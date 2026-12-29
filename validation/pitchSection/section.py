# -- One Pitch of a Cooled Wall in Finite Elements -- #

'''

Half a pitch of a regeneratively cooled wall, heated, pressurized and cycled in CalculiX on a Gmsh mesh.

The section runs from the middle of a channel to the middle of a rib, one layer of 20-node bricks with reduced
integration thick. Both sides are planes through the axis and stay so. The far face moves along the axis as one, by a
strain that is given or by the one that leaves a given force on it (generalized plane strain).

- `mesh` draws a rectangular or a round channel under a wall, with a closeout that may be another metal.
- `heat` solves the conduction, steady or through a cycle, with a film on each wetted face.
- `cycle` takes it through static steps, each with the section's temperatures, pressures and axial strain or force. Metals
  are elastic and plastic with linear kinematic hardening, or perfectly plastic, all against temperature.
- `limit` finds how many times its pressures the section carries before it collapses.

The scripts beside it use it: `cylinders.py` on the copper cylinders NASA cycled to failure, `jacket.py` on an engine and
`bimetal.py` on an engine whose jacket is a second alloy.
Run in an environment with gmsh, numpy, scipy and CalculiX (conda-forge: calculix gmsh).

Lengths are meters, stresses pascals and temperatures kelvin. x runs outward along the channel's middle, y round the axis.

Author: Sean Bowman

'''

# Standard library imports
import math
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass, field

# Third-party imports
import gmsh
import numpy as np

ccx = shutil.which('ccx') or os.path.join(sys.prefix, 'Library', 'bin', 'ccx.exe')
scale = 1e3                 # the decks are in mm, N, MPa and s, which keeps their numbers near one
# CalculiX's 20-node brick in Gmsh's node order
order = [0, 1, 2, 3, 4, 5, 6, 7, 8, 11, 13, 9, 16, 18, 19, 17, 10, 12, 14, 15]
faces = {1: (0, 1, 2, 3), 2: (4, 7, 6, 5), 3: (0, 4, 5, 1), 4: (1, 5, 6, 2), 5: (2, 6, 7, 3), 6: (3, 7, 4, 0)}

#----------------------------------------------------------------------#
# -- Metals -- #
#----------------------------------------------------------------------#

@dataclass
class Metal:

    '''

    A metal against temperature.

    Attributes:
    -----------
    temperature : list
        [K], rising, that every list below is at.
    modulus, yieldStrength, hardening : list
        [Pa]; the hardening is the slope of stress on plastic strain.
    expansion : list
        Thermal strain from `reference` [-].
    conductivity, heat : list
        [W/m/K], [J/kg/K].
    density : float
        [kg/m^3].
    reference : float
        The temperature the expansion is measured from [K].

    '''

    temperature:   list
    modulus:       list
    yieldStrength: list
    hardening:     list
    expansion:     list
    conductivity:  list = field(default_factory = list)
    heat:          list = field(default_factory = list)
    density:       float = 8900.0
    reference:     float = 294.0
    poisson:       float = 0.34

    def strain(self, temperature):

        '''The free thermal strain at a temperature [-].'''

        return np.interp(temperature, self.temperature, self.expansion)

    def deck(self, name: str, hardens: bool = True, plastic: bool = True) -> str:

        '''The metal's cards.'''

        lines = [f'*MATERIAL, NAME={name}', '*ELASTIC']
        lines += [f'{1e-6*E:.6g}, {self.poisson:g}, {T:g}' for E, T in zip(self.modulus, self.temperature)]
        if plastic:
            lines.append('*PLASTIC, HARDENING=KINEMATIC' if hardens else '*PLASTIC')
            for sy, H, T in zip(self.yieldStrength, self.hardening, self.temperature):
                lines += [f'{1e-6*sy:.6g}, 0., {T:g}', f'{1e-6*(sy + (10.0*H if hardens else 0.0)):.8g}, 10., {T:g}']
        lines.append(f'*EXPANSION, ZERO={self.reference:g}')
        for strain, T in zip(self.expansion, self.temperature):
            # The secant coefficient, its limit taken either side of the reference
            near = abs(T - self.reference) < 1.0
            secant = (self.strain(T + 5.0) - self.strain(T - 5.0)) / 10.0 if near else strain / (T - self.reference)
            lines.append(f'{secant:.6g}, {T:g}')
        if self.conductivity:
            lines.append('*CONDUCTIVITY')
            lines += [f'{k:.6g}, {T:g}' for k, T in zip(self.conductivity, self.temperature)]          # W/m/K is mW/mm/K
            lines.append('*SPECIFIC HEAT')
            lines += [f'{1e6*c:.6g}, {T:g}' for c, T in zip(self.heat, self.temperature)]              # mJ/t/K
            lines += ['*DENSITY', f'{1e-12*self.density:.6g}']                                          # t/mm^3
        return '\n'.join(lines) + '\n'

#----------------------------------------------------------------------#
# -- The section -- #
#----------------------------------------------------------------------#

@dataclass
class Shape:

    '''

    Half a pitch: the gas side's radius, the hot wall over the channel, the channel and the shell over it [m], and how many
    pitches go round, which need not come out whole. The channel is a rectangle with sharp corners, or `round` a circle; a width
    of zero leaves a plain ring, whose wall is the hot wall's and the shell's together. `closeout` [m] is how much of the shell
    over a round channel is the wall's own metal, with the other metal round it; zero leaves the whole shell the other's.

    '''

    radius: float
    wall:   float
    width:  float
    depth:  float
    shell:  float
    count:  float
    round:  bool = False
    closeout: float = 0.0

    @property
    def bond(self) -> float:

        '''The radius the two metals meet at [m].'''

        return self.radius + self.wall + self.depth + self.closeout

    @property
    def half(self) -> float:

        '''Half the angle a pitch turns through [rad].'''

        return math.pi / self.count

class Mesh:

    '''The bricks, their nodes [m], and each surface as (element, face).'''

    def __init__(self, shape: Shape, size: float, coarse: float | None = None, thickness: float | None = None):

        self.shape, self.thickness = shape, thickness or 0.5 * shape.wall
        r, t, w, d, s, half = shape.radius, shape.wall, shape.width, shape.depth, shape.shell, shape.half
        coarse = coarse or 3.0 * size
        gmsh.initialize()
        gmsh.option.setNumber('General.Terminal', 0)
        try:
            geo, top = gmsh.model.geo, r + t + d + s
            point = lambda x, y, fine: geo.addPoint(x, y, 0.0, size if fine else coarse)
            center = geo.addPoint(0.0, 0.0, 0.0)
            spoke = lambda radius, fine: point(radius * math.cos(half), radius * math.sin(half), fine)
            if shape.round:
                a = 0.5 * d
                middle = geo.addPoint(r + t + a, 0.0, 0.0)
                p = [point(r, 0.0, True), spoke(r, True), spoke(r + t + a, True), spoke(top, False), point(top, 0.0, False),
                     point(r + t + d, 0.0, False), point(r + t + a, a, True), point(r + t, 0.0, True)]
                gas = geo.addCircleArc(p[0], center, p[1])
                back = geo.addCircleArc(p[3], center, p[4])
                bore = [geo.addCircleArc(p[5], middle, p[6]), geo.addCircleArc(p[6], middle, p[7])]
                lower = geo.addLine(p[7], p[0])
                rib = [geo.addLine(p[1], p[2])]
                if shape.closeout:
                    ends = [point(shape.bond, 0.0, True), spoke(shape.bond, True)]
                    bond, rib = geo.addCircleArc(ends[1], center, ends[0]), [*rib, geo.addLine(p[2], ends[1])]
                    inner = [gas, *rib, bond, geo.addLine(ends[0], p[5]), *bore, lower]
                    outer = [geo.addLine(ends[1], p[3]), back, geo.addLine(p[4], ends[0]), -bond]
                    loops = [geo.addPlaneSurface([geo.addCurveLoop(lines)]) for lines in (inner, outer)]
                else:
                    loops = [geo.addPlaneSurface([geo.addCurveLoop([gas, *rib, geo.addLine(p[2], p[3]), back, geo.addLine(p[4], p[5]),
                                                                    *bore, lower])])]
                geo.synchronize()
                gmsh.option.setNumber('Mesh.Algorithm', 8)
                gmsh.option.setNumber('Mesh.RecombinationAlgorithm', 2)
            elif shape.width == 0.0:
                rows = [[point(radius, 0.0, True), spoke(radius, True)] for radius in (r, top)]
                over = [geo.addCircleArc(row[0], center, row[1]) for row in rows]
                up = [geo.addLine(rows[0][j], rows[1][j]) for j in range(2)]
                for curve, n in ((over, max(round(half * r / size), 2)), (up, max(round((top - r) / size), 2))):
                    for line in curve:
                        geo.mesh.setTransfiniteCurve(line, n + 1)
                loops = [geo.addPlaneSurface([geo.addCurveLoop([over[0], up[1], -over[1], -up[0]])])]
                geo.mesh.setTransfiniteSurface(loops[0])
                geo.synchronize()
            else:
                # Six blocks: wall, channel's height and closeout, over the channel and over the rib
                levels, n = [r, r + t, r + t + d, top], [max(round(v / size), 2) for v in (t, d)] + [max(round(s / coarse), 3)]
                across = [max(round(0.5 * w / size), 2), max(round(0.5 * (2.0 * half * r - w) / size), 2)]
                rows = []
                for radius in levels:
                    # Levels are arcs on the gas side and the back, and flats at the channel's floor and roof
                    side = 0.5 * w
                    beside = math.sqrt(radius**2 - side**2) if radius in (r, top) else radius
                    rows.append([point(radius, 0.0, True), point(beside, side, True),
                                 spoke(radius if radius in (r, top) else radius / math.cos(half), True)])
                arc = lambda k, a, b: geo.addCircleArc(a, center, b) if k in (0, 3) else geo.addLine(a, b)
                over = [[arc(k, row[0], row[1]), arc(k, row[1], row[2])] for k, row in enumerate(rows)]
                up = [[geo.addLine(rows[k][j], rows[k + 1][j]) for j in range(3)] for k in range(3)]
                for k in range(4):
                    for j in range(2):
                        geo.mesh.setTransfiniteCurve(over[k][j], across[j] + 1)
                for k in range(3):
                    for j in range(3):
                        geo.mesh.setTransfiniteCurve(up[k][j], n[k] + 1, 'Progression', 1.25 if k == 2 else 1.0)
                loops = []
                for k in range(3):
                    for j in range(2):
                        if (k, j) == (1, 0):
                            continue
                        loops.append(geo.addPlaneSurface([geo.addCurveLoop([over[k][j], up[k][j + 1], -over[k + 1][j], -up[k][j]])]))
                        geo.mesh.setTransfiniteSurface(loops[-1])
                geo.synchronize()
            for surface in loops:
                geo.mesh.setRecombine(2, surface)
            geo.extrude([(2, surface) for surface in loops], 0.0, 0.0, self.thickness, numElements = [1], recombine = True)
            geo.synchronize()
            gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 1)
            gmsh.option.setNumber('Mesh.SecondOrderIncomplete', 1)
            gmsh.model.mesh.generate(3)
            gmsh.model.mesh.setOrder(2)
            tags, places, _ = gmsh.model.mesh.getNodes()
            kinds, _, nodes = gmsh.model.mesh.getElements(3)
            if list(kinds) != [17]:
                raise RuntimeError(f'the section did not mesh into bricks alone: {list(kinds)}')
        finally:
            gmsh.finalize()
        used = np.asarray(nodes[0]).reshape(-1, 20)[:, order]
        kept, self.elements = np.unique(used, return_inverse = True)
        self.elements = self.elements.reshape(-1, 20)
        where = np.empty(int(max(tags)) + 1, dtype = int)
        where[np.asarray(tags, dtype = int)] = np.arange(len(tags))
        self.nodes = np.asarray(places).reshape(-1, 3)[where[kept]]
        self._surfaces()

    def _surfaces(self) -> None:

        '''Sorts the outside faces into the gas side, the channel and the back, and the nodes on each plane.'''

        shape, small = self.shape, 1e-3 * self.shape.wall
        seen = {}
        for face, corners in faces.items():
            for k, nodes in enumerate(self.elements[:, corners]):
                seen.setdefault(tuple(sorted(nodes)), []).append((k, face))
        x, y, z = self.nodes.T
        radial, angle = np.hypot(x, y), np.arctan2(y, x)
        self.gas, self.channel, self.back = [], [], []
        for corners, owners in seen.items():
            corners = list(corners)
            if len(owners) > 1 or np.ptp(z[corners]) < small:
                continue
            if np.all(np.abs(radial[corners] - shape.radius) < small):
                self.gas.append(owners[0])
            elif np.all(np.abs(radial[corners] - shape.radius - shape.wall - shape.depth - shape.shell) < small):
                self.back.append(owners[0])
            elif np.all(np.abs(y[corners]) < small) or np.all(np.abs(angle[corners] - shape.half) * radial[corners] < small):
                continue
            else:
                self.channel.append(owners[0])
        self.middle = np.nonzero(np.abs(y) < small)[0]
        self.rib = np.nonzero(np.abs(angle - shape.half) * radial < small)[0]
        self.near, self.far = np.nonzero(np.abs(z) < small)[0], np.nonzero(np.abs(z - self.thickness) < small)[0]
        # What is over the channel's outer side, or over the bond, may be another metal
        if shape.closeout:
            self.closeout = radial[self.elements[:, :8]].mean(axis = 1) > shape.bond
            self.bonded = np.nonzero((np.abs(radial - shape.bond) < small) & (np.abs(z) < small))[0]
            self.bonded = self.bonded[np.argsort(angle[self.bonded])]
        else:
            self.closeout = self.nodes[self.elements[:, :8], 0].mean(axis = 1) > shape.radius + shape.wall + shape.depth

    def nearest(self, x: float, y: float) -> int:

        '''The node on the near face nearest a point [m].'''

        there = self.nodes[self.near]
        return int(self.near[np.argmin(np.hypot(there[:, 0] - x, there[:, 1] - y))])

    def deck(self) -> str:

        '''The nodes, elements, metals' sets and surfaces.'''

        lines = ['*NODE, NSET=ALL']
        lines += [f'{k + 1}, {scale*p[0]:.9g}, {scale*p[1]:.9g}, {scale*p[2]:.9g}' for k, p in enumerate(self.nodes)]
        for name, chosen in (('INNER', ~self.closeout), ('OUTER', self.closeout)):
            lines.append(f'*ELEMENT, TYPE=C3D20R, ELSET={name}')
            for k in np.nonzero(chosen)[0]:
                ids = [str(n + 1) for n in self.elements[k]]
                lines += [f'{k + 1}, ' + ', '.join(ids[:12]) + ',', ', '.join(ids[12:])]
        for name, nodes in (('MIDDLE', self.middle), ('RIB', self.rib), ('NEAR', self.near), ('FAR', self.far)):
            lines.append(f'*NSET, NSET={name}')
            lines += [', '.join(str(n + 1) for n in nodes[k:k + 12]) for k in range(0, len(nodes), 12)]
        for name, held in (('GAS', self.gas), ('CHANNEL', self.channel)):
            lines.append(f'*SURFACE, NAME={name}')
            lines += [f'{k + 1}, S{face}' for k, face in held]
        return '\n'.join(lines) + '\n'

    def held(self, given: bool) -> str:

        '''The rib's middle kept on its plane through the axis and, unless its strain is given, the far face moving as one.'''

        half, lead, lines = self.shape.half, int(self.far[0]), ['*EQUATION']
        for n in self.rib:
            lines += ['2', f'{n + 1}, 2, {math.cos(half):.12g}, {n + 1}, 1, {-math.sin(half):.12g}']
        if not given:
            for n in self.far[1:]:
                lines += ['2', f'{n + 1}, 3, 1., {lead + 1}, 3, -1.']
        return '\n'.join(lines) + '\n'

#----------------------------------------------------------------------#
# -- CalculiX -- #
#----------------------------------------------------------------------#

def run(path: str, threads: int = 1) -> None:

    '''CalculiX on `<path>.inp`.'''

    library = os.path.dirname(os.path.dirname(os.path.abspath(ccx)))
    environment = dict(os.environ, OMP_NUM_THREADS = str(threads))
    # conda-forge's Windows build keeps ARPACK apart from CalculiX's own folder
    environment['PATH'] = os.pathsep.join([os.path.join(library, 'bin'), os.path.join(library, 'mingw-w64', 'bin'), environment['PATH']])
    with open(path + '.log', 'w') as log:
        code = subprocess.run([ccx, '-i', os.path.basename(path)], cwd = os.path.dirname(os.path.abspath(path)), stdout = log,
                              stderr = log, env = environment).returncode
    with open(path + '.log') as log:
        text = log.read()
    if code or 'Job finished' not in text:
        wrong = [line.strip() for line in text.splitlines() if 'ERROR' in line]
        raise RuntimeError(f'CalculiX stopped on {os.path.basename(path)}: {" ".join(wrong[-3:]) or text[-300:]}')

def readFrd(path: str, nodeCount: int, wanted: tuple) -> dict:

    '''Every written state of the named nodal results in an .frd file: name to (states, nodes, components), with 'time'.'''

    found, times, block, name = {key: [] for key in wanted}, {key: [] for key in wanted}, None, None
    with open(path) as handle:
        for line in handle:
            if line.startswith('  100CL'):
                time = float(line[12:24])
            elif line.startswith(' -4'):
                name = line.split()[1]
                block, components = (np.full((nodeCount, 6), np.nan), 0) if name in wanted else (None, 0)
            elif block is not None and line.startswith(' -1'):
                values = [float(line[k:k + 12]) for k in range(13, len(line.rstrip()), 12)]
                block[int(line[3:13]) - 1, :len(values)] = values
                components = max(components, len(values))
            elif line.startswith(' -3') and block is not None:
                found[name].append(block[:, :components])
                times[name].append(time)
                block = None
    return {key: np.array(states) for key, states in found.items()} | {'time': {key: np.array(t) for key, t in times.items()}}

def heat(mesh: Mesh, metals: tuple, folder: str, name: str, start: float, steps: list) -> tuple:

    '''

    The section's temperatures.

    Parameters:
    -----------
    metals : tuple
        Of the wall and the closeout.
    start : float
        The uniform temperature it begins at [K].
    steps : list
        Of (duration [s], greatest increment [s], gas film, coolant film), each film ((h, T) at the step's start and at its
        end), in W/m^2/K and K. A duration of None is a steady state on the films at its end.

    Returns:
    --------
    tuple
        Times [s] and temperatures at every node [K], (times, nodes).

    '''

    text = mesh.deck() + metals[0].deck('WALL', plastic = False) + metals[1].deck('CLOSEOUT', plastic = False)
    text += '*SOLID SECTION, ELSET=INNER, MATERIAL=WALL\n*SOLID SECTION, ELSET=OUTER, MATERIAL=CLOSEOUT\n'
    text += f'*INITIAL CONDITIONS, TYPE=TEMPERATURE\nALL, {start:g}\n'
    clock, amplitudes = 0.0, []
    # One amplitude a film quantity through the whole history, on the total time
    for index, key in enumerate(('GAS', 'CHANNEL')):
        for part, quantity in enumerate(('H', 'T')):
            points, clock = [], 0.0
            for duration, _, *films in steps:
                length = duration or 1.0
                points += [(clock + 1e-9, films[index][0][part]), (clock + length, films[index][1][part])]
                clock += length
            # W/m^2/K is 1e-3 mW/mm^2/K
            factor = 1e-3 if quantity == 'H' else 1.0
            amplitudes.append(f'*AMPLITUDE, NAME={key[:3]}{quantity}, TIME=TOTAL TIME\n'
                              + '\n'.join(f'{t:.9g}, {factor*v:.8g}' for t, v in points) + '\n')
    text += ''.join(amplitudes)
    for duration, increment, *_ in steps:
        text += '*STEP, INC=100000\n'
        text += ('*HEAT TRANSFER, STEADY STATE\n1., 1.\n' if duration is None else
                 f'*HEAT TRANSFER, DIRECT\n{increment:g}, {duration:g}\n')
        for key, held in (('GAS', mesh.gas), ('CHA', mesh.channel)):
            text += f'*FILM, OP=NEW, AMPLITUDE={key}T, FILM AMPLITUDE={key}H\n'
            text += '\n'.join(f'{k + 1}, F{face}, 1., 1.' for k, face in held) + '\n'
        text += '*NODE FILE\nNT\n*END STEP\n'
    path = os.path.join(folder, name)
    with open(path + '.inp', 'w', newline = '\n') as handle:
        handle.write(text)
    run(path)
    found = readFrd(path + '.frd', len(mesh.nodes), ('NDTEMP',))
    return found['time']['NDTEMP'], found['NDTEMP'][:, :, 0]

@dataclass
class State:

    '''

    The section at the end of a static step: temperatures at every node [K], the gas's and the coolant's pressure [Pa], and
    the axial strain [-] or, where that is None, the axial force on the half pitch [N].

    '''

    temperature: np.ndarray
    gas:         float
    coolant:     float
    strain:      float | None = None
    force:       float = 0.0

def cycle(mesh: Mesh, metals: tuple, folder: str, name: str, start: float, states: list, hardens: bool = True, plastic: bool = True,
          large: bool = True, increments: int = 1, threads: int = 1) -> dict:

    '''

    The section through a history of states, from rest at `start` [K].

    Returns:
    --------
    dict
        Nodal results after each state: 'DISP' [m], 'STRESS' [Pa], 'MESTRAIN' (mechanical strain) and 'PE' (plastic strain).
        Tensors are xx, yy, zz, xy, yz, zx.

    '''

    text = mesh.deck()
    text += metals[0].deck('WALL', hardens, plastic) + metals[1].deck('CLOSEOUT', hardens, plastic)
    text += '*SOLID SECTION, ELSET=INNER, MATERIAL=WALL\n*SOLID SECTION, ELSET=OUTER, MATERIAL=CLOSEOUT\n'
    given, lead = states[0].strain is not None, int(mesh.far[0])
    text += mesh.held(given)
    text += f'*INITIAL CONDITIONS, TYPE=TEMPERATURE\nALL, {start:g}\n*BOUNDARY\nMIDDLE, 2, 2\nNEAR, 3, 3\n'
    for state in states:
        text += f'*STEP, INC=1000{", NLGEOM" if large else ""}\n*STATIC\n{1.0/increments:g}, 1., 1e-6, {1.0/increments:g}\n'
        if given:
            text += f'*BOUNDARY\nFAR, 3, 3, {state.strain*scale*mesh.thickness:.9g}\n'
        else:
            text += f'*CLOAD, OP=NEW\n{lead + 1}, 3, {state.force:.9g}\n'
        there = np.broadcast_to(state.temperature, len(mesh.nodes))
        text += '*TEMPERATURE\n' + '\n'.join(f'{k + 1}, {T:.6g}' for k, T in enumerate(there)) + '\n'
        text += '*DLOAD, OP=NEW\n'
        for held, pressure in ((mesh.gas, state.gas), (mesh.channel, state.coolant)):
            text += '\n'.join(f'{k + 1}, P{face}, {1e-6*pressure:.8g}' for k, face in held) + '\n'
        text += f'*NODE FILE, FREQUENCY={increments*1000}\nU\n*EL FILE, FREQUENCY={increments*1000}\nS, ME, PEEQ\n*END STEP\n'
    path = os.path.join(folder, name)
    with open(path + '.inp', 'w', newline = '\n') as handle:
        handle.write(text)
    run(path, threads)
    found = readFrd(path + '.frd', len(mesh.nodes), ('DISP', 'STRESS', 'MESTRAIN', 'PE'))
    return {'DISP': found['DISP'][:, :, :3] / scale, 'STRESS': 1e6 * found['STRESS'], 'MESTRAIN': found['MESTRAIN'],
            'PE': found['PE'][:, :, 0] if plastic else np.zeros(found['DISP'].shape[:2])}

def limit(mesh: Mesh, metals: tuple, folder: str, name: str, temperature: np.ndarray, gas: float, coolant: float, force: float | None,
          most: float) -> float:

    '''

    How many times its pressures and axial force the section carries before it collapses, perfectly plastic at small
    displacements with each point's yield at its own temperature.

    The loads rise together until the solver finds no equilibrium, so the answer is the last share it did find one at, to a
    thousandth. Expansion is left out: a thermal stress balances itself and does not move the limit.

    Parameters:
    -----------
    temperature : np.ndarray
        At every node [K].
    gas, coolant : float
        [Pa].
    force : float | None
        Along the axis on the half pitch [N]; None holds it from straining that way.
    most : float
        The largest multiple tried [-].

    '''

    still = [Metal(metal.temperature, metal.modulus, metal.yieldStrength, metal.hardening, [0.0] * len(metal.temperature),
                   reference = metal.reference, poisson = metal.poisson) for metal in metals]
    text = mesh.deck() + still[0].deck('WALL', False) + still[1].deck('CLOSEOUT', False)
    text += '*SOLID SECTION, ELSET=INNER, MATERIAL=WALL\n*SOLID SECTION, ELSET=OUTER, MATERIAL=CLOSEOUT\n' + mesh.held(force is None)
    text += '*INITIAL CONDITIONS, TYPE=TEMPERATURE\n' + '\n'.join(f'{k + 1}, {T:.6g}' for k, T in enumerate(temperature)) + '\n'
    text += '*BOUNDARY\nMIDDLE, 2, 2\nNEAR, 3, 3\n*STEP, INC=1000\n*STATIC\n0.02, 1., 1e-5, 0.02\n'
    text += '*BOUNDARY\nFAR, 3, 3\n' if force is None else f'*CLOAD\n{int(mesh.far[0]) + 1}, 3, {most*force:.9g}\n'
    text += '*DLOAD\n'
    for held, pressure in ((mesh.gas, gas), (mesh.channel, coolant)):
        text += '\n'.join(f'{k + 1}, P{face}, {1e-6*most*pressure:.8g}' for k, face in held) + '\n'
    text += '*NODE FILE, FREQUENCY=1000\nU\n*END STEP\n'
    path = os.path.join(folder, name)
    with open(path + '.inp', 'w', newline = '\n') as handle:
        handle.write(text)
    try:
        run(path)
    except RuntimeError:
        # It is meant to stop short of the whole load
        pass
    share = 0.0
    with open(path + '.sta') as handle:
        for line in handle:
            cells = line.split()
            if len(cells) == 7 and cells[0] == '1' and cells[2].isdigit():
                share = float(cells[5])
    if share > 0.999:
        raise RuntimeError(f'{name} carries more than {most:.2f} times its load')
    return share * most

def effective(strain: np.ndarray) -> np.ndarray:

    '''The equivalent strain of a tensor's six components, xx, yy, zz, xy, yz, zx (tensor shears) [-].'''

    normal = strain[..., :3] - strain[..., :3].mean(axis = -1, keepdims = True)
    return np.sqrt(2.0 / 3.0 * (np.sum(normal**2, axis = -1) + 2.0 * np.sum(strain[..., 3:6]**2, axis = -1)))

def strainRange(history: np.ndarray) -> np.ndarray:

    '''The largest equivalent strain between any two states, (states, nodes, 6) to (nodes) [-].'''

    largest = np.zeros(history.shape[1])
    for k in range(len(history) - 1):
        largest = np.maximum(largest, effective(history[k + 1:] - history[k]).max(axis = 0))
    return largest

if __name__ == '__main__':
    raise SystemExit('run cylinders.py or jacket.py')
