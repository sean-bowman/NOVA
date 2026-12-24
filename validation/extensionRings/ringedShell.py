# -- Cross-Check: Ringed Extensions Against Finite Elements -- #

'''

The formulas of `NOVA.extensionRings` against a finite-element solution of the same shells.

    python ringedShell.py [results.json]

The section of the shell and its rings is meshed in eight-node quadrilaterals and the displacements go round it as
cos n a, so each number of waves is a small problem of its own and nothing is assumed of a thin shell. A buckling
load is the factor on the outside pressure at which the stiffness, the prestress and the turning of the pressure
with the wall add to nothing.

    known     a cylinder held round at its ends under pressure on its side, against Donnell's equation, and a
              free ring, against Levy's 3 E I / R^3: these check the finite elements
    bays      cones between two rings, against `bayPressure` with no knockdown and no yield
    engines   extensions as `stiffenExtension` rings them, each with its own temperatures and pressures: what the
              whole shell buckles at against what the weakest bay is given, and the greatest hoop stress the side
              load puts in each ring, wherever it stands, against the module's before its allowance

Runs in NOVA's environment in under a minute.

'''

import json
import math
import os
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, eigsh, splu

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', '..', 'src'))
from NOVA import extensionRings as rings            # noqa: E402
from NOVA.materials import shellCurves              # noqa: E402

poisson = rings.poisson
gauss = 1.0 / math.sqrt(3.0)
points = [(-gauss, -gauss), (gauss, -gauss), (gauss, gauss), (-gauss, gauss)]

def shapes(a: float, b: float) -> tuple:

    '''The eight shape functions of a serendipity quadrilateral and their slopes, corners first.'''

    corners = np.array([(-1, -1), (1, -1), (1, 1), (-1, 1)], dtype = float)
    n, da, db = np.zeros(8), np.zeros(8), np.zeros(8)
    for i, (p, q) in enumerate(corners):
        n[i] = 0.25 * (1 + p*a) * (1 + q*b) * (p*a + q*b - 1)
        da[i] = 0.25 * p * (1 + q*b) * (2*p*a + q*b)
        db[i] = 0.25 * q * (1 + p*a) * (p*a + 2*q*b)
    for i, q in ((4, -1.0), (6, 1.0)):
        n[i], da[i], db[i] = 0.5 * (1 - a*a) * (1 + q*b), -a * (1 + q*b), 0.5 * q * (1 - a*a)
    for i, p in ((5, 1.0), (7, -1.0)):
        n[i], da[i], db[i] = 0.5 * (1 - b*b) * (1 + p*a), 0.5 * p * (1 - b*b), -b * (1 + p*a)
    return n, da, db

class Section:

    '''The half section of a shell with blades on its outside, meshed.'''

    def __init__(self, axial, radius, thickness: float, modulus, blades: list, step: float) -> None:

        # Axial places every element starts at: the ends, both sides of each blade, and steps between
        self.axial, self.radius, self.thickness = np.asarray(axial), np.asarray(radius), thickness
        self.across = np.hypot(1.0, np.gradient(self.radius, self.axial))
        self.modulusAt = np.asarray(modulus) * np.ones_like(self.axial)
        marks = sorted({float(axial[0]), float(axial[-1])} | {round(edge, 9) for middle, width, _ in blades
                                                               for edge in (middle - 0.5 * width, min(middle + 0.5 * width, axial[-1]))})
        columns = [marks[0]]
        for low, high in zip(marks[:-1], marks[1:]):
            count = max(1, math.ceil((high - low) / step))
            columns += list(np.linspace(low, high, count + 1)[1:])
        self.nodes, self.index, self.elements, self.moduli = [], {}, [], []
        self.pressed, self.held, self.inner = [], [], []
        for low, high in zip(columns[:-1], columns[1:]):
            middle = 0.5 * (low + high)
            inside, outside = (lambda x: self.at(x, 0.0)), (lambda x: self.at(x, 1.0))
            element = self.add([(low, inside(low)), (high, inside(high)), (high, outside(high)), (low, outside(low))], middle)
            self.pressed.append((element, middle))
            for center, width, height in blades:
                if abs(middle - center) < 0.5 * width:
                    top = outside(center) + height
                    rows = max(4, math.ceil(height / step))
                    for row in range(rows):
                        part = [(1 - share) for share in (row / rows, (row + 1) / rows)]
                        levels = [[top + (outside(x) - top) * p for x in (low, high)] for p in part]
                        self.add([(low, levels[0][0]), (high, levels[0][1]), (high, levels[1][1]), (low, levels[1][0])], middle)
        self.nodes = np.array(self.nodes)
        self.columns = np.array(columns)

    def at(self, x: float, share: float) -> float:

        return float(np.interp(x, self.axial, self.radius) + share * self.thickness * np.interp(x, self.axial, self.across))

    def node(self, x: float, r: float) -> int:

        key = (round(1e8 * x), round(1e8 * r))
        if key not in self.index:
            self.index[key] = len(self.nodes)
            self.nodes.append((x, r))
        return self.index[key]

    def add(self, corners: list, middle: float) -> int:

        sides = [tuple(0.5 * (np.array(corners[i]) + np.array(corners[(i + 1) % 4]))) for i in range(4)]
        self.elements.append([self.node(*place) for place in corners + sides])
        self.moduli.append(float(np.interp(middle, self.axial, self.modulusAt)))
        return len(self.elements) - 1

    def nearest(self, x: float, r: float) -> int:

        return int(np.argmin(np.hypot(self.nodes[:, 0] - x, self.nodes[:, 1] - r)))

    def gaussPoints(self):

        '''Every integration point: its element, shape functions, slopes along the axis and the radius, radius and area.'''

        for number, element in enumerate(self.elements):
            place = self.nodes[element]
            for a, b in points:
                n, da, db = shapes(a, b)
                jacobian = np.array([da @ place, db @ place])
                slopes = np.linalg.solve(jacobian, np.array([da, db]))
                yield number, element, n, slopes[0], slopes[1], float(n @ place[:, 1]), abs(np.linalg.det(jacobian))

    def strain(self, n: int, shape, dx, dr, r: float) -> np.ndarray:

        '''Strains (axial, radial, hoop, axial-radial, axial-hoop, radial-hoop) over displacements (axial, radial, hoop).'''

        matrix = np.zeros((6, 24))
        matrix[0, 0::3], matrix[1, 1::3] = dx, dr
        matrix[2, 1::3], matrix[2, 2::3] = shape / r, n * shape / r
        matrix[3, 0::3], matrix[3, 1::3] = dr, dx
        matrix[4, 0::3], matrix[4, 2::3] = -n * shape / r, dx
        matrix[5, 1::3], matrix[5, 2::3] = -n * shape / r, dr - shape / r
        return matrix

    def stiffness(self, n: int, prestress: dict | None = None, pressure = None) -> tuple:

        '''The stiffness for n waves, and with a prestress and a pressure what they add to it.'''

        lame = poisson / ((1 + poisson) * (1 - 2 * poisson))
        elastic = np.diag([1 / (1 + poisson)] * 3 + [0.5 / (1 + poisson)] * 3)
        elastic[:3, :3] += lame
        rows, columns, stiff, stress = [], [], [], []
        # A full turn's integral of cos^2 is pi; of 1, for no waves, 2 pi
        turn = math.pi if n else 2.0 * math.pi
        parts = {}
        for count, (number, element, shape, dx, dr, r, area) in enumerate(self.gaussPoints()):
            strain = self.strain(n, shape, dx, dr, r)
            weight = turn * r * area
            matrix, extra = parts.setdefault(number, (np.zeros((24, 24)), np.zeros((24, 24))))
            matrix += self.moduli[number] * weight * strain.T @ elastic @ strain
            if prestress is not None:
                x, radial, hoop, shear = prestress[count]
                for own in range(3):
                    along, out, around = (np.zeros(24) for _ in range(3))
                    along[own::3], out[own::3] = dx, dr
                    around[own::3] = {0: -n, 1: -n, 2: n}[own] * shape / r
                    if own == 1:
                        around[2::3] = -shape / r
                    elif own == 2:
                        around[1::3] = shape / r
                    extra += weight * (x * np.outer(along, along) + radial * np.outer(out, out) + hoop * np.outer(around, around)
                                       + shear * (np.outer(along, out) + np.outer(out, along)))
        if pressure is not None:
            # The outside pressure stays square to the wall as it moves: minus the pressure on the volume it sweeps
            for number, middle in self.pressed:
                element = self.elements[number]
                edge = [element[3], element[6], element[2]]
                place = self.nodes[edge]
                for a, w in ((-math.sqrt(0.6), 5/9), (0.0, 8/9), (math.sqrt(0.6), 5/9)):
                    shape = np.array([0.5 * a * (a - 1), 1 - a*a, 0.5 * a * (a + 1)])
                    slope = np.array([a - 0.5, -2 * a, a + 0.5])
                    x1, r1 = slope @ place
                    r = shape @ place[:, 1]
                    rowsOf = {}
                    for own, position in enumerate((3, 6, 2)):
                        for axis in range(3):
                            rowsOf[(axis, own)] = 3 * position + axis
                    u, v, wide = np.zeros(24), np.zeros(24), np.zeros(24)
                    du, dw = np.zeros(24), np.zeros(24)
                    for own in range(3):
                        u[rowsOf[(0, own)]], wide[rowsOf[(1, own)]], v[rowsOf[(2, own)]] = (shape[own],) * 3
                        du[rowsOf[(0, own)]], dw[rowsOf[(1, own)]] = (slope[own],) * 2
                    form = (r * (np.outer(u, dw) - np.outer(wide, du)) - x1 * (2 * n * np.outer(v, wide) + np.outer(v, v)
                            + np.outer(wide, wide)) + r1 * (2 * n * np.outer(u, v) + np.outer(u, wide)))
                    # The pressure times twice the swept volume's quadratic part, made symmetric
                    value = -0.5 * math.pi * w * float(pressure(middle)) * (form + form.T)
                    parts[number][1][:] += value
        for number, (matrix, extra) in parts.items():
            freedom = np.array([3 * node + axis for node in self.elements[number] for axis in range(3)])
            rows.append(np.repeat(freedom, 24))
            columns.append(np.tile(freedom, 24))
            stiff.append(matrix.ravel())
            stress.append(extra.ravel())
        size = 3 * len(self.nodes)
        place = (np.concatenate(rows), np.concatenate(columns))
        return tuple(coo_matrix((np.concatenate(values), place), shape = (size, size)).tocsc() for values in (stiff, stress))

    def holds(self, ends: str) -> np.ndarray:

        '''The displacements left free: 'joint' clamps the first section, 'round' keeps both ends round and lets them slide.'''

        free = np.ones(3 * len(self.nodes), dtype = bool)
        for x in ((self.axial[0],) if ends == 'joint' else (self.axial[0], self.axial[-1]) if ends == 'round' else ()):
            at = np.nonzero(np.abs(self.nodes[:, 0] - x) < 1e-9)[0]
            for axis in ((0, 1, 2) if ends == 'joint' else (1, 2)):
                free[3 * at + axis] = False
        return free

    def prestress(self, pressure, ends: str) -> dict:

        '''The stress the outside pressure puts at every integration point before anything buckles.'''

        stiff, _ = self.stiffness(0)
        load = np.zeros(3 * len(self.nodes))
        for number, middle in self.pressed:
            edge = [self.elements[number][i] for i in (3, 6, 2)]
            place = self.nodes[edge]
            for a, w in ((-math.sqrt(0.6), 5/9), (0.0, 8/9), (math.sqrt(0.6), 5/9)):
                shape = np.array([0.5 * a * (a - 1), 1 - a*a, 0.5 * a * (a + 1)])
                x1, r1 = np.array([a - 0.5, -2 * a, a + 0.5]) @ place
                push = 2 * math.pi * float(shape @ place[:, 1]) * w * float(pressure(middle))
                for own, node in enumerate(edge):
                    load[3 * node] += push * r1 * shape[own]
                    load[3 * node + 1] -= push * x1 * shape[own]
        free = self.holds(ends)
        free[2::3] = False      # no swirl
        if ends != 'joint':
            free[3 * self.nearest(self.axial[0], self.radius[0])] = False
            if ends == 'round':
                # The ends hold the shell round but the prestress is the pressure's alone, as Donnell's equation has it
                free[1::3] = True
        moved = np.zeros(len(load))
        moved[free] = splu(stiff[free][:, free]).solve(load[free])
        found = {}
        lame = poisson / ((1 + poisson) * (1 - 2 * poisson))
        for count, (number, element, shape, dx, dr, r, _) in enumerate(self.gaussPoints()):
            strain = self.strain(0, shape, dx, dr, r) @ moved[np.array([3 * node + axis for node in element for axis in range(3)])]
            direct = self.moduli[number] * (strain[:3] / (1 + poisson) + lame * strain[:3].sum())
            found[count] = (*direct, self.moduli[number] * 0.5 / (1 + poisson) * strain[3])
        return found

    def buckling(self, pressure, ends: str, orders) -> dict:

        '''The factor on the pressure each number of waves buckles at.'''

        prestress, free, found = self.prestress(pressure, ends), self.holds(ends), {}
        for n in orders:
            stiff, extra = self.stiffness(n, prestress, pressure)
            stiff, extra = stiff[free][:, free], -extra[free][:, free]
            value = self.largest(stiff, extra)
            found[int(n)] = 1.0 / value if value > 0 else math.inf
        return found

    @staticmethod
    def largest(stiff, extra) -> float:

        '''The largest root of extra x = value stiff x, by Lanczos on the stiffness's own factors.'''

        inverse = splu(stiff.tocsc())
        size = stiff.shape[0]
        operator = LinearOperator((size, size), matvec = inverse.solve, dtype = float)
        return float(eigsh(extra, k = 1, M = stiff, Minv = operator, which = 'LA', return_eigenvectors = False, tol = 1e-5)[0])

def known() -> dict:

    '''The finite elements against a cylinder and a ring with closed solutions.'''

    # Donnell's equation under pressure on the side alone, a cylinder of steel's proportions held round at its ends
    radius, thickness, length, modulus = 1.0, 1.0 / 300.0, 0.6, 1.0
    beta, orders = math.pi * radius / length, np.arange(4, 25)
    donnell = min((modulus * thickness / radius) * ((beta**2 + n**2)**2 * thickness**2 / (12 * (1 - poisson**2) * radius**2)
                                                    + beta**4 / (beta**2 + n**2)**2) / n**2 for n in orders)
    axial = np.linspace(0.0, length, 200)
    shell = Section(axial, np.full(200, radius - 0.5 * thickness), thickness, modulus, [], length / 24)
    found = shell.buckling(lambda x: 1.0, 'round', range(8, 15))
    waves = min(found, key = found.get)
    # A free ring twice as wide as it is deep, so that it buckles in its own plane, its load on the outside
    side = 0.02
    ring = Section(np.linspace(0.0, 2.0 * side, 5), np.full(5, 1.0 - 0.5 * side), side, 1.0, [], 0.5 * side)
    levy = 3.0 * side**3 / 12.0
    factor = ring.buckling(lambda x: 1.0, 'free', [2])[2]
    return {'cylinder': {'donnell': donnell, 'finiteElement': found[waves], 'waves': waves},
            'ring': {'levy': levy, 'finiteElement': factor}}

def bays() -> list:

    '''Cones held round between two rings against `bayPressure`'s theory.'''

    rows = []
    for angle, ratio, share in ((0.0, 300, 0.3), (10.0, 300, 0.2), (15.0, 400, 0.3), (15.0, 600, 0.15), (25.0, 400, 0.3), (25.0, 250, 0.5)):
        lean = math.radians(angle)
        radius, thickness = 1.0, 1.0 / ratio
        length = share * math.cos(lean)
        axial = np.linspace(0.0, length, 100)
        inner = radius + math.tan(lean) * (axial - 0.5 * length) - 0.5 * thickness / math.cos(lean)
        shell = Section(axial, inner, thickness, 1.0, [], length / 16)
        given = float(rings.bayPressure(share, radius / math.cos(lean), thickness, 1.0, 1e9, 1.0))
        likely = max(4, int(round((7.06 * radius / share * math.sqrt(radius / thickness) * math.cos(lean)) ** 0.5)))
        found = shell.buckling(lambda x: 1.0, 'round', range(max(3, likely - 4), likely + 9))
        waves = min(found, key = found.get)
        rows.append({'angle': angle, 'radiusOverWall': ratio, 'slantOverRadius': share, 'given': given, 'finiteElement': found[waves],
                     'waves': waves, 'ratio': found[waves] / given})
    return rows

def engine(name: str, axial, radius, thickness: float, temperature, pressure, mach, step: float = 6e-3) -> dict:

    '''One extension with the rings the module gives it.'''

    ringed = rings.stiffenExtension(axial, radius, thickness, temperature, pressure, mach, 'C103')
    curves = shellCurves('C103')
    shell = rings._Shell(axial, radius, thickness, temperature, pressure, mach, 101325.0, curves, rings.SafetyFactors(), None)
    blades = [(ring.axial, ring.width, ring.height) for ring in ringed.rings]
    section = Section(shell.axial, shell.radius, thickness, shell.modulus, blades, step)
    load = lambda x: np.interp(x, shell.axial, shell.pressure)

    # What the weakest bay is given with no knockdown, no yield and no side load
    stations = [0] + [int(np.argmin(np.abs(shell.axial - ring.axial))) for ring in ringed.rings[:-1]] + [len(shell.axial) - 1]
    weakest = math.inf
    for start, end in zip(stations[:-1], stations[1:]):
        slant = shell.along[end] - shell.along[start]
        cosine = (shell.axial[end] - shell.axial[start]) / slant
        capacity = rings.bayPressure(slant, 0.5 * (shell.radius[start] + shell.radius[end]) / cosine, thickness,
                                     float(np.min(shell.modulus[start:end + 1])), 1e12, 1.0)
        weakest = min(weakest, float(capacity / np.max(shell.pressure[start:end + 1])))
    found = section.buckling(load, 'joint', [2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 23, 26, 30])
    waves = min(found, key = found.get)

    # The side load over the arc that bends each ring most, wave by wave, at the ring's own station
    orders = np.arange(2, 13)
    free = section.holds('joint')
    solved = {}
    for n in orders:
        stiff, _ = section.stiffness(int(n))
        solved[n] = splu(stiff[free][:, free])
    bases = [section.nearest(ring.axial, section.at(ring.axial, 0.0)) for ring in ringed.rings]
    tips = [section.nearest(ring.axial, section.at(ring.axial, 1.0) + ring.height) for ring in ringed.rings]
    stretch = np.array([float(np.interp(ring.axial, shell.axial, shell.modulus)) for ring in ringed.rings])
    arcs, around = np.linspace(0.1, 0.5 * np.pi, 30), np.linspace(0.0, np.pi, 37)
    # Hoop stress at each ring's edge, for the load at each ring, over the arc it covers and round the circumference
    total = np.zeros((len(arcs), len(around), len(tips), len(bases)))
    for n in orders:
        force = np.zeros((3 * len(section.nodes), len(bases)))
        for j, base in enumerate(bases):
            force[3 * base + 1, j] = math.pi * section.nodes[base, 1] * rings.suddenness * shell.line[stations[1:][j]]
        moved = np.zeros_like(force)
        moved[free] = solved[n].solve(force[free])
        hoop = np.array([stiff * (moved[3 * tip + 1] + n * moved[3 * tip + 2]) / section.nodes[tip, 1]
                         for tip, stiff in zip(tips, stretch)])
        total += (2.0 / (np.pi * n) * np.sin(n * arcs)[:, None, None, None] * np.cos(n * around)[None, :, None, None] * hoop[None, None])
    stresses = [float(value) for value in np.max(np.abs(total), axis = (0, 1, 3))]
    blade = []
    # The module's own, with the pressure's help to the bending left out, as it is in the elements here
    held, shell.pressure = shell.pressure, np.zeros_like(shell.pressure)
    beams = [rings._Blade(shell, station, before, after) for station, before, after in
             zip(stations[1:], np.diff(shell.along[stations]), [*np.diff(shell.along[stations])[1:], 0.0])]
    sections = [beam.section(ring.width, ring.height) for beam, ring in zip(beams, ringed.rings)]
    moments = shell.ovaling(stations[1:], [(part[1], part[3]) for part in sections], 1.0)
    shell.pressure = held
    for ring, part, moment in zip(ringed.rings, sections, moments):
        blade.append(float(moment * part[2] / part[1]) / rings.bendingAllowance)
    return {'name': name, 'wall': thickness, 'rings': [[round(1e3 * value, 1) for value in entry[1:]] for entry in blades],
            'buckling': {'weakestBay': weakest, 'finiteElement': found[waves], 'waves': waves, 'ratio': found[waves] / weakest,
                         'byWaves': {str(n): value for n, value in found.items()}},
            'ringStress': {'module': blade, 'finiteElement': stresses,
                           'ratio': [high / low for high, low in zip(stresses, blade)]}}

def cone(name: str, start: float, exit: float, length: float, thickness: float, hot: tuple, flow: tuple, mach: tuple) -> dict:

    '''A bell's end drawn as a parabola, its temperature, pressure and Mach number running between two values each.'''

    share = np.linspace(0.0, 1.0, 100)
    radius = start + (exit - start) * share * (1.6 - 0.6 * share)
    return engine(name, length * share, radius, thickness, hot[0] + (hot[1] - hot[0]) * share,
                  flow[0] * (flow[1] / flow[0]) ** share, mach[0] + (mach[1] - mach[0]) * share)

def engines() -> list:

    return [cone('half-meter exit, 1.5 mm', 0.30, 0.47, 0.60, 1.5e-3, (850.0, 1340.0), (150e3, 45e3), (3.0, 3.9)),
            cone('half-meter exit, 2.0 mm', 0.30, 0.47, 0.60, 2.0e-3, (850.0, 1340.0), (150e3, 45e3), (3.0, 3.9)),
            cone('one-meter exit, 3.0 mm', 0.55, 1.00, 1.60, 3.0e-3, (620.0, 860.0), (120e3, 40e3), (3.2, 4.2))]

def main() -> None:

    found = {'known': known(), 'bays': bays(), 'engines': engines()}
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, 'results', 'ringedShell.json')
    with open(path, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(found, handle, indent = 2)
        handle.write('\n')
    print(json.dumps(found, indent = 1))

if __name__ == '__main__':
    main()
