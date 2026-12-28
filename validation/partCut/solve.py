# -- The Fused Part at a Volute in Finite Elements -- #

'''

The cut `cut.py` makes of the fused part, meshed by Gmsh and solved by CalculiX.

**Loads.** The coolant's pressure on every passage and the gas's on the hot wall. The line's cut face pulls with the pressure on its
bore, as a line that goes on to a closed end does. The cut across the jacket pulls with the gas's push on the walls downstream, the
ring check's axial load, and with the coolant's on the channels cut there. Forward of the chamber's first station, where the injector
stands, the wall carries no gas pressure and takes no heat. The two radial planes are planes of symmetry, the second only as far as
the scroll's taper is slow.

**What holds the part.** The far rim of what is joined to it past the scroll: the injector's or the extension's flange where one is
drawn, and otherwise a plain neck that runs on along the gas side and leaves the scroll and the channels' climb free. Nothing joins the
aft end of a jacket with no extension, so an inlet there is held by the jacket.

**Three solutions.**
- *Elastic, under pressure.* The stress at each fillet, against the factor and the stress NOVA gives it (`NOVA.blends`).
- *Elastic, under pressure and heat.* The steady temperatures on the jacket's own films, with every other face passing no heat.
- *Collapse.* Elastic and perfectly plastic on the alloy's yield at room temperature, every pressure growing together until
  no equilibrium is found, against the 1.50 that `voluteFOS` sizes the volute and the line to on yield. The jacket aft of the volute is
  kept elastic, so the answer is the volute's end of the part and not the jacket's; `../pitchSection` has the jacket's. The metal
  that is left stands within a few kelvin of the coolant, where the alloy's yield is that at room temperature.

    python solve.py <folder> [largest element, mm] [threads] [elastic | limit] [finer=0.4] [mouth=0.4] [still=350] [slope=1100]

`elastic` leaves the collapse out and `limit` leaves out all else. `finer=` meshes each fillet's worst place, as the run before left
it in found.json, with elements of that size [mm] in a ball 4 mm in radius. `mouth=` meshes the channels' whole mouth into the scroll
that fine, which only a slice is small enough for. `still=` is how far forward of the throat [mm] the jacket is kept elastic at
collapse: past the mouth, it leaves the scroll's own limit. `slope=` has the metal harden by that many megapascals a unit of plastic
strain, which finds no limit but strains as the alloy would.

Reads what `cut.py` left in the folder. Writes there found.json, stress.npz with every node's results, and section.npz with what
featureShowcase/buildFiniteElementShowcase.py draws.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import sys
import time

# Third-party imports
import gmsh
import numpy as np
from scipy.spatial import cKDTree

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'pitchSection'))

# Local imports
import section                                                          # noqa: E402

modulus, poisson = 124e3, 0.34                          # [MPa], [-]
rimWidth = 3.0                                          # [mm] of the forward rim that is held
smallest, perTurn = 0.8, 14                             # [mm] the least element, and elements to a full turn of a curved face
faceCorners = ((0, 1, 2), (0, 3, 1), (1, 3, 2), (2, 3, 0))      # C3D10's faces P1 to P4
temperatures = [28.0, 100.0, 200.0, 293.0, 373.0, 473.0, 573.0, 673.0, 773.0, 873.0, 973.0, 1073.0]                # [K]
strains = [-0.324, -0.286, -0.163, 0.0, 0.136, 0.306, 0.476, 0.66, 0.85, 1.05, 1.26, 1.48]                        # [%] from 293 K, copper's
conductivities = [330.0, 300.0, 290.0, 289.0, 301.0, 310.0, 313.0, 312.0, 308.0, 301.0, 293.0, 284.0]              # [W/m/K], GRCop-42's

def principal(stress: np.ndarray) -> np.ndarray:

    '''The greatest principal stress of CalculiX's six components, xx, yy, zz, xy, yz, zx.'''

    xx, yy, zz, xy, yz, zx = np.moveaxis(stress, -1, 0)
    return np.linalg.eigvalsh(np.stack([np.stack([xx, xy, zx], -1), np.stack([xy, yy, yz], -1), np.stack([zx, yz, zz], -1)], -2))[..., -1]

def mises(stress: np.ndarray) -> np.ndarray:

    xx, yy, zz, xy, yz, zx = np.moveaxis(stress, -1, 0)
    return np.sqrt(0.5 * ((xx - yy)**2 + (yy - zz)**2 + (zz - xx)**2) + 3.0 * (xy**2 + yz**2 + zx**2))

class Cut:

    '''The mesh of the cut, its nodes in millimeters, and its faces by what bears on them.'''

    def __init__(self, folder: str, largest: float, threads: int, finer: float = None, mouth: float = None):

        with open(os.path.join(folder, 'cut.json'), encoding = 'utf-8') as handle:
            self.given = json.load(handle)
        gmsh.initialize()
        try:
            for name, value in (('General.Terminal', 0), ('General.NumThreads', threads), ('Mesh.MeshSizeMax', largest),
                                ('Mesh.MeshSizeMin', smallest), ('Mesh.MeshSizeFromCurvature', perTurn), ('Mesh.Optimize', 1),
                                ('Mesh.OptimizeNetgen', 1), ('Mesh.SecondOrderLinear', 1)):
                gmsh.option.setNumber(name, value)
            gmsh.model.occ.importShapes(os.path.join(folder, 'cut.step'))
            gmsh.model.occ.synchronize()
            if finer is not None:
                with open(os.path.join(folder, 'found.json'), encoding = 'utf-8') as handle:
                    worst = [entry['at_mm'] for entry in json.load(handle)['pressure']]
                balls = [gmsh.model.mesh.field.add('Ball') for _ in worst]
                for ball, place in zip(balls, worst):
                    for name, value in (('VIn', finer), ('VOut', largest), ('Radius', 4.0), ('Thickness', 8.0),
                                        ('XCenter', place[0]), ('YCenter', place[1]), ('ZCenter', place[2])):
                        gmsh.model.mesh.field.setNumber(ball, name, value)
                self._sizeBy(balls, finer)
            if mouth is not None:
                (aft, forward), (low, high) = self.given['mouth']
                box = gmsh.model.mesh.field.add('Box')
                for name, value in (('VIn', mouth), ('VOut', largest), ('XMin', aft), ('XMax', forward), ('YMin', -20.0),
                                    ('YMax', 20.0), ('ZMin', low), ('ZMax', high), ('Thickness', 12.0)):
                    gmsh.model.mesh.field.setNumber(box, name, value)
                self._sizeBy([box], mouth)
            gmsh.model.mesh.generate(3)
            quality = np.array(gmsh.model.mesh.getElementQualities(gmsh.model.mesh.getElementsByType(4)[0], 'gamma'))
            self.poor = int(np.sum(quality < 0.05))
            gmsh.model.mesh.setOrder(2)
            tags, points, _ = gmsh.model.mesh.getNodes()
            place = np.zeros(int(tags.max()) + 1, dtype = int)
            elements = gmsh.model.mesh.getElementsByType(11)[1].reshape(-1, 10).astype(int)
            used = np.unique(elements)
            nodes = np.zeros((int(tags.max()) + 1, 3))
            nodes[tags.astype(int)] = points.reshape(-1, 3)
            place[used] = np.arange(len(used))
            # Gmsh numbers a tetrahedron's last two middles the other way round
            self.nodes, self.elements = nodes[used], place[elements][:, [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]]
            triangles = {tag: place[gmsh.model.mesh.getElementsByType(9, tag)[1].reshape(-1, 6).astype(int)[:, :3]]
                         for _, tag in gmsh.model.getEntities(2)}
            edges = {tag: set(abs(edge) for _, edge in gmsh.model.getBoundary([(2, tag)], oriented = False)) for tag in triangles}
        finally:
            gmsh.finalize()
        self._faces(triangles, edges)

    @staticmethod
    def _sizeBy(fields: list, least: float) -> None:

        field = gmsh.model.mesh.field.add('Min')
        gmsh.model.mesh.field.setNumbers(field, 'FieldsList', fields)
        gmsh.model.mesh.field.setAsBackgroundMesh(field)
        gmsh.option.setNumber('Mesh.MeshSizeMin', min(least, smallest))

    def _faces(self, triangles: dict, edges: dict) -> None:

        '''Sorts the solid's faces: the four cut planes, the hot wall, the passages, the forward end and the outside.'''

        given, small = self.given, 1e-3
        x, y, z = self.nodes.T
        along, corner = np.array(given['lineDirection']), np.array(given['lineCorner'])
        sweep = given['sweep']
        planes = {'line': np.abs((self.nodes - corner) @ along), 'aft': np.abs(x - given['start']), 'near': np.abs(y),
                  'far': np.abs(y * math.cos(sweep) - z * math.sin(sweep))}
        self.on = {name: np.nonzero(away < small)[0] for name, away in planes.items()}
        kind = {}
        for tag, corners in triangles.items():
            for name, away in planes.items():
                if np.all(away[corners] < small):
                    kind[tag] = name
        # What is left falls apart along the cut planes into the passages and the outside, which the chamber's wall is part of
        left, groups = {tag for tag in triangles if tag not in kind and len(triangles[tag])}, []
        while left:
            group, ahead = set(), [left.pop()]
            while ahead:
                tag = ahead.pop()
                group.add(tag)
                beside = {other for other in left if edges[other] & edges[tag]}
                left -= beside
                ahead += beside
            groups.append(group)
        if len(groups) != 2:
            raise RuntimeError(f'the faces fall into {len(groups)} groups and not the passages and the outside')
        wall = given['hotWall']
        radius, inner = np.hypot(y, z), np.interp(x, wall['axial'][::-1], wall['radius'][::-1])
        # The gas is on the chamber's wall, which a face may run on past to the injector's end
        heated = (np.abs(radius - inner) < 0.05) & (x < max(wall['axial']) + small)
        gasSide = [any(np.any(np.all(heated[triangles[tag]], axis = 1)) for tag in group) for group in groups]
        if sum(gasSide) != 1:
            raise RuntimeError('the chamber\'s wall is on both groups of faces, or on neither')
        kind.update({tag: 'outside' if gasSide[k] else 'wet' for k, group in enumerate(groups) for tag in group})
        owner = {}
        for k, element in enumerate(self.elements[:, :4]):
            for face, corners in enumerate(faceCorners):
                owner[tuple(sorted(element[list(corners)]))] = (k, face)
        self.loaded = {name: [] for name in ('line', 'aft', 'near', 'far', 'hot', 'wet', 'outside')}
        self.areas = {name: 0.0 for name in self.loaded}
        for tag, corners in triangles.items():
            if tag not in kind:
                continue
            edge = self.nodes[corners]
            normal = 0.5 * np.cross(edge[:, 1] - edge[:, 0], edge[:, 2] - edge[:, 0])
            hot = np.all(heated[corners], axis = 1) & (kind[tag] == 'outside')
            for name, chosen in (('hot', hot), (kind[tag], ~hot)):
                self.areas[name] += float(np.linalg.norm(normal[chosen], axis = 1).sum())
                self.loaded[name] += [owner[tuple(sorted(three))] + (float(point[0]),)
                                      for three, point in zip(corners[chosen], edge[chosen].mean(axis = 1))]
        # The forward rim steps back round the axis with the scroll, so it is found in each degree
        degree = np.degrees(np.arctan2(y, z))
        foremost = np.full(int(math.degrees(sweep)) + 2, -np.inf)
        np.maximum.at(foremost, np.clip(np.round(degree).astype(int), 0, len(foremost) - 1), x)
        self.on['rim'] = np.nonzero(x > foremost[np.clip(np.round(degree).astype(int), 0, len(foremost) - 1)] - rimWidth)[0]
        # What the coolant opens of the ring at the cut across the jacket [mm^2]
        cut = np.hypot(y, z)[self.on['aft']]
        self.opened = 0.5 * sweep * (cut.max()**2 - cut.min()**2) - self.areas['aft']
        self.jacketDepth = float(np.ptp(cut))                           # [mm] from the gas wall to the shell's outside
        self.skin = np.unique(np.concatenate([corners.ravel() for tag, corners in triangles.items()
                                              if kind.get(tag) in ('wet', 'outside')]))

    def deck(self, conduction: bool = False) -> str:

        kind = 'DC3D10' if conduction else 'C3D10'
        text = '*NODE, NSET=ALL\n' + '\n'.join(f'{k + 1}, {a:.9g}, {b:.9g}, {c:.9g}' for k, (a, b, c) in enumerate(self.nodes))
        text += f'\n*ELEMENT, TYPE={kind}, ELSET=PART\n'
        text += '\n'.join(f'{k + 1}, ' + ', '.join(str(n + 1) for n in element) for k, element in enumerate(self.elements)) + '\n'
        for name in ('near', 'far', 'rim', 'aft'):
            text += f'*NSET, NSET={name.upper()}\n' + '\n'.join(str(n + 1) for n in self.on[name]) + '\n'
        return text

    def held(self) -> str:

        '''The two planes of symmetry, and the forward rim or the cut across the jacket.'''

        across, along = math.sin(self.given['sweep']), math.cos(self.given['sweep'])
        turned = f'*TRANSFORM, NSET=FAR, TYPE=R\n1., 0., 0., 0., {across:.12g}, {along:.12g}\n'
        # In FAR's own axes 1 is x, 2 is the radius and 3 is round the axis
        return turned + '*BOUNDARY\nNEAR, 2, 2\nFAR, 3, 3\n' + ('AFT, 1, 1\n' if self.given.get('held') == 'jacket' else 'RIM, 1, 3\n')

    def loads(self, share: float = 1.0) -> str:

        given = self.given
        pressure, forward = 1e-6 * given['pressure'], 1e-6 * np.array(given['hotWall']['gasPressure'])
        axial = np.array(given['hotWall']['axial'])
        rows = [(k, face, pressure) for k, face, _ in self.loaded['wet']]
        rows += [(k, face, float(np.interp(x, axial[::-1], forward[::-1]))) for k, face, x in self.loaded['hot']]
        bore = 0.5 * math.pi * (0.5 * given['lineBore'])**2
        rows += [(k, face, -pressure * bore / self.areas['line']) for k, face, _ in self.loaded['line']]
        pull = (given['axialForce'] + pressure * self.opened) / self.areas['aft']
        rows += [(k, face, -pull) for k, face, _ in self.loaded['aft']]
        return '*DLOAD\n' + '\n'.join(f'{k + 1}, P{face + 1}, {share*value:.8g}' for k, face, value in rows) + '\n'

    def conduct(self, folder: str, threads: int) -> np.ndarray:

        '''The steady temperatures on the jacket's films [K]. Lengths are millimeters, so films and conductivities carry 1e-6 and 1e-3.'''

        wall = {name: np.array(values)[::-1] for name, values in self.given['hotWall'].items()}
        text = self.deck(True) + '*MATERIAL, NAME=ALLOY\n*CONDUCTIVITY\n'
        text += '\n'.join(f'{1e-3*k:.8g}, {T:.8g}' for k, T in zip(conductivities, temperatures))
        text += '\n*SOLID SECTION, ELSET=PART, MATERIAL=ALLOY\n*INITIAL CONDITIONS, TYPE=TEMPERATURE\nALL, 300.\n'
        text += '*STEP, INC=100\n*HEAT TRANSFER, STEADY STATE\n1., 1.\n*FILM\n'
        for name, drives, film in (('hot', 'gasDrives', 'gasFilm'), ('wet', 'coolant', 'coolantFilm')):
            text += '\n'.join(f'{k + 1}, F{face + 1}, {np.interp(x, wall["axial"], wall[drives]):.8g}, '
                              f'{1e-6*np.interp(x, wall["axial"], wall[film]):.8g}' for k, face, x in self.loaded[name]) + '\n'
        text += '*NODE FILE\nNT\n*END STEP\n'
        path = os.path.join(folder, 'heat')
        with open(path + '.inp', 'w', newline = '\n') as handle:
            handle.write(text)
        section.run(path, threads)
        return section.readFrd(path + '.frd', len(self.nodes), ('NDTEMP',))['NDTEMP'][-1][:, 0]

    def elastic(self, folder: str, threads: int, temperature: np.ndarray | None = None) -> tuple:

        '''The displacements [mm] and stresses [MPa] at the nodes.'''

        name = 'pressure' if temperature is None else 'both'
        text = self.deck() + f'*MATERIAL, NAME=ALLOY\n*ELASTIC\n{modulus}, {poisson}\n'
        secant = [0.01*e/(T - 293.0) if T != 293.0 else 1.65e-5 for e, T in zip(strains, temperatures)]
        text += '*EXPANSION, ZERO=293.\n' + '\n'.join(f'{s:.8g}, {T}' for s, T in zip(secant, temperatures))
        text += '\n*SOLID SECTION, ELSET=PART, MATERIAL=ALLOY\n' + self.held() + '*INITIAL CONDITIONS, TYPE=TEMPERATURE\nALL, 293.\n'
        text += '*STEP\n*STATIC\n' + self.loads()
        if temperature is not None:
            text += '*TEMPERATURE\n' + '\n'.join(f'{k + 1}, {T:.6g}' for k, T in enumerate(temperature)) + '\n'
        text += '*NODE FILE\nU\n*EL FILE\nS\n*END STEP\n'
        path = os.path.join(folder, name)
        with open(path + '.inp', 'w', newline = '\n') as handle:
            handle.write(text)
        section.run(path, threads)
        found = section.readFrd(path + '.frd', len(self.nodes), ('DISP', 'STRESS'))
        return found['DISP'][-1][:, :3], found['STRESS'][-1]

    def collapse(self, folder: str, threads: int, most: float, elasticTo: float, slope: float | None = None) -> tuple:

        '''

        The shares of `most` times the loads that were solved, at each the furthest any node moves [mm] and the greatest equivalent
        plastic strain [-], and that strain at every node at the last.

        Perfectly plastic at small displacements unless `slope` [MPa] hardens it, with `elasticTo` [mm] the place along the axis up to
        which the jacket is kept elastic.

        '''

        middle = self.nodes[self.elements[:, :4]].mean(axis = 1)
        within = self.given['hotWall']['radius'][0] + max(16.0, self.jacketDepth + 1.0)
        kept = (middle[:, 0] < elasticTo) & (np.hypot(middle[:, 1], middle[:, 2]) < within)
        text = self.deck()
        for name, chosen in (('KEPT', kept), ('FREE', ~kept)):
            text += f'*ELSET, ELSET={name}\n' + '\n'.join(str(k + 1) for k in np.nonzero(chosen)[0]) + '\n'
        text += f'*MATERIAL, NAME=STILL\n*ELASTIC\n{modulus}, {poisson}\n*MATERIAL, NAME=ALLOY\n*ELASTIC\n{modulus}, {poisson}\n'
        least = 1e-6 * self.given['yieldStrength']
        text += f'*PLASTIC\n{least:.8g}, 0.\n' + ('' if slope is None else f'{least + slope:.8g}, 1.\n')
        text += '*SOLID SECTION, ELSET=KEPT, MATERIAL=STILL\n*SOLID SECTION, ELSET=FREE, MATERIAL=ALLOY\n' + self.held()
        text += '*STEP, INC=200\n*STATIC\n0.2, 1., 0.004, 0.2\n' + self.loads(most)
        text += '*NODE FILE\nU\n*EL FILE\nPEEQ\n*END STEP\n'
        path = os.path.join(folder, 'collapse')
        with open(path + '.inp', 'w', newline = '\n') as handle:
            handle.write(text)
        try:
            section.run(path, threads)
        except RuntimeError:
            # It is meant to stop short of the whole load
            pass
        shares = []
        with open(path + '.sta') as handle:
            for line in handle:
                cells = line.split()
                if len(cells) == 7 and cells[0] == '1' and cells[2].isdigit():
                    shares.append(float(cells[5]))
        found = section.readFrd(path + '.frd', len(self.nodes), ('PE', 'DISP'))
        # The solver writes one state more, the one that found no equilibrium
        travel = [float(np.linalg.norm(state[:, :3], axis = 1).max()) for state in found['DISP'][:len(shares)]]
        beyond = self.nodes[:, 0] > elasticTo
        strained = [float(state[beyond, 0].max()) for state in found['PE'][:len(shares)]]
        return shares, travel, strained, found['PE'][len(shares) - 1][:, 0]

def fillets(cut: Cut, stress: np.ndarray, folder: str) -> list:

    '''The stress on each fillet's face, against what NOVA gives it.'''

    grids = np.load(os.path.join(folder, 'fillets.npz'))
    said = {entry['name']: entry for entry in cut.given['blends']}
    skin, found = cut.nodes[cut.skin], []
    for name in grids.files:
        away, _ = cKDTree(grids[name].reshape(-1, 3)).query(skin)
        there = cut.skin[away < 0.35]
        inside = there
        if math.degrees(cut.given['sweep']) > 10.0:
            # The ends of the cut are left out: a fillet leaves the model there
            degree = np.degrees(np.arctan2(cut.nodes[there, 1], cut.nodes[there, 2]))
            inside = there[(cut.nodes[there, 1] > 2.0) & (degree < math.degrees(cut.given['sweep']) - 4.0)]
        if not len(inside):
            continue
        worst, equivalent = principal(stress[inside]), mises(stress[inside])
        k = int(np.argmax(worst))
        found.append({'name': name, 'nodes': len(inside), 'principal_MPa': float(worst[k]), 'mises_MPa': float(equivalent.max()),
                      'at_mm': np.round(cut.nodes[inside[k]], 1).tolist(), **said.get(name.rstrip(' 0123456789'), {}), 'name': name})
    return found

def forTheFigure(path: str, nodes: np.ndarray, elements: np.ndarray, stress: np.ndarray, sweep: float, plastic: np.ndarray | None = None,
                 eye: tuple = (0.45, 0.75, 0.5)) -> None:

    '''

    What the figure draws, small enough to keep: the von Mises stress on what is seen of the cut from `eye` and on the plane y = 0, and
    the plastic strain at collapse on the plane at the other end of the sweep, a rib's middle in a slice.

    '''

    corners = np.concatenate([elements[:, list(three)] for three in faceCorners])
    opposite = np.concatenate([elements[:, 6 - sum(three)] for three in faceCorners])
    _, first, count = np.unique(np.sort(corners, axis = 1), axis = 0, return_index = True, return_counts = True)
    skin, behind = corners[first[count == 1]], opposite[first[count == 1]]
    points, equivalent = nodes[skin], mises(stress)
    normal = np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0])
    normal *= np.sign(np.sum(normal * (points.mean(axis = 1) - nodes[behind]), axis = 1))[:, None]
    seen = normal @ np.array(eye) > 0.0
    plane = skin[np.all(np.abs(points[..., 1]) < 1e-3, axis = 1)]
    used, renumbered = np.unique(plane, return_inverse = True)
    kept = {}
    if plastic is not None:
        far = skin[np.all(np.abs(points[..., 1] * math.cos(sweep) - points[..., 2] * math.sin(sweep)) < 1e-3, axis = 1)]
        there, order = np.unique(far, return_inverse = True)
        kept = {'far': np.stack([nodes[there, 0], np.hypot(nodes[there, 1], nodes[there, 2])], axis = -1).astype(np.float32),
                'farTriangles': order.reshape(-1, 3).astype(np.int32), 'farPlastic': plastic[there].astype(np.float32)}
    np.savez_compressed(path, outside = points[seen].astype(np.float32),
                        outsideStress = equivalent[skin[seen]].mean(axis = 1).astype(np.float32),
                        plane = nodes[used][:, [0, 2]].astype(np.float32), planeTriangles = renumbered.reshape(-1, 3).astype(np.int32),
                        planeStress = equivalent[used].astype(np.float32), **kept)

def main(folder: str, largest: float = 5.0, threads: int = 5, elasticOnly: bool = False, limitOnly: bool = False, finer: float = None,
         mouth: float = None, still: float = None, slope: float = None) -> None:

    began = time.time()
    cut = Cut(folder, largest, threads, finer, mouth)
    print(f'{time.time() - began:.0f} s', len(cut.elements), 'elements', len(cut.nodes), 'nodes', cut.poor, 'poor',
          {name: round(area) for name, area in cut.areas.items()}, flush = True)
    found = {'elements': len(cut.elements), 'nodes': len(cut.nodes), 'largest_mm': largest, 'finer_mm': finer, 'mouth_mm': mouth,
             'areas_mm2': cut.areas}
    stress = np.zeros((len(cut.nodes), 6))
    kept = {'nodes': cut.nodes, 'elements': cut.elements, 'skin': cut.skin}
    if not limitOnly:
        travel, stress = cut.elastic(folder, threads)
        print(f'{time.time() - began:.0f} s elastic', flush = True)
        found['pressure'] = fillets(cut, stress, folder)
        for entry in found['pressure']:
            print(entry, flush = True)
        temperature = cut.conduct(folder, threads)
        print(f'{time.time() - began:.0f} s heat', temperature.min(), temperature.max(), flush = True)
        travelBoth, stressBoth = cut.elastic(folder, threads, temperature)
        found['both'] = fillets(cut, stressBoth, folder)
        for entry in found['both']:
            print(entry, flush = True)
        kept.update(stress = stress, travel = travel, temperature = temperature, stressBoth = stressBoth, travelBoth = travelBoth)
    if not elasticOnly:
        elasticTo = cut.given['start'] + 45.0 if still is None else still
        shares, moved, strained, plastic = cut.collapse(folder, threads, 2.5, elasticTo, slope)
        found['collapse'] = {'elasticTo_mm': elasticTo, 'slope_MPa': slope, 'times': 2.5 * max(shares),
                             'timesSolved': [2.5 * s for s in shares], 'travel_mm': moved, 'plasticStrain': strained}
        kept['plastic'] = plastic
        print(f'{time.time() - began:.0f} s collapse', found['collapse'], flush = True)
    np.savez_compressed(os.path.join(folder, 'stress.npz'), **kept)
    forTheFigure(os.path.join(folder, 'section.npz'), cut.nodes, cut.elements, stress, cut.given['sweep'], kept.get('plastic'))
    with open(os.path.join(folder, 'found.json'), 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(found, handle, indent = 1)
        handle.write('\n')

if __name__ == '__main__':
    fine = {name: float(size) for name, size in (value.split('=') for value in sys.argv[2:] if '=' in value)}
    main(sys.argv[1], *(cast(value) for cast, value in zip((float, int), sys.argv[2:4])), elasticOnly = 'elastic' in sys.argv[2:],
         limitOnly = 'limit' in sys.argv[2:], **fine)
