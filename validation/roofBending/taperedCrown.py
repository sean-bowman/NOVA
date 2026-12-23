# -- A Roofed Volute Section With a Tapered Crown -- #

'''

The roofed section whose wall thickens toward its apex, solved in plane strain. The bore is NOVA's teardrop, a
unit circle under two flats at the overhang limit. The shell is a teardrop on a circle one side wall larger,
its flats steeper than the bore's, so the wall grows from the side wall at the tangent point to its thickest at
the apex.

Two runs:

    python taperedCrown.py table ../../src/NOVA/assets/roofCrown.json
    python taperedCrown.py check results/taperedCrown.json

**The table** is the force and moment across the roof's axis at the apex, for a unit pressure in the bore,
over side walls, shell angles and overhang limits. Half the section is meshed and held on its axis, and the
two are the sums of the nodes' reactions there. With them the rest of the ring is statics
(`NOVA.roofCrown`), so the table is all NOVA needs of the solution.

**The check** reads the table between its points against fresh solves, and holds NOVA's net section check to
the section's plastic collapse. The collapse is the pressure an elastic, perfectly plastic section can no longer
hold, by von Mises with small displacements. A thick cylinder has it exactly, (2 / sqrt 3) ln(b / a) times the
yield, and checks the solver.

Lengths are over the bore's radius and stresses over the pressure or the yield. Needs the gmsh, scipy and pint
modules. The elements are `roofSection.py`'s.

Author: Sean Bowman

'''

# Standard library imports
import concurrent.futures
import json
import math
import os
import sys
import types

# Third-party imports
import gmsh
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

# Local imports
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import roofSection as solution

limits = [30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0]                             # [deg] of the bore's flats
sides = [0.04, 0.06, 0.09, 0.13, 0.18, 0.25, 0.35, 0.5, 0.7, 1.0]               # [-] the side wall over the bore's radius
steepness = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]                                      # [-] of the way from the limit to `steepest`
steepest = 75.0             # [deg] of the shell's flats
points, pointWeights = (-math.sqrt(0.6), 0.0, math.sqrt(0.6)), (5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0)

#----------------------------------------------------------------------#
# -- The section -- #
#----------------------------------------------------------------------#

def mesh(side: float, limit: float | None, shellAngle: float | None, size: float) -> tuple:

    '''

    The half section on x >= 0 in six-node triangles, the roof's axis along y; a plain ring with no angles.

    Returns:
    --------
    tuple
        Nodes (n, 2), elements (m, 6) and the bore's edges (k, 3) as (end, middle, end).

    '''

    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    gmsh.model.add('crown')
    occ = gmsh.model.occ
    centre = occ.addPoint(0.0, 0.0, 0.0)

    def half(radius: float, angle: float | None, atApex: float) -> tuple:

        bottom, aside = occ.addPoint(0.0, -radius, 0.0, size), occ.addPoint(radius, 0.0, 0.0, size)
        if angle is None:
            top = occ.addPoint(0.0, radius, 0.0, size)
            return bottom, top, [occ.addCircleArc(bottom, centre, aside), occ.addCircleArc(aside, centre, top)]
        turn = math.radians(angle)
        touch = occ.addPoint(radius * math.sin(turn), radius * math.cos(turn), 0.0, size)
        top = occ.addPoint(0.0, radius / math.cos(turn), 0.0, atApex)
        return bottom, top, [occ.addCircleArc(bottom, centre, aside), occ.addCircleArc(aside, centre, touch), occ.addLine(touch, top)]

    innerBottom, innerTop, inner = half(1.0, limit, size / 3.0)
    outerBottom, outerTop, outer = half(1.0 + side, shellAngle, size)
    loop = occ.addCurveLoop([occ.addLine(innerBottom, outerBottom)] + outer + [occ.addLine(outerTop, innerTop)]
                            + [-curve for curve in reversed(inner)])
    occ.addPlaneSurface([loop])
    occ.synchronize()
    gmsh.option.setNumber('Mesh.MeshSizeMax', size)
    gmsh.option.setNumber('Mesh.ElementOrder', 2)
    gmsh.option.setNumber('Mesh.SecondOrderLinear', 0)
    gmsh.model.mesh.generate(2)
    tags, coordinates, _ = gmsh.model.mesh.getNodes()
    index = np.zeros(int(tags.max()) + 1, dtype = int)
    index[tags.astype(int)] = np.arange(len(tags))
    nodes = coordinates.reshape(-1, 3)[:, :2]
    kinds, _, held = gmsh.model.mesh.getElements(2)
    elements = index[np.array(held[list(kinds).index(9)], dtype = int)].reshape(-1, 6)
    edges = []
    for curve in inner:
        kinds, _, held = gmsh.model.mesh.getElements(1, curve)
        edges.append(index[np.array(held[list(kinds).index(8)], dtype = int)].reshape(-1, 3)[:, [0, 2, 1]])
    gmsh.finalize()
    return nodes, elements, np.vstack(edges)

class Section:

    '''One mesh with its strain matrices, the load of a unit pressure in the bore and the nodes held.'''

    def __init__(self, nodes: np.ndarray, elements: np.ndarray, edges: np.ndarray):

        self.nodes, self.elements = nodes, elements
        corners, count, size = nodes[elements], len(elements), 2 * len(nodes)
        self.strain, self.volume = [], []
        for (r, s), weight in zip(solution.gauss, solution.weights):
            slopes = solution.shapeDerivatives(r, s)
            jacobian = np.einsum('ij,ejk->eik', slopes, corners)
            spatial = np.linalg.solve(jacobian, np.broadcast_to(slopes, (count, 2, 6)))
            matrix = np.zeros((count, 3, 12))
            matrix[:, 0, 0::2], matrix[:, 1, 1::2] = spatial[:, 0], spatial[:, 1]
            matrix[:, 2, 0::2], matrix[:, 2, 1::2] = spatial[:, 1], spatial[:, 0]
            self.strain.append(matrix)
            self.volume.append(weight * np.linalg.det(jacobian))
        self.dofs = np.stack([2 * elements, 2 * elements + 1], axis = 2).reshape(count, 12)

        self.load = np.zeros(size)
        for xi, weight in zip(points, pointWeights):
            shape = np.array([0.5 * xi * (xi - 1.0), 1.0 - xi * xi, 0.5 * xi * (xi + 1.0)])
            tangent = np.einsum('k,ekj->ej', np.array([xi - 0.5, -2.0 * xi, xi + 0.5]), nodes[edges])
            normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis = 1)
            # Out of the void, whose centre is the origin
            normal *= np.sign((normal * np.einsum('k,ekj->ej', shape, nodes[edges])).sum(axis = 1))[:, None]
            for k in range(3):
                np.add.at(self.load, 2 * edges[:, k], weight * shape[k] * normal[:, 0])
                np.add.at(self.load, 2 * edges[:, k] + 1, weight * shape[k] * normal[:, 1])

        held = np.ones(size, dtype = bool)
        used = np.unique(elements)
        held[2 * used], held[2 * used + 1] = False, False
        self.axis = used[np.abs(nodes[used, 0]) < 1e-9]
        held[2 * self.axis] = True
        held[2 * self.axis[np.argmin(nodes[self.axis, 1])] + 1] = True
        self.free = np.flatnonzero(~held)

    def assemble(self, moduli: list):

        '''The stiffness for a material matrix at each point, (3, 3) or (elements, 3, 3).'''

        local = sum(volume[:, None, None] * (strain.transpose(0, 2, 1) @ modulus @ strain)
                    for strain, volume, modulus in zip(self.strain, self.volume, moduli))
        size = 2 * len(self.nodes)
        return coo_matrix((local.ravel(), (np.repeat(self.dofs, 12, axis = 1).ravel(), np.tile(self.dofs, (1, 12)).ravel())),
                          shape = (size, size)).tocsr()

def apexForces(side: float, limit: float, shellAngle: float, size: float | None = None) -> tuple:

    '''

    The force across the axis at the apex and its moment about the bore's apex, for a unit pressure [-]: positive
    where the other half pushes this one, and where it turns it from the axis toward the side.

    '''

    size = min(0.25 * side, 0.08) if size is None else size
    section = Section(*mesh(side, limit, shellAngle, size))
    matrix = section.assemble([solution.elasticity()] * 3)
    displacement = np.zeros(2 * len(section.nodes))
    displacement[section.free] = splu(matrix[section.free][:, section.free].tocsc()).solve(section.load[section.free])
    reaction = matrix @ displacement - section.load
    top = section.axis[section.nodes[section.axis, 1] > 0.0]
    across = reaction[2 * top]
    return float(across.sum()), float((across * (section.nodes[top, 1] - 1.0 / math.cos(math.radians(limit)))).sum())

def _one(case: tuple) -> tuple:

    return apexForces(*case)

def table() -> dict:

    '''The apex's force and moment over every side wall, shell angle and limit.'''

    cases = [(side, limit, limit + share * (steepest - limit)) for limit in limits for side in sides for share in steepness]
    with concurrent.futures.ProcessPoolExecutor(max_workers = 4) as pool:
        found = np.array(list(pool.map(_one, cases, chunksize = 4)))
    shape = (len(limits), len(sides), len(steepness))
    return {
        'about': 'The force and moment across the axis of a roofed section at its apex under a unit pressure in the bore, by the '
                 'plane-strain solution in validation/roofBending/taperedCrown.py. The bore is a unit circle under flats at the '
                 'overhang limit, the shell a circle one side wall larger under flats at the shell angle, which stands a share of '
                 'the way from the limit to steepest_deg. The moment is about the bore\'s apex.',
        'limit_deg': limits, 'side': sides, 'share': steepness, 'steepest_deg': steepest,
        'force': np.round(found[:, 0].reshape(shape), 6).tolist(), 'moment': np.round(found[:, 1].reshape(shape), 6).tolist()}

#----------------------------------------------------------------------#
# -- Collapse -- #
#----------------------------------------------------------------------#

def collapse(section: Section, step: float = 0.05, finest: float = 2e-4) -> float:

    '''

    The pressure over the yield an elastic, perfectly plastic section holds and no more, by von Mises [-].

    The pressure climbs in steps, each brought to balance by Newton's method on the radial return's own
    tangent. A step that does not balance is halved until it is under `finest`.

    '''

    modulus, poisson = 1000.0, solution.poisson
    shear, bulk = modulus / (2.0 * (1.0 + poisson)), modulus / (3.0 * (1.0 - 2.0 * poisson))
    elastic = modulus * solution.elasticity()
    count, free = len(section.elements), section.free
    # In-plane and axial stress at each point, (points, elements, 4) as xx, yy, zz, xy
    stress = np.zeros((3, count, 4))
    displacement = np.zeros(2 * len(section.nodes))
    pressure = 0.0
    unit = np.array([1.0, 1.0, 1.0, 0.0])

    def respond(change: np.ndarray) -> tuple:

        '''Stresses after a change of displacement, the forces they carry and the tangent at each point.'''

        after, moduli, inside = np.empty_like(stress), [], np.zeros(len(change))
        for k, (strain, volume) in enumerate(zip(section.strain, section.volume)):
            step = np.einsum('eij,ej->ei', strain, change[section.dofs])
            full = np.stack([step[:, 0], step[:, 1], np.zeros(count), 0.5 * step[:, 2]], axis = 1)
            volumetric = full[:, :3].sum(axis = 1)
            trial = stress[k] + 2.0 * shear * (full - volumetric[:, None] / 3.0 * unit) + bulk * volumetric[:, None] * unit
            mean = trial[:, :3].mean(axis = 1)
            deviator = trial - mean[:, None] * unit
            size = np.sqrt((deviator[:, :3]**2).sum(axis = 1) + 2.0 * deviator[:, 3]**2)
            radius = math.sqrt(2.0 / 3.0)
            past = size > radius
            scale = np.where(past, radius / np.maximum(size, 1e-300), 1.0)
            after[k] = scale[:, None] * deviator + mean[:, None] * unit
            direction = deviator / np.maximum(size, 1e-300)[:, None]
            tangent = np.tile(elastic, (count, 1, 1))
            if past.any():
                n = direction[past][:, [0, 1, 3]]
                projector = np.array([[2.0 / 3.0, -1.0 / 3.0, 0.0], [-1.0 / 3.0, 2.0 / 3.0, 0.0], [0.0, 0.0, 0.5]])
                volumePart = bulk * np.array([[1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 0.0]])
                tangent[past] = (volumePart + 2.0 * shear * scale[past][:, None, None]
                                 * (projector - np.einsum('ei,ej->eij', n, n)))
            moduli.append(tangent)
            carried = np.einsum('eij,ei->ej', strain, after[k][:, [0, 1, 3]]) * volume[:, None]
            np.add.at(inside, section.dofs.ravel(), carried.ravel())
        return after, inside, moduli

    while step >= finest:
        target = pressure + step
        change = np.zeros_like(displacement)
        balanced = False
        for _ in range(25):
            after, inside, moduli = respond(change)
            left = target * section.load - inside
            if np.linalg.norm(left[free]) < 1e-6 * np.linalg.norm(target * section.load[free]):
                balanced = True
                break
            matrix = section.assemble(moduli)[free][:, free].tocsc()
            try:
                move = splu(matrix).solve(left[free])
            except RuntimeError:
                break
            if not np.isfinite(move).all() or np.abs(move).max() > 1.0:
                break
            change[free] += move
        if balanced:
            stress, pressure = after, target
            displacement += change
        else:
            step *= 0.5
    return pressure

def _collapse(case: tuple) -> float:

    return collapse(Section(*mesh(*case)))

def main(arguments: list) -> int:

    mode, target = arguments
    if mode == 'table':
        found = table()
        with open(target, 'w', encoding = 'utf-8', newline = '\n') as handle:
            json.dump(found, handle, indent = 1)
            handle.write('\n')
        return 0
    # The two modules alone: the package imports the whole suite, which the mesher's environment does not carry
    package = types.ModuleType('NOVA')
    package.__path__ = [os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src', 'NOVA')]
    sys.modules['NOVA'] = package
    from NOVA import roofCrown, structuralMargins
    rows = {'rings': [], 'between': [], 'collapse': []}
    between = ((0.1, 45.0, 60.0), (0.2, 45.0, 61.0), (0.3, 45.0, 50.0), (0.15, 37.0, 63.0), (0.22, 52.0, 66.0), (0.4, 45.0, 45.0),
               (0.6, 33.0, 48.0))
    # Sized at an allowable over the pressure, with the taper and uniform by the frame analysis
    crowns = []
    for limit, allowable in ((45.0, 6.0), (45.0, 10.3), (45.0, 20.0), (35.0, 10.3), (55.0, 10.3)):
        crowns.append((limit, allowable, 'tapered', *roofCrown.sizeCrown(1.0, allowable, limit)))
        crowns.append((limit, allowable, 'uniform', structuralMargins.roofWallRatio(1.0, allowable, limit), limit))
    with concurrent.futures.ProcessPoolExecutor(max_workers = 4) as pool:
        rings = [(wall, None, None, wall / count) for wall in (0.2, 0.5) for count in (3, 6)]
        solved = [pool.submit(_collapse, case) for case in rings]
        grids = [pool.submit(_collapse, (side, limit, angle, side / count))
                 for limit, _, _, side, angle in crowns for count in (2, 4)]
        fresh = [pool.submit(_one, (*case, min(0.125 * case[0], 0.04))) for case in between]
        for (wall, _, _, size), held in zip(rings, solved):
            rows['rings'].append({'wall': wall, 'size': size, 'collapse': held.result(), 'exact': 2.0 / math.sqrt(3.0) * math.log(1.0 + wall)})
        for (side, limit, angle), held in zip(between, fresh):
            read = roofCrown.apexForces(side, angle, limit)
            rows['between'].append({'side': side, 'limit': limit, 'shellAngle': angle, 'force': held.result()[0],
                                    'moment': held.result()[1], 'readForce': read[0], 'readMoment': read[1]})
        for (limit, allowable, name, side, angle), coarse, fine in zip(crowns, grids[::2], grids[1::2]):
            rows['collapse'].append({'limit': limit, 'allowableOverPressure': allowable, 'crown': name, 'side': side,
                                     'shellAngle': angle, 'metal': roofCrown.metalArea(side, angle, limit),
                                     'stressOverPressure': roofCrown.crownStressRatio(side, angle, limit) + 0.5,
                                     'collapseCoarse': coarse.result(), 'collapse': fine.result(),
                                     'collapseOverDesign': fine.result() * allowable})
    for kind, held in rows.items():
        for row in held:
            print(kind, {key: round(value, 4) if isinstance(value, float) else value for key, value in row.items()})
    with open(target, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(rows, handle, indent = 1)
        handle.write('\n')
    return 0

if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
