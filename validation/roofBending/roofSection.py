# -- Elastic Stress in a Roofed Volute Section -- #

'''

The stress a roofed volute section carries under internal pressure, from a two-dimensional elastic
finite-element solution in plane strain. A cross-check of the closed form NOVA sizes a roof's flat faces
with (`NOVA.structuralMargins.roofStress`).

A roof turns a circular bore into a teardrop: the two lines tangent to the circle whose outward normals
stand the overhang limit either side of the build direction, meeting at an apex (`NOVA.printPreparation.
roofSection`). The shell is the same construction on the circle a wall thickness larger, so its flats are
parallel to the bore's at one wall's distance. The section is solved in its own plane, which is right while
the scroll's radius is large against the section, and the half on one side of the roof's axis is meshed with
that axis a plane of symmetry.

The solver is written here rather than taken from a package: six-node triangles, isoparametric, three-point
quadrature, assembled into a sparse system. Gmsh draws the mesh. A plain ring, which has Lame's exact
solution, checks the solver before any roof is read.

The flats are read along lines square to them through the wall: the stress along the flat is split into its
mean and its linear part across the wall (membrane and bending, as ASME VIII-2 Annex 5-A linearizes them),
at stations from the apex to the tangent point. The bore's apex is a re-entrant corner of the metal, where the
elastic stress is singular, so the station nearest it stands a fiftieth of the flat back; the linearization
integrates through the corner's field there.

    python roofSection.py results/roofSection.json

Stresses are over the pressure and lengths over the bore's radius.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import sys

# Third-party imports
import gmsh
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

poisson = 0.33              # [-] about GRCop-42's
stations = (0.02, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0)    # [-] of the flat from the apex where it is read
across = 41                 # points on each line through the wall

#----------------------------------------------------------------------#
# -- The mesh -- #
#----------------------------------------------------------------------#

def mesh(wall: float, overhangAngle: float | None, size: float) -> tuple:

    '''

    The half section on the side x >= 0, the roof's axis along y, meshed in six-node triangles.

    Parameters:
    -----------
    wall : float
        Over the bore's radius [-].
    overhangAngle : float | None
        The roof's limit [deg]; None draws a plain ring.
    size : float
        Element size over the bore's radius [-].

    Returns:
    --------
    tuple
        Nodes (n, 2), elements (m, 6) in Gmsh's order (corners, then the mid-sides of edges 0-1, 1-2,
        2-0), and the inner boundary's edges (k, 3), each as (end, middle, end).

    '''

    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    gmsh.model.add('roof')
    occ = gmsh.model.occ

    def half(radius: float) -> list:

        '''The curve loop's points and curves of one teardrop's half, from its bottom up to its apex.'''

        bottom, centre = occ.addPoint(0.0, -radius, 0.0), occ.addPoint(0.0, 0.0, 0.0)
        if overhangAngle is None:
            top = occ.addPoint(0.0, radius, 0.0)
            side = occ.addPoint(radius, 0.0, 0.0)
            return bottom, top, [occ.addCircleArc(bottom, centre, side), occ.addCircleArc(side, centre, top)]
        limit = math.radians(overhangAngle)
        touch = occ.addPoint(radius * math.sin(limit), radius * math.cos(limit), 0.0)
        side = occ.addPoint(radius, 0.0, 0.0)
        apex = occ.addPoint(0.0, radius / math.cos(limit), 0.0)
        return bottom, apex, [occ.addCircleArc(bottom, centre, side), occ.addCircleArc(side, centre, touch),
                              occ.addLine(touch, apex)]

    innerBottom, innerTop, inner = half(1.0)
    outerBottom, outerTop, outer = half(1.0 + wall)
    loop = occ.addCurveLoop([occ.addLine(innerBottom, outerBottom)] + outer + [occ.addLine(outerTop, innerTop)]
                            + [-curve for curve in reversed(inner)])
    occ.addPlaneSurface([loop])
    occ.synchronize()
    gmsh.option.setNumber('Mesh.MeshSizeMax', size)
    gmsh.option.setNumber('Mesh.MeshSizeMin', 0.25 * size)
    gmsh.option.setNumber('Mesh.ElementOrder', 2)
    gmsh.option.setNumber('Mesh.SecondOrderLinear', 0)
    gmsh.model.mesh.generate(2)

    tags, coordinates, _ = gmsh.model.mesh.getNodes()
    index = {int(tag): k for k, tag in enumerate(tags)}
    nodes = coordinates.reshape(-1, 3)[:, :2]
    kinds, _, connectivity = gmsh.model.mesh.getElements(2)
    elements = np.array([index[int(tag)] for tag in connectivity[list(kinds).index(9)]]).reshape(-1, 6)
    edges = []
    for curve in inner:
        kinds, _, connectivity = gmsh.model.mesh.getElements(1, abs(curve))
        for a, b, m in np.array(connectivity[list(kinds).index(8)]).reshape(-1, 3):
            edges.append((index[int(a)], index[int(m)], index[int(b)]))
    gmsh.finalize()
    return nodes, elements, np.array(edges)

#----------------------------------------------------------------------#
# -- The solver -- #
#----------------------------------------------------------------------#

gauss = np.array([[1.0 / 6.0, 1.0 / 6.0], [2.0 / 3.0, 1.0 / 6.0], [1.0 / 6.0, 2.0 / 3.0]])
weights = np.full(3, 1.0 / 6.0)

def shapeDerivatives(r: float, s: float) -> np.ndarray:

    '''Derivatives of the six shape functions in (r, s), shape (2, 6), in Gmsh's node order.'''

    t = 1.0 - r - s
    return np.array([[-(4.0 * t - 1.0), 4.0 * r - 1.0, 0.0, 4.0 * (t - r), 4.0 * s, -4.0 * s],
                     [-(4.0 * t - 1.0), 0.0, 4.0 * s - 1.0, -4.0 * r, 4.0 * r, 4.0 * (t - s)]])

def elasticity() -> np.ndarray:

    '''Plane strain stiffness with a unit modulus [-].'''

    factor = 1.0 / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
    return factor * np.array([[1.0 - poisson, poisson, 0.0], [poisson, 1.0 - poisson, 0.0], [0.0, 0.0, 0.5 - poisson]])

def strainMatrix(corners: np.ndarray, r: float, s: float) -> tuple:

    '''The strain-displacement matrix (3, 12) at a point and the Jacobian's determinant there.'''

    derivatives = shapeDerivatives(r, s)
    jacobian = derivatives @ corners
    spatial = np.linalg.solve(jacobian, derivatives)
    strain = np.zeros((3, 12))
    strain[0, 0::2], strain[1, 1::2] = spatial[0], spatial[1]
    strain[2, 0::2], strain[2, 1::2] = spatial[1], spatial[0]
    return strain, float(np.linalg.det(jacobian))

def solve(nodes: np.ndarray, elements: np.ndarray, edges: np.ndarray, pressure: float = 1.0) -> np.ndarray:

    '''

    Displacements under a pressure on the inner boundary, with the symmetry line x = 0 held in x and the
    lowest node of it held in y [-].

    '''

    stiffness = elasticity()
    rows, columns, values = [], [], []
    for element in elements:
        corners = nodes[element]
        local = np.zeros((12, 12))
        for (r, s), weight in zip(gauss, weights):
            strain, determinant = strainMatrix(corners, r, s)
            local += weight * determinant * strain.T @ stiffness @ strain
        dofs = np.ravel(np.column_stack([2 * element, 2 * element + 1]))
        rows.append(np.repeat(dofs, 12))
        columns.append(np.tile(dofs, 12))
        values.append(local.ravel())
    size = 2 * len(nodes)
    matrix = coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))), shape = (size, size)).tocsr()

    # The pressure on each quadratic edge, its normal pointing from the void into the metal
    load = np.zeros(size)
    points, edgeWeights = np.array([-math.sqrt(0.6), 0.0, math.sqrt(0.6)]), np.array([5.0, 8.0, 5.0]) / 9.0
    centre = np.zeros(2)
    for edge in edges:
        corners = nodes[edge]
        for xi, weight in zip(points, edgeWeights):
            shape = np.array([0.5 * xi * (xi - 1.0), 1.0 - xi**2, 0.5 * xi * (xi + 1.0)])
            slope = np.array([xi - 0.5, -2.0 * xi, xi + 0.5])
            tangent = slope @ corners
            normal = np.array([tangent[1], -tangent[0]])
            where = shape @ corners
            if np.dot(normal, where - centre) < 0.0:
                normal = -normal
            for k in range(3):
                load[2 * edge[k]:2 * edge[k] + 2] += pressure * weight * shape[k] * normal
    # The outward normal of the roof's flats is not radial, but every edge's normal points away from the
    # bore's centre, which lies inside the void for any convex bore

    # The arcs' centre is a node of the geometry that no element holds
    held = np.ones(size, dtype = bool)
    used = np.unique(elements)
    held[2 * used], held[2 * used + 1] = False, False
    onAxis = used[np.abs(nodes[used, 0]) < 1e-9]
    held[2 * onAxis] = True
    held[2 * onAxis[np.argmin(nodes[onAxis, 1])] + 1] = True
    free = np.flatnonzero(~held)
    displacement = np.zeros(size)
    displacement[free] = spsolve(matrix[free][:, free], load[free])
    return displacement

def stressAt(nodes: np.ndarray, elements: np.ndarray, displacement: np.ndarray, point: np.ndarray) -> np.ndarray:

    '''The stress (xx, yy, xy) at a point, from the element whose straight-sided triangle holds it [-].'''

    corners = nodes[elements[:, :3]]
    a, b, c = corners[:, 0], corners[:, 1], corners[:, 2]
    v0, v1, v2 = b - a, c - a, point - a
    d00, d01, d11 = (v0 * v0).sum(1), (v0 * v1).sum(1), (v1 * v1).sum(1)
    d20, d21 = (v2 * v0).sum(1), (v2 * v1).sum(1)
    denominator = d00 * d11 - d01**2
    r, s = (d11 * d20 - d01 * d21) / denominator, (d00 * d21 - d01 * d20) / denominator
    inside = (r >= -1e-9) & (s >= -1e-9) & (r + s <= 1.0 + 1e-9)
    candidates = np.flatnonzero(inside)
    if not len(candidates):
        candidates = [int(np.argmin(np.linalg.norm(corners.mean(axis = 1) - point, axis = 1)))]
    element = elements[candidates[0]]
    strain, _ = strainMatrix(nodes[element], float(np.clip(r[candidates[0]], 0.0, 1.0)), float(np.clip(s[candidates[0]], 0.0, 1.0)))
    dofs = np.ravel(np.column_stack([2 * element, 2 * element + 1]))
    return elasticity() @ strain @ displacement[dofs]

def linearized(nodes, elements, displacement, start: np.ndarray, finish: np.ndarray, along: np.ndarray) -> tuple:

    '''

    The mean and the linear part across the wall of the stress along a direction, on the line from one face
    to the other (membrane, bending at the start's face) [-].

    '''

    ends = np.linspace(0.0, 1.0, across)
    inset = 1e-6
    values = []
    for fraction in ends:
        point = start + np.clip(fraction, inset, 1.0 - inset) * (finish - start)
        xx, yy, xy = stressAt(nodes, elements, displacement, point)
        values.append(along[0]**2 * xx + along[1]**2 * yy + 2.0 * along[0] * along[1] * xy)
    values = np.array(values)
    membrane = np.trapezoid(values, ends)
    bending = 6.0 * np.trapezoid(values * (0.5 - ends), ends)
    return float(membrane), float(bending)

#----------------------------------------------------------------------#
# -- The cases -- #
#----------------------------------------------------------------------#

def ring(wall: float, size: float) -> dict:

    '''A plain ring against Lame's hoop stress at the bore and the mean across the wall.'''

    nodes, elements, edges = mesh(wall, None, size)
    displacement = solve(nodes, elements, edges)
    outer = 1.0 + wall
    membrane, bending = linearized(nodes, elements, displacement, np.array([1.0, 0.0]), np.array([outer, 0.0]),
                                   np.array([0.0, 1.0]))
    bore = float(stressAt(nodes, elements, displacement, np.array([0.0, -1.0 - 1e-6]))[0])
    return dict(wall = wall, elements = len(elements),
                hoopAtBore = bore, lameAtBore = (outer**2 + 1.0) / (outer**2 - 1.0),
                hoopMean = membrane, lameMean = 1.0 / wall)

def roofed(wall: float, overhangAngle: float, size: float) -> dict:

    '''A roofed section, read across its flat at each station.'''

    nodes, elements, edges = mesh(wall, overhangAngle, size)
    displacement = solve(nodes, elements, edges)
    limit = math.radians(overhangAngle)
    touch, apex = np.array([math.sin(limit), math.cos(limit)]), np.array([0.0, 1.0 / math.cos(limit)])
    span = float(np.linalg.norm(apex - touch))
    along = (apex - touch) / span
    outward = np.array([math.sin(limit), math.cos(limit)])
    readings = []
    for station in stations:
        start = apex - station * span * along
        membrane, bending = linearized(nodes, elements, displacement, start, start + wall * outward, along)
        readings.append(dict(fromApex = station, membrane = membrane, bendingAtBore = bending))
    worst = max(abs(reading['membrane']) + abs(reading['bendingAtBore']) for reading in readings)
    return dict(wall = wall, overhangAngle = overhangAngle, span = span, elements = len(elements), readings = readings,
                worst = worst)

def main(arguments: list) -> int:

    target = arguments[0] if arguments else os.path.join(os.path.dirname(__file__), 'results', 'roofSection.json')
    results = dict(rings = [], roofs = [])
    for wall in (0.1, 0.3):
        for size in (wall / 4.0, wall / 8.0):
            results['rings'].append(dict(ring(wall, size), size = size))
            print(results['rings'][-1])
    for wall in (0.1, 0.2, 0.35, 0.5):
        for size in (wall / 4.0, wall / 8.0):
            case = dict(roofed(wall, 45.0, size), size = size)
            results['roofs'].append(case)
            print({key: value for key, value in case.items() if key != 'readings'})
    os.makedirs(os.path.dirname(os.path.abspath(target)), exist_ok = True)
    with open(target, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(results, handle, indent = 1)
    return 0

if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
