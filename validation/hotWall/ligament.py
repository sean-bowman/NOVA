# -- Elastic Stress in the Hot Wall Over a Channel -- #

'''

The bending the coolant's pressure puts in the hot wall over one cooling channel, from a two-dimensional
elastic finite-element solution in plane strain. A cross-check of the closed form NOVA checks the hot
wall with (`NOVA.structuralMargins.ligamentRatio`).

The section is half a pitch of the jacket, from the middle of a channel to the middle of the rib beside it:
the hot wall below, the channel, and the shell above. Both sides are planes of symmetry. The jacket's curve
round its axis is left out, a pitch being small against its radius. The pressure acts in the channel and
nowhere else, so it stands for the coolant's over the gas's.

The side in the rib moves as one, by the amount that leaves no force across the pitch but the pressure's own
push in the channel. The hoop force the gas adds is the ring check's. The stress along the wall is read on
lines square to the gas's face and split into its mean and its linear part across the wall (membrane and
bending, as ASME VIII-2 Annex 5-A linearizes them).

A circular channel deep in metal with one free face near it has an exact solution (G. B. Jeffery, Phil.
Trans. R. Soc. A 221, 1921, p. 265). It checks the solver, on a hole in a block wide enough to stand for the
half plane: the stress on the free face over the hole is 4 a^2 / (d^2 - a^2) times the pressure, d the
depth of the hole's center.

The elements and the readings are `validation/roofBending/roofSection.py`'s.

    python ligament.py results/ligament.json

Needs the gmsh and scipy modules. Stresses are over the pressure and lengths over the hot wall.

Author: Sean Bowman

'''

# Standard library imports
import json
import os
import sys

# Third-party imports
import gmsh
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

# Local imports
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'roofBending'))
import roofSection as solution

#----------------------------------------------------------------------#
# -- The mesh -- #
#----------------------------------------------------------------------#

def mesh(width: float, depth: float, corner: float, rib: float, shell: float, size: float) -> tuple:

    '''

    Half a pitch, the gas's face on y = 0 and the channel's middle on x = 0, in six-node triangles.

    Parameters:
    -----------
    width, depth, corner : float
        The channel's; a circle has all of width, depth and twice the corner equal [-].
    rib : float
        Between two channels where it is thinnest [-].
    shell : float
        Over the channel [-].
    size : float
        Element size in the hot wall [-].

    Returns:
    --------
    tuple
        Nodes (n, 2), elements (m, 6) and the channel's edges (k, 3), as `roofSection.mesh` returns them.

    '''

    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    gmsh.model.add('ligament')
    occ = gmsh.model.occ
    side, top = 0.5 * (width + rib), 1.0 + depth + shell
    block = occ.addRectangle(0.0, 0.0, 0.0, side, top)
    if abs(width - 2.0 * corner) < 1e-9 and abs(depth - width) < 1e-9:
        channel = occ.addDisk(0.0, 1.0 + corner, 0.0, corner, corner)
    else:
        channel = occ.addRectangle(-0.5 * width, 1.0, 0.0, width, depth, roundedRadius = corner)
    occ.cut([(2, block)], [(2, channel)])
    occ.synchronize()
    inner = []
    for _, curve in gmsh.model.getEntities(1):
        low, high = gmsh.model.getParametrizationBounds(1, curve)
        middle = gmsh.model.getValue(1, curve, [0.5 * (low[0] + high[0])])
        if 1e-6 < middle[0] < side - 1e-6 and 1e-6 < middle[1] < top - 1e-6:
            inner.append(curve)
    # Fine in the hot wall, coarse away from it
    field = gmsh.model.mesh.field
    box = field.add('Box')
    for name, value in (('VIn', size), ('VOut', max(size, 0.06 * side, 0.25 * rib)), ('XMin', 0.0), ('XMax', 0.5 * width + 1.0),
                        ('YMin', 0.0), ('YMax', 1.5), ('Thickness', 0.5 * side)):
        field.setNumber(box, name, value)
    field.setAsBackgroundMesh(box)
    for option in ('MeshSizeFromPoints', 'MeshSizeFromCurvature', 'MeshSizeExtendFromBoundary'):
        gmsh.option.setNumber(f'Mesh.{option}', 0)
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
        kinds, _, connectivity = gmsh.model.mesh.getElements(1, curve)
        for a, b, m in np.array(connectivity[list(kinds).index(8)]).reshape(-1, 3):
            edges.append((index[int(a)], index[int(m)], index[int(b)]))
    gmsh.finalize()
    return nodes, elements, np.array(edges)

#----------------------------------------------------------------------#
# -- The solution -- #
#----------------------------------------------------------------------#

def solve(nodes: np.ndarray, elements: np.ndarray, edges: np.ndarray, middle: float, freeSide: bool = False) -> np.ndarray:

    '''

    Displacements under unit pressure in the channel. The side in the rib moves as one along x with no
    force on it, or is free where `freeSide` is set (a block standing for the half plane).

    Parameters:
    -----------
    middle : float
        Height of the channel's middle [-]; the load points away from it.

    '''

    stiffness = solution.elasticity()
    rows, columns, values = [], [], []
    for element in elements:
        local = np.zeros((12, 12))
        for (r, s), weight in zip(solution.gauss, solution.weights):
            strain, determinant = solution.strainMatrix(nodes[element], r, s)
            local += weight * abs(determinant) * strain.T @ stiffness @ strain
        dofs = np.ravel(np.column_stack([2 * element, 2 * element + 1]))
        rows.append(np.repeat(dofs, 12))
        columns.append(np.tile(dofs, 12))
        values.append(local.ravel())
    size = 2 * len(nodes)
    matrix = coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))), shape = (size, size)).tocsr()

    load = np.zeros(size)
    for edge in edges:
        for xi, weight in zip((-np.sqrt(0.6), 0.0, np.sqrt(0.6)), (5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0)):
            shape = np.array([0.5 * xi * (xi - 1.0), 1.0 - xi**2, 0.5 * xi * (xi + 1.0)])
            tangent = np.array([xi - 0.5, -2.0 * xi, xi + 0.5]) @ nodes[edge]
            normal = np.array([tangent[1], -tangent[0]])
            if np.dot(normal, shape @ nodes[edge] - np.array([0.0, middle])) < 0.0:
                normal = -normal
            for k in range(3):
                load[2 * edge[k]:2 * edge[k] + 2] += weight * shape[k] * normal

    # Tie the side's x displacements to one unknown, the last column of the reduction
    used = np.unique(elements)
    side = nodes[used, 0].max()
    held = np.ones(size, dtype = bool)
    held[2 * used], held[2 * used + 1] = False, False
    onAxis = used[np.abs(nodes[used, 0]) < 1e-9]
    held[2 * onAxis] = True
    held[2 * onAxis[np.argmax(nodes[onAxis, 1])] + 1] = True
    tied = np.zeros(size, dtype = bool)
    if not freeSide:
        tied[2 * used[np.abs(nodes[used, 0] - side) < 1e-9]] = True
    free = np.flatnonzero(~held & ~tied)
    together = np.flatnonzero(tied)
    count = len(free)
    reduction = coo_matrix((np.ones(count + len(together)), (np.concatenate([free, together]),
                            np.concatenate([np.arange(count), np.full(len(together), count)]))),
                           shape = (size, count + bool(len(together)))).tocsr()
    small = splu((reduction.T @ matrix @ reduction).tocsc())
    return reduction @ small.solve(reduction.T @ load)

#----------------------------------------------------------------------#
# -- The cases -- #
#----------------------------------------------------------------------#

def read(nodes, elements, displacement, x: float, height: float) -> tuple:

    '''Membrane and bending at the gas's face of the stress along the wall, on the line at x [-].'''

    return solution.linearized(nodes, elements, displacement, np.array([x, 0.0]), np.array([x, height]), np.array([1.0, 0.0]))

def jeffery(radius: float, size: float) -> dict:

    '''The free face's stress over a pressurized hole in a wide block, beside Jeffery's.'''

    reach = 40.0 * radius
    nodes, elements, edges = mesh(2.0 * radius, 2.0 * radius, radius, 2.0 * reach, reach, size)
    displacement = solve(nodes, elements, edges, 1.0 + radius, freeSide = True)
    found = float(solution.stressAt(nodes, elements, displacement, np.array([1e-6, 1e-6]))[0])
    exact = 4.0 * radius**2 / ((1.0 + radius)**2 - radius**2)
    membrane, bending = read(nodes, elements, displacement, 1e-6, 1.0)
    return dict(radius = radius, size = size, elements = len(elements), face = found, exact = exact, error = found / exact - 1.0,
                membrane = membrane, bending = bending)

def cell(width: float, depth: float, corner: float, rib: float, shell: float, size: float) -> dict:

    '''One pitch of a jacket, read at the channel's middle and where its wall meets the rib.'''

    nodes, elements, edges = mesh(width, depth, corner, rib, shell, size)
    displacement = solve(nodes, elements, edges, 1.0 + 0.5 * depth)
    readings = []
    flat = 0.5 * width - corner
    for x in np.unique(np.concatenate([np.linspace(0.0, 0.5 * width, 21), [flat]])):
        height = 1.0 + corner - np.sqrt(max(corner**2 - max(x - flat, 0.0)**2, 0.0))
        membrane, bending = read(nodes, elements, displacement, max(float(x), 1e-6), float(height))
        readings.append(dict(x = float(x), wall = float(height), membrane = membrane, bending = bending))
    return dict(width = width, depth = depth, corner = corner, rib = rib, shell = shell, size = size, elements = len(elements),
                middle = readings[0]['bending'], membrane = readings[0]['membrane'], readings = readings,
                worst = max(abs(entry['bending']) for entry in readings))

def main(arguments: list) -> int:

    target = arguments[0] if arguments else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'ligament.json')
    results = dict(jeffery = [], circles = [], rectangles = [])
    for radius in (2.0, 8.0):
        for size in (0.25, 0.125):
            results['jeffery'].append(jeffery(radius, size))
            print(results['jeffery'][-1])
    for radius, shell in ((1.0, 2.0), (2.0, 2.0), (4.5, 4.0), (8.0, 2.0)):
        for size in (0.25, 0.125):
            case = cell(2.0 * radius, 2.0 * radius, radius, 1.0, shell, size)
            results['circles'].append(case)
            print({key: value for key, value in case.items() if key != 'readings'})
    for width, depth, rib in ((2.0, 4.0, 1.0), (4.0, 8.0, 2.0), (8.0, 8.0, 2.0), (8.0, 8.0, 8.0)):
        for size in (0.25, 0.125):
            case = cell(width, depth, 0.25, rib, 2.0, size)
            results['rectangles'].append(case)
            print({key: value for key, value in case.items() if key != 'readings'})
    with open(target, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(results, handle, indent = 1)
    return 0

if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
