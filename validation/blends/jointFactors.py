# -- Stress Concentration of a Filleted Joint, by Finite Elements -- #

'''

How much a fillet of a given radius leaves of the stress concentration where a wall meets a thick body.

`NOVA.blends.stressFactor` interpolates this script's solutions, for a wall of thickness t that stands on a thick body
with a fillet of radius r on each side, pulled along itself and bent. The wall leans, so one of its corners is open
wider than a right angle and the other less. A blend's face crosses each surface at a small angle instead of running
out tangent to it, and the table is solved with that crossing.

The solution is plane strain, linear and elastic, on six-node triangles meshed by Gmsh. It is held to a published
case first: the flat bar with a shoulder fillet on each side, Peterson's charts as Pilkey's formulas carry them.

Gmsh is not one of NOVA's dependencies. Run from the NOVA root in an environment that has it with NumPy and SciPy,
half a minute on four processes:

    python validation/blends/jointFactors.py

Writes validation/blends/results/jointFactors.json, and the table into src/NOVA/assets/blendFactors.json.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor

# Third-party imports
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

here = os.path.dirname(os.path.abspath(__file__))
resultPath = os.path.join(here, 'results', 'jointFactors.json')
assetPath = os.path.join(here, '..', '..', 'src', 'NOVA', 'assets', 'blendFactors.json')

poisson = 0.33                          # [-]
onArc = 14                              # [-] elements along each radian of a fillet
anglesOpen = (30.0, 45.0, 60.0, 75.0, 90.0, 105.0, 120.0, 135.0, 150.0)   # [deg] of air at the corner
radii = (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0)                            # [-] over the wall's thickness
entries = (0.0, 3.0, 8.0, 15.0)            # [deg] at which the arc runs into each surface, beside the table's
tableEntry = 5.0                           # [deg] a blend's own (NOVA.blends.entryAngle)

#----------------------------------------------------------------------#
# -- Geometry -- #
#----------------------------------------------------------------------#

def filletArc(corner: np.ndarray, first: np.ndarray, second: np.ndarray, radius: float, entry: float, count: int) -> np.ndarray:

    '''

    The arc across a corner of air between two straight faces.

    Parameters:
    -----------
    corner : numpy.ndarray
        Where the faces meet.
    first, second : numpy.ndarray
        Unit vectors along the faces, away from the corner.
    radius : float
        Of the arc.
    entry : float
        The angle the arc meets each face at [rad], 0 where it is tangent to them.
    count : int
        Points on it.

    '''

    half = 0.5 * math.acos(float(np.clip(first @ second, -1.0, 1.0)))
    middle = (first + second) / np.linalg.norm(first + second)
    center = corner + middle * radius * math.cos(entry) / math.sin(half)
    # Round from one face to the other on the side of the corner
    sweep = 0.5 * math.pi - half - entry
    across = np.array([-middle[1], middle[0]])
    across = across if across @ first > 0.0 else -across
    angle = np.linspace(sweep, -sweep, count)
    return center + radius * (-np.cos(angle)[:, None] * middle + np.sin(angle)[:, None] * across)

def leaningWall(radius: float, lean: float, entry: float = 0.0) -> tuple:

    '''

    A wall one thick on a thick block, its left corner open by `lean` [rad] and its right by the rest of a half turn.

    Returns:
    --------
    tuple
        The outline counterclockwise, the mesh size at each point, and the loaded end's middle and direction.

    '''

    along = np.array([-math.cos(lean), math.sin(lean)])         # up the wall, leaning to the left
    across = np.array([along[1], -along[0]])                    # to its right
    reach, half = 0.5 / math.sin(lean), max(8.0, 6.0 * radius + 6.0)
    left, right = np.array([-reach, 0.0]), np.array([reach, 0.0])
    count = max(9, int(onArc * math.pi)) | 1
    toLeft = filletArc(left, np.array([-1.0, 0.0]), along, radius, entry, count)
    toRight = filletArc(right, np.array([1.0, 0.0]), along, radius, entry, count)
    height = max(np.dot(toLeft[-1], along), np.dot(toRight[-1], along)) + 3.0
    end = height * along
    points = np.vstack([[-half, -8.0], [half, -8.0], [half, 0.0], toRight, end + 0.5 * across, end - 0.5 * across,
                        toLeft[::-1], [-half, 0.0]])
    fine = radius / onArc
    sizes = np.r_[1.0, 1.0, 0.8, np.full(count, fine), 0.12, 0.12, np.full(count, fine), 0.8]
    arcs = {'right': toRight, 'left': toLeft}
    return points, sizes, (end, along), arcs

def shoulderedBar(radius: float, wide: float) -> tuple:

    '''A flat bar one wide that steps to `wide` with a fillet at each shoulder, as `leaningWall` returns it.'''

    count = max(9, int(onArc * math.pi)) | 1
    left = filletArc(np.array([-0.5, 0.0]), np.array([-1.0, 0.0]), np.array([0.0, 1.0]), radius, 0.0, count)
    right = left[:, :] * np.array([-1.0, 1.0])
    height, half, fine = radius + 3.0, 0.5 * wide, radius / onArc
    points = np.vstack([[-half, -2.0 * wide], [half, -2.0 * wide], [half, 0.0], right, [0.5, height], [-0.5, height],
                        left[::-1], [-half, 0.0]])
    sizes = np.r_[0.3, 0.3, 0.2, np.full(count, fine), 0.12, 0.12, np.full(count, fine), 0.2]
    return points, sizes, (np.array([0.0, height]), np.array([0.0, 1.0])), {'right': right, 'left': left}

#----------------------------------------------------------------------#
# -- Finite elements -- #
#----------------------------------------------------------------------#

def triangulated(points: np.ndarray, sizes: np.ndarray) -> tuple:

    '''Six-node triangles inside an outline: nodes (n, 2) and elements (m, 6), corners first.'''

    import gmsh

    # Each process keeps one Gmsh
    if not gmsh.isInitialized():
        gmsh.initialize(interruptible = False)
        gmsh.option.setNumber('General.Terminal', 0)
        gmsh.option.setNumber('General.NumThreads', 1)
    gmsh.clear()
    tags = [gmsh.model.geo.addPoint(*point, 0.0, size) for point, size in zip(points, sizes)]
    lines = [gmsh.model.geo.addLine(a, b) for a, b in zip(tags, tags[1:] + tags[:1])]
    gmsh.model.geo.addPlaneSurface([gmsh.model.geo.addCurveLoop(lines)])
    gmsh.model.geo.synchronize()
    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.setOrder(2)
    names, coordinates, _ = gmsh.model.mesh.getNodes()
    place = np.zeros(int(names.max()) + 1, dtype = int)
    place[names.astype(int)] = np.arange(len(names))
    _, elements = gmsh.model.mesh.getElementsByType(9)
    return coordinates.reshape(-1, 3)[:, :2], place[elements.astype(int)].reshape(-1, 6)

def shapes(s: float, t: float) -> tuple:

    '''A six-node triangle's shape functions and their slopes in its own coordinates.'''

    u = 1.0 - s - t
    value = np.array([u * (2*u - 1), s * (2*s - 1), t * (2*t - 1), 4*u*s, 4*s*t, 4*t*u])
    slope = np.array([[1 - 4*u, 4*s - 1, 0.0, 4*(u - s), 4*t, -4*t], [1 - 4*u, 0.0, 4*t - 1, -4*s, 4*s, 4*(u - t)]])
    return value, slope

def strainRows(nodes: np.ndarray, elements: np.ndarray, s: float, t: float) -> tuple:

    '''Each element's strain over its displacements at one point, (m, 3, 12), and its Jacobian's determinant.'''

    _, slope = shapes(s, t)
    corner = nodes[elements]
    jacobian = np.einsum('ai,mij->maj', slope, corner)
    determinant = jacobian[:, 0, 0] * jacobian[:, 1, 1] - jacobian[:, 0, 1] * jacobian[:, 1, 0]
    inverse = np.stack([np.stack([jacobian[:, 1, 1], -jacobian[:, 0, 1]], -1),
                        np.stack([-jacobian[:, 1, 0], jacobian[:, 0, 0]], -1)], 1) / determinant[:, None, None]
    gradient = np.einsum('mab,bi->mai', inverse, slope)
    rows = np.zeros((len(elements), 3, 12))
    rows[:, 0, 0::2], rows[:, 1, 1::2] = gradient[:, 0], gradient[:, 1]
    rows[:, 2, 0::2], rows[:, 2, 1::2] = gradient[:, 1], gradient[:, 0]
    return rows, determinant

def stressAtNodes(nodes: np.ndarray, elements: np.ndarray, loads: np.ndarray, held: np.ndarray) -> tuple:

    '''

    The greatest principal stress, by size, at the corner nodes of a plane-strain body.

    Parameters:
    -----------
    nodes, elements : numpy.ndarray
        From `triangulated`.
    loads : numpy.ndarray
        (2 n, cases) forces.
    held : numpy.ndarray
        The displacements that are zero, by number.

    Returns:
    --------
    tuple
        The corner nodes (k, 2) and the stress there (k, cases).

    '''

    plane = 1.0 / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
    law = plane * np.array([[1 - poisson, poisson, 0], [poisson, 1 - poisson, 0], [0, 0, 0.5 - poisson]])

    stiffness = np.zeros((len(elements), 12, 12))
    for s, t in ((1/6, 1/6), (2/3, 1/6), (1/6, 2/3)):
        rows, determinant = strainRows(nodes, elements, s, t)
        stiffness += np.einsum('mia,ij,mjb,m->mab', rows, law, rows, determinant / 6.0)
    freedom = np.stack([2 * elements, 2 * elements + 1], -1).reshape(len(elements), 12)
    size = 2 * len(nodes)
    matrix = coo_matrix((stiffness.ravel(), (np.repeat(freedom, 12, axis = 1).ravel(), np.tile(freedom, (1, 12)).ravel())),
                        shape = (size, size)).tocsr()
    free = np.setdiff1d(np.arange(size), held)
    moved = np.zeros((size, loads.shape[1]))
    moved[free] = spsolve(matrix[free][:, free].tocsc(), loads[free]).reshape(len(free), -1)

    # Stress at the elements' corners, averaged at each node
    total, uses = np.zeros((len(nodes), 3, loads.shape[1])), np.zeros(len(nodes))
    for corner, (s, t) in enumerate(((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))):
        rows, _ = strainRows(nodes, elements, s, t)
        stress = np.einsum('ij,mja,mak->mik', law, rows, moved[freedom])
        np.add.at(total, elements[:, corner], stress)
        np.add.at(uses, elements[:, corner], 1.0)
    stress = total[uses > 0] / uses[uses > 0][:, None, None]
    middle, half = 0.5 * (stress[:, 0] + stress[:, 1]), np.hypot(0.5 * (stress[:, 0] - stress[:, 1]), stress[:, 2])
    return nodes[uses > 0], np.maximum(np.abs(middle + half), np.abs(middle - half))

def onLine(kept: np.ndarray, line: np.ndarray) -> np.ndarray:

    '''Which nodes are points of a line.'''

    return np.min(np.linalg.norm(kept[:, None] - line[None], axis = -1), axis = 1) < 1e-9

def solved(shape: tuple) -> dict:

    '''

    The greatest stress along each fillet over the wall's nominal stress, pulled and bent, the body held at its foot.

    '''

    points, sizes, (end, along), arcs = shape
    nodes, elements = triangulated(points, sizes)

    # Traction on the wall's end: even, then linear across it with a stress of one at its faces
    across = np.array([along[1], -along[0]])
    atEnd = (np.abs((nodes - end) @ along) < 1e-9) & (np.abs((nodes - end) @ across) < 0.5 + 1e-9)
    loads = np.zeros((2 * len(nodes), 2))
    for a, b, middle in np.concatenate([elements[:, [0, 1, 3]], elements[:, [1, 2, 4]], elements[:, [2, 0, 5]]]):
        if atEnd[a] and atEnd[b]:
            length = float(np.linalg.norm(nodes[b] - nodes[a]))
            for share, weight in ((-math.sqrt(0.6), 5/18), (0.0, 8/18), (math.sqrt(0.6), 5/18)):
                values = np.array([0.5*share*(share - 1), 0.5*share*(share + 1), 1 - share**2])
                offset = float((values @ nodes[[a, b, middle]] - end) @ across)
                for node, value in zip((a, b, middle), values):
                    loads[2*node:2*node + 2] += weight * length * value * np.outer(along, [1.0, 2.0 * offset])
    held = np.nonzero(nodes[:, 1] < nodes[:, 1].min() + 1e-9)[0]
    kept, greatest = stressAtNodes(nodes, elements, loads, np.r_[2 * held, 2 * held + 1])
    return {name: greatest[onLine(kept, arc)].max(axis = 0) for name, arc in arcs.items()}

#----------------------------------------------------------------------#
# -- Cases -- #
#----------------------------------------------------------------------#

def pilkey(radius: float, wide: float, bending: bool) -> float:

    '''

    A flat bar one wide with opposite shoulder fillets, stepping to `wide`: Pilkey, Formulas for Stress, Strain and
    Structural Matrices, 2nd ed., Table 6-1, fitted to Peterson's charts for a shoulder of 0.1 to 20 radii.

    '''

    height = 0.5 * (wide - 1.0)
    share, step, root = 2.0 * height / wide, height / radius, math.sqrt(height / radius)
    if step <= 2.0:
        rows = (((1.006, 0.967, 0.013), (-0.270, -2.372, 0.708), (0.662, 1.157, -0.908), (-0.405, 0.249, 0.200)) if bending else
                ((1.006, 1.008, -0.044), (-0.115, -0.584, 0.315), (0.245, -1.006, -0.257), (-0.135, 0.582, -0.017)))
    else:
        rows = (((1.058, 1.002, -0.038), (-3.652, 1.639, -0.436), (6.170, -5.687, 1.175), (-2.558, 3.046, -0.701)) if bending else
                ((1.020, 1.009, -0.048), (-0.065, -0.165, -0.007), (-3.459, 1.266, -0.016), (3.505, -2.109, 0.069)))
    return sum((a + b * root + c * step) * share**k for k, (a, b, c) in enumerate(rows))

def runCase(case: tuple) -> dict:

    '''One solution: ('bar', radius, width) or ('wall', radius, lean [deg], entry [deg]).'''

    if case[0] == 'bar':
        _, radius, wide = case
        found = solved(shoulderedBar(radius, wide))['left']
        return {'radius': radius, 'width': wide, 'tension': float(found[0]), 'bending': float(found[1]),
                'pilkeyTension': pilkey(radius, wide, False), 'pilkeyBending': pilkey(radius, wide, True)}
    _, radius, lean, entry = case
    found = solved(leaningWall(radius, math.radians(lean), math.radians(entry)))
    return {'radius': radius, 'entry': entry,
            'corners': {f'{angle:g}': {'tension': float(found[side][0]), 'bending': float(found[side][1])}
                        for side, angle in (('left', lean), ('right', 180.0 - lean))}}

def writeTable(name: str, table: dict) -> None:

    '''Put one table into the asset NOVA reads, beside the others there.'''

    held = {}
    if os.path.exists(assetPath):
        with open(assetPath, encoding = 'utf-8') as handle:
            held = json.load(handle)
    held[name] = table
    with open(assetPath, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(dict(sorted(held.items())), handle)
        handle.write('\n')

def main(workers: int = 4) -> None:

    bars = [('bar', radius, wide) for wide in (2.0, 3.0) for radius in (0.1, 0.15, 0.2, 0.3)]
    walls = [('wall', radius, lean, tableEntry) for lean in anglesOpen if lean <= 90.0 for radius in radii]
    walls += [('wall', radius, 90.0, entry) for entry in entries for radius in (0.2, 0.5, 1.0)]
    with ProcessPoolExecutor(workers) as pool:
        rows = list(pool.map(runCase, bars + walls))
    record = {'poisson': poisson, 'bars': rows[:len(bars)], 'walls': rows[len(bars):]}
    with open(resultPath, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(record, handle, indent = 1)
        handle.write('\n')
    worst = {(row['radius'], angle): max(values.values()) for row in rows[len(bars):] if row['entry'] == tableEntry
             for angle, values in row['corners'].items()}
    writeTable('joint', {'openAngles_deg': list(anglesOpen), 'radiusOverWall': list(radii),
                         'factor': [[round(worst[radius, f'{angle:g}'], 4) for radius in radii] for angle in anglesOpen]})
    for row in record['bars']:
        print(f'bar r {row["radius"]:.2f} D {row["width"]:.0f}: pulled {row["tension"]:.3f} ({row["pilkeyTension"]:.3f}), '
              f'bent {row["bending"]:.3f} ({row["pilkeyBending"]:.3f})')
    for row in record['walls']:
        print(f'wall r {row["radius"]:.2f} entry {row["entry"]:.0f}: '
              + ', '.join(f'{angle} deg {values["tension"]:.3f} / {values["bending"]:.3f}' for angle, values in row['corners'].items()))

if __name__ == '__main__':
    main(*(int(value) for value in sys.argv[1:]))
