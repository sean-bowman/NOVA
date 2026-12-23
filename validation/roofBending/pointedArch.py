# -- A Pointed-Arch Crown Against the Flat Roof -- #

'''

Whether a pointed arch over a volute's bore carries its pressure with less bending than the flat roof NOVA
draws (`NOVA.printPreparation.roofSection`), by the same two methods the flat roof is sized and
cross-checked with: the thin-ring frame analysis and the plane-strain finite-element solution of
`roofSection.py`.

Each side of the arch is a circular arc tangent to the bore, of a radius k times the bore's, meeting the
other on the roof's axis at an apex whose tangents stand at the overhang limit, so the whole crown faces the
plate no flatter than the limit, as the flat roof's does. The tangent point stands at an angle a from the
build direction with

    sin a = k sin(limit) / (k - 1),

which reaches the bore's widest point, a = 90 degrees, at k = 1 / (1 - sin(limit)), 3.41 at a 45 degree
limit. No arch of a smaller radius meets the bore and the limit both. As k grows the arch closes on the flat
roof. The shell is the arch offset by the wall, its arcs on the same centres, so the wall is uniform.

The frame analysis sizes the wall at which the greatest membrane and bending stress round the ring, with
the 1.5 credit on bending, is a given multiple of the pressure. The finite-element solution reads the largest
membrane and bending stress across the wall all round the crown and the arc, at one wall for every crown,
from a fiftieth of the crown's length back from the apex.

    python pointedArch.py results/pointedArch.json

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

# Local imports
import roofSection as solution

overhangAngle = 45.0                    # [deg] the shipped engine's limit
bendingCredit = 1.5                     # [-] the rectangular section's shape factor, as structuralMargins takes it
allowableOverPressure = 10.3            # [-] about the shipped outlet volute's: printed GRCop-42 over 1.5, at 11.5 MPa
frameRadii = (None, 50.0, 20.0, 8.0, 4.0)
solutionRadii = (None, 8.0, 4.0)        # None is the flat roof

#----------------------------------------------------------------------#
# -- The section -- #
#----------------------------------------------------------------------#

def smallestRadius(limit: float) -> float:

    '''The smallest arch radius over the bore's that meets the bore and the limit both [-].'''

    return 1.0 / (1.0 - math.sin(limit))

def archGeometry(k: float, limit: float) -> tuple:

    '''The tangent point's angle from the build direction [rad] and the centre of the arc on the side x >= 0.'''

    tangent = math.asin(min(1.0, k * math.sin(limit) / (k - 1.0)))
    return tangent, (1.0 - k) * np.array([math.sin(tangent), math.cos(tangent)])

def halfOutline(offset: float, limit: float, k: float | None, count: int = 1500) -> np.ndarray:

    '''

    The half section from its apex on the axis down to its bottom, the bore of unit radius offset outward by
    `offset`: the flat roof where k is None, else the arch of radius k.

    '''

    if k is None:
        radius = 1.0 + offset
        apex = np.array([0.0, radius / math.cos(limit)])
        touch = radius * np.array([math.sin(limit), math.cos(limit)])
        crown = apex + np.linspace(0.0, 1.0, count)[:, None] * (touch - apex)
        start = limit
    else:
        tangent, centre = archGeometry(k, limit)
        apexAngle = math.asin(-centre[0] / (k + offset))
        angles = np.linspace(apexAngle, tangent, count)
        crown = centre + (k + offset) * np.column_stack([np.sin(angles), np.cos(angles)])
        start = tangent
    angles = np.linspace(start, math.pi, count)[1:]
    return np.vstack([crown, (1.0 + offset) * np.column_stack([np.sin(angles), np.cos(angles)])])

def area(limit: float, k: float | None) -> float:

    '''The bore's area over its radius squared [-].'''

    x, y = halfOutline(0.0, limit, k).T
    return float(abs(np.sum(x[:-1] * y[1:] - x[1:] * y[:-1])))

#----------------------------------------------------------------------#
# -- The frame analysis -- #
#----------------------------------------------------------------------#

def frameStress(wall: float, limit: float, k: float | None) -> float:

    '''

    The greatest membrane and bending stress round the ring over the pressure, bending at the credit, on the
    wall's own thickness [-]. Castigliano's method on the closed ring, as `NOVA.structuralMargins.roofFrame`
    solves the flat roof: no net rotation and no net displacement across the axis between the half ring's ends.

    '''

    bore, middle = halfOutline(0.0, limit, k), halfOutline(0.5 * wall, limit, k)
    step = np.diff(bore, axis = 0)
    force = np.column_stack([-step[:, 1], step[:, 0]])
    centre = 0.5 * (bore[:-1] + bore[1:])
    total = np.vstack([[0.0, 0.0], np.cumsum(force, axis = 0)])
    turning = np.concatenate([[0.0], np.cumsum(centre[:, 0] * force[:, 1] - centre[:, 1] * force[:, 0])])
    pressureMoment = turning - (middle[:, 0] * total[:, 1] - middle[:, 1] * total[:, 0])
    arm = middle[:, 1] - middle[0, 1]
    length = np.linalg.norm(np.diff(middle, axis = 0), axis = 1)
    weight = np.concatenate([[0.5 * length[0]], 0.5 * (length[:-1] + length[1:]), [0.5 * length[-1]]])
    system = np.array([[weight.sum(), (arm * weight).sum()], [(arm * weight).sum(), (arm * arm * weight).sum()]])
    apexMoment, apexForce = np.linalg.solve(system, -np.array([(pressureMoment * weight).sum(),
                                                                (pressureMoment * arm * weight).sum()]))
    moment = apexMoment + apexForce * arm + pressureMoment
    tangent = np.gradient(middle, axis = 0)
    tangent /= np.linalg.norm(tangent, axis = 1)[:, None]
    membrane = np.abs(((total + np.array([apexForce, 0.0])) * tangent).sum(axis = 1))
    return float((membrane / wall + 6.0 * np.abs(moment) / wall**2 / bendingCredit).max())

def sizedWall(limit: float, k: float | None) -> float:

    '''The wall over the bore's radius at which the frame's stress and the mean radial part meet the allowable [-].'''

    target = allowableOverPressure - 0.5
    low, high = 1e-3, 3.0
    for _ in range(50):
        middle = 0.5 * (low + high)
        if frameStress(middle, limit, k) > target:
            low = middle
        else:
            high = middle
    return high

#----------------------------------------------------------------------#
# -- The finite-element solution -- #
#----------------------------------------------------------------------#

def mesh(wall: float, limit: float, k: float | None, size: float) -> tuple:

    '''The half section on the side x >= 0 in six-node triangles, as `roofSection.mesh` returns it.'''

    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    gmsh.model.add('arch')
    occ = gmsh.model.occ

    def half(offset: float) -> tuple:

        radius = 1.0 + offset
        origin = occ.addPoint(0.0, 0.0, 0.0)
        bottom, side = occ.addPoint(0.0, -radius, 0.0), occ.addPoint(radius, 0.0, 0.0)
        curves = [occ.addCircleArc(bottom, origin, side)]
        if k is None:
            touch = occ.addPoint(radius * math.sin(limit), radius * math.cos(limit), 0.0)
            apex = occ.addPoint(0.0, radius / math.cos(limit), 0.0)
            return bottom, apex, curves + [occ.addCircleArc(side, origin, touch), occ.addLine(touch, apex)]
        tangent, centre = archGeometry(k, limit)
        start = side
        if tangent < 0.5 * math.pi - 1e-9:
            start = occ.addPoint(radius * math.sin(tangent), radius * math.cos(tangent), 0.0)
            curves.append(occ.addCircleArc(side, origin, start))
        apexAngle = math.asin(-centre[0] / (k + offset))
        apex = occ.addPoint(0.0, centre[1] + (k + offset) * math.cos(apexAngle), 0.0)
        curves.append(occ.addCircleArc(start, occ.addPoint(centre[0], centre[1], 0.0), apex))
        return bottom, apex, curves

    innerBottom, innerTop, inner = half(0.0)
    outerBottom, outerTop, outer = half(wall)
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
    index = {int(tag): j for j, tag in enumerate(tags)}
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

def readingLines(limit: float, k: float | None, count: int = 60) -> list:

    '''Points on the bore from a fiftieth of the crown back from the apex to the bottom, each with its normal and tangent.'''

    lines = []
    if k is None:
        apex, touch = np.array([0.0, 1.0 / math.cos(limit)]), np.array([math.sin(limit), math.cos(limit)])
        along = (apex - touch) / np.linalg.norm(apex - touch)
        lines += [(apex + share * (touch - apex), touch.copy(), along) for share in np.linspace(0.02, 1.0, count // 3)]
        start = limit
    else:
        tangent, centre = archGeometry(k, limit)
        apexAngle = math.asin(-centre[0] / k)
        for share in np.linspace(0.02, 1.0, count // 3):
            angle = apexAngle + share * (tangent - apexAngle)
            normal = np.array([math.sin(angle), math.cos(angle)])
            lines.append((centre + k * normal, normal, np.array([-math.cos(angle), math.sin(angle)])))
        start = tangent
    for angle in np.linspace(start, math.pi - 0.02, count):
        normal = np.array([math.sin(angle), math.cos(angle)])
        lines.append((normal.copy(), normal, np.array([-math.cos(angle), math.sin(angle)])))
    return lines

def largestStress(wall: float, limit: float, k: float | None, size: float) -> dict:

    '''The largest membrane and bending stress across the wall round the section, and where it is.'''

    nodes, elements, edges = mesh(wall, limit, k, size)
    displacement = solution.solve(nodes, elements, edges)
    largest, where = 0.0, None
    for point, normal, along in readingLines(limit, k):
        membrane, bending = solution.linearized(nodes, elements, displacement, point, point + wall * normal, along)
        if abs(membrane) + abs(bending) > largest:
            largest, where = abs(membrane) + abs(bending), [float(point[0]), float(point[1])]
    return dict(archRadius = k, wall = wall, size = size, elements = len(elements), largest = largest, at = where)

def main(arguments: list) -> int:

    target = arguments[0] if arguments else os.path.join(os.path.dirname(__file__), 'results', 'pointedArch.json')
    limit = math.radians(overhangAngle)
    smallest = smallestRadius(limit)
    results = dict(overhangAngle = overhangAngle, smallestArchRadius = smallest, allowableOverPressure = allowableOverPressure,
                   frame = [], solution = [])
    for k in (*frameRadii, smallest * (1.0 + 1e-6)):
        case = dict(archRadius = k, sizedWall = sizedWall(limit, k), apexHeight = float(halfOutline(0.0, limit, k)[0, 1]),
                    area = area(limit, k))
        results['frame'].append(case)
        print(case, flush = True)
    for wall in (0.3, 0.5):
        for k in solutionRadii:
            for size in (wall / 4.0, wall / 8.0):
                case = largestStress(wall, limit, k, size)
                results['solution'].append(case)
                print(case, flush = True)
    os.makedirs(os.path.dirname(os.path.abspath(target)), exist_ok = True)
    with open(target, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(results, handle, indent = 1)
    return 0

if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
