'''

Tests for the print check in printPreparation.py.

The overhang geometry is held to closed forms on meshes drawn here: the down-facing cap of a sphere,
the crown of a horizontal round hole (its area and its width), a flat roof either side of the limit,
and a passage's section. The build direction is held to the convention its docstring states. Parts
fused by the mesh kernel then hold the classification: a passage wall from the outside, a hole
wider than the limit from one that is not, a sealed network from one that drains.

The mesh kernel is optional, and the tests that use it skip without it.

Author: Sean Bowman

'''

# Third-party imports
import numpy as np
import pytest

# Local imports
from NOVA import fusedPart, printPreparation
from NOVA.fusedPart import PartBodies, Revolved, Swept
from NOVA.printPreparation import PrintSettings, buildDirection, holeCrownWidth

needsKernels = pytest.mark.skipif(not fusedPart.kernelsInstalled(), reason = 'the cad extra is not installed')

limit = 45.0                                                      # [deg]
effective = np.radians(limit - printPreparation.angleTolerance)   # [rad] the steepest a flagged facet faces from down

#----------------------------------------------------------------------#
# -- Meshes with known answers -- #
#----------------------------------------------------------------------#

def sphere(radius: float, rings: int = 400, around: int = 800) -> tuple:

    '''A closed UV sphere about the origin, its axis on X, facets facing out.'''

    polar = np.linspace(0.0, np.pi, rings + 1)
    azimuth = np.linspace(0.0, 2.0 * np.pi, around, endpoint = False)
    p, a = np.meshgrid(polar[1:-1], azimuth, indexing = 'ij')
    body = np.stack([radius * np.cos(p), radius * np.sin(p) * np.cos(a), radius * np.sin(p) * np.sin(a)], axis = -1)
    vertices = np.vstack([[[radius, 0.0, 0.0]], body.reshape(-1, 3), [[-radius, 0.0, 0.0]]])
    last = len(vertices) - 1

    def at(i, j):

        return 1 + i * around + (j % around)

    triangles = []
    for j in range(around):
        triangles.append([0, at(0, j), at(0, j + 1)])
        triangles.append([last, at(rings - 2, j + 1), at(rings - 2, j)])
    for i in range(rings - 2):
        for j in range(around):
            triangles.append([at(i, j), at(i + 1, j), at(i + 1, j + 1)])
            triangles.append([at(i, j), at(i + 1, j + 1), at(i, j + 1)])
    triangles = np.array(triangles)
    corners = vertices[triangles]
    outward = np.einsum('ij,ij->i', np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]),
                        corners.mean(axis = 1))
    triangles[outward < 0] = triangles[outward < 0][:, ::-1]
    return vertices, triangles

def holeWall(radius: float, length: float, around: int = 720) -> tuple:

    '''

    The wall of a horizontal round hole along Z, its facets facing into the hole, with the build
    direction +X: the crown is at +X.

    '''

    angle = np.linspace(0.0, 2.0 * np.pi, around, endpoint = False)
    ring = np.stack([radius * np.cos(angle), radius * np.sin(angle)], axis = -1)
    vertices = np.vstack([np.column_stack([ring, np.full(around, z)]) for z in (0.0, length)])
    i = np.arange(around)
    a, b, c, d = i, (i + 1) % around, around + (i + 1) % around, around + i
    triangles = np.vstack([np.column_stack([a, c, b]), np.column_stack([a, d, c])])
    return vertices, triangles

def flatPlate(slope: float, size: float = 20.0) -> tuple:

    '''A square facing down, at `slope` degrees to the plate, with the build direction +X.'''

    s = np.radians(slope)
    along = np.array([np.sin(s), np.cos(s), 0.0])
    across = np.array([0.0, 0.0, 1.0])
    # Raised off the plate, which is the lowest of the plate's own points
    vertices = 5.0 * np.array([1.0, 0.0, 0.0]) + np.array([u * along + v * across for u, v in
                                                            ((0, 0), (size, 0), (size, size), (0, size))])
    vertices = np.vstack([vertices, [[0.0, 0.0, 0.0]]])
    triangles = np.array([[0, 2, 1], [0, 3, 2]])
    normal = np.cross(vertices[2] - vertices[0], vertices[1] - vertices[0])
    if normal[0] > 0:
        triangles = triangles[:, ::-1]
    return vertices, triangles

def ringSections(radius: float, axial: float, ringRadius: float, points: int = 181, sections: int = 5) -> tuple:

    '''A ring's circular sections, one a row, each in its own meridional plane.'''

    angle = np.linspace(0.0, 2.0 * np.pi, points)
    around = np.linspace(0.0, 2.0 * np.pi, sections)[:, None]
    r = ringRadius + radius * np.sin(angle)
    x = np.tile(axial + radius * np.cos(angle), (sections, 1))
    x[:, -1] = x[:, 0]
    return x, np.cos(around) * r, np.sin(around) * r

def crossesItself(axial: np.ndarray, radial: np.ndarray) -> bool:

    '''Whether two sides of a closed section, other than neighbors, cross.'''

    points = np.column_stack([axial, radial])
    start, step = points[:-1], np.diff(points, axis = 0)
    cross = lambda a, b: a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]
    between, over = start[None] - start[:, None], cross(step[:, None], step[None])
    with np.errstate(divide = 'ignore', invalid = 'ignore'):
        first, second = cross(between, step[None]) / over, cross(between, step[:, None]) / over
    inside = lambda share: (share > 1e-6) & (share < 1.0 - 1e-6)
    return bool(np.any(inside(first) & inside(second)))

def sectionArea(axial: np.ndarray, radial: np.ndarray) -> float:

    '''The area a closed outline encloses, its first point repeated last.'''

    return 0.5 * abs(np.dot(axial[:-1], radial[1:]) - np.dot(radial[:-1], axial[1:]))

#----------------------------------------------------------------------#
# -- The geometry against closed forms -- #
#----------------------------------------------------------------------#

class TestAgainstClosedForms:

    def testTheBuildDirectionFollowsTiltAndClocking(self):

        # Tilt 0: the exit plane on the plate, the forward end (+X) up
        assert buildDirection(0.0) == pytest.approx([1.0, 0.0, 0.0])
        assert buildDirection(180.0) == pytest.approx([-1.0, 0.0, 0.0], abs = 1e-12)
        # On its side, clocking 0 puts the +Z side down and clocking 90 the -Y side
        assert buildDirection(90.0, 0.0) == pytest.approx([0.0, 0.0, -1.0], abs = 1e-12)
        assert buildDirection(90.0, 90.0) == pytest.approx([0.0, 1.0, 0.0], abs = 1e-12)
        assert np.linalg.norm(buildDirection(37.0, 211.0)) == pytest.approx(1.0)

    def testTheCapOfASpherePastTheLimit(self):

        radius = 10.0
        vertices, triangles = sphere(radius)
        inside = np.zeros(len(triangles), dtype = bool)
        regions = printPreparation.overhangRegions(vertices, triangles, inside, np.array([1.0, 0.0, 0.0]), limit)
        _, areas, _ = printPreparation._facets(vertices, triangles)
        cap = 2.0 * np.pi * radius**2 * (1.0 - np.cos(effective))

        # One cap round the bottom, its pole on the plate
        assert len(regions) == 1
        assert areas[regions[0]].sum() == pytest.approx(cap, rel = 5e-3)

    def testTheCrownOfAHorizontalHole(self):

        radius, length = 4.0, 200.0
        vertices, triangles = holeWall(radius, length)
        inside = np.ones(len(triangles), dtype = bool)
        up = np.array([1.0, 0.0, 0.0])
        regions = printPreparation.overhangRegions(vertices, triangles, inside, up, limit)
        _, areas, _ = printPreparation._facets(vertices, triangles)

        assert len(regions) == 1
        assert areas[regions[0]].sum() == pytest.approx(2.0 * effective * radius * length, rel = 5e-3)
        # Its width is the chord from the top to either end of the arc, twice over
        width = printPreparation.regionWidth(vertices, triangles, regions[0])
        assert width == pytest.approx(2.0 * 2.0 * radius * np.sin(0.5 * effective), rel = 5e-3)
        assert holeCrownWidth(2.0 * radius, limit) == pytest.approx(4.0 * radius * np.sin(np.radians(22.5)))

    def testARoofAtTheLimitPrints(self):

        up = np.array([1.0, 0.0, 0.0])
        for slope, flagged in ((45.0, 0), (44.0, 1), (30.0, 1), (60.0, 0)):
            vertices, triangles = flatPlate(slope)
            regions = printPreparation.overhangRegions(vertices, triangles, np.zeros(2, dtype = bool), up, limit)
            assert len(regions) == flagged, slope

    def testAFaceOnThePlateIsNoOverhang(self):

        vertices = np.array([[0.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 10.0, 10.0], [0.0, 0.0, 10.0]])
        triangles = np.array([[0, 2, 1], [0, 3, 2]])
        regions = printPreparation.overhangRegions(vertices, triangles, np.zeros(2, dtype = bool),
                                                   np.array([1.0, 0.0, 0.0]), limit)
        assert regions == []

    def testThePassageSections(self):

        angle = np.linspace(0.0, 2.0 * np.pi, 65)
        round = np.stack([np.zeros_like(angle), 1.5 * np.cos(angle), 1.5 * np.sin(angle)], axis = -1)
        assert printPreparation._sectionSize(round) == pytest.approx(3.0, rel = 2e-3)

        # A 2 by 5 mm rectangle with points along its sides
        side = np.linspace(0.0, 1.0, 9)[:-1]
        corners = np.array([[0.0, -1.0, -2.5], [0.0, 1.0, -2.5], [0.0, 1.0, 2.5], [0.0, -1.0, 2.5]])
        rectangle = np.vstack([a + side[:, None] * (b - a) for a, b in zip(corners, np.roll(corners, -1, axis = 0))])
        rectangle = np.vstack([rectangle, rectangle[:1]])
        assert printPreparation._sectionSize(rectangle) == pytest.approx(2.0)

    def testARoofTurnsACircleIntoATeardrop(self):

        # A circle of radius R in a meridional plane, built with the forward end up (axial -1)
        radius, centre = 10.0, np.array([0.0, 50.0])
        angle = np.linspace(0.0, 2.0 * np.pi, 721)
        axial, radial = centre[0] + radius * np.cos(angle), centre[1] + radius * np.sin(angle)
        x, r, apexIndex = printPreparation.roofSection(axial, radial, -1.0, limit)

        assert len(x) == len(axial) and x[0] == x[-1] and r[0] == r[-1]
        # The apex stands R sqrt(2) from the centre along the build direction
        assert x[apexIndex] == pytest.approx(centre[0] - radius * np.sqrt(2.0), rel = 1e-9)
        assert r[apexIndex] == pytest.approx(centre[1], abs = 1e-9)
        # The squircle's area, (1 + 3 pi / 4) R^2, to the polygon's own chord error
        area = 0.5 * abs(np.dot(x[:-1], np.roll(r[:-1], -1)) - np.dot(r[:-1], np.roll(x[:-1], -1)))
        assert area == pytest.approx((1.0 + 0.75 * np.pi) * radius**2, rel = 1e-4)
        # Both faces stand at the limit from the plate
        for neighbor in (apexIndex - 1, apexIndex + 1):
            slope = np.degrees(np.arctan2(abs(r[neighbor] - r[apexIndex]), abs(x[neighbor] - x[apexIndex])))
            assert slope == pytest.approx(limit, abs = 1e-6)

    def testARoofLeavesASectionThatPrints(self):

        # The teardrop already standing corner up: nothing on it faces the plate past the limit
        radius = 10.0
        arc = np.radians(np.linspace(225.0, 495.0, 271))
        axial = np.concatenate([[-radius * np.sqrt(2.0)], radius * np.cos(arc), [-radius * np.sqrt(2.0)]])
        radial = np.concatenate([[50.0], 50.0 + radius * np.sin(arc), [50.0]])
        _, _, apexIndex = printPreparation.roofSection(axial, radial, -1.0, limit)
        assert apexIndex is None

    def testARoofedSweepKeepsEachSectionInItsPlane(self):

        # Three sections of a ring at three clockings, each roofed in its own meridional plane
        angle = np.linspace(0.0, 2.0 * np.pi, 181)
        clockings = np.radians([0.0, 100.0, 250.0])
        x = np.tile(5.0 * np.cos(angle), (3, 1))
        radius = 40.0 + 5.0 * np.sin(angle)
        y, z = np.cos(clockings)[:, None] * radius, np.sin(clockings)[:, None] * radius
        rx, ry, rz = printPreparation.roofedSweep(x, y, z, 1.0, limit)
        for row, clocking in enumerate(clockings):
            turned = np.arctan2(rz[row], ry[row])
            assert np.allclose(np.mod(turned - clocking + np.pi, 2.0 * np.pi) - np.pi, 0.0, atol = 1e-12)
        # Points every 2 degrees put the touch points a degree off the tangent: the polygon's own apex
        assert rx.max() == pytest.approx(5.0 * np.sqrt(2.0), rel = 1e-3)
        with pytest.raises(ValueError):
            printPreparation.axialUp(90.0)

    def testASkirtFillsDownToTheJacketAtTheLimit(self):

        # A circle of radius R whose center stands h outside the line the foot runs on, built
        # toward +axial. The skirt is the region between the circle's underside, the tangent at 45
        # degrees and that line: with v the height, the circle's underside is -sqrt(R^2 - (u - h)^2)
        # a distance u out, and the tangent falls one for one from where it touches
        radius, h, line = 10.0, 6.0, 50.0
        x, y, z = ringSections(radius, 0.0, line + h, points = 1441)
        middle = (np.array([-200.0, 200.0]), np.array([line, line]))
        sx, sy, sz = printPreparation.skirtedSweep(x, y, z, 1.0, limit, middle)
        assert sx.shape == x.shape and np.allclose(sx[:, 0], sx[:, -1])

        half = radius / np.sqrt(2.0)
        touch = h + half
        under = 0.5 * (half * np.sqrt(radius**2 - half**2) + h * np.sqrt(radius**2 - h**2)
                       + radius**2 * (np.arcsin(half / radius) + np.arcsin(h / radius)))
        expected = touch * half + 0.5 * touch**2 - under
        added = [sectionArea(sx[k], np.hypot(sy[k], sz[k])) - sectionArea(x[k], np.hypot(y[k], z[k])) for k in range(len(x))]
        assert added == pytest.approx([expected] * len(x), rel = 2e-3)
        # Its lowest point is the tangent's foot on the line
        assert sx.min() == pytest.approx(-half - touch, rel = 1e-4)

    def testASkirtLeavesTheRestOfTheSectionAlone(self):

        x, y, z = ringSections(10.0, 0.0, 56.0, points = 361)
        middle = (np.array([-200.0, 200.0]), np.array([50.0, 50.0]))
        sx, sy, sz = printPreparation.skirtedSweep(x, y, z, 1.0, limit, middle)
        moved = np.hypot(np.hypot(sx - x, sy - y), sz - z) > 1e-9
        # The same points move in every section: the arc from 45 degrees below the outer side round
        # the bottom to 30 above the inner one
        assert np.all(moved.any(axis = 0) == moved.all(axis = 0))
        assert moved[0].mean() == pytest.approx((45.0 + 90.0 + printPreparation.creviceAngle) / 360.0, abs = 0.01)
        assert np.all(x[moved] < 10.0 * np.sin(np.radians(printPreparation.creviceAngle)) + 1e-9)
        assert np.allclose(np.arctan2(sz, sy), np.arctan2(z, y))

    @pytest.mark.parametrize('slope', [0.0, 0.6, -0.6])
    @pytest.mark.parametrize('height', [2.0, 9.0, 12.0, 20.0])
    @pytest.mark.parametrize('stations', [11, 16, 131])
    def testASkirtNeverCutsIntoItsSection(self, slope, height, stations):

        # A scroll's wall is its section, so the skirted outline stays on the circle or outside it
        # wherever the circle stands: across the line the foot runs on, touching it or clear of it, on
        # a barrel or on a cone either way, its stations far apart or close. A moved point lies on a chord of the circle's own points,
        # its sagitta in at most, and the chord to the next takes as much again
        radius, count = 10.0, 61
        x, y, z = ringSections(radius, 0.0, 60.0 + height, points = count)
        axial = np.linspace(-200.0, 60.0, stations)
        sx, sy, sz = printPreparation.skirtedSweep(x, y, z, 1.0, limit, (axial, 60.0 - slope * axial))
        outline = np.column_stack([sx[0], np.hypot(sy[0], sz[0]) - 60.0 - height])
        fine = np.vstack([a + np.linspace(0.0, 1.0, 50)[:, None] * (b - a) for a, b in zip(outline, outline[1:])])
        sagitta = radius * (1.0 - np.cos(np.pi / (count - 1)))
        assert np.linalg.norm(fine, axis = 1).min() > radius - 2.0 * sagitta
        assert sectionArea(sx[0], np.hypot(sy[0], sz[0])) > sectionArea(x[0], np.hypot(y[0], z[0]))

    @pytest.mark.parametrize('height', [9.2, 9.8, 12.0, 25.0])
    def testASkirtFillsTheCreviceBesideItsSection(self, height):

        # A circle of radius R whose center stands `height` outside the line the foot runs on, built
        # toward +axial. The skirt fills the quadrilateral between the point the 45 degree line
        # touches, that line's foot, the foot of the perpendicular from the skirt's end, and the end
        # itself. The circle's segment beyond the chord from the touch to the end takes its part of
        # that, less the cap of it below the line where the circle dips into it
        radius, line = 10.0, 50.0
        x, y, z = ringSections(radius, 0.0, line + height, points = 1441)
        middle = (np.linspace(-200.0, 200.0, 8), np.full(8, line))
        sx, sy, sz = printPreparation.skirtedSweep(x, y, z, 1.0, limit, middle)

        touch, end = np.radians(135.0), np.radians(270.0 + printPreparation.creviceAngle)
        corners = np.array([radius * np.cos([touch, end]), height + radius * np.sin([touch, end])]).T
        outline = np.array([corners[0], [corners[0, 0] - corners[0, 1], 0.0], [corners[1, 0], 0.0], corners[1], corners[0]])
        segment = 0.5 * radius**2 * (end - touch - np.sin(end - touch))
        dips = min(height, radius)
        cap = radius**2 * np.arccos(dips / radius) - dips * np.sqrt(radius**2 - dips**2)
        expected = sectionArea(*outline.T) - segment + cap
        added = [sectionArea(sx[k], np.hypot(sy[k], sz[k])) - sectionArea(x[k], np.hypot(y[k], z[k])) for k in range(len(x))]
        assert added == pytest.approx([expected] * len(x), rel = 2e-3)

    @pytest.mark.parametrize('height', [11.7, 12.8, 14.0, 19.0])
    def testASkirtUnderARoofEndsClearOfAJacketThatFallsAway(self, height):

        # A circle of radius R [m] with a roof at 62 degrees over a line that falls 0.6 for one toward the
        # build direction, the jacket half a depth either side of it. The skirt ends where the section is the
        # crevice's width off the jacket: on the roof's inner face at the two low heights, on the circle at
        # the third. The last section is that clear where the crevice opens, `creviceAngle` past the line's
        # own slope, and ends there
        radius, line, slope, half, roof = 0.010, 0.060, 0.6, 0.002, 62.0
        height, falls, off = 1e-3 * height, np.arctan(slope), half + printPreparation.creviceWidth
        x, y, z = (1e-3 * values for values in ringSections(1e3 * radius, 0.0, 1e3 * (line + height), points = 1441))
        x, y, z = printPreparation.roofedSweep(x, y, z, 1.0, roof)
        axial = np.linspace(-0.200, 0.090, 16)
        middle = (axial, line - slope * axial)
        sx, sy, sz = printPreparation.skirtedSweep(x, y, z, 1.0, limit, middle, np.full(16, half))

        # (along the axis from the circle's center, outward from the line there). A point of the circle at an
        # angle t from the line's own normal stands D - R cos(t) off it, D being the center's distance
        circle = lambda angle: np.array([radius * np.cos(angle), height + radius * np.sin(angle)])
        normal = np.array([np.sin(falls), np.cos(falls)])
        distance, touch, foot = height * np.cos(falls), np.radians(135.0), np.radians(360.0 - roof)
        opens = np.radians(270.0 + printPreparation.creviceAngle) - falls
        reached = np.radians(270.0) - falls + np.arccos(np.clip((distance - off) / radius, -1.0, 1.0))
        angle = min(max(opens, reached), foot)
        end = circle(angle)
        if angle == foot:
            face = np.array([np.sin(np.radians(roof)), np.cos(np.radians(roof))])
            end = end + face * (off - end @ normal) / (face @ normal)
        assert (angle == foot) == (height < 0.013) and (end @ normal > 1.01 * off) == (height > 0.018)

        # It adds the polygon from the 45 degree line's touch to its foot, square off the line to the end, and
        # back to the touch, less the segment the circle fills beyond the chord that closes it
        drop = (circle(touch) @ [slope, 1.0]) / (1.0 + slope)
        outline = np.array([circle(touch), circle(touch) - drop, end - (end @ normal) * normal, end, circle(angle), circle(touch)])
        turn = angle - touch
        expected = sectionArea(*outline.T) - 0.5 * radius**2 * (turn - np.sin(turn))
        added = [sectionArea(sx[k], np.hypot(sy[k], sz[k])) - sectionArea(x[k], np.hypot(y[k], z[k])) for k in range(len(x))]
        assert added == pytest.approx([expected] * len(x), rel = 5e-3)

        # Given no depth it runs on to the apex. Beside a level jacket the crevice angle alone sets its end
        whole = printPreparation.skirtedSweep(x, y, z, 1.0, limit, middle)
        assert sectionArea(whole[0][0], np.hypot(whole[1][0], whole[2][0])) > sectionArea(sx[0], np.hypot(sy[0], sz[0])) + 0.5 * expected
        level = (axial, np.full(16, line))
        for given, without in zip(printPreparation.skirtedSweep(x, y, z, 1.0, limit, level, np.full(16, half)),
                                  printPreparation.skirtedSweep(x, y, z, 1.0, limit, level)):
            assert np.array_equal(given, without)

    @pytest.mark.parametrize('roof', [None, 45.0, 62.0])
    @pytest.mark.parametrize('climb', [0.0, 45.0])
    def testASkirtOnAShroudEndsWhereTheCreviceAngleSays(self, roof, climb):

        # A scroll at the end of a shroud that climbs to it from a level jacket, square to the jacket or at 45 degrees.
        # The climb lies under the scroll and is no fall toward the axis, so the jacket's depth changes nothing
        radius, line, rise = 0.010, 0.050, 0.025
        x, y, z = ringSections(radius, 0.0, line + rise + 0.8 * radius)
        if roof is not None:
            x, y, z = printPreparation.roofedSweep(x, y, z, 1.0, roof)
        corner = -rise * np.tan(np.radians(climb))
        middle = (np.append(np.linspace(-0.200, corner, 12), np.linspace(corner, 0.0, 6)[1:] if climb else np.zeros(5)),
                  np.append(np.full(12, line), line + np.linspace(0.0, rise, 6)[1:]))
        given = printPreparation.skirtedSweep(x, y, z, 1.0, limit, middle, np.full(17, 0.002))
        for one, other in zip(given, printPreparation.skirtedSweep(x, y, z, 1.0, limit, middle)):
            assert np.array_equal(one, other)
        assert not crossesItself(given[0][0], np.hypot(given[1][0], given[2][0]))

    def testASkirtsEndMovesSmoothlyAsItsScrollShrinks(self):

        # The same jacket under a scroll that shrinks from 10 to 2 mm of radius. The large sections end clear of the jacket,
        # the small ones stand nowhere that far off it, and between the two neither the skirt nor what it leaves open jumps
        line, slope = 0.060, 0.6
        axial = np.linspace(-0.200, 0.090, 16)
        middle = (axial, line - slope * axial)
        radii = np.linspace(0.010, 0.002, 81)
        # Every scroll in the jacket by a fifth of its radius
        rings = [ringSections(radius, 0.0, line + 0.002 * np.hypot(1.0, slope) + 0.8 * radius, sections = 2) for radius in radii]
        sections = printPreparation.roofedSweep(*(np.array([ring[k][0] for ring in rings]) for k in range(3)), 1.0, 62.0)
        ended = printPreparation.skirtedSweep(*sections, 1.0, limit, middle, np.full(16, 0.002))
        whole = printPreparation.skirtedSweep(*sections, 1.0, limit, middle)

        areas = [[1e6 * sectionArea(x, np.hypot(y, z)) for x, y, z in zip(*swept)] for swept in (sections, ended, whole)]
        added, left = (np.subtract(areas[k], areas[j]) for k, j in ((1, 0), (2, 1)))
        assert np.all(left > 0.0) and np.all(added > 0.0)
        for each in (added, left):
            assert np.all(np.diff(each) < 0.0) and np.abs(np.diff(each)).max() < 0.05 * each[0]
        # The apex of the largest stands farther off the jacket than a skirt's end does and the smallest's does not
        apex = [(x.max(), np.hypot(y, z)[np.argmax(x)] - line) for x, y, z in zip(*sections)]
        off = [(v + slope * u) / np.hypot(1.0, slope) - 0.002 for u, v in apex]
        assert off[-1] < printPreparation.creviceWidth < off[0]
        # No section crosses itself and no two points of one fall together
        assert not any(crossesItself(x, np.hypot(y, z)) for x, y, z in zip(*ended))
        x, r = ended[0], np.hypot(ended[1], ended[2])
        assert np.hypot(np.diff(x, axis = 1), np.diff(r, axis = 1)).min() > 1e-7

    @pytest.mark.parametrize('slope', [0.0, 0.6, -0.6])
    @pytest.mark.parametrize('height', [2.0, 11.7, 14.0, 20.0])
    def testASkirtDoesNotDependOnTheStations(self, slope, height):

        # The line the foot runs on is straight, so where its stations fall says nothing about it
        x, y, z = ringSections(10.0, 0.0, 60.0 + height, points = 61)
        skirts = []
        for stations in (2, 11, 16, 131):
            axial = np.linspace(-200.0, 90.0, stations)
            skirts.append(np.stack(printPreparation.skirtedSweep(x, y, z, 1.0, limit, (axial, 60.0 - slope * axial))))
        for other in skirts[1:]:
            assert np.allclose(other, skirts[0], rtol = 0.0, atol = 1e-9)

    @pytest.mark.parametrize('slope', [0.0, 0.6, -0.6])
    def testASkirtDoesNotStepAsItsScrollMoves(self, slope):

        # A scroll carried along the line past a dozen stations moves its skirt by as much as itself
        def farthest(centers: np.ndarray) -> float:

            angle = np.linspace(0.0, 2.0 * np.pi, 61)
            x = centers[:, :1] + 10.0 * np.cos(angle)
            r = centers[:, 1:] + 10.0 * np.sin(angle)
            axial = np.linspace(-200.0, 200.0, 16)
            sx, sy, _ = printPreparation.skirtedSweep(x, r, np.zeros_like(r), 1.0, limit, (axial, 60.0 - slope * axial))
            return float(np.hypot(np.diff(sx, axis = 0), np.diff(sy, axis = 0)).max())

        along = np.linspace(-20.0, 40.0, 241)
        step = float(np.hypot(1.0, slope) * (along[1] - along[0]))
        assert farthest(np.column_stack([along, 80.0 - slope * along])) == pytest.approx(step, rel = 1e-6)
        # One lowered until it dips into the line moves it by less the finer the steps are
        coarse, fine = (farthest(np.column_stack([np.zeros(count), np.linspace(76.0, 66.0, count)])) for count in (401, 6401))
        assert fine < 0.2 and fine < 0.15 * coarse

    def testASectionInsideTheJacketTakesNoSkirt(self):

        x, y, z = ringSections(3.0, 0.0, 44.0, points = 73)
        middle = (np.array([-200.0, 200.0]), np.array([50.0, 50.0]))
        for before, after in zip((x, y, z), printPreparation.skirtedSweep(x, y, z, 1.0, limit, middle)):
            assert np.allclose(before, after, atol = 1e-12)

    def testASkirtThatMissesTheJacketIsRefused(self):

        # The jacket ends 5 mm under a scroll whose skirt would need 23
        x, y, z = ringSections(10.0, 0.0, 56.0, points = 73)
        with pytest.raises(printPreparation.SkirtMissesJacket, match = 'misses the jacket'):
            printPreparation.skirtedSweep(x, y, z, 1.0, limit, (np.array([-5.0, 200.0]), np.array([50.0, 50.0])))

    def testAStockRingSquaresASlantedFace(self):

        # An annulus whose aft face (toward -X) runs 9 degrees off radial, as a bell's jacket ends
        corners = [(0.0, 40.0), (80.0, 40.0), (80.0, 60.0), (3.0, 60.0)]
        outline = [(np.array([a[0], b[0]]), np.array([a[1], b[1]])) for a, b in zip(corners, corners[1:] + corners[:1])]
        face = printPreparation.endFace(outline, -1.0)
        assert face is not None and sorted(face[0].tolist()) == [0.0, 3.0]
        ring = printPreparation.endFaceRing(face, -1.0, 1.5)
        spliced = fusedPart.spliceOutlines(outline, [ring])

        # The joined outline's aft end is a plane 1.5 mm beyond the face's outer corner
        aft = min(float(np.min(axial)) for axial, _ in spliced)
        assert aft == pytest.approx(-1.5)
        # Its area by Pappus: the ring adds a triangle and a strip to the annulus's section
        def revolved(pieces):
            points = np.array([(a, r) for axial, radial in pieces for a, r in zip(axial[:-1], radial[:-1])])
            a, r = points[:, 0], points[:, 1]
            area = 0.5 * (np.dot(a, np.roll(r, -1)) - np.dot(r, np.roll(a, -1)))
            moment = np.sum((a * np.roll(r, -1) - np.roll(a, -1) * r) * (r + np.roll(r, -1))) / 6.0
            return 2.0 * np.pi * abs(moment) * np.sign(area)
        added = 2.0 * np.pi * (0.5 * 3.0 * 20.0 * (60.0 - 20.0 / 3.0) + 1.5 * 20.0 * 50.0)
        assert abs(revolved(spliced)) - abs(revolved(outline)) == pytest.approx(added, rel = 1e-12)

    def testTheSettingsAreHeldToTheirRanges(self):

        for bad in ({'tilt': -1.0}, {'tilt': 181.0}, {'overhangAngle': 90.0}, {'unsupportedHole': 0.0}):
            with pytest.raises(ValueError):
                PrintSettings(**bad)

@pytest.mark.parametrize('shape', [{'outletVolutePrintability': 'roof'}, {'outletVoluteSkirt': True}])
def testARoofAndASkirtAskForABuildAlongTheAxis(shape, tmp_path, monkeypatch):

    from NOVA import Nozzle
    from NOVA.errors import InvalidInputError
    monkeypatch.setattr(Nozzle, '_getOutputRoot', lambda self: str(tmp_path))

    plain = {f'{side}Volute{key}': value for side in ('inlet', 'outlet')
             for key, value in (('Printability', 'off'), ('Skirt', False))} | {'printDatums': False}
    nozzle = Nozzle()
    nozzle.setInputs(inputsPath = shippedConfig(**plain, printTilt = 90.0))
    for tilt in (90.0, 10.0):
        with pytest.raises(InvalidInputError, match = 'printTilt 0 or 180'):
            Nozzle().setInputs(inputsPath = shippedConfig(**plain | shape, printTilt = tilt))
    nozzle.setInputs(inputsPath = shippedConfig(**plain | shape, printTilt = 180.0))
    assert nozzle.outletVolutePrintability == shape.get('outletVolutePrintability', 'off')
    assert nozzle.outletVoluteSkirt == ('on' if 'outletVoluteSkirt' in shape else 'off')

def testATaperedRoofAsksForALimitItsTableCovers(tmp_path, monkeypatch):

    from NOVA import Nozzle
    from NOVA.errors import InvalidInputError
    monkeypatch.setattr(Nozzle, '_getOutputRoot', lambda self: str(tmp_path))

    nozzle = Nozzle()
    unnamed = shippedConfig()
    del unnamed['voluteRoofWall']
    nozzle.setInputs(inputsPath = unnamed)
    assert nozzle.voluteRoofWall == 'uniform'
    nozzle.setInputs(inputsPath = shippedConfig(voluteRoofWall = 'uniform', printOverhangAngle = 25.0))
    with pytest.raises(InvalidInputError, match = 'overhang limits from 30 to 60'):
        Nozzle().setInputs(inputsPath = shippedConfig(voluteRoofWall = 'tapered', printOverhangAngle = 25.0))
    with pytest.raises(InvalidInputError, match = 'uniform'):
        Nozzle().setInputs(inputsPath = shippedConfig(voluteRoofWall = 'thick'))

def testAScrollOverThePlateIsLeftWithoutASkirt(tmp_path):

    # The single-pass reference takes its coolant in at the jacket's aft end, over the plate at a
    # tilt of 0, and lets it out at the forward end, over the jacket
    from NOVA.exports import voluteSectionDegree
    from testDefectGuards import runConfiguration

    with pytest.warns(UserWarning, match = 'inlet volute has no skirt'):
        nozzle = runConfiguration(tmp_path, inletVoluteSkirt = True, outletVoluteSkirt = True)
    assert np.array_equal(nozzle.xInletVoluteShell, nozzle.inletVolute.zShell)
    assert nozzle.xOutletVoluteShell.max() > nozzle.outletVolute.zShell.max() + 1.0e-3
    # A shell with a skirt has corners round its section, and one without keeps its family's
    assert voluteSectionDegree(nozzle, 'Inlet') == 3 and voluteSectionDegree(nozzle, 'Outlet') == 1

#----------------------------------------------------------------------#
# -- Parts fused by the mesh kernel -- #
#----------------------------------------------------------------------#

innerRadius, outerRadius, length = 40.0, 60.0, 80.0        # [mm]

def annulus() -> Revolved:

    corners = [(0.0, innerRadius), (length, innerRadius), (length, outerRadius), (0.0, outerRadius)]
    return Revolved('annulus', [(np.array([a[0], b[0]]), np.array([a[1], b[1]]))
                                for a, b in zip(corners, corners[1:] + corners[:1])])

def tube(radius: float, start, end, name: str = 'channel', openEnds: tuple = ()) -> Swept:

    start, end = np.asarray(start, dtype = float), np.asarray(end, dtype = float)
    axis = (end - start) / np.linalg.norm(end - start)
    first = np.cross(axis, [0.0, 0.0, 1.0] if abs(axis[2]) < 0.9 else [1.0, 0.0, 0.0])
    first /= np.linalg.norm(first)
    second = np.cross(axis, first)
    angle = np.linspace(0.0, 2.0 * np.pi, 41)
    ring = radius * (np.cos(angle)[:, None] * first + np.sin(angle)[:, None] * second)
    grid = ring[:, None, :] + (start + np.linspace(0.0, 1.0, 4)[:, None] * (end - start))[None, :, :]
    grid[-1] = grid[0]
    return Swept(name, grid, openEnds = openEnds)

def throughChannels(radius: float, copies: int = 6) -> PartBodies:

    channel = tube(radius, (0.0, 50.0, 0.0), (length, 50.0, 0.0), openEnds = (0, 1))
    return PartBodies('through', [annulus()], [channel], copies = copies)

def teardropRing(radius: float = 6.0, axial: float = 40.0, ringRadius: float = 50.0) -> PartBodies:

    '''

    The annulus holding a ring bore round the axis whose section is a circle with a square corner
    toward +X, the forward end, and one channel through to drain it.

    '''

    arc = np.radians(np.linspace(45.0, 315.0, 91))
    corner = np.array([[axial + radius * np.sqrt(2.0), ringRadius]])
    section = np.vstack([corner, np.column_stack([axial + radius * np.cos(arc), ringRadius + radius * np.sin(arc)]),
                         corner])
    around = np.linspace(0.0, 2.0 * np.pi, 241)
    grid = np.stack([section[:, :1] * np.ones_like(around), section[:, 1:] * np.cos(around),
                     section[:, 1:] * np.sin(around)], axis = -1)
    grid[:, -1] = grid[:, 0]
    bore = Swept('bore', grid, sectionDegree = 1, ring = True)
    # A channel from the bore down through the aft face, so the ring has a way out
    channel = tube(2.0, (-1.0, 50.0, 0.0), (axial, 50.0, 0.0), openEnds = (0,))
    return PartBodies('teardrop', [annulus()], [channel], copies = 1, bores = [bore])

def check(bodies: PartBodies, **settings) -> dict:

    return printPreparation.checkPrint(fusedPart.MeshPart(bodies), PrintSettings(**settings))[0]

def shippedConfig(**changes) -> dict:

    import json
    import os

    path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'src', 'NOVA', 'assets',
                        'NOVANozzle.json')
    with open(path, encoding = 'utf-8') as handle:
        config = json.load(handle)
    config.update(changes)
    return config

@needsKernels
class TestFusedParts:

    def testUprightChannelsPrint(self):

        # The axis vertical, the channels run straight up: nothing faces the plate but the face on it
        report = check(throughChannels(4.0), tilt = 0.0)
        assert report['regionsNeedingAction'] == 0 and report['prints']
        assert report['buildHeight_mm'] == pytest.approx(length)
        assert all(entry['mouths'] == 2 for entry in report['networks'])

    def testAChannelLaidFlatPrintsBelowTheLargestHole(self):

        # On its side the channels are horizontal holes, 6 mm across against the 6.35 mm default
        report = check(throughChannels(3.0), tilt = 90.0)
        assert not any(region['kind'] == 'passage' for region in report['regions'])
        assert report['overhangArea_mm2']['passage'] > 0.0
        # The annulus's underside needs support from the plate
        assert report['externalSupportArea_mm2'] > 0.0
        assert report['prints']

    def testAChannelLaidFlatWiderThanTheLargestHoleDoesNot(self):

        report = check(throughChannels(4.0), tilt = 90.0)
        passages = [region for region in report['regions'] if region['kind'] == 'passage']
        assert passages and not report['prints']
        # Named for the body of the pitch it lies on, not the joined pitch
        assert all(region['body'] == 'channel' for region in passages)
        assert all(region['width_mm'] > report['widthLimit_mm'] for region in passages)
        assert printPreparation.findings(report)

    def testATeardropBorePrintsWithItsCornerUp(self):

        # A ring bore 12 mm across, its section a circle with a square corner on the axis side of
        # the build: the corner's two faces stand at 45 degrees and print, the round part beneath
        # faces down no steeper than the limit allows. Turned over, the round part is a crown
        report = check(teardropRing(), tilt = 0.0)
        assert not any(region['kind'] == 'passage' for region in report['regions'])
        assert report['networks'][0]['volutes'] == ['bore']

        report = check(teardropRing(), tilt = 180.0)
        crown = [region for region in report['regions'] if region['kind'] == 'passage']
        assert len(crown) == 1 and crown[0]['body'] == 'bore' and not report['prints']
        assert crown[0]['width_mm'] == pytest.approx(holeCrownWidth(12.0, limit), rel = 2e-2)

    def testSupportsDropToThePlateAndToThePartBelow(self):

        # On its side the annulus's underside stands over the plate and the crown of its bore over
        # the bore's floor: a column under each drops to the plate, or across the bore by the
        # vertical chord 2 sqrt(r^2 - y^2)
        mesh = fusedPart.MeshPart(throughChannels(2.0))
        report, _, _, columns = printPreparation.checkPrint(mesh, PrintSettings(tilt = 90.0))
        up = buildDirection(90.0)
        columns = columns.reshape(-1, 8, 3, 3)
        top, foot = columns[:, 0].mean(axis = 1), columns[:, 1].mean(axis = 1)
        drop = (top - foot) @ up
        across = np.cross(up, [1.0, 0.0, 0.0])
        radius = np.hypot(top[:, 1], top[:, 2])
        bore = radius < 0.5 * (innerRadius + outerRadius)
        offset = top @ across
        chord = 2.0 * np.sqrt(np.maximum(innerRadius**2 - offset[bore]**2, 0.0))
        assert bore.any() and (~bore).any()
        assert np.max(np.abs(drop[bore] - chord)) < 0.1
        assert np.max(np.abs(drop[~bore] - (top[~bore] @ up - report['plateHeight_mm']))) < 1e-6
        supports = report['supports']
        assert supports['onPart_mm2'] > 0.0 and supports['onPlate_mm2'] > 0.0
        assert supports['tallest_mm'] == pytest.approx(2.0 * innerRadius, rel = 1e-3)

    @pytest.mark.parametrize('skirt', [False, True])
    def testASkirtedScrollNeedsNoSupport(self, skirt):

        # A scroll on the outside of the annulus, its wall 2 mm, growing from 8 to 12 mm in radius
        # half way round and back. Its underside hangs over the plate unless a skirt carries it
        around = np.linspace(0.0, 2.0 * np.pi, 121)[:, None]
        angle = np.linspace(0.0, 2.0 * np.pi, 73)
        radius = 10.0 - 2.0 * np.cos(around)

        def grids(size: np.ndarray) -> tuple:

            r = 58.0 + radius + size * np.sin(angle)
            return 55.0 + size * np.cos(angle), np.cos(around) * r, np.sin(around) * r

        bore, shell = grids(radius - 2.0), grids(radius)
        if skirt:
            middle = np.array([0.0, length]), np.full(2, 0.5 * (innerRadius + outerRadius))
            shell = printPreparation.skirtedSweep(*shell, 1.0, limit, middle)

        def ring(name: str, sweep: tuple) -> Swept:

            grid = np.transpose(np.stack(sweep, axis = -1), (1, 0, 2))
            grid[-1], grid[:, -1] = grid[0], grid[:, 0]
            return Swept(name, grid, sectionDegree = 1, ring = True)

        feed = tube(1.0, (-1.0, 59.0 - 2.5, 0.0), (55.0, 59.0 - 2.5, 0.0), openEnds = (0,))
        report = check(PartBodies('scroll', [annulus(), ring('shell', shell)], [feed], copies = 1,
                                  bores = [ring('bore', bore)]), tilt = 0.0)
        outside = [region for region in report['regions'] if region['kind'] == 'outside']
        if skirt:
            assert not outside and report['supports']['columns'] == 0
        else:
            assert outside[0]['body'] == 'shell' and report['supports']['tallest_mm'] > 20.0

    def testASealedNetworkDoesNotDrain(self):

        along = tube(4.0, (10.0, 50.0, 0.0), (70.0, 50.0, 0.0), 'along')
        report = check(PartBodies('sealed', [annulus()], [along], copies = 5), tilt = 0.0)
        assert len(report['networks']) == 5
        assert not any(entry['drains'] for entry in report['networks'])
        assert not report['prints']

    def testAPocketSealedInTheMetalIsReported(self):

        # A block cut from inside the annulus before the channels are: a cavity no passage reaches
        bodies = throughChannels(2.0, copies = 2)
        ends = np.array([[[35.0, y, z], [45.0, y, z]] for y, z in ((-2.0, 47.0), (2.0, 47.0), (2.0, 53.0), (-2.0, 53.0),
                                                                  (-2.0, 47.0))])
        assert not check(bodies, tilt = 0.0)['pockets']
        bodies.trims = [Swept('block', ends, 1)]
        report = check(bodies, tilt = 0.0)
        assert [pocket['volume_mm3'] for pocket in report['pockets']] == pytest.approx([10.0 * 4.0 * 6.0], rel = 1e-9)
        assert report['pockets'][0]['axial_mm'] == pytest.approx(-40.0)
        assert not report['prints'] and any('pocket' in finding for finding in printPreparation.findings(report))

    def testTheSmallestPassage(self):

        report = check(throughChannels(0.3), tilt = 0.0)
        assert report['smallestPassage']['size_mm'] == pytest.approx(0.6, rel = 1e-2)
        assert not report['smallestPassage']['opens'] and not report['prints']
