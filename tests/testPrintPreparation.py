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

def testARoofAsksForABuildAlongTheAxis(tmp_path, monkeypatch):

    from NOVA import Nozzle
    from NOVA.errors import InvalidInputError
    monkeypatch.setattr(Nozzle, '_getOutputRoot', lambda self: str(tmp_path))

    nozzle = Nozzle()
    with pytest.raises(InvalidInputError, match = 'printTilt 0 or 180'):
        nozzle.setInputs(inputsPath = roofedConfig(printTilt = 90.0))
    nozzle = Nozzle()
    nozzle.setInputs(inputsPath = roofedConfig(printTilt = 180.0))
    assert nozzle.outletVolutePrintability == 'roof'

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

def roofedConfig(**changes) -> dict:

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

    def testASealedNetworkDoesNotDrain(self):

        along = tube(4.0, (10.0, 50.0, 0.0), (70.0, 50.0, 0.0), 'along')
        report = check(PartBodies('sealed', [annulus()], [along], copies = 5), tilt = 0.0)
        assert len(report['networks']) == 5
        assert not any(entry['drains'] for entry in report['networks'])
        assert not report['prints']

    def testTheSmallestPassage(self):

        report = check(throughChannels(0.3), tilt = 0.0)
        assert report['smallestPassage']['size_mm'] == pytest.approx(0.6, rel = 1e-2)
        assert not report['smallestPassage']['opens'] and not report['prints']
