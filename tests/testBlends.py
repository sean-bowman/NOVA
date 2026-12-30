# -- Blends Between Bodies: Factors, the Rolling Ball, the Roof's Apex and Wiring -- #

'''

The fillets where one body of the fused part meets another (`NOVA.blends`).

The stress factors are held to the finite elements in validation/blends. The geometry is held to corners whose fillet is
known in closed form: two flat faces, a cylinder on a plane. A fillet is then held to what it promises, on a whole
engine: its buried sides stay in metal, it seals no hollow and both kernels take it.

'''

# Standard library imports
import json
import math
import os
import pickle
import sys
from dataclasses import replace

# Third-party imports
import numpy as np
import pytest

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(repositoryRoot, 'src'))
sys.path.insert(0, repositoryRoot)

# Local imports
from NOVA import Nozzle, blends, extensionRings, figures, fusedPart, printPreparation   # noqa: E402
from NOVA.errors import InvalidInputError                                               # noqa: E402
from NOVA.structuralMargins import SafetyFactors                                        # noqa: E402
from novaGui.analysis import resultRows                                                 # noqa: E402

settings = blends.BlendSettings()

def held(name: str) -> dict:

    with open(os.path.join(repositoryRoot, 'validation', 'blends', 'results', f'{name}.json'), encoding = 'utf-8') as handle:
        return json.load(handle)

def shippedConfig(**changes) -> dict:

    with open(os.path.join(repositoryRoot, 'src', 'NOVA', 'assets', 'NOVANozzle.json'), encoding = 'utf-8') as handle:
        return json.load(handle) | changes

def box(low: tuple, high: tuple) -> np.ndarray:

    return np.array([low, (high[0], low[1]), high, (low[0], high[1])], dtype = float)

@pytest.fixture(scope = 'module')
def engine(tmp_path_factory, request):

    '''The shipped engine with a line on its inlet, a flange on its aft end and its joints blended.'''

    folder = str(tmp_path_factory.mktemp('blends'))
    original, Nozzle._getOutputRoot = Nozzle._getOutputRoot, lambda self: folder
    request.addfinalizer(lambda: setattr(Nozzle, '_getOutputRoot', original))
    nozzle = Nozzle()
    nozzle.generateNozzle(configPath = shippedConfig(
        filename = 'blends', divergingSectionType = 'cone', blends = True, inletLineFitting = 'flange', extensionFlange = True, firingCycles = 200,
        plotsEnabled = False, fusedPart = False, export = False, plumeAmbientPressure = None))
    return nozzle

@pytest.fixture(scope = 'module')
def part(engine):

    '''The engine's metal and passages fused by the mesh kernel.'''

    return fusedPart.checkedMesh(fusedPart.partBodies(engine))

class TestTheFactors:

    def testTheElementsRepeatThePublishedBar(self):

        '''A flat bar with shoulder fillets, against Pilkey's Table 6-1, which fits Peterson's charts.'''

        for row in held('jointFactors')['bars']:
            assert row['tension'] == pytest.approx(row['pilkeyTension'], rel = 0.05)
            assert row['bending'] == pytest.approx(row['pilkeyBending'], rel = 0.02)

    def testTheElementsRepeatAThickCylinder(self):

        for row in held('apexFactors')['rows']:
            if row['kind'] == 'plain':
                assert row['stress'] == pytest.approx(row['lame'], rel = 1e-3)

    def testTheTableIsTheElements(self):

        for row in held('jointFactors')['walls']:
            if row['entry'] != 5.0:
                continue
            for angle, found in row['corners'].items():
                assert blends.stressFactor(row['radius'], float(angle)) == pytest.approx(max(found.values()), abs = 1e-3)

    def testTheApexTableIsTheElements(self):

        for row in held('apexFactors')['rows']:
            if row['kind'] == 'plain':
                continue
            found = blends.apexFactor(row['rounding'], row['side'], row['limit'], row['shellAngle'])
            assert found == pytest.approx(row['factor'], rel = 0.02)

    def testALargerFilletLeavesLess(self):

        for angle in (40.0, 72.0, 90.0, 118.0, 146.0):
            factors = [blends.stressFactor(ratio, angle) for ratio in (0.05, 0.1, 0.3, 0.6, 1.0)]
            assert all(np.diff(factors) < 0.0)

    def testTheLeastRadiusLeavesTheFactorAskedFor(self):

        for factor in (1.5, 2.0, 2.4):
            for angle in (60.0, 75.0, 90.0):
                ratio = blends.radiusOver(factor, angle)
                assert 0.05 < ratio < 1.0
                assert blends.stressFactor(ratio, angle) == pytest.approx(factor, abs = 1e-3)

    def testAFilletIsHeldToTheTable(self):

        assert blends.radiusOver(9.0, 90.0) == 0.05
        assert blends.radiusOver(1.0, 90.0) == 1.0

    def testTheLifeFallsWithTheFactor(self):

        factors = SafetyFactors()
        lives = [blends.designCycles('GRCop-42', factor, 300.0, factors) for factor in (2.0, 3.0, 5.0, 8.0)]
        assert all(np.diff(lives) <= 0.0) and lives[-1] < lives[0]
        assert blends.designCycles('Inconel 718', 2.0, 300.0, factors) is None

class TestARollingBall:

    def testItRestsInASquareCorner(self):

        '''Between a disk and the shaft it stands on: the ball stands its reach off both, and its face closes the corner.'''

        shaft, disk = box((-50.0, 0.0), (50.0, 20.0)), box((0.0, 0.0), (10.0, 40.0))
        blend = blends.cornerBlend('disk', shaft, disk, np.array([0.0, 20.0]), 4.0, replace(settings, radius = 3.0))
        reach = 3.0 * math.cos(blends.entryAngle)
        axial, radial = blend.pieces[1]
        middle = len(axial) // 2
        center = np.array([-reach, 20.0 + reach])
        assert math.dist(center, (axial[middle], radial[middle])) == pytest.approx(3.0, abs = 1e-6)
        assert blend.openAngle[0] == pytest.approx(90.0)
        assert blend.factor == pytest.approx(blends.stressFactor(0.75, 90.0))
        assert blend.limit == 'given'

    def testItsSidesStayInTheMetal(self):

        shaft, disk = box((-50.0, 0.0), (50.0, 20.0)), box((0.0, 0.0), (10.0, 40.0))
        blend = blends.cornerBlend('disk', shaft, disk, np.array([10.0, 20.0]), 4.0, settings)
        off = blends._onPolygons([blends._closed(shaft), blends._closed(disk)])
        for axial, radial in (blend.pieces[0], blend.pieces[2]):
            share = np.linspace(0.0, 1.0, 30)[:, None]
            points = np.column_stack([axial, radial])
            assert off(points[0] + share * (points[1] - points[0]))[0].max() < 0.0

    def testItsSidesStayDeepInANarrowCorner(self):

        '''

        Under a wall that rises 15 degrees with an arch 0.1 mm high in it, straight sides from the face's usual ends come out
        at the arch. The ends go in deeper there, and the sides stay as deep as a scroll's fillet is held to.

        '''

        along = np.linspace(-3.0, 12.0, 61)
        arch = np.where((along > 0.0) & (along < 8.0), 0.1 * np.sin(math.pi * along / 8.0), 0.0)
        wall = np.vstack([np.column_stack([along, 50.0 + math.tan(math.radians(15.0)) * along + arch]), [[12.0, 70.0], [-3.0, 70.0]]])
        ground = blends._closed(box((-20.0, 40.0), (30.0, 50.0)))
        bodies, radius = tuple(blends._onPolygons([blends._closed(each)]) for each in (ground, wall)), 0.9
        center = max(blends._contacts([ground], bodies[1], np.array([-5.0, 48.0]), np.array([14.0, 56.0]), radius * math.cos(blends.entryAngle)),
                     key = lambda place: place[0])
        section = blends._section(center, *(-off(center[None])[1][0] for off in bodies), radius, bodies, 1.5 * blends.sunkTo)
        share = np.linspace(0.0, 1.0, 60)[:, None]
        for end in (section[1], section[-2]):
            points = section[0] + share * (end - section[0])
            assert np.minimum(*(off(points)[0] for off in bodies)).max() < -blends.sunkTo

    def testAFilletOfTheRoomThereIs(self):

        shaft, disk = box((-50.0, 0.0), (50.0, 20.0)), box((0.0, 0.0), (10.0, 40.0))
        blend = blends.cornerBlend('disk', shaft, disk, np.array([0.0, 20.0]), 10.0, settings, most = 1.5)
        assert (blend.limit, float(blend.radius[0])) == ('room', 1.5)
        assert blend.factor > settings.factor

    def testACornerUnderAnotherBodyTakesNone(self):

        shaft, disk = box((-50.0, 0.0), (50.0, 20.0)), box((0.0, 0.0), (10.0, 40.0))
        over = blends.Meridional(None, blends._closed(box((-20.0, 10.0), (5.0, 60.0))))
        assert blends.cornerBlend('disk', shaft, disk, np.array([0.0, 20.0]), 4.0, settings, clear = (over,)) is None

    def testNoCornerIsRefused(self):

        apart = box((-50.0, 0.0), (-40.0, 20.0)), box((40.0, 0.0), (50.0, 20.0))
        with pytest.raises(blends.BlendError, match = 'rests in the corner'):
            blends.cornerBlend('gap', *apart, np.array([0.0, 20.0]), 4.0, settings)

    def testRoundATubeOnAPlate(self):

        '''A tube square to a wide disk's face: the same fillet at every bearing, on a circle.'''

        disk = blends.Meridional(None, blends._closed(box((-10.0, 0.0), (0.0, 400.0))))
        origin = np.array([-5.0, 0.0, 200.0])
        axes = (np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0]))
        blend = blends.loopBlend('tube', origin, axes, np.array([[0.0, 12.0], [40.0, 12.0]]), [disk], 5.0, settings)
        reach = blend.radius * math.cos(blends.entryAngle)
        assert blend.openAngle == pytest.approx(90.0, abs = 0.05)
        assert float(np.ptp(blend.radius)) < 0.02
        assert blend.length == pytest.approx(2.0 * math.pi * (12.0 + reach[0]), rel = 2e-3)
        assert blend.factor == pytest.approx(2.0, abs = 0.02)

    def testATubeWiderThanTheRingItLeaves(self):

        '''

        A tube of 8 mm out of a ring of 5 mm on a shaft. The corner runs over the ring, down both its flanks and across the shaft,
        and the ball stands where the closed forms of a cylinder, a torus and a shaft put it.

        '''

        turn = np.linspace(0.0, 2.0 * math.pi, 181)[:-1]
        ring = blends.Meridional(None, blends._closed(np.column_stack([5.0 * np.cos(turn), 60.0 + 5.0 * np.sin(turn)])))
        shaft = blends.Meridional(None, blends._closed(box((-60.0, 0.0), (60.0, 57.0))))
        axes = (np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]))
        profile, given = np.array([[50.0, 8.0], [90.0, 8.0]]), replace(settings, radius = 1.0)
        blend = blends.loopBlend('line', np.zeros(3), axes, profile, [ring, shaft], 2.0, given)
        reach = math.cos(blends.entryAngle)
        # The face's middle lies on the ball, on the line from its center to the corner
        runs = [body.grid for body in blend.bodies]
        assert len(runs) == 4 and len(blend.stops) == 4
        onRing, onShaft = [], []
        for grid in runs:
            face = grid[2:2 + blends.arcPoints]
            middle = len(face) // 2
            # Three points of each arc give its center
            a, b, c = face[0], face[middle], face[-1]
            u, v = b - a, c - a
            normal = np.cross(u, v)
            size = (normal**2).sum(axis = 1, keepdims = True)
            center = a + (np.cross(normal, u) * (v**2).sum(axis = 1, keepdims = True)
                          + np.cross(v, normal) * (u**2).sum(axis = 1, keepdims = True)) / (2.0 * size)
            assert np.linalg.norm(center - a, axis = 1) == pytest.approx(np.ones(len(a)), abs = 1e-6)
            assert np.hypot(center[:, 0], center[:, 1]) == pytest.approx(np.full(len(a), 8.0 + reach), abs = 1e-6)
            radius = np.hypot(center[:, 1], center[:, 2])
            offRing, offShaft = np.hypot(radius - 60.0, center[:, 0]) - 5.0, radius - 57.0
            assert np.minimum(offRing, offShaft) == pytest.approx(np.full(len(a), reach), abs = 2e-3)
            (onRing if np.abs(offRing - reach).max() < 2e-3 else onShaft).append(center)
        assert len(onRing) == len(onShaft) == 2
        # Each run stops where the ball meets the third face, a quarter of its radius short
        corner = math.sqrt((5.0 + reach)**2 - (3.0 - reach)**2)
        for centers in onRing:
            assert np.abs(centers[[0, -1], 0]) == pytest.approx([corner, corner], abs = 0.35)
        # Nothing is left open behind it
        tube = blends._onPolygons([blends._closed(np.vstack([[50.0, 0.0], [90.0, 0.0], profile[::-1]]))])

        def off(points: np.ndarray) -> np.ndarray:

            along = np.column_stack([points[:, 2], np.hypot(points[:, 0], points[:, 1])])
            return np.minimum(tube(along)[0], blends._nearest(points, [ring, shaft])[0])

        assert min(blends._sunkBetween(body, off).min() for body in blend.bodies) > 0.5 * blends.sunkTo

    def testARingOnAShaft(self):

        '''A scroll of one round section about a shaft: both sides alike, with the ball in the closed form's place.'''

        turn, bore = np.linspace(0.0, 2.0 * math.pi, 61), np.linspace(0.0, 2.0 * math.pi, 73)
        circle = np.column_stack([10.0 * np.cos(bore), 58.0 + 10.0 * np.sin(bore)])
        scroll = blends.Meridional(turn, np.broadcast_to(circle, (len(turn), *circle.shape)))
        shaft = blends._closed(box((-60.0, 0.0), (60.0, 50.0)))
        given = replace(settings, radius = 2.0)
        aft, forward = blends.ringBlends('scroll', scroll, [shaft], np.full(len(turn), 3.0), given)
        # The centers stand 2 cos 5 deg over the shaft and 10 + 2 cos 5 deg from the section's own center
        reach = 2.0 * math.cos(blends.entryAngle)
        place = math.sqrt((10.0 + reach)**2 - (8.0 - reach)**2)
        for blend, side in ((aft, -1.0), (forward, 1.0)):
            low = np.hypot(*blend.grid[2, :, 1:].T)
            assert np.ptp(low) < 0.01
            face = blend.face()[..., 0]
            assert side * face.mean() > 0.0
            assert np.abs(face - side * place).max() <= 2.0
            assert blend.length == pytest.approx(2.0 * math.pi * (50.0 + reach), rel = 2e-3)

    def testAFilletThatHangsStopsWhereAHoleWould(self):

        shaft, disk = box((-50.0, 0.0), (50.0, 20.0)), box((0.0, 0.0), (10.0, 60.0))
        # The build runs up the axis, so the corner under the disk faces the plate and the one over it does not
        under = blends.cornerBlend('disk', shaft, disk, np.array([0.0, 20.0]), 19.0, replace(settings, up = np.array([1.0, 0.0, 0.0])))
        over = blends.cornerBlend('disk', shaft, disk, np.array([10.0, 20.0]), 19.0, replace(settings, up = np.array([1.0, 0.0, 0.0])))
        assert (under.limit, float(under.radius[0])) == ('printing', settings.hanging)
        assert over.limit == 'stress' and over.radius[0] > settings.hanging

class TestAScrollInAHollow:

    '''

    A round scroll in the hollow of a throat, whose outline is given at stations 17 mm apart on a circle of 100 mm. The kernels draw a
    spline through them, up to 0.36 mm off the straight lines between.

    '''

    turn = np.linspace(0.0, 2.0 * math.pi, 61)

    def hollow(self) -> fusedPart.Revolved:

        axial = np.linspace(-59.5, 59.5, 8)
        loop = [(axial[-1], 30.0), (axial[0], 30.0)]
        radial = 150.0 - np.sqrt(100.0**2 - axial**2)
        return fusedPart.Revolved('shaft', [(axial, radial), (np.array([axial[-1], loop[0][0]]), np.array([radial[-1], loop[0][1]])),
                                            (np.array([loop[0][0], loop[1][0]]), np.array([30.0, 30.0])),
                                            (np.array([loop[1][0], axial[0]]), np.array([30.0, radial[0]]))])

    def drawn(self, shaft: fusedPart.Revolved) -> np.ndarray:

        '''The curve a kernel draws, as a closed line of points [mm].'''

        vertices, _ = fusedPart.revolvedMesh(shaft, 8, 0.001)
        first = np.abs(np.arctan2(vertices[:, 2], vertices[:, 1])) < 1e-6
        return np.column_stack([vertices[first, 0], np.hypot(vertices[first, 1], vertices[first, 2])])

    def testTheOutlineIsTheCurveTheKernelsDraw(self):

        shaft = self.hollow()
        straight = blends._closed(np.vstack([np.column_stack(piece) for piece in shaft.pieces]))
        assert np.abs(blends._toPolygon(self.drawn(shaft), blends._outlineOf(shaft.pieces))[0]).max() < 0.6 * blends.followedTo
        assert np.abs(blends._toPolygon(self.drawn(shaft), straight)[0]).max() > 0.3

    def testItsFilletsLieInTheMetal(self):

        around, shaft = np.linspace(0.0, 2.0 * math.pi, 41), self.hollow()
        axial = np.broadcast_to((8.0 + 9.0 * np.cos(around))[:, None], (len(around), len(self.turn)))
        radial = (57.5 + 9.0 * np.sin(around))[:, None]
        scroll = fusedPart.Swept('scroll', np.stack([axial, radial * np.cos(self.turn), radial * np.sin(self.turn)], axis = -1), 3, ring = True)
        angles, sections, _ = blends._sections(scroll, off = blends.followedTo)
        followed = blends.Meridional(angles, sections)
        fillets = blends.ringBlends('scroll', followed, [blends._outlineOf(shaft.pieces)], np.full(len(angles), 3.0),
                                    replace(settings, radius = 1.0), blends._sections(scroll)[0])
        metal = blends._onPolygons([blends._closed(self.drawn(shaft))])
        assert len(fillets) == 2
        for body in (body for fillet in fillets for body in fillet.bodies):
            assert blends._buriedDepths(body, metal, followed, 20).min() > 0.5 * blends.sunkTo

class TestAScrollThatSinksThroughAShoulder:

    '''

    A scroll whose 45 degree flat drops through the 45 degree shoulder it stands on, as the shipped engine's outlet does.
    For a fraction of a degree the two flats are one plane, and the corner goes from the shoulder's foot to its top at once.
    The fillet stops there and starts again.

    '''

    shoulder = blends._closed(np.array([(0.0, 80.0), (60.0, 80.0), (60.0, 95.0), (40.0, 110.0), (30.0, 100.0), (0.0, 100.0)]))
    turn = np.linspace(0.0, 2.0 * math.pi, 61)

    def scroll(self, most: float = 1.5, rate: float = 4.0, start: float = 0.0, over: float = 0.0) -> fusedPart.Swept:

        # The flat's height over the shoulder's, 1.5 mm at most and -1.5 at least, turning fast about 90 and 270 degrees
        lift = over + most * np.tanh(rate * np.cos(self.turn - start)) / math.tanh(rate)
        corners = np.array([(25.0, 95.0), (45.0, 115.0), (55.0, 115.0), (55.0, 90.0), (25.0, 90.0)])
        section = blends._closed(np.concatenate([a + np.linspace(0.0, 1.0, 9)[:-1, None] * (b - a)
                                                 for a, b in zip(corners, np.roll(corners, -1, axis = 0))]))
        axial, radial = section[:, 0, None] * np.ones(len(self.turn)), section[:, 1, None] + lift
        grid = np.stack([axial, radial * np.cos(self.turn), radial * np.sin(self.turn)], axis = -1)
        return fusedPart.Swept('scroll', grid, 1, ring = True)

    def testItsSectionsAreTheSurfacesOwn(self):

        # The built surface's points against the section drawn at each one's own angle
        vertices, _ = fusedPart.sweptMesh(self.scroll(), chord = 0.002)
        drawn = blends.Meridional(*blends._sections(self.scroll(), off = blends.followedTo)[:2])
        assert np.abs(drawn.distance(vertices[::7])[0]).max() < 3.0 * blends.followedTo

    def ring(self, body: fusedPart.Swept, radius: float) -> tuple:

        '''The scroll as its sections, its two fillets, and all of it with the shaft as a part with one hole for a passage.'''

        angles, sections, _ = blends._sections(body, off = blends.followedTo)
        drawn = blends.Meridional(angles, sections)
        fillets = blends.ringBlends('scroll', drawn, [self.shoulder], np.full(len(angles), 3.0), replace(settings, radius = radius),
                                    blends._sections(body)[0])
        loop = self.shoulder
        shaft = fusedPart.Revolved('shaft', [(loop[k:k + 2, 0], loop[k:k + 2, 1]) for k in range(len(loop) - 1)])
        hole = fusedPart.Swept('hole', np.stack([np.stack([np.full(25, x), 88.0 + np.cos(np.linspace(0.0, 2.0 * math.pi, 25)),
                                                           np.sin(np.linspace(0.0, 2.0 * math.pi, 25))], axis = -1)
                                                 for x in np.linspace(5.0, 20.0, 5)], axis = 1))
        metal = [shaft, body, *(each for fillet in fillets for each in fillet.bodies)]
        return drawn, fillets, fusedPart.PartBodies('ring', metal, [hole], 1)

    def testItsFilletStopsWhereTheCornerJumps(self):

        drawn, (aft, forward), bodies = self.ring(self.scroll(), 2.0)
        onGround = blends._onPolygons([self.shoulder])
        assert [body.name for body in bodies.metal[2:]] == ['scroll aft blend 1', 'scroll aft blend 2', 'scroll forward blend']
        assert forward.stops == () and not np.isnan(forward.face()).any()
        # One run on the shoulder's foot and one on its top, ending within 2 degrees of where the flats cross
        first, second = aft.bodies
        assert abs(first.grid[8, :, 0].mean() - second.grid[8, :, 0].mean()) > 8.0
        for body in aft.bodies:
            assert not body.ring
            ends = np.degrees(np.arctan2(body.grid[8, [0, -1], 2], body.grid[8, [0, -1], 1]))
            assert np.all((0.1 < np.abs(np.abs(ends) - 90.0)) & (np.abs(np.abs(ends) - 90.0) < 2.0))
            # No thinner than it is drawn, and no faster along the axis than a fillet follows
            flat = np.stack([body.grid[2:-2, :, 0], np.hypot(body.grid[2:-2, :, 1], body.grid[2:-2, :, 2])], axis = -1)
            off = np.minimum(onGround(flat.reshape(-1, 2))[0], drawn.distance(body.grid[2:-2].reshape(-1, 3))[0]).reshape(flat.shape[:2])
            assert off.max(axis = 0).min() > 0.9 * blends.thinnest
            assert np.abs(np.diff(flat[6], axis = 0)).max() < blends.longestStep
        for fillet in (aft, forward):
            for body in fillet.bodies:
                assert blends._buriedDepths(body, onGround, drawn, 20).min() > 0.0
            assert len(fillet.radius) == len(fillet.openAngle) == len(fillet.wall) == fillet.grid.shape[1] - 1
        # The view shows the gap as one
        assert np.isnan(aft.face()).any(axis = (0, 2)).sum() == len(aft.stops) == 2
        assert aft.length < forward.length + 2.0 * math.pi * 15.0

    def testASideWithNothingToRoundIsLeft(self, monkeypatch):

        # A scroll that never sinks into the shoulder. Its aft corner is open 135 degrees, where a ball of 2 mm leaves 0.17 mm,
        # and the forward one 127, where it leaves 0.24
        monkeypatch.setattr(blends, 'thinnest', 0.2)
        body, refused = self.scroll(over = 3.0), []
        angles, sections, _ = blends._sections(body, off = blends.followedTo)
        given = 'scroll', blends.Meridional(angles, sections), [self.shoulder], np.full(len(angles), 3.0), replace(settings, radius = 2.0)
        fillets = blends.ringBlends(*given, blends._sections(body)[0], refused)
        assert [fillet.name for fillet in fillets] == ['scroll forward blend']
        assert refused == ['the scroll has no corner on its aft side deep enough to round']
        with pytest.raises(blends.BlendError, match = 'aft side'):
            blends.ringBlends(*given, blends._sections(body)[0])

    @pytest.mark.skipif(not fusedPart.kernelsInstalled(), reason = 'the cad extra is not installed')
    @pytest.mark.parametrize('most, rate, start, radius', [(1.5, 4.0, 0.0, 2.0), (0.81, 2.6, 5.03, 2.54), (1.38, 5.9, 2.0, 3.01)])
    def testBothKernelsJoinIt(self, most, rate, start, radius):

        '''

        One closed ring to the mesh kernel, on chords whose two surfaces stray no further than the edges are sunk, and to the
        exact one at the first attempt. The second scroll's flat sinks slowly, and the third's leaves a ball on both flats at once.

        '''

        _, _, bodies = self.ring(self.scroll(most, rate, start), radius)
        meshes = [fusedPart.MeshPart(bodies, chord = chord) for chord in (0.5 * blends.sunkTo, fusedPart.finestChord)]
        assert [mesh.metalSurfaces for mesh in meshes] == [[0], [0]]
        exact = fusedPart.ExactPart(bodies)
        assert exact.metalSurfaces == [0] and fusedPart._isValid(exact.shape)
        assert exact.shown == meshes[0].shown(meshes[0].metal) == {body.name for body in bodies.metal}

@pytest.mark.skipif(not fusedPart.kernelsInstalled(), reason = 'the cad extra is not installed')
class TestARevolvedFillet:

    @pytest.mark.parametrize('radius', [43.75, 295.0 / 6.0, 347.0 / 6.0, 707.0 / 12.0])
    def testTheExactKernelJoinsItToItsFitting(self, radius):

        '''A line's neck on its tilted axis, at sizes where the join loses metal with both seams in one plane.'''

        from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse
        from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt
        from OCP.TopAbs import TopAbs_SOLID

        wall = 0.12 * radius + 2.0
        start, bore = -0.5 * wall, radius - wall
        frame = (np.array([436.32596, 0.0, 235.37669]), np.array([math.sqrt(0.5), 0.0, math.sqrt(0.5)]))
        hub = np.array([[start, radius + start], [0.05 * radius, 1.05 * radius], [1.5 * radius, 1.5 * radius],
                        [2.5 * radius, 1.5 * radius], [2.5 * radius, bore], [start, bore]])
        tube = box((start - 40.0, 0.0), (start + 2.0 * wall, radius))
        fillet = blends.cornerBlend('neck', tube, hub, np.array([0.0, radius]), wall, settings, frame).bodies[0]
        loop = np.vstack([hub, hub[:1]])
        fitting = fusedPart.Revolved('fitting', [(loop[k:k + 2, 0], loop[k:k + 2, 1]) for k in range(len(hub))], frame)
        exact = object.__new__(fusedPart.ExactPart)
        exact.axis, exact.bodyVolumes, exact.bodyAreas = gp_Ax1(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(1.0, 0.0, 0.0)), {}, {}
        alone, added = exact._measured(fitting), exact._measured(fillet)
        joined = exact._boolean(BRepAlgoAPI_Fuse(), [alone], [added])
        assert fusedPart.exactSurfaces(joined) == [0] and len(fusedPart._shapesOf(joined, TopAbs_SOLID)) == 1
        assert 0.0 < fusedPart.sizesOf(joined)[0] - exact.bodyVolumes['fitting'] < exact.bodyVolumes[fillet.name]

class TestTheRoofsApex:

    def testTheArcIsTangentToBothFlats(self):

        turn = np.linspace(0.0, 2.0 * math.pi, 241)
        for limit in (35.0, 45.0, 55.0):
            axial, radial, apex = printPreparation.roofSection(np.cos(turn), 5.0 + np.sin(turn), -1.0, limit, 0.3)
            center = -(1.0 - 0.3) / math.cos(math.radians(limit))
            arc = np.hypot(axial - center, radial - 5.0) < 0.3 + 1e-9
            assert np.allclose(np.hypot(axial - center, radial - 5.0)[arc], 0.3, atol = 1e-4)
            assert axial[apex] == pytest.approx(center - 0.3, abs = 2e-3)
            sharp = printPreparation.roofSection(np.cos(turn), 5.0 + np.sin(turn), -1.0, limit)[0]
            assert sharp.min() < axial.min() and len(sharp) == len(axial)

    def testAnApexNoWiderThanItsFlats(self):

        turn = np.linspace(0.0, 2.0 * math.pi, 241)
        axial, radial, _ = printPreparation.roofSection(np.cos(turn), 5.0 + np.sin(turn), -1.0, 45.0, 5.0)
        assert np.hypot(axial, radial - 5.0).max() < 1.05

    def testItsRadiusMeetsTheFactorOrThePrinter(self):

        bore, wall = np.array([4.0, 8.0]), np.array([0.8, 1.6])
        radius, factor, limit = blends.roundedApex(bore, wall, 45.0, 62.3, settings)
        assert limit == 'stress' and factor == pytest.approx(2.0, abs = 0.01)
        assert radius[1] == pytest.approx(2.0 * radius[0])
        radius, factor, limit = blends.roundedApex(4.0 * bore, 4.0 * wall, 45.0, 62.3, settings)
        assert limit == 'printing' and radius.max() == settings.hanging and factor > 2.0

class TestARingsFeet:

    def testTheyAreRoundedAndTheMarginsStand(self):

        from testExtensionRings import bell

        sharp, rounded = extensionRings.stiffenExtension(**bell()), extensionRings.stiffenExtension(**bell(), blends = settings)
        assert sharp.fillets == []
        # Both feet of each ring but the last, whose aft face is the exit
        assert len(rounded.fillets) == 2 * len(rounded.rings) - 1
        assert all(radius >= 1e-3 - 1e-12 and factor <= 2.0 + 1e-6 for radius, factor in rounded.fillets)
        assert [margin.value for margin in rounded.margins] == [margin.value for margin in sharp.margins]
        ends = [(piece[0][-1], piece[1][-1]) for piece in rounded.outline]
        starts = [(piece[0][0], piece[1][0]) for piece in rounded.outline]
        assert np.allclose(ends, starts[1:] + starts[:1], atol = 1e-9)

class TestAnEngine:

    def testEveryJointIsBlended(self, engine):

        names = {blend.name for blend in engine.jointBlends}
        assert {'inlet volute aft blend', 'inlet volute forward blend', 'outlet volute aft blend', 'outlet volute forward blend',
                'inlet line blend', 'inlet fitting neck blend', 'inlet flange blend', 'extension flange blend',
                'inlet volute roof apex', 'outlet volute roof apex'} == names

    def testNoneLeavesMoreThanAskedUnlessThePrinterStopsIt(self, engine):

        for blend in engine.jointBlends:
            assert blend.radius.min() >= blends.leastRadius - 1e-9
            if blend.limit in ('stress', 'least'):
                assert blend.factor <= 1.02 * engine.blendStressFactor
            else:
                assert blend.limit == 'printing' and blend.radius.max() <= 500.0 * engine.printUnsupportedHole + 1e-9

    def testTheFilletsTouchBothBodies(self, engine):

        '''

        Each end of a volute fillet's face lies on the jacket or the volute, or as far past an edge of theirs as the
        ball's arc reaches there, and what follows it goes into the metal.

        '''

        named = {body.name: body for body in fusedPart.partBodies(engine, finished = False).metal}
        ground = blends._onPolygons([blends._outlineOf(body.pieces) for body in named.values()
                                     if isinstance(body, fusedPart.Revolved) and body.frame is None])
        scroll = blends.Meridional(*blends._sections(named['outlet volute shell'])[:2])
        for blend in engine.jointBlends:
            if not blend.name.startswith('outlet volute ') or blend.grid is None:
                continue
            onGround = lambda points: ground(np.column_stack([points[:, 0], np.hypot(*points[:, 1:].T)]))[0]
            reach = 1.3 * float(blend.radius.max()) * math.sin(blends.entryAngle)
            face = blend.grid[2:-2]
            off = np.minimum(onGround(face.reshape(-1, 3)), scroll.distance(face.reshape(-1, 3))[0]).reshape(face.shape[:2])
            assert off.max(axis = 0).min() > 0.0
            for values in (onGround(blend.grid[2]), scroll.distance(blend.grid[-3])[0]):
                assert np.median(np.abs(values)) < 1e-3 and np.abs(values).max() < reach
            for points in (blend.grid[1], blend.grid[-2]):
                assert np.minimum(onGround(points), scroll.distance(points)[0]).max() < 0.0

    def testThePartIsOneBodyWithNoHollow(self, engine, part):

        assert len(part.metalSurfaces) == 1 and len(part.surfaces()) == 1
        assert max(part.filled, default = 0.0) < 0.1

    @pytest.mark.skipif(not fusedPart.kernelsInstalled(), reason = 'the cad extra is not installed')
    def testTheExactKernelJoinsTheSameMetal(self, engine, part):

        bodies = fusedPart.partBodies(engine)
        exact = fusedPart.ExactPart(bodies, mesh = part)
        # As a run holds them: on the mesh refined until the two agree, since a fillet's edges are sunk to clear that one
        meshed = exact.mesh
        assert exact.metalSurfaces == meshed.metalSurfaces and len(exact.metalSurfaces) == 1
        # The mesh kernel's volume with what its chords cut off each body put back
        lost = sum(exact.bodyVolumes[body.name] - meshed.bodyVolumes[body.name] for body in bodies.metal)
        assert fusedPart.sizesOf(exact.shape)[0] == pytest.approx(meshed.metal.volume() + lost, rel = 1e-4)

    def testTheVolutesFilletsStayInTheMetalBetweenTheirStations(self, engine):

        named = {body.name: body for body in fusedPart.partBodies(engine, finished = False).metal}
        ground = blends._onPolygons([blends._outlineOf(body.pieces) for body in named.values()
                                     if isinstance(body, fusedPart.Revolved) and body.frame is None])
        for blend in engine.jointBlends:
            side = blend.name.split(' ')[0]
            if blend.name in (f'{side} volute aft blend', f'{side} volute forward blend'):
                scroll = blends.Meridional(*blends._sections(named[f'{side} volute shell'], off = 0.5 * blends.followedTo)[:2])
                for body in blend.bodies:
                    assert blends._buriedDepths(body, ground, scroll, 20).min() > 0.0, body.name

    def testTheyAddTheMetalTheyAreSaidTo(self, engine, part):

        bodies = fusedPart.partBodies(engine)
        fillets = {body.name for blend in engine.jointBlends for body in blend.bodies}
        bodies.metal = [body for body in bodies.metal if body.name not in fillets]
        added = part.volume - fusedPart.checkedMesh(bodies).volume
        said = sum(blend.volume for blend in engine.jointBlends if blend.bodies)
        assert added == pytest.approx(said, rel = 0.25)

    def testTheLifeHasAMargin(self, engine):

        margins = [margin for margin in engine.structuralMargins if margin.model == 'blends']
        assert len(margins) == 1 and margins[0].quantity == 'cycles' and margins[0].stress == 200.0
        lives = [blend.cycles for blend in engine.jointBlends if blend.cycles is not None]
        assert margins[0].value == pytest.approx(min(lives) / 200.0 - 1.0)

    def testTheResultsAndTheViewCarryThem(self, engine):

        rows = dict(resultRows(engine)[1])['Blends']
        assert {'Inlet volute aft', 'Inlet line', 'Outlet volute roof apex'} <= {label for label, _ in rows}
        shown = len(figures.volutesFigure(engine).data)
        kept, engine.jointBlends = engine.jointBlends, []
        try:
            assert shown - len(figures.volutesFigure(engine).data) == sum(bool(blend.bodies) for blend in kept)
        finally:
            engine.jointBlends = kept

class TestTheShippedEngine:

    def testItsVolutesFilletsLeaveNoSlit(self):

        '''

        The shipped engine's jacket and volutes with their fillets are one closed ring to the mesh kernel, on chords whose
        two surfaces stray no further than the fillets' edges are sunk. A slit behind an edge shows as a hole through it.

        The engine comes from the cooling showcase's runs. They are local outputs and not in the repository, so the test
        is skipped without one.

        '''

        path = os.path.join(repositoryRoot, 'featureShowcase', 'coolingRuns', 'NOVANozzle.pkl')
        if not os.path.isfile(path):
            pytest.skip('NOVANozzle.pkl is a local showcase run and is not in this checkout')
        with open(path, 'rb') as handle:
            nozzle = pickle.load(handle)
        nozzle.blends = 'on'
        nozzle.jointBlends, refused = blends.buildBlends(nozzle)
        assert not refused
        bodies = fusedPart.partBodies(nozzle)
        ring = ('jacket', 'inlet volute shell', 'outlet volute shell')
        fillets = [body.name for blend in nozzle.jointBlends if ' volute ' in blend.name for body in blend.bodies]
        bodies.metal, bodies.trims = [body for body in bodies.metal if body.name in ring or body.name in fillets], []
        assert len(bodies.metal) == len(ring) + len(fillets)
        for chord in (0.5 * blends.sunkTo, fusedPart.finestChord):
            assert fusedPart.checkedMesh(bodies, chord = chord).metalSurfaces == [0], chord

class TestTheWiring:

    @pytest.mark.parametrize('changes', [{'blends': 'yes'}, {'blendStressFactor': 1.0}, {'blendStressFactor': 9.0},
                                         {'blendRadius': 0.0}, {'blendRadius': 0.5}])
    def testWhatItRefuses(self, changes):

        with pytest.raises(InvalidInputError):
            Nozzle().setInputs(inputsPath = shippedConfig(**changes))

    def testOffByDefault(self):

        nozzle = Nozzle()
        nozzle.setInputs(inputsPath = shippedConfig())
        assert nozzle.blends == 'off' and not nozzle.blendsRequested()

    def testAJacketWithNothingOnItAsksForNone(self):

        nozzle = Nozzle()
        nozzle.setInputs(inputsPath = shippedConfig(blends = True, makeInletVolute = False, makeOutletVolute = False))
        assert not nozzle.blendsRequested()
        assert 'blends' not in [key for key, _ in nozzle.progressPlan()]
