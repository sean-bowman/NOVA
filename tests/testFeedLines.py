# -- NOVA: Tests of the Feed and Drain Lines -- #

'''

The line from a volute's throat to its fitting, against closed forms and the sources of its data.

**The fittings** are transcribed tables, so what is tested is what ties a row together: a hub's bore
inside its pipe, its neck inside its lip; the one distance MS33656 keeps between a seat's cone and the
start of the thread chamfer; a flange's holes between its raised face and its rim. The outlines are
held to the volumes of the frustums they are made of.

**The route** is straight, an arc and straight, so its length, its end and the way it looks there are
closed forms. The ball it starts in is held to the reach it is placed for.

**The loss** is correlations, which tests can hold only to their own arithmetic. The joint's coefficient
is compared with a second published model of a junction.

**The fused part** is an annulus with a line standing off its end face, whose volume is a closed form,
and a cooled engine with both lines on.

Author: Sean Bowman

'''

# Standard library imports
import math
import os
import sys

# Third-party imports
import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

# Local imports
from NOVA import feedLines, fusedPart
from NOVA.errors import InvalidInputError, VoluteGenerationError
from NOVA.exports import exportFrame
from NOVA.fusedPart import PartBodies, Revolved, Swept
from NOVA.stepWriter import enclosedVolume
from NOVA.structuralMargins import junctionStress
from testPrintPreparation import shippedConfig

needsKernels = pytest.mark.skipif(not fusedPart.kernelsInstalled(), reason = 'the cad extra is not installed')

INCH = 0.0254
catalog = feedLines._catalog()

def revolved(profile: np.ndarray) -> float:

    '''Volume of the frustums under an open profile of (distance, radius) points, its distances not decreasing.'''

    s, r = np.asarray(profile).T
    return float(np.sum(np.pi / 3.0 * np.diff(s) * (r[1:]**2 + r[1:] * r[:-1] + r[:-1]**2)))

#----------------------------------------------------------------------#
# -- The tables -- #
#----------------------------------------------------------------------#

class TestTheTables:

    def testEveryHubIsInOrder(self):

        for row in catalog['grayloc']['sizes']:
            assert row['bore'] < row['pipeOD'] <= row['neckOD'] < row['lipOD'], row['size']
            assert row['lip'] < row['length'] and row['ratingPsi'] > 0, row['size']

    def testALargerBoreInOneHubIsRatedLower(self):

        # One clamp and one pipe size, so the hub's outside is the same and only its wall changes
        groups = {}
        for row in catalog['grayloc']['sizes']:
            groups.setdefault((row['clamp'], row['pipeOD']), []).append((row['bore'], row['ratingPsi']))
        for key, rows in groups.items():
            ratings = [rating for _, rating in sorted(rows)]
            assert ratings == sorted(ratings, reverse = True), key

    def testTheFlaredEndsKeepOneDistancePastTheSeat(self):

        # From size 12 to 32 the nose is the 37 degree cone and 0.133 in more. Two of the standard's
        # digits are hard to read in the scan, and this is what settles them
        for row in catalog['flared']['sizes']:
            cone = 0.5 * (row['noseOD'] - row['seatOD']) / math.tan(math.radians(37.0))
            assert cone < row['noseLength'] and row['bore'] < row['seatOD'] < row['noseOD'] < row['threadOD'], row['size']
            if 12 <= int(row['size']) <= 32:
                assert row['noseLength'] - cone == pytest.approx(0.133, abs = 1.0e-3), row['size']

    def testEveryFlangesHolesClearItsFaceAndRim(self):

        for row in catalog['flange']['sizes']:
            assert row['raisedFaceOD'] < row['boltCircle'] - row['holeDiameter'] + 1e-9, row['size']
            assert row['boltCircle'] + row['holeDiameter'] < row['OD'], row['size']
            assert row['hubOD'] < row['boltCircle'] - row['holeDiameter'] and row['neckOD'] < row['hubOD'], row['size']
            assert row['holes'] % 4 == 0, row['size']

    def testTheFormOffersEverySize(self):

        from novaGui.configSchema import lineSizeChoices

        offered = [value for _, value in lineSizeChoices]
        assert offered == [None] + [size for kind in ('grayloc', 'flared', 'flange') for size in feedLines.fittingSizes(kind)]
        assert len(set(offered)) == len(offered)

#----------------------------------------------------------------------#
# -- Choosing a fitting -- #
#----------------------------------------------------------------------#

class TestChoosing:

    @staticmethod
    def wall(bore: float) -> float:

        return 12.0e6 * bore / (2.0 * 133.0e6)

    def testTheSmallestThatTakesTheLineAndThePressure(self):

        # 44.06 mm at 12 MPa: the 2 in hubs are the first with the bore, schedule 80 the smaller bore
        chosen = feedLines.chooseFitting('grayloc', None, 44.06e-3, 12.0e6, self.wall)
        assert chosen['size'] == '2 XS 2GR20' and chosen['bore_m'] == pytest.approx(1.939 * INCH)
        # The same bore at 50 MPa needs the higher pressure clamp
        assert feedLines.chooseFitting('grayloc', None, 44.06e-3, 50.0e6, self.wall)['clamp'] == 'B'
        assert feedLines.chooseFitting('flared', None, 44.06e-3, 12.0e6, self.wall)['size'] == '32'
        # A flange is bored to its line, and class 900 carries 12 MPa where class 1500 is needed at 20
        flange = feedLines.chooseFitting('flange', None, 76.7e-3, 12.0e6, self.wall)
        assert flange['size'] == '3 class 900' and flange['bore_m'] == 76.7e-3
        assert feedLines.chooseFitting('flange', None, 76.7e-3, 20.0e6, self.wall)['size'] == '3 class 1500'
        # A wall too thick for that flange's neck takes the next one up
        assert feedLines.chooseFitting('flange', None, 76.7e-3, 20.0e6, lambda bore: 7.0e-3)['size'] == '4 class 1500'

    def testANamedSizeIsTaken(self):

        assert feedLines.chooseFitting('grayloc', ' 3 std  3gr27', 10e-3, 12.0e6, self.wall)['size'] == '3 STD 3GR27'
        assert feedLines.chooseFitting('stub', None, 10e-3, 12.0e6, self.wall) is None

    def testWhatItRefuses(self):

        with pytest.raises(InvalidInputError, match = '2 XXS B14'):
            feedLines.chooseFitting('grayloc', '2 XS 2GR99', 40e-3, 12.0e6, self.wall)
        with pytest.raises(InvalidInputError, match = 'widest it has is 70.6 mm'):
            feedLines.chooseFitting('flared', None, 76.7e-3, 12.0e6, self.wall)
        with pytest.raises(InvalidInputError, match = 'wider than'):
            feedLines.chooseFitting('flared', '16', 20e-3, 12.0e6, lambda bore: 10.0e-3)

    def testASizeRatedUnderTheLineWarns(self):

        with pytest.warns(UserWarning, match = 'rated for 22.7 MPa'):
            feedLines.chooseFitting('grayloc', '1 STD 1GR11', 20e-3, 23.0e6, lambda bore: 2.0e-3)

#----------------------------------------------------------------------#
# -- A fitting's outline -- #
#----------------------------------------------------------------------#

def outlined(kind: str, size: str, stock: float = 0.0, outer: float = None) -> tuple:

    chosen = feedLines.chooseFitting(kind, size, 60.0e-3, 1.0e5, lambda bore: 2.0e-3)
    outer = 0.5 * chosen['bore_m'] + 2.0e-3 if outer is None else outer
    return chosen, outer, feedLines.fittingOutline(chosen, chosen['bore_m'], outer, stock)

class TestOutlines:

    def testAHubIsItsCatalogDrawing(self):

        chosen, outer, body = outlined('grayloc', '2 XS B20')
        C, D, E, F = (INCH * chosen[key] for key in ('lipOD', 'length', 'neckOD', 'lip'))
        assert body['length'] == pytest.approx(D)
        profile = body['outline'][1:-2]
        # Back from the face: the lip, then the shoulder down to the neck at 25 degrees from the face
        assert profile[-1] == pytest.approx((D, 0.5 * C)) and profile[-2] == pytest.approx((D - F, 0.5 * C))
        shoulder = profile[-2] - profile[-3]
        assert profile[-3, 1] == pytest.approx(0.5 * E)
        assert math.degrees(math.atan2(shoulder[0], shoulder[1])) == pytest.approx(25.0)
        # The whole solid by its frustums: a 45 degree cone from the line, the neck, the shoulder, the lip
        rise = 0.5 * (C - E) * math.tan(math.radians(25.0))
        cone = 0.5 * E - outer
        expected = (np.pi / 3.0 * cone * (outer**2 + 0.5 * E * outer + 0.25 * E**2) + 0.25 * np.pi * E**2 * (D - F - rise - cone)
                    + np.pi / 12.0 * rise * (E**2 + E * C + C**2) + 0.25 * np.pi * C**2 * F)
        assert revolved(np.vstack([[0.0, outer], profile])) == pytest.approx(expected, rel = 1e-12)

    def testAFlaredEndIsTheStandardsDrawing(self):

        chosen, outer, body = outlined('flared', '24')
        A, B, C, D, T, J = (INCH * chosen[key] for key in ('bore', 'noseLength', 'noseOD', 'seatOD', 'threadOD', 'threadLength'))
        L, profile = body['length'], body['outline'][1:-2]
        assert chosen['bore_m'] == pytest.approx(A)
        assert L == pytest.approx(J + 0.5 * T - outer)
        assert profile == pytest.approx(np.array([
            (L - J, 0.5 * T), (L - B - 0.5 * (T - C), 0.5 * T), (L - B, 0.5 * C),
            (L - 0.5 * (C - D) / math.tan(math.radians(37.0)), 0.5 * C), (L, 0.5 * D)]))

    def testAFlangeIsTheStandardsWeldingNeck(self):

        chosen, outer, body = outlined('flange', '3 class 1500')
        O, Q, R, X, H, Y = (INCH * chosen[key] for key in ('OD', 'thickness', 'raisedFaceOD', 'hubOD', 'neckOD', 'length'))
        L, raised, profile = body['length'], 0.25 * INCH, body['outline'][1:-2]
        # The tabled length runs from the weld end to the flange's front, without the raised face
        assert L == pytest.approx(0.5 * H - outer + Y + raised)
        assert profile == pytest.approx(np.array([
            (L - raised - Y, 0.5 * H), (L - raised - Q, 0.5 * X), (L - raised - Q, 0.5 * O), (L - raised, 0.5 * O),
            (L - raised, 0.5 * R), (L, 0.5 * R)]))
        assert body['holes']['count'] == 8 and body['holes']['circle'] == pytest.approx(4.0 * INCH)
        assert body['holes']['start'] < L - raised - Q and body['holes']['stop'] > L

    @pytest.mark.parametrize('kind, size', [('grayloc', '2 XS B20'), ('flared', '24'), ('flange', '3 class 1500')])
    def testStockStandsSquareToEachMachinedSurface(self, kind, size):

        stock = 1.0e-3
        (_, _, bare), (_, _, thick) = outlined(kind, size), outlined(kind, size, stock)
        assert thick['length'] == bare['length'] and thick['printedLength'] == pytest.approx(bare['length'] + stock)
        assert bare['printedLength'] == pytest.approx(bare['length'])
        machined = {'grayloc': (2, 3, 4), 'flared': (1, 2, 3, 4, 5), 'flange': (4, 6)}[kind]
        for k in range(len(bare['outline']) - 2):
            a, b = bare['outline'][k], bare['outline'][k + 1]
            along = (b - a) / np.linalg.norm(b - a)
            off = np.array([-along[1], along[0]]) @ (thick['outline'][k] - a)
            assert off == pytest.approx(stock if k in machined else 0.0, abs = 1e-12), k

    def testTheBackConeStandsAtFortyFiveDegrees(self):

        for kind, size in (('grayloc', '2 XS B20'), ('flared', '24'), ('flange', '3 class 1500')):
            _, outer, body = outlined(kind, size)
            first, second = body['outline'][:2]
            assert second[0] - first[0] == pytest.approx(second[1] - first[1])
            # It leaves the line's surface at distance 0, from inside the wall
            assert first[1] - first[0] == pytest.approx(outer) and first[1] < outer

#----------------------------------------------------------------------#
# -- The route and the line's surface -- #
#----------------------------------------------------------------------#

radial, forward = np.array([0.0, 0.0, 1.0]), np.array([-1.0, 0.0, 0.0])

class TestTheRoute:

    def testAStraightLine(self):

        path = feedLines.route((0.1, 0.0, 0.2), radial, forward, 30.0, 0.0, 0.0, 0.04, 0.06, 0.1)
        assert path.length == pytest.approx(0.14)
        point, tangent = path.at(path.length)
        way = np.array([-0.5, 0.0, math.sqrt(0.75)])
        assert point[0] == pytest.approx(np.array([0.1, 0.0, 0.2]) + 0.14 * way) and tangent[0] == pytest.approx(way)

    def testABendEndsWhereItsArcDoes(self):

        # Out radially 40 mm, through 90 degrees toward the forward end on a 60 mm radius, 100 mm on
        path = feedLines.route((0.0, 0.0, 0.2), radial, forward, 0.0, 90.0, 0.0, 0.04, 0.06, 0.1)
        assert path.length == pytest.approx(0.04 + 0.5 * np.pi * 0.06 + 0.1)
        assert path.at(path.length)[0][0] == pytest.approx((-0.16, 0.0, 0.30)) and path.arrive == pytest.approx(forward)

    @pytest.mark.parametrize('clocking, way', [(0.0, (-1.0, 0.0, 0.0)), (90.0, (0.0, -1.0, 0.0)), (180.0, (1.0, 0.0, 0.0))])
    def testTheClockingTurnsItRoundTheWayItLeft(self, clocking, way):

        # At the top of the part the angle about +x grows toward -y
        path = feedLines.route((0.0, 0.0, 0.2), radial, forward, 0.0, 90.0, clocking, 0.04, 0.06, 0.1)
        assert path.arrive == pytest.approx(way, abs = 1e-12)

    @pytest.mark.parametrize('turn', [0.0, 70.0])
    def testTheSurfaceEnclosesABallAStraightAndAnArc(self, turn):

        # The ball cut flat at `ballOpening`, then a tube, whose volume a bend does not change (Pappus)
        path = feedLines.route((0.1, 0.0, 0.2), radial, forward, 45.0, turn, 30.0, 0.05, 0.06, 0.08)
        radius = 0.02
        grid = np.stack(feedLines.tube(path, radius, path.length, count = 721), axis = -1)
        depth = radius * math.cos(feedLines.ballOpening)
        expected = np.pi * (radius**2 * depth - depth**3 / 3.0) + np.pi * radius**2 * path.length
        assert abs(enclosedVolume(grid, closedSweep = False)) == pytest.approx(expected, rel = 3e-3)
        # Every station past the ball is a circle of the bore about the centerline
        centers = grid[:-1].mean(axis = 0)
        assert np.linalg.norm(grid[:, 12:] - centers[None, 12:], axis = -1) == pytest.approx(radius, rel = 1e-9)

    def testItNarrowsToItsJoint(self):

        path = feedLines.route((0.1, 0.0, 0.2), radial, forward, 45.0, 0.0, 0.0, 0.05, 0.06, 0.08)
        grid = np.stack(feedLines.tube(path, 0.02, path.length, 0.0186), axis = -1)
        reach = np.linalg.norm(grid[:-1] - grid[:-1].mean(axis = 0), axis = -1).mean(axis = 0)
        assert reach.max() == pytest.approx(0.02) and reach[12] == pytest.approx(0.0186)
        assert np.all(np.diff(reach) >= -1e-12)

#----------------------------------------------------------------------#
# -- The loss -- #
#----------------------------------------------------------------------#

class TestTheLoss:

    def testTheJointAgainstASecondModel(self):

        # Mynard and Valen-Sendstad's junction: a total pressure loss of (u1^2 + u2^2 - 2 u1 u2
        # cos(3/4 (pi - theta))) / 2 per unit density, here a flow that splits square to the way it came at one speed
        other = 2.0 - 2.0 * math.cos(0.75 * 0.5 * np.pi)
        assert other == pytest.approx(1.235, abs = 1e-3)
        for bore, expected in ((0.0762, 1.333), (0.0445, 1.571)):
            coefficient = feedLines.jointLossCoefficient(1e7, bore)
            assert coefficient == pytest.approx(expected, abs = 1e-3)
            assert 1.0 < coefficient / other < 1.3

    def testTheBoreThatHoldsTheScrollsVelocity(self):

        area = 2.31e-3
        bore = feedLines.lineBore(area)
        flow, density, velocity = 3.4, 10.1, None
        loss = feedLines.lineLoss(flow, density, 9e-6, bore, 0.2, 3e-5, 0.0, 1.5, 70.0)
        velocity = 0.5 * flow / (density * area)
        assert loss['velocity'] == pytest.approx(velocity, rel = 1e-12)

    def testTheTotalIsItsParts(self):

        loss = feedLines.lineLoss(3.4, 74.0, 1.3e-5, 0.044, 0.3, 1.5e-5, 45.0, 1.5, 20.0)
        assert loss['drop'] == pytest.approx(loss['jointDrop'] + loss['bendDrop'] + loss['straightDrop'])
        assert loss['straightDrop'] == pytest.approx(loss['friction'] * 0.3 / 0.044 * loss['head'])
        # Idelchik's diagram at 45 degrees and 1.5 bores, above a Reynolds number of 3e5: 0.9 sin 45 x 0.21 / sqrt 1.5
        assert loss['reynolds'] > 3e5
        assert loss['bend'] == pytest.approx(0.9 * math.sin(math.radians(45.0)) * 0.21 / math.sqrt(1.5), rel = 1e-9)

    def testTheJointIsChargedOnTheFasterStream(self):

        slow = feedLines.lineLoss(3.4, 74.0, 1.3e-5, 0.044, 0.3, 1.5e-5, 0.0, 1.5, 20.0)
        fast = feedLines.lineLoss(3.4, 74.0, 1.3e-5, 0.044, 0.3, 1.5e-5, 0.0, 1.5, 60.0)
        assert slow['jointDrop'] == pytest.approx(slow['joint'] * slow['head'])
        assert fast['jointDrop'] == pytest.approx(fast['joint'] * 0.5 * 74.0 * 60.0**2)

#----------------------------------------------------------------------#
# -- One line -- #
#----------------------------------------------------------------------#

throatRadius, scrollRadius, scrollWall = 0.0156, 0.12, 1.5e-3

def built(side: str = 'inlet', **changes) -> feedLines.FeedLine:

    '''A line off a ring scroll that stands on a 104.4 mm cylinder, hydrogen at 12 MPa.'''

    area, angle = np.pi * throatRadius**2, np.linspace(0.0, 2.0 * np.pi, 181)
    center = changes.get('throatCenter', np.array([0.0, 0.0, scrollRadius]))
    outside = center + (throatRadius + scrollWall) * np.column_stack([np.cos(angle), np.zeros(181), np.sin(angle)])
    inputs = dict(
        fitting = 'stub', size = None, bore = None, lean = 45.0, turn = 0.0, clocking = 0.0, length = 0.05, bendRatio = 1.5,
        throatCenter = center, throatNormal = radial, throatRadius = throatRadius, throatArea = area,
        scrollSection = outside, scrollWall = scrollWall, scrollVelocity = 0.5 * 3.4 / (74.4 * area), runs = 2,
        massFlow = 3.4, density = 74.4, viscosity = 1.4e-5, soundSpeed = 1300.0, pressure = 12.0e6, allowable = 133.0e6,
        minWall = 1.0e-3, roughness = 1.5e-5, stock = 0.0, profile = (np.array([-0.4, 0.4]), np.array([0.1, 0.1])))
    return feedLines.buildFeedLine(side, **{**inputs, **changes})

class TestOneLine:

    @pytest.mark.parametrize('bore', [None, 0.04, 0.07, 0.015])
    def testItsBallReachesNoDeeperThanTheScroll(self, bore):

        line = built(bore = bore)
        points = np.stack(line.passage, axis = -1).reshape(-1, 3)
        inner = scrollRadius - throatRadius
        depth = np.hypot(points[:, 1], points[:, 2]).min() - inner
        if line.bore > 2.0 * throatRadius:
            # Its lowest point stands a little off the ring's inner line, where a section's point lands within its spacing
            assert depth == pytest.approx(feedLines.ballLift * throatRadius, abs = 2e-4)
        else:
            assert depth > 0.0

    def testABoreThatGrazesTheScrollNarrowsAtTheJoint(self):

        line = built(bore = 2.0 * throatRadius)
        grid = np.stack(line.passage, axis = -1)
        reach = np.linalg.norm(grid[:-1] - grid[:-1].mean(axis = 0), axis = -1).mean(axis = 0)
        assert reach[12] == pytest.approx(throatRadius * (1.0 - feedLines.grazingBand)) and reach[-1] == pytest.approx(throatRadius)

    def testItsWallHoldsTheFittingsPressure(self):

        line = built()
        # An inlet's wall sees the pressure at its fitting's end, the loss on top of the scroll's
        pressure = 12.0e6 + line.loss['drop']
        assert line.wallPressure == pytest.approx(pressure, rel = 1e-3)
        # Its mean stress, p (d / 2s + 1/2), is the allowable
        assert line.wallThickness == pytest.approx(line.wallPressure * line.bore / (2.0 * 133.0e6 - line.wallPressure), rel = 1e-9)
        bent = built(turn = 45.0)
        # Round a bend of 1.5 bores the inner side carries 1.25 times as much, and a little more for the wall inside it
        assert 1.25 < bent.wallThickness / line.wallThickness < 1.30
        assert built(pressure = 1.0e5).wallThickness == 1.0e-3

    @pytest.mark.parametrize('bore', [None, 0.03, 0.02, 2.0 * throatRadius])
    def testItsJointIsThickerPastTheCrotch(self, bore):

        '''The line's wall, measured between its two surfaces: the joint's as far as that metal counts, then the line's own.'''

        line = built(bore = bore)
        assert line.jointWall > line.wallThickness
        assert junctionStress(line.wallPressure, line.bore, line.jointWall, 2.0 * throatRadius, scrollWall) == pytest.approx(133.0e6)

        def reach(surface: tuple) -> tuple:

            # Distance along the line from the ball's center, and the radius there
            grid = np.stack(surface, axis = -1)[:-1] - line.path.ball
            along = (grid @ line.path.leave).mean(axis = 0)
            return along, np.linalg.norm(grid - grid.mean(axis = 0), axis = -1).mean(axis = 0)

        s = np.linspace(0.0, line.path.rise + 0.02, 200)
        wall = np.interp(s, *reach(line.shell)) - np.interp(s, *reach(line.passage))
        counted = throatRadius + scrollWall - line.jointOffset + math.sqrt((line.bore + line.jointWall) * line.jointWall)
        assert wall[s < counted] == pytest.approx(line.jointWall, rel = 5e-3)
        assert wall[s > line.thickenedTo + 2.0e-3] == pytest.approx(line.wallThickness, rel = 5e-3)
        assert wall.min() > line.wallThickness * (1.0 - 5e-3)

    def testAThickJointIsNoDeeperBehind(self):

        line = built()
        grid = np.stack(line.shell, axis = -1).reshape(-1, 3) - line.path.ball
        deepest = 0.5 * line.bore * math.cos(feedLines.ballOpening) + line.wallThickness
        assert (grid @ line.path.leave).min() == pytest.approx(-deepest, rel = 1e-6)

    def testAJointThatReachesTheGasSideIsRefused(self):

        axial = np.array([-0.4, 0.4])
        built(gasWall = (axial, np.array([0.09, 0.09])))
        with pytest.raises(VoluteGenerationError, match = 'inside the gas-side wall'):
            built(gasWall = (axial, np.array([0.103, 0.103])))

    def testThePressureAtEachFitting(self):

        inlet, outlet = built('inlet', bore = 0.06), built('outlet', bore = 0.06)
        head = 0.5 * 74.4 * (0.5 * 3.4 / (74.4 * np.pi * throatRadius**2))**2
        assert inlet.pressure == pytest.approx(12.0e6 + head - inlet.loss['head'] + inlet.loss['drop'])
        assert outlet.pressure == pytest.approx(12.0e6 + head - outlet.loss['head'] - outlet.loss['drop'])

    def testItEndsAtItsFace(self):

        for kind in ('stub', 'grayloc', 'flared', 'flange'):
            line = built(fitting = kind, stock = 1.0e-3, length = 0.12)
            assert line.path.at(line.length)[0][0] == pytest.approx(line.face)
            # The bore runs out to the printed face, the stock past the finished one
            last = np.stack(line.passage, axis = -1)[:-1, -1].mean(axis = 0)
            assert (last - line.face) @ line.direction == pytest.approx(1.0e-3)

    def testWhatItRefuses(self):

        with pytest.raises(VoluteGenerationError, match = 'into the nozzle'):
            built(turn = 135.0, length = 0.2)
        with pytest.raises(VoluteGenerationError, match = 'into its own volute'):
            # Turned right back round the axis, it comes down on the ring beside where it left
            built(lean = 0.0, turn = 180.0, clocking = 90.0, bendRatio = 1.0, length = 0.08,
                  profile = (np.array([1.0, 2.0]), np.array([0.1, 0.1])))
        with pytest.raises(InvalidInputError, match = 'all the pressure'):
            built('outlet', bore = 0.006, pressure = 2.0e6)
        with pytest.warns(UserWarning, match = 'Mach'):
            built(bore = 0.011, soundSpeed = 1300.0)

    def testTwoLinesThatMeetAreRefused(self):

        first = built()
        assert feedLines.linesClear(first, built('outlet', throatCenter = np.array([0.3, 0.0, scrollRadius]))) > 0.2
        with pytest.raises(VoluteGenerationError, match = 'into each other'):
            feedLines.linesClear(first, built('outlet', throatCenter = np.array([0.02, 0.0, scrollRadius])))

#----------------------------------------------------------------------#
# -- The configuration -- #
#----------------------------------------------------------------------#

class TestTheConfiguration:

    @pytest.mark.parametrize('changes, named', [
        (dict(inletLineFitting = 'swagelok'), 'inletLineFitting'),
        (dict(inletLineFitting = 'stub', makeInletVolute = False), 'inletLineFitting'),
        (dict(outletLineFitting = 'stub', voluteScrollType = 'cutwater'), 'voluteScrollType'),
        (dict(outletLineFitting = 'stub', outletLineSize = '32'), 'outletLineSize'),
        (dict(outletLineFitting = 'stub', outletLineTurn = 200.0), 'outletLineTurn'),
        (dict(outletLineFitting = 'stub', outletLineLength = 0.0), 'outletLineLength'),
        (dict(outletLineFitting = 'stub', outletLineBore = -0.01), 'outletLineBore'),
        (dict(lineBendRadius = 0.6), 'lineBendRadius')])
    def testWhatItRefuses(self, changes, named, tmp_path, monkeypatch):

        from NOVA import Nozzle

        monkeypatch.setattr(Nozzle, '_getOutputRoot', lambda self: str(tmp_path))
        with pytest.raises(InvalidInputError, match = named):
            Nozzle().setInputs(inputsPath = shippedConfig(**changes))

    def testAFileWithTheRetiredSealDiametersStillReads(self, tmp_path, monkeypatch):

        # The volutes once named their Grayloc seals by diameter, in inches, which nothing was built from
        from NOVA import Nozzle

        monkeypatch.setattr(Nozzle, '_getOutputRoot', lambda self: str(tmp_path))
        nozzle = Nozzle()
        nozzle.setInputs(inputsPath = shippedConfig(inletGraylocDiameter = 1.0, outletGraylocDiameter = 1.0))
        assert nozzle.inletLineFitting == 'off' and not hasattr(nozzle, 'inletGraylocDiameter')

    def testASizeWrittenAsANumberIsItsName(self, tmp_path, monkeypatch):

        from NOVA import Nozzle

        monkeypatch.setattr(Nozzle, '_getOutputRoot', lambda self: str(tmp_path))
        nozzle = Nozzle()
        nozzle.setInputs(inputsPath = shippedConfig(inletLineFitting = 'flared', inletLineSize = 32))
        assert nozzle.inletLineSize == '32' and nozzle.outletLineSize is None and nozzle.inletLineLean is None

#----------------------------------------------------------------------#
# -- On a fused part -- #
#----------------------------------------------------------------------#

@needsKernels
class TestOnAFusedPart:

    @pytest.mark.parametrize('kind, size', [('grayloc', '1/2 XS 1GR5'), ('flared', '8'), ('flange', '1/2 class 1500')])
    def testBothKernelsBuildALineOffAnAnnulus(self, kind, size, tmp_path):

        '''

        A line standing off an annulus's end face, parallel to the axis, its ball buried in the metal
        and met there by one channel. Past the face it is its wall and its fitting, less the bore.

        '''

        stock, wall, bury = 0.5e-3, 2.0e-3, 0.03
        chosen = feedLines.chooseFitting(kind, size, 11.0e-3, 1.0e5, lambda bore: wall)
        bore, outer = chosen['bore_m'], 0.5 * chosen['bore_m'] + wall
        body = feedLines.fittingOutline(chosen, bore, outer, stock)
        # Along +X in the export frame, off the face at x = 60 mm
        path = feedLines.route((-0.06 + bury, 0.0, 0.05), radial, forward, 90.0, 0.0, 0.0, 0.04, 0.02, 0.03)
        line = feedLines.FeedLine(
            side = 'outlet', kind = kind, fitting = chosen, bore = bore, wallThickness = wall, jointWall = wall, scrollBore = bore,
            scrollWall = wall, jointOffset = 0.0, thickenedTo = 0.0, path = path, length = path.length + body['length'], face = None,
            direction = path.arrive, scrollPressure = 0.0, pressure = 0.0, wallPressure = 0.0, loss = {},
            passage = feedLines.tube(path, 0.5 * bore, path.length + body['printedLength']),
            shell = feedLines.tube(path, outer, path.length + body['solidTo']), body = body, bodyOrigin = path.at(path.length)[0][0])
        grid = lambda surface: np.stack(exportFrame(*surface), axis = -1)
        loop = 1e3 * np.vstack([body['outline'], body['outline'][:1]])
        corners = [(0.0, 30.0), (60.0, 30.0), (60.0, 70.0), (0.0, 70.0), (0.0, 30.0)]
        annulus = Revolved('annulus', [(np.array([a[0], b[0]]), np.array([a[1], b[1]])) for a, b in zip(corners, corners[1:])])
        angle = np.linspace(0.0, 2.0 * np.pi, 49)
        along = np.linspace(10.0, 28.0, 6)
        channel = np.stack([np.tile(along, (49, 1)), np.tile(2.0 * np.sin(angle)[:, None], 6),
                            50.0 + np.tile(2.0 * np.cos(angle)[:, None], 6)], axis = -1)
        channel[-1] = channel[0]
        bodies = PartBodies(
            'line', [annulus, Swept('outlet line', grid(line.shell)),
                     Revolved('outlet fitting', [(loop[k:k + 2, 0], loop[k:k + 2, 1]) for k in range(len(loop) - 1)],
                              (np.array(exportFrame(*line.bodyOrigin)), np.array(exportFrame(*line.direction, scale = 1.0))))],
            [Swept('channel', channel)], copies = 1, bores = [Swept('outlet line bore', grid(line.passage), openEnds = (1,))],
            trims = [Swept(f'bolt hole {k}', grid(hole)) for k, hole in enumerate(line.boltHoles())], printing = None)
        report = fusedPart.buildPart(bodies, str(tmp_path / 'part'))
        assert report['checks']['openings'] == {'found': 1, 'expected': 1}

        # What stands outside the face, as frustums about the line's axis, less the bore
        profile = body['outline'][:-1]
        profile = np.vstack([[-(path.length - bury), outer], [0.0, outer], profile[1:-1], [body['printedLength'], profile[-2, 1]]])
        outside = revolved(profile) - 0.25 * np.pi * bore**2 * (path.length - bury + body['printedLength'])
        if body['holes']:
            through = INCH * chosen['thickness'] + stock
            outside -= body['holes']['count'] * np.pi * body['holes']['radius']**2 * through
        # Inside it, the bore with its ball, joined to the channel
        depth = 0.5 * bore * math.cos(feedLines.ballOpening)
        buried = np.pi * (0.25 * bore**2 * (bury + depth) - depth**3 / 3.0)
        channelOutside = np.pi * 2.0e-3**2 * (0.030 - depth - 0.010)
        expected = np.pi * (0.07**2 - 0.03**2) * 0.06 + outside - buried - channelOutside
        assert report['volume_mm3'] * 1e-9 == pytest.approx(expected, rel = 2e-5)

@pytest.fixture(scope = 'module')
def engine(tmp_path_factory):

    if not fusedPart.kernelsInstalled():
        pytest.skip('the cad extra is not installed')
    from testDefectGuards import runConfiguration
    from testFusedPart import ENGINE

    return runConfiguration(
        tmp_path_factory.mktemp('linedEngine'), export = True, fusedPart = True, **ENGINE, inletLineFitting = 'grayloc',
        inletLineTurn = 45.0, outletLineFitting = 'flange', outletLineTurn = 45.0)

class TestAnEngine:

    def testItsPartOpensAtItsTwoLines(self, engine):

        checks = engine.fusedPartReport['checks']
        assert checks['networks'] == {'found': 1, 'expected': 1} and checks['openings'] == {'found': 2, 'expected': 2}
        assert abs(checks['volumeDifference']['value']) < 2e-4
        # One surface where the sealed engine has two, whose characteristics come to two less for each channel: each line's end
        # takes a disk from both, and each of the flange's bolt holes is a handle
        assert checks['eulerCharacteristics']['exact'] == [-2 * engine.nChannel - 2 * 2 - 2 * engine.outletLine.fitting['holes']]

    def testNothingInsideALineNeedsSupport(self, engine):

        # Leaned to the overhang limit toward the build direction, and turned up from there
        failing = {group['body'] for group in engine.fusedPartReport['print']['groups'] if group['kind'] == 'passage'}
        assert not {'inlet line bore', 'outlet line bore'} & failing

    def testTheDatumsPlaceEachFace(self, engine):

        datums = engine.fusedPartReport['datums']
        places = {place['name']: place for place in datums['places']}
        for side, kind in (('inlet', 'grayloc'), ('outlet', 'flange')):
            line = getattr(engine, f'{side}Line')
            place = places[f'{side} {kind} face']
            # Both turn to look forward, which is into the part from datum A on the plate
            assert place['direction'] == pytest.approx([1.0, 0.0, 0.0], abs = 1e-9)
            assert place['x_mm'] == pytest.approx(datums['A']['axial_mm'] - 1e3 * line.face[0])
            assert place['radius_mm'] == pytest.approx(1e3 * np.hypot(*line.face[1:]))

    def testItsBodiesAndItsNumbersAreWritten(self, engine):

        from novaGui import analysis

        written = set(os.listdir(engine.dataFolder))
        for body in ('InletLine', 'InletLineShell', 'InletLineFitting', 'OutletLine', 'OutletLineShell', 'OutletLineFitting'):
            assert {f'guard{body}.stl', f'guard{body}.step'} <= written, body
        sections = dict(analysis.resultRows(engine)[1])
        rows = dict(sections['Feed and drain lines'])
        assert rows['Inlet line'] == f'Grayloc {engine.inletLine.size}' and rows['Outlet line'] == f'B16.5 flange {engine.outletLine.size}'
        assert len(sections['Structural margins']) == 1 + len(engine.structuralMargins)
        assert sum(margin.body.endswith('line') for margin in engine.structuralMargins) == 8
        assert engine.inletLine.pressure > engine.coolantInitialPressure
        assert engine.outletLine.pressure < engine.coolantExitPressure
