# -- Tests: the Jacket Where Its Channels Open Into a Volute -- #

'''

Tests for the check across the channels' mouth: the least surface a part splits on, the scroll's wall at its limit, the ribs torn open
from the scroll's bore or parted under it as that wall folds, and the widths of metal and coolant they are worked out on.

Parting is held to sections whose limit is a sum by hand, and the wall to a clamped strip's. Tearing and spreading are held to the same
mechanisms written out for a round scroll on a square climb, whose folds can stretch and whose swept volume is found without the raster,
and to the least of each over every tear and every place to fold. The widths are held to a circle's own chords. The slices the check is
compared with are finite elements of the fused part (`validation/partCut`).

Author: Sean Bowman

'''

import copy
import dataclasses
import json
import math
import os
import tracemalloc

import numpy as np
import pytest
from scipy.optimize import minimize

from NOVA import fusedPart, voluteMouths
from NOVA.errors import InvalidInputError
from NOVA.exports import exportFrame, voluteArrays
from NOVA.geometryTools import parallelOffset
from NOVA.voluteMouths import MouthSection, _Arch, _fromEither, _mirrored, _Surfaces, leastOpening, leastSplit, openedRound
from testDefectGuards import runConfiguration

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

#----------------------------------------------------------------------#
# -- Parting -- #
#----------------------------------------------------------------------#

CELL = 0.1      # [mm]

def bar(columns: int = 60, rows: int = 51, width: float = 2.0) -> tuple:

    '''A raster of solid metal: the cells' centers, its widths and nothing opened.'''

    axial, radial = CELL * np.arange(columns), 50.0 + CELL * np.arange(rows)
    return axial, radial, np.full((columns, rows), width), np.zeros((columns, rows))

class TestParting:

    def testASolidPartsStraightAcross(self):

        axial, radial, metal, opened = bar()
        split = leastSplit(axial, radial, metal, opened, 200.0, 10.0, 1000.0)
        # Strength times width times height, over the pull
        assert split.times == pytest.approx(200.0 * 2.0 * 5.0 / 1000.0, rel = 1e-9)
        assert np.ptp(split.path[:, 0]) == 0.0 and (split.load, split.resistance) == pytest.approx((1000.0, 2000.0))

    def testTwoWallsRoundAPressurizedBore(self):

        axial, radial, metal, opened = bar(rows = 61)
        # A square bore 3 mm tall, with 2 mm of metal under it and 1 over, and 0.1 mm of the change from one to the other
        metal[:, 20:51], opened[:, 20:51] = 0.0, 2.0
        split = leastSplit(axial, radial, metal, opened, 200.0, 10.0, 0.0)
        assert split.times == pytest.approx(200.0 * (1.95 + 0.95) / (10.0 * 3.1), rel = 1e-6)

    def testItGoesRoundWhatIsStrong(self):

        axial, radial, metal, opened = bar()
        # Weak up one column, along one row and on up another: tension over the height and shear along the way across
        strength = np.full(metal.shape, 1e5)
        strength[20, :26], strength[45, 25:], strength[20:46, 25] = 200.0, 200.0, 200.0
        split = leastSplit(axial, radial, metal, opened, strength, 10.0, 1000.0)
        assert split.times == pytest.approx(200.0 * 2.0 * (5.0 + 2.5 / math.sqrt(3.0)) / 1000.0, rel = 1e-6)

    def testNoSurfacePassesUnderWhereItStarts(self):

        axial, radial, metal, opened = bar()
        starts = np.where(np.arange(60) < 30, 0, 40)
        # Past the neck there is a millimeter to part and no pull, so the pressure on an open band does it
        opened[30:, 45:], metal[30:, 45:] = 2.0, 0.0
        split = leastSplit(axial, radial, metal, opened, 200.0, 10.0, 0.0, starts)
        assert split.path[0] == pytest.approx([split.path[0, 0], radial[40]]) and split.path[0, 0] >= axial[30]

    def testALimitRulesASectionOutOrChangesNothing(self):

        axial, radial, metal, opened = bar()
        given = (axial, radial, metal, opened, 200.0, 10.0, 1000.0)
        assert leastSplit(*given, under = 1.999) is None
        assert leastSplit(*given, under = 2.5).times == pytest.approx(leastSplit(*given).times, rel = 1e-9)

    def testWhatIsHeldBesideTheMetalAddsToIt(self):

        axial, radial, metal, opened = bar()
        load, resistance, _ = _Surfaces(axial, radial, metal, opened, 200.0, 10.0, 1000.0).least(1.0, held = 500.0)
        assert (load, resistance) == pytest.approx((1000.0, 2500.0), rel = 1e-9)

    def testNoneMayStartIsNone(self):

        assert leastSplit(*bar(), 200.0, 10.0, -np.inf) is None

    @pytest.mark.parametrize('cell', [0.2, 0.1, 0.05])
    def testCuttingTheNeckAndTheScrollAtOnceIsNoWayOfItsOwn(self, cell):

        axial, radial = -8.0 + cell * (np.arange(round(16.0 / cell)) + 0.5), 50.0 + cell * (np.arange(round(10.0 / cell)) + 0.5)
        x, r = np.meshgrid(axial, radial, indexing = 'ij')
        # A block 10 mm tall that stands 3 mm off the gas side forward of x = 0, with a bore 2 mm tall through it, and a neck under it
        bore = (np.abs(x) < 5.0) & (r > 56.0) & (r < 58.0)
        metal, opened = np.where(((x < 0.0) | (r > 53.0)) & ~bore, 2.0, 0.0), np.where(bore, 2.0, 0.0)
        gasSide, neck = axial < 0.0, round(0.6 / cell)
        starts, pull = np.where(gasSide, 0, neck), np.where(gasSide, 1000.0, 0.0)
        ring = np.array([[-5.0, 56.0], [5.0, 56.0], [5.0, 58.0], [-5.0, 58.0]])
        section = MouthSection(axial, radial, metal, opened, np.zeros(metal.shape, dtype = bool), gasSide, starts, ring, ring,
                               slice(0, len(axial)), 0.0)
        fromGas, fromNeck = (leastSplit(axial, radial, widths, opened, 200.0, 10.0, pulled, rows)
                             for widths, rows, pulled in _fromEither(section, metal, pull))
        # 8 mm of metal against the pull and the bore's pressure, and 5 mm against the pressure alone. Rows run between cells' centers
        assert fromGas.times == pytest.approx(200.0 * 2.0 * (8.0 - cell) / (1000.0 + 10.0 * 2.0 * 2.0), rel = 1e-3)
        assert fromNeck.times == pytest.approx(200.0 * 2.0 * (5.0 - 0.5 * cell) / (10.0 * 2.0 * 2.0), rel = 1e-3)
        # One surface through both the neck's root and the scroll would seem to take less, and the less the thinner the neck
        both = leastSplit(axial, radial, metal, opened, 200.0, 10.0, pull, starts)
        assert both.times < 0.8 * fromGas.times and both.path[0, 0] < 0.0 < both.path[np.argmax(both.path[:, 1] > 52.0), 0]

#----------------------------------------------------------------------#
# -- The scroll's wall -- #
#----------------------------------------------------------------------#

class TestTheWallAtItsLimit:

    '''A flat strip 40 mm long, 1 mm thick and 2 mm wide, clamped at both ends and so far from the axis that nothing resists round it.'''

    LONG, THICK, WIDE, FAR = 40.0, 1.0, 2.0, 1.0e6

    def strip(self, pressure: float) -> _Arch:

        '''From its +x end to the other, with the pressure under it.'''

        line = np.column_stack([np.linspace(0.5 * self.LONG, -0.5 * self.LONG, 401), np.full(401, self.FAR)])
        return _Arch(line - [0.0, 0.5 * self.THICK], np.full(401, self.THICK), line, 200.0, self.WIDE / self.FAR, pressure)

    def pulled(self, load: float) -> np.ndarray:

        '''A side that a load pulls off, with next to nothing to hold it but the wall.'''

        return np.array([[1.0, 0.0, 0.0, load, 1e-3]])

    def testItIsPulledApart(self):

        times, state, _, share = self.strip(0.0).most(self.pulled(100.0), 1e3)
        full = 200.0 * self.THICK * self.WIDE
        assert times == pytest.approx(full / 100.0, rel = 1e-4) and state[0] == pytest.approx(-full, rel = 1e-4)
        assert share == pytest.approx([1.0 / 100.0], rel = 1e-6)

    def testThePressureFoldsItAtItsEndsAndItsMiddle(self):

        arch = self.strip(5.0)
        times, _, turned, _ = arch.most(np.empty((0, 5)), 1e3)
        # A strip clamped at both ends gives way at 16 times its fold's strength over the square of its length
        assert times == pytest.approx(16.0 * 0.25 * 200.0 * self.THICK**2 / (5.0 * self.LONG**2), rel = 1e-3)
        assert arch.folds(turned)[:, 0] == pytest.approx([20.0, 0.0, -20.0], abs = 0.01)

    @pytest.mark.parametrize('share', [0.25, 0.5, 0.75])
    def testTensionTakesItsSquareOffAFold(self, share):

        # Pulled to a share of what tears it as the pressure folds it. The shares are ends of the chords the limit is taken as
        full, fold = 200.0 * self.THICK * self.WIDE, 0.25 * 200.0 * self.THICK**2 * self.WIDE
        pressure = 16.0 * fold * (1.0 - share**2) / (self.WIDE * self.LONG**2)
        times = self.strip(pressure).most(self.pulled(share * full), 1e3)[0]
        assert times == pytest.approx(1.0, rel = 1e-3)

    def testBetweenThemTheLimitIsTakenLow(self):

        full, fold, share = 200.0 * self.THICK * self.WIDE, 0.25 * 200.0 * self.THICK**2 * self.WIDE, 0.625
        pressure = 16.0 * fold * (1.0 - share**2) / (self.WIDE * self.LONG**2)
        assert 0.98 < self.strip(pressure).most(self.pulled(share * full), 1e3)[0] < 1.0

    def testTwoWaysAtOnceTakeLessThanEither(self):

        # One pulls the first section and the other bends it, each to its limit at the same multiple alone. Together that is k + k^2 = 1
        full, fold = 200.0 * self.THICK * self.WIDE, 0.25 * 200.0 * self.THICK**2 * self.WIDE
        pulls, bends = np.array([1.0, 0.0, 0.0, full, 1e-3]), np.array([0.0, 0.0, 1.0, fold, 1e-3])
        for way in (pulls, bends):
            assert self.strip(0.0).most(way[None], 1e3)[0] == pytest.approx(1.0, rel = 1e-4)
        times, _, _, shares = self.strip(0.0).most(np.vstack([pulls, bends]), 1e3)
        assert times == pytest.approx(0.5 * (math.sqrt(5.0) - 1.0), rel = 0.015) and np.all(shares > 0.0)

    def testTheStressRoundTheAxisHoldsItIn(self):

        # A long tube's wall carries S t / r beside what it carries bending, which is next to nothing at this length
        line = np.column_stack([np.linspace(100.0, -100.0, 2001), np.full(2001, 50.0)])
        times = _Arch(line - [0.0, 0.05], np.full(2001, 0.1), line, 200.0, 0.1, 0.4).most(np.empty((0, 5)), 1e3)[0]
        assert times == pytest.approx(200.0 * 0.1 / (0.4 * 49.95), rel = 0.002)

#----------------------------------------------------------------------#
# -- Tearing -- #
#----------------------------------------------------------------------#

FLOOR, RISE = 1.0e4, 4.0            # [mm] the climb's outer face, so far out that nothing stretches round the axis, and up to the bore
BORE, WALL, EDGE = 5.0, 1.0, 4.0    # [mm] the scroll's bore and wall, and the climb's free end past the bore's middle
BACK, PITCH, RIB = 1.0, 2.0, 0.6    # [mm] the climb's walls round the channels, and a pitch's width with the rib's share of it
CENTER = FLOOR + RISE + BORE
STRENGTH, PRESSURE = 178.0, 20.0    # [MPa]
PULL = 400.0                        # [N] on a pitch of the jacket, where the ribs part

def made(x, r, edge: float = EDGE) -> tuple:

    '''What a pitch is at each place, metal and coolant [mm]: a round scroll on a climb with a square end, its channels open to it.'''

    x, r = np.broadcast_arrays(x, r)
    away = np.hypot(x, r - CENTER)
    solid = (away >= BORE) & ((away < BORE + WALL) | ((x <= edge) & (x > -8.0) & (r < CENTER)))
    channel = solid & (x > -8.0) & (x < edge - BACK) & (r > FLOOR + BACK) & (r < CENTER - 2.0)
    return np.where(channel, RIB, PITCH * solid), np.where(channel, PITCH - RIB, PITCH * (away < BORE))

def scroll(edge: float = EDGE, **changes) -> MouthSection:

    '''The section on a raster of 0.05 mm.'''

    cell = 0.05
    axial, radial = -9.0 + cell * (np.arange(360) + 0.5), FLOOR + cell * (np.arange(320) + 0.5)
    metal, opened = made(*np.meshgrid(axial, radial, indexing = 'ij'), edge)
    turn = np.linspace(0.0, 2.0 * math.pi, 801)[:-1]
    ring = np.column_stack([np.sin(turn), -np.cos(turn)])
    return dataclasses.replace(MouthSection(
        axial, radial, metal, opened, np.zeros(metal.shape, dtype = bool), axial < -6.0, np.zeros(len(axial), dtype = int),
        [0.0, CENTER] + BORE * ring, [0.0, CENTER] + (BORE + WALL) * ring, slice(0, len(axial)), 0.0), **changes)

def cut(outline: np.ndarray, times: int) -> np.ndarray:

    '''The same outline with each of its edges cut in so many pieces.'''

    steps = np.diff(outline, axis = 0)[:, None] * (np.arange(times) / times)[None, :, None]
    return np.vstack([(outline[:-1, None] + steps).reshape(-1, 2), outline[-1:]])

def at(angle, radius: float) -> np.ndarray:

    '''Places on a circle about the scroll's middle, by the angle from its bottom toward +x.'''

    return np.stack([radius * np.sin(angle), CENTER - radius * np.cos(angle)], axis = -1)

def moving(place: np.ndarray, about: np.ndarray, turn: float, along) -> np.ndarray:

    '''The speed of a place on a body that moves by `along` at one place and turns about it, counterclockwise from +x to +r.'''

    away = place - about
    return np.asarray(along) + turn * np.stack([-away[..., 1], away[..., 0]], axis = -1)

def swept(first: float, stop: float, *motion) -> float:

    '''How fast the bore grows between two angles as its wall moves [mm^2].'''

    angles = np.linspace(first, stop, 2001)
    speed = moving(at(angles, BORE), *motion)
    return BORE * float(np.trapezoid(np.sum(speed * np.column_stack([np.sin(angles), -np.cos(angles)]), axis = 1), angles))

def folded(turn: float, stretch: float) -> float:

    '''What a fold takes over the strength and the width [mm^2]: its fibers' stretch, summed through the wall.'''

    fibers = (np.arange(400) + 0.5) / 400.0 - 0.5
    return WALL * float(np.mean(np.abs(stretch + turn * WALL * fibers)))

MIDDLE = BORE + 0.5 * WALL          # [mm] the radius of the wall's middle

def ring(folds: tuple, stretched: tuple, leaves: np.ndarray, spin: float) -> tuple:

    '''

    The scroll's wall between a side that moves and one that stands, folded at three angles from its bottom [rad] and stretched by so
    much at each. The side that moves does so by `leaves` at the first fold and turns by `spin`.

    Returns:
    --------
    tuple
        What the folds take over the strength [mm^3] and how fast the bore grows along the two arcs [mm^3].

    '''

    A, Q, B = at(np.array(folds), MIDDLE)
    first, middle, last = (stretch * np.array([math.cos(angle), math.sin(angle)]) for stretch, angle in zip(stretched, folds))
    # Going round from the side that moves to the one that stands, what the two arcs' turns have to make up
    start = leaves + first
    one, two = np.array([-(Q - A)[1], (Q - A)[0]]), np.array([-(B - Q)[1], (B - Q)[0]])
    turns = np.linalg.solve(np.column_stack([one, two]), -(start + middle + last))
    then = moving(Q, A, turns[0], start) + middle
    takes = sum(folded(turn, stretch) for turn, stretch in zip((turns[0] - spin, turns[1] - turns[0], -turns[1]), stretched))
    return PITCH * takes, PITCH * (swept(folds[0], folds[1], A, turns[0], start) + swept(folds[1], folds[2], Q, turns[1], then))

CORNER, BEHIND = math.asin(EDGE / (BORE + WALL)), 1.5 * math.pi    # [rad] where the wall leaves the climb and where it is back on it

def torn(place: float, height: float, hinge: float, folds: tuple, stretched: tuple, edge: float = EDGE) -> float:

    '''

    What the loads could be multiplied by for one tear, by hand: up the column `place`, `height` deep, about a hinge at `hinge`, with the
    scroll's wall folded where it leaves the climb and at two more angles.

    '''

    top, corner = np.array([place, CENTER - math.sqrt(BORE**2 - place**2)]), math.asin(edge / (BORE + WALL))
    H = np.array([hinge, top[1] - height])
    takes, grows = ring((corner, *folds), stretched, moving(at(corner, MIDDLE), H, -1.0 / height, [0.0, 0.0]), -1.0 / height)
    down, row = np.linspace(0.0, 1.0, 2001), np.linspace(place, edge, 2001)
    (ribs, wet), (left, under) = made(place, H[1] + height * down * 0.99999, edge), made(row, H[1], edge)
    metal = height * np.trapezoid(ribs * np.hypot(down, abs(hinge - place) / height / math.sqrt(3.0)), down)
    metal += np.trapezoid(left * np.abs(row - hinge), row) / height + takes
    pushed = height * np.trapezoid(wet * down, down) + np.trapezoid(under * (hinge - row), row) / height + grows
    pushed += PITCH * swept(math.asin(place / BORE), corner, H, -1.0 / height, [0.0, 0.0])
    return STRENGTH * metal / (PRESSURE * pushed) if pushed > 0.0 else 1e3

def folding(times, tried: tuple, stretches: tuple = (0.1, 0.1, 0.1)):

    '''The least of a mechanism over where the wall folds and how far it stretches there, from a few starts.'''

    def least(given) -> float:

        folds = given[:-3]
        if not CORNER < folds[0] or folds[-1] > BEHIND or np.any(np.diff(folds) < 0.1):
            return 1e3
        return times(tuple(folds), tuple(given[-3:]))

    found = [minimize(least, (*start, *stretches), method = 'Nelder-Mead', options = {'maxiter': 3000, 'maxfev': 3000}) for start in tried]
    return min(found, key = lambda one: one.fun)

class TestTearing:

    strength = np.full((360, 320), STRENGTH)

    def least(self, section: MouthSection, **changes):

        return leastOpening(section, self.strength, PRESSURE, 0.0, ways = ('tearing',), **changes)

    @pytest.fixture(scope = 'class')
    def tear(self):

        return self.least(scroll())

    @pytest.mark.parametrize('edge', [EDGE, -0.5])
    def testItIsTheMechanismWorkedByHand(self, edge):

        # The second climb ends short of the scroll's middle, so the wall comes free of it under the bore
        tear = self.least(scroll(edge = edge))
        hinge, foot, top = tear.path
        found = folding(lambda folds, stretched: torn(foot[0], top[1] - foot[1], hinge[0], folds, stretched, edge),
                        ((2.5, 4.7), (2.0, 4.0), (3.0, 4.5)))
        assert tear.way == 'tearing' and foot[0] < edge and tear.times == pytest.approx(found.fun, rel = 0.015)
        # It folds where the hand's does. The last of the hand's three can be idle
        angles = (np.arctan2(tear.folds[:, 0], CENTER - tear.folds[:, 1]) + 0.5) % (2.0 * math.pi) - 0.5
        hand = [math.asin(edge / (BORE + WALL)), *found.x[:2]]
        assert len(angles) >= 2 and angles == pytest.approx(hand[:len(angles)], abs = 0.25)

    def testNoOtherTearTakesLess(self, tear):

        hinge, foot, top = tear.path

        def times(given) -> float:

            place, height, about = given[:3]
            if not (abs(place) < 0.5 * BORE and 0.2 < height < CENTER - math.sqrt(BORE**2 - place**2) - FLOOR and place <= about < EDGE
                    and 1.0 < given[3] < given[4] - 0.1 < BEHIND - 0.1):
                return 1e3
            return torn(place, height, about, tuple(given[3:5]), tuple(given[5:]))

        near = (foot[0], top[1] - foot[1], hinge[0], 2.5, 4.6, 0.1, 0.1, 0.1)
        least = min(minimize(times, start, method = 'Nelder-Mead', options = {'maxiter': 6000, 'maxfev': 6000}).fun for start in (
            near, (0.0, 2.0, 1.5, *near[3:]), (1.5, 2.5, 2.5, *near[3:])))
        assert tear.times == pytest.approx(least, rel = 0.015)

    def testAWallThatOnlyFoldsTakesMore(self, tear):

        # Folds that cannot stretch, the way a wall with no tension in it goes
        hinge, foot, top = tear.path
        rigid = folding(lambda folds, stretched: torn(foot[0], top[1] - foot[1], hinge[0], folds, (0.0, 0.0, 0.0)), ((2.5, 4.7), (2.0, 4.0)))
        assert 1.05 < rigid.fun / tear.times < 1.3

    def testItScalesWithTheStrengthAndThePressure(self, tear):

        again = leastOpening(scroll(), 2.0 * self.strength, 0.5 * PRESSURE, 0.0, ways = ('tearing',))
        assert again.times == pytest.approx(4.0 * tear.times, rel = 1e-6)

    def testItReadsEitherWayRound(self, tear):

        turned = self.least(_mirrored(scroll()))
        assert turned.times == pytest.approx(tear.times, rel = 1e-9)
        assert turned.path * [-1.0, 1.0] == pytest.approx(tear.path, abs = 1e-9) and turned.folds * [-1.0, 1.0] == pytest.approx(tear.folds)

    def testNothingSwingsWhereTheWallRunsOn(self):

        assert self.least(scroll(gasSide = np.ones(360, dtype = bool))) is None

    def testAFlangeAgainstTheClimbHoldsIt(self, tear):

        plain = scroll()
        x, r = np.meshgrid(plain.axial, plain.radial, indexing = 'ij')
        ring = (x >= EDGE) & (r < FLOOR + 3.5) & (plain.metal == 0.0)
        found = self.least(scroll(metal = np.where(ring, PITCH, plain.metal), flange = ring))
        assert found is None or found.times > 1.1 * tear.times
        # One that stands clear of it changes nothing
        ring = (x >= EDGE + 1.0) & (r < FLOOR + 1.0)
        assert self.least(scroll(metal = np.where(ring, PITCH, plain.metal), flange = ring)).times == pytest.approx(tear.times, rel = 1e-9)

    def testTheOutlinesPointsDoNotSetIt(self):

        # A shell with a skirt, whose corners stand far apart, and a bore of 24 sides
        turn = np.linspace(0.0, 2.0 * math.pi, 25)
        bore = np.column_stack([BORE * np.sin(turn), CENTER - BORE * np.cos(turn)])
        shell = np.array([[-7.0, 3.8], [4.2, 3.8], [6.4, 7.0], [6.4, 12.0], [2.0, 15.4], [-3.0, 15.4], [-7.0, 12.0], [-7.0, 3.8]]) + [0.0, FLOOR]
        few, many = (self.least(scroll(bore = cut(bore, times), shell = cut(shell, times))).times for times in (1, 40))
        assert few == pytest.approx(many, rel = 2e-3)

#----------------------------------------------------------------------#
# -- Spreading -- #
#----------------------------------------------------------------------#

def clamped(place: float, folds: tuple, stretched: tuple) -> float:

    '''

    What the loads could be multiplied by for one way to spread, by hand: the ribs parted straight up at `place`, and the scroll's wall
    folded at three angles from its bottom [rad], as the +x side moves off by one.

    '''

    takes, grows = ring(folds, stretched, np.array([1.0, 0.0]), 0.0)
    rows = np.linspace(FLOOR, CENTER - math.sqrt(BORE**2 - place**2), 2001)
    metal, wet = made(place, rows - 1e-9)
    pushed = PULL / PRESSURE + np.trapezoid(wet, rows) + PITCH * swept(math.asin(place / BORE), folds[0], np.zeros(2), 0.0, [1.0, 0.0]) + grows
    return STRENGTH * (np.trapezoid(metal, rows) + takes) / (PRESSURE * pushed) if pushed > 0.0 else 1e3

class TestSpreading:

    strength = np.full((360, 320), STRENGTH)

    def under(self, **changes) -> MouthSection:

        '''The scroll, with every surface up through the ribs under it and none round the climb's free end.'''

        return scroll(starts = np.where(np.abs(scroll().axial) < 0.5 * BORE, 0, 319), **changes)

    def least(self, section: MouthSection, **changes):

        return leastOpening(section, self.strength, PRESSURE, PULL, ways = ('spreading',), **changes)

    @pytest.fixture(scope = 'class')
    def spread(self):

        return self.least(self.under())

    def testNoOtherWayToSpreadTakesLess(self, spread):

        place = float(spread.path[-1, 0])
        least = folding(lambda folds, stretched: clamped(place, folds, stretched), ((1.0, 3.0, 4.5), (1.5, 2.5, 4.0), (0.8, 2.0, 4.6)))
        # The raster starts half a cell into the wall, which is 1.3 percent of the metal there
        assert spread.way == 'spreading' and np.ptp(spread.path[:, 0]) < 0.11 and spread.times == pytest.approx(least.fun, rel = 0.02)

    def testItScalesWithTheStrengthAndThePressure(self, spread):

        again = leastOpening(self.under(), 2.0 * self.strength, 0.5 * PRESSURE, 0.5 * PULL, ways = ('spreading',))
        assert again.times == pytest.approx(4.0 * spread.times, rel = 1e-6)

    def testItReadsEitherWayRound(self, spread):

        assert self.least(_mirrored(self.under())).times == pytest.approx(spread.times, rel = 1e-9)

    def testALimitRulesItOutOrChangesNothing(self, spread):

        assert self.least(self.under(), under = 0.99 * spread.times) is None
        assert self.least(self.under(), under = 1.2 * spread.times).times == pytest.approx(spread.times, rel = 1e-3)

    def testAWallThatBurstsFirstIsNotTheMouths(self):

        # With no pull on the jacket the ribs outlast the wall, which gives way to the pressure as a tube does
        assert leastOpening(self.under(), self.strength, PRESSURE, 0.0, ways = ('spreading',)) is None

    def testAJacketThatPushesBackStillSpreads(self):

        # Pushed together hard enough, the loads on the ribs alone work against their parting, and the scroll's wall pulls them apart
        weak = np.where(np.arange(320) * 0.05 < 3.5, 0.2, 1.0) * self.strength
        eased, pushed = (leastOpening(self.under(), weak, PRESSURE, pull, ways = ('spreading',)) for pull in (-120.0, -160.0))
        assert pushed.way == 'spreading' and pushed.times > 1.2 * eased.times and len(pushed.path) > 1

    def testAScrollHeldAtItsCrownDoesNotFold(self):

        plain = scroll()
        x, r = np.meshgrid(plain.axial, plain.radial, indexing = 'ij')
        assert self.least(self.under(metal = np.where((np.abs(x) < 2.0) & (r > CENTER + BORE), PITCH, plain.metal))) is None

class TestBothAtOnce:

    @pytest.mark.parametrize('ribs, way', [(1.0, 'tearing'), (1.4, 'tearing'), (1.6, 'spreading')])
    def testAPartGoesTheWayThatTakesLess(self, ribs, way):

        # Stronger metal under the bore is harder to tear than to part
        section, below = scroll(), np.arange(320) * 0.05 < 3.5
        field = np.where(below[None, :], ribs * STRENGTH, STRENGTH) * np.ones((360, 1))
        both, *alone = (leastOpening(section, field, PRESSURE, 0.0, ways = ways)
                        for ways in (('tearing', 'spreading'), ('tearing',), ('spreading',)))
        least = min(one.times for one in alone)
        assert both.way == way and 0.98 * least < both.times < 1.001 * least

#----------------------------------------------------------------------#
# -- What a pitch is made of -- #
#----------------------------------------------------------------------#

def tube(radius: float, bore: float, clocking: float = 0.0, stations: int = 9) -> np.ndarray:

    '''A round passage along the axis at `radius` from it [mm].'''

    turn = np.linspace(0.0, 2.0 * math.pi, 361)
    x = np.linspace(-5.0, 5.0, stations)
    out, across = radius + bore * np.cos(turn), bore * np.sin(turn)
    c, s = math.cos(clocking), math.sin(clocking)
    y, z = across * c + out * s, out * c - across * s
    return np.stack([np.tile(x, (len(turn), 1)), np.tile(y[:, None], (1, stations)), np.tile(z[:, None], (1, stations))], axis = -1)

class TestTheWidthsRoundTheAxis:

    axial, radial = np.arange(-2.0, 2.05, 0.1), np.arange(47.0, 53.05, 0.1)

    def chord(self, radius: float, bore: float) -> np.ndarray:

        '''The angle a circle of `bore` centered at `radius` takes of each circle round the axis.'''

        cosine = (self.radial**2 + radius**2 - bore**2) / (2.0 * self.radial * radius)
        return 2.0 * np.arccos(np.clip(cosine, -1.0, 1.0))

    @pytest.mark.parametrize('clocking', [0.0, 0.05, math.pi / 30.0, 2.0])
    def testARoundPassageOpensItsChords(self, clocking):

        opened = openedRound([tube(50.0, 2.0, clocking)], 30, self.axial, self.radial)
        expected = self.chord(50.0, 2.0)
        inside = np.abs(self.radial - 50.0) < 1.9
        assert np.allclose(opened[:, inside], expected[inside], rtol = 2e-3)
        assert np.all(opened[:, np.abs(self.radial - 50.0) > 2.01] == 0.0)

    def testWherePassagesOverlapTheyCountOnce(self):

        alone = openedRound([tube(50.0, 2.0)], 30, self.axial, self.radial)
        assert np.allclose(openedRound([tube(50.0, 2.0), tube(50.0, 1.5)], 30, self.axial, self.radial), alone)
        apart = openedRound([tube(50.0, 2.0), tube(50.0, 1.5, 0.1)], 30, self.axial, self.radial)
        assert np.allclose(apart, alone + openedRound([tube(50.0, 1.5)], 30, self.axial, self.radial), atol = 1e-9)

    def testNoneIsNothing(self):

        assert not openedRound([], 30, self.axial, self.radial).any()

    def testAPassageIsTheSameTakenAFewCellsAtATime(self, monkeypatch):

        whole = openedRound([tube(50.0, 2.0, 0.05)], 30, self.axial, self.radial)
        monkeypatch.setattr(voluteMouths, 'atOnce', 40)
        assert np.array_equal(openedRound([tube(50.0, 2.0, 0.05)], 30, self.axial, self.radial), whole)

    def testAWideFinelyDrawnPassageTakesNoMoreMemory(self):

        # 30 mm across with 360 points round it, on cells of 0.1 mm: its pieces reach ten million cells between them
        axial, radial = np.arange(-4.95, 5.0, 0.1), np.arange(284.05, 316.0, 0.1)
        tracemalloc.start()
        try:
            opened = openedRound([tube(300.0, 15.0)], 60, axial, radial)
            peak = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
        assert opened[:, np.abs(radial - 300.0) < 14.0].all() and peak < 4e8

#----------------------------------------------------------------------#
# -- On an engine -- #
#----------------------------------------------------------------------#

@pytest.fixture(scope = 'module')
def engine(tmp_path_factory):

    '''The single-pass reference with ribs and climbs a hot wall thick, and a volute at each end.'''

    return runConfiguration(tmp_path_factory.mktemp('mouths'), makeRadiativeExtension = False, infillThickness = 1.0e-3,
                            climbWallThickness = None)

def mouths(nozzle) -> dict:

    return {(margin.body, margin.mode): margin for margin in nozzle.structuralMargins if margin.model == 'mouthMargins'}

def reshrouded(nozzle, climbWallThickness: float | None):

    '''The same jacket and scrolls with another wall under the climbs.'''

    again = copy.copy(nozzle)
    again.climbWallThickness = climbWallThickness
    again.structuralMargins = list(nozzle.structuralMargins)
    again.generateRegenVolutes()
    return again

class TestOnAnEngine:

    @pytest.fixture(scope = 'class')
    def thicker(self, engine):

        return reshrouded(engine, 3.0 * engine.hotWallThickness)

    @pytest.fixture(scope = 'class')
    def heavy(self, engine):

        '''The same engine in a shell of 14 mm, which is more than either climb turns in.'''

        again = copy.copy(engine)
        again.shellThicknessTrimmed = np.full(len(engine.xRegenNozzleTrimmed), 14.0e-3)
        again.xNozzleShell, again.rNozzleShell = parallelOffset(engine.xRegenNozzleTrimmed, engine.rRegenNozzleTrimmed,
            engine.hotWallThickness + engine.channelDepthTrimmed + again.shellThicknessTrimmed)
        return reshrouded(again, engine.climbWallThickness)

    def testARunCarriesBothMouths(self, engine):

        found = mouths(engine)
        assert set(found) == {(f'{side} volute', mode) for side in ('inlet', 'outlet') for mode in ('yield', 'ultimate')}
        for margin in found.values():
            assert margin.stress > 0.0 and margin.factor == (1.10 if margin.mode == 'yield' else 1.5)

    def testVolutesBuiltAgainDropTheOldMouths(self, thicker):

        # The flanges may move with them, so the check waits for the run to ask for it
        assert mouths(thicker) == {}
        thicker.checkVoluteMouths()
        assert len(mouths(thicker)) == 4

    def testNoOutlineRunsBackOverItself(self, engine, thicker, heavy):

        from NOVA.fusedPart import jacketSection

        for nozzle in (engine, thicker, heavy):
            loop = np.vstack([np.column_stack(piece)[:-1] for piece in jacketSection(nozzle)[1]])
            steps = np.roll(loop, -1, axis = 0) - loop
            steps = steps[np.linalg.norm(steps, axis = 1) > 1e-9]
            after = np.roll(steps, -1, axis = 0)
            turns = np.degrees(np.arccos(np.clip(np.sum(steps * after, axis = 1) / np.linalg.norm(steps, axis = 1)
                                                 / np.linalg.norm(after, axis = 1), -1.0, 1.0)))
            assert turns.max() < 150.0

    def testAShellThickerThanTheClimbTurnsInStaysAheadOfTheJacket(self, heavy):

        for side, end in (('inlet', -1), ('outlet', 0)):
            inner, _, outer, face = (np.column_stack(piece) for piece in getattr(heavy, f'{side}ShroudOutline'))
            depth = face[0] - face[1]
            square = np.array([-depth[1], depth[0]]) / np.linalg.norm(depth)
            square *= np.sign(square @ (inner[-1] - inner[0]))
            assert np.linalg.norm(depth) > 14.0e-3 and np.array_equal(outer[-1], face[0])
            # The cap leans by as much as the climb's last direction does
            assert np.min((outer - face[0]) @ square) > -5.0e-5
            # The shell and the channel together never thin to less than the turn's own radius
            assert np.min(np.linalg.norm(outer[:, None] - inner[None], axis = 2)) > 9.0e-3

    def testAHeavyShellOnlyHoldsMoreOfTheScrollsWall(self, engine, heavy):

        heavy.checkVoluteMouths()
        for (body, mode), margin in mouths(engine).items():
            gained = mouths(heavy)[body, mode].value - margin.value
            # The aft climb's shell buries its scroll's wall 50 degrees round from the bottom, and the forward one's no farther than a thin one
            assert -0.005 < gained < (0.15 if body == 'inlet volute' else 0.005)

    @pytest.mark.parametrize('side', ['inlet', 'outlet'])
    def testTheWallUnderTheClimbThickens(self, engine, thicker, side):

        plain, thick = (getattr(nozzle, f'{side}ShroudOutline') for nozzle in (engine, thicker))
        hot = engine.hotWallThickness
        # The outer line and the jacket's end stay, and the inner one stands off by what was asked for past half the climb
        assert np.allclose(np.column_stack(plain[2]), np.column_stack(thick[2]), atol = 1e-12)
        assert np.allclose(np.column_stack(plain[3]), np.column_stack(thick[3]), atol = 1e-12)
        between = np.linalg.norm(np.column_stack(plain[0]) - np.column_stack(thick[0]), axis = 1)
        assert between[0] == 0.0 and between[-40:] == pytest.approx(np.full(40, 2.0 * hot), rel = 0.01)

    def testTheHotWallsOwnThicknessIsTheDefault(self, engine):

        same = reshrouded(engine, engine.hotWallThickness)
        for side in ('inlet', 'outlet'):
            for one, other in zip(getattr(engine, f'{side}ShroudOutline'), getattr(same, f'{side}ShroudOutline')):
                assert np.array_equal(np.column_stack(one), np.column_stack(other))

    def testAThickerClimbRaisesTheMargin(self, engine, thicker):

        thicker.checkVoluteMouths()
        before, after = mouths(engine), mouths(thicker)
        assert after['outlet volute', 'yield'].value > before['outlet volute', 'yield'].value + 0.1
        assert after['inlet volute', 'yield'].value > before['inlet volute', 'yield'].value + 0.1

    @pytest.mark.parametrize('side', ['inlet', 'outlet'])
    def testNeitherTheOutlinesPointsNorTheCellsSetTheMargin(self, engine, side, monkeypatch):

        sections = voluteMouths.mouthSections(engine, side, 2)
        margins = voluteMouths.mouthMargins(engine, side, sections)[0]
        finer = [dataclasses.replace(section, bore = cut(section.bore, 16), shell = cut(section.shell, 16)) for section in sections]
        for margin, again in zip(margins, voluteMouths.mouthMargins(engine, side, finer)[0]):
            assert again.value == pytest.approx(margin.value, abs = 0.003)
        monkeypatch.setattr(voluteMouths, 'cellsThroughWall', 8)
        for margin, again in zip(margins, voluteMouths.mouthMargins(engine, side, voluteMouths.mouthSections(engine, side, 2))[0]):
            assert again.value == pytest.approx(margin.value, abs = 0.02)

    @pytest.mark.parametrize('side', ['inlet', 'outlet'])
    def testTheSectionHoldsAllTheMetalUnderTheScroll(self, engine, side):

        # The hot wall goes on inward past the scroll, and a raster that started higher would cut it off
        jacket = -1e3 * np.asarray(engine.xRegenNozzleTrimmed)
        for section in voluteMouths.mouthSections(engine, side, 2):
            # The scroll's larger sections reach past the jacket's end, where a smaller one leaves its columns empty
            along = (section.axial > jacket.min()) & (section.axial < jacket.max())
            assert section.metal[along].any(axis = 1).all()
            assert not section.metal[:, 0].any() and not section.metal[:, -1].any()

    def testTheLowestOfAnOutlineIsFoundBetweenItsCorners(self):

        square = np.array([(0.0, 10.0), (100.0, 60.0), (100.0, 90.0), (0.0, 90.0)])
        assert voluteMouths._lowest(square, 20.0, 40.0) == pytest.approx(20.0)
        assert voluteMouths._lowest(square, -10.0, 40.0) == pytest.approx(10.0)
        assert voluteMouths._lowest(square, 200.0, 300.0) == math.inf

    @pytest.mark.parametrize('side', ['inlet', 'outlet'])
    def testTheJacketIsReadOnTheCurveThroughItsStations(self, engine, side, monkeypatch):

        '''The scroll on a jacket whose outside is a sine, with stations 10 mm apart over its crest: the metal beside the scroll is as
        thick as the sine, which stands 0.8 mm off the straight line between those two.'''

        jacket = -1e3 * np.asarray(engine.xRegenNozzleTrimmed)
        low, high, inside = jacket.min(), jacket.max(), 0.9e3 * float(np.min(engine.rRegenNozzleTrimmed))
        shell = np.stack(exportFrame(*voluteArrays(engine, f'{side.capitalize()}VoluteShell')))
        middle = float(np.hypot(shell[1], shell[2]).max()) - 12.0
        # The crest is in the longer stretch of the section the scroll leaves free
        plain = voluteMouths.mouthSections(engine, side, 1)[0]
        crest = float(np.mean(max((max(low, plain.axial[0]), plain.shell[:, 0].min()),
                                  (plain.shell[:, 0].max(), min(high, plain.axial[-1])), key = np.diff)))
        stations = np.r_[crest - np.arange(5.0, 600.0, 2.5)[::-1], crest + np.arange(5.0, 600.0, 2.5)]
        stations = np.r_[low, stations[(stations > low + 1.0) & (stations < high - 1.0)], high]

        def outside(axial: np.ndarray) -> np.ndarray:

            return middle + 6.0 * np.cos(2.0 * math.pi * (axial - crest) / 60.0)

        gasSide = (np.array([high, low]), np.array([inside, inside]))
        pieces = [gasSide, (np.array([low, low]), np.array([inside, outside(low)])), (stations, outside(stations)),
                  (np.array([high, high]), np.array([outside(high), inside]))]
        monkeypatch.setattr(fusedPart, 'jacketSection', lambda nozzle: (pieces, pieces, {}))
        monkeypatch.setattr(fusedPart, 'pitchPassages', lambda nozzle: [])
        section = voluteMouths.mouthSections(engine, side, 1)[0]
        cell = section.axial[1] - section.axial[0]
        beside = (section.axial < section.shell[:, 0].min() - cell) | (section.axial > section.shell[:, 0].max() + cell)
        beside &= (section.axial > low + cell) & (section.axial < high - cell)
        thick = (section.metal / (2.0 * math.pi / engine.nChannel * section.radial)).sum(axis = 1)[beside] * cell
        axial = section.axial[beside]
        chords = np.interp(axial, stations, outside(stations))
        assert beside.sum() > 20 and np.abs(chords - outside(axial)).max() > 0.7
        # To the raster, whose cells the two faces fall between
        assert np.abs(thick - (outside(axial) - inside)).max() < cell

    def testAMouthUnderItsLoadIsWarnedOf(self, engine):

        harder = copy.copy(engine)
        harder.coolantInitialPressure, harder.coolantExitPressure = (3.0 * float(value) for value in (
            engine.coolantInitialPressure, engine.coolantExitPressure))
        _, summary, warning = voluteMouths.checkVoluteMouths(harder)
        assert 'least margin -' in summary and warning.count('the margin of safety is -') == 2
        assert warning.count('infillThickness') == warning.count('climbWallThickness') == warning.count('voluteFOS') == 2
        assert 'extensionFlange' in warning and 'injectorFlange' in warning

    def testAThinnerClimbThanTheHotWallIsRefused(self, tmp_path):

        with pytest.raises(InvalidInputError, match = 'climbWallThickness'):
            runConfiguration(tmp_path, climbWallThickness = 1.0e-4)

#----------------------------------------------------------------------#
# -- Against finite elements -- #
#----------------------------------------------------------------------#

class TestAgainstTheSlices:

    @pytest.fixture(scope = 'class')
    def compared(self):

        with open(os.path.join(repositoryRoot, 'validation', 'partCut', 'results', 'mouths.json'), encoding = 'utf-8') as handle:
            return json.load(handle)

    def testTheCheckStandsNearTheSolver(self, compared):

        ratios = {tuple(entry[key] for key in ('engine', 'side', 'heldBy', 'inputs', 'clocking_deg')): entry['checked'] / entry['solved']
                  for entry in compared['slices']}
        assert len(ratios) == 28 and 0.745 < min(ratios.values()) and max(ratios.values()) < 1.0
        # What resists the shipped outlet with no flange is nearly half its scroll's fold, with the pressure's tension in it
        bare = [ratio for key, ratio in ratios.items() if key[:3] == ('NOVANozzle', 'outlet', 'neck')]
        assert len(bare) == 3 and min(bare) > 0.965

    def testTheWeakestPlaceOfEachScroll(self, compared):

        # The least of the slices round a scroll is what the part holds, and the least of the check's is its margin
        stretches = {}
        for entry in compared['slices']:
            stretches.setdefault((entry['engine'], entry['side'], entry['heldBy'], entry['inputs']), []).append(entry)
        assert len(stretches) == 10
        for found in stretches.values():
            solved, checked = (min(found, key = lambda entry: entry[key]) for key in ('solved', 'checked'))
            # A rib cannot draw in along the cut as it parts, so it resists more than the plain tension the check counts
            least = 0.80 if checked['way'] == 'spreading' else 0.82
            assert least < checked['checked'] / solved['solved'] < 1.0

    def testEveryEngineAsItShipsHoldsByTheSolverToo(self, compared):

        # The yield factor of safety is 1.10. With ribs and climbs of 1 mm both examples' mouths give way under their own pressure
        shipped = [entry for entry in compared['slices'] if entry['inputs'] == 'example']
        assert {(entry['engine'], entry['side']) for entry in shipped} == {
            ('novaSinglePass', 'inlet'), ('novaSinglePass', 'outlet'), ('methaloxBooster', 'outlet'), ('NOVANozzle', 'outlet')}
        assert min(entry['solved'] for entry in shipped) > 1.4 and min(entry['checked'] for entry in shipped) > 1.18
        thin = [entry for entry in compared['slices'] if entry['inputs'] == 'thin' and entry['clocking_deg'] == 30]
        assert len(thin) == 4 and max(entry['solved'] for entry in thin) < 1.0

    @pytest.mark.parametrize('name', ['novaSinglePass', 'methaloxBooster'])
    def testTheExamplesCarryTheInputsTheirSlicesWereDrawnWith(self, name):

        with open(os.path.join(repositoryRoot, 'src', 'NOVA', 'assets', 'examples', f'{name}.json'), encoding = 'utf-8') as handle:
            config = json.load(handle)
        inputs = ('infillThickness', 'ribSizing', 'ribMargin', 'climbWallThickness', 'voluteFOS', 'shellThickness', 'shellSizing', 'shellMargin')
        assert tuple(config.get(key) for key in inputs) == {
            'novaSinglePass': (2.0e-3, None, None, 3.0e-3, 1.75, 2.0e-3, 'sized', 0.02),
            'methaloxBooster': (1.0e-3, 'sized', 1.3, 3.0e-3, 2.5, 2.0e-3, 'sized', 0.05)}[name]

    def testAFinerMeshTakesLittleOffIt(self, compared):

        first = {f"{entry['engine']} {entry['side']} {entry['clocking_deg']}{', thicker' if entry['inputs'] == 'thicker' else ''}":
                 entry['solved'] for entry in compared['slices']
                 if (entry['heldBy'], entry['inputs']) in (('jacket', 'thin'), ('flange', 'thin'), ('neck', 'thicker'))}
        assert len(compared['finer']) == 3
        for name, sizes in compared['finer'].items():
            assert 0.95 < min(sizes.values()) / first[name] <= 1.0
