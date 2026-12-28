# -- Tests: the Jacket Where Its Channels Open Into a Volute -- #

'''

Tests for the check across the channels' mouth: the least surface a part splits on, the ribs torn open from the scroll's bore, the ribs
parted under a scroll that folds open, and the widths of metal and coolant all three are worked out on.

Parting is held to sections whose limit is a sum by hand. Tearing and spreading are held to the same mechanisms written out for a round
scroll on a square climb, whose folds, areas and swept volume are found without the raster, and to the least of each over every tear and
every three folds. The widths are held to a circle's own chords. The slices the check is compared with are finite elements of the fused
part (`validation/partCut`).

Author: Sean Bowman

'''

import copy
import dataclasses
import json
import math
import os

import numpy as np
import pytest
from scipy.optimize import minimize

from NOVA import voluteMouths
from NOVA.errors import InvalidInputError
from NOVA.geometryTools import parallelOffset
from NOVA.voluteMouths import MouthSection, _fromEither, leastSplit, leastSpread, leastTear, openedRound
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
        split = leastSplit(axial, radial, metal, opened, 200.0, 10.0, 1000.0, held = 500.0)
        assert (split.times, split.resistance) == pytest.approx((2.5, 2500.0), rel = 1e-9)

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
# -- Tearing -- #
#----------------------------------------------------------------------#

FLOOR, RISE = 1.0e4, 4.0            # [mm] the climb's outer face, so far out that nothing stretches round the axis, and up to the bore
BORE, WALL, EDGE = 5.0, 1.0, 4.0    # [mm] the scroll's bore and wall, and the climb's free end past the bore's middle
BACK, PITCH, RIB = 1.0, 2.0, 0.6    # [mm] the climb's walls round the channels, and a pitch's width with the rib's share of it
CENTER = FLOOR + RISE + BORE
STRENGTH, PRESSURE = 178.0, 20.0    # [MPa]

def made(x, r) -> tuple:

    '''What a pitch is at each place, metal and coolant [mm]: a round scroll on a climb with a square end, its channels open to it.'''

    x, r = np.broadcast_arrays(x, r)
    away = np.hypot(x, r - CENTER)
    solid = (away >= BORE) & ((away < BORE + WALL) | ((x <= EDGE) & (x > -8.0) & (r < CENTER)))
    channel = solid & (x > -8.0) & (x < EDGE - BACK) & (r > FLOOR + BACK) & (r < CENTER - 2.0)
    return np.where(channel, RIB, PITCH * solid), np.where(channel, PITCH - RIB, PITCH * (away < BORE))

def scroll(**changes) -> MouthSection:

    '''The section on a raster of 0.05 mm.'''

    cell = 0.05
    axial, radial = -9.0 + cell * (np.arange(360) + 0.5), FLOOR + cell * (np.arange(320) + 0.5)
    metal, opened = made(*np.meshgrid(axial, radial, indexing = 'ij'))
    turn = np.linspace(0.0, 2.0 * math.pi, 801)[:-1]
    ring = np.column_stack([np.sin(turn), -np.cos(turn)])
    return dataclasses.replace(MouthSection(
        axial, radial, metal, opened, np.zeros(metal.shape, dtype = bool), axial < -6.0, np.zeros(len(axial), dtype = int),
        [0.0, CENTER] + BORE * ring, [0.0, CENTER] + (BORE + WALL) * ring, slice(0, len(axial)), 0.0), **changes)

def cut(outline: np.ndarray, times: int) -> np.ndarray:

    '''The same outline with each of its edges cut in so many pieces.'''

    steps = np.diff(outline, axis = 0)[:, None] * (np.arange(times) / times)[None, :, None]
    return np.vstack([(outline[:-1, None] + steps).reshape(-1, 2), outline[-1:]])

def worked(place: float, height: float, hinge: float) -> float:

    '''

    What the loads could be multiplied by for one tear, by hand: up the column `place`, `height` deep, about a hinge at `hinge`.

    '''

    top = np.array([place, CENTER - math.sqrt(BORE**2 - place**2)])
    H = np.array([hinge, top[1] - height])
    # The climb's end meets the scroll's outer face at J, and the line from the hinge through J meets the wall's middle again at Q
    middle, angle = BORE + 0.5 * WALL, math.asin(EDGE / (BORE + WALL))
    J = np.array([middle * math.sin(angle), CENTER - middle * math.cos(angle)])
    along = (J - H) / np.linalg.norm(J - H)
    Q = J - 2.0 * along @ (J - [0.0, CENTER]) * along
    swing = np.linalg.norm(J - H) / np.linalg.norm(Q - J) / height
    down, row = np.linspace(0.0, 1.0, 4001), np.linspace(place, EDGE, 4001)
    (torn, wet), (left, under) = made(place, H[1] + height * down * 0.99999), made(row, H[1])
    metal = height * np.trapezoid(torn * np.hypot(down, abs(hinge - place) / height / math.sqrt(3.0)), down)
    metal += np.trapezoid(left * np.abs(row - hinge), row) / height + PITCH * 0.25 * WALL**2 * (2.0 * swing + 1.0 / height)
    pushed = height * np.trapezoid(wet * down, down) + np.trapezoid(under * (hinge - row), row) / height
    # What the bore grows by as its two parts turn, from the area inside it before and after a small turn
    small, last = 1e-6, math.atan2(Q[0], CENTER - Q[1]) % (2.0 * math.pi)

    def swept(first: float, stop: float, about: np.ndarray, turn: float) -> np.ndarray:

        places = np.linspace(first, stop, 4001)
        away = np.column_stack([BORE * np.sin(places), CENTER - BORE * np.cos(places)]) - about
        return about + away @ np.array([[math.cos(turn), -math.sin(turn)], [math.sin(turn), math.cos(turn)]])

    def area(turn: float) -> float:

        # The climb's half opens the tear by one at its top, and the arc turns the other way about Q. Both ends are where they were
        end = [BORE * math.sin(last), CENTER - BORE * math.cos(last)]
        loop = np.vstack([[[0.0, CENTER], top], swept(math.asin(place / BORE), angle, H, turn / height),
                          swept(angle, last, Q, -turn * swing), [end]]) - [0.0, CENTER]
        return 0.5 * float(np.sum(loop[:, 0] * np.roll(loop[:, 1], -1) - np.roll(loop[:, 0], -1) * loop[:, 1]))

    pushed += PITCH * (area(small) - area(-small)) / (2.0 * small)
    return STRENGTH * metal / (PRESSURE * pushed)

class TestTearing:

    @pytest.fixture(scope = 'class')
    def torn(self):

        return leastTear(scroll(), np.full((360, 320), STRENGTH), PRESSURE)

    def testItIsTheMechanismWorkedByHand(self, torn):

        hinge, foot, top, _, _ = torn.path
        assert torn.times == pytest.approx(worked(foot[0], top[1] - foot[1], hinge[0]), rel = 0.015)

    def testNoOtherTearTakesLess(self, torn):

        def times(given) -> float:

            place, height, about = given
            if not (abs(place) < 0.5 * BORE and 0.2 < height < CENTER - math.sqrt(BORE**2 - place**2) - FLOOR and place <= about < EDGE):
                return 1e3
            return worked(place, height, about)

        least = min((minimize(times, start, method = 'Nelder-Mead') for start in ((-1.0, 3.0, 3.0), (0.0, 2.0, 1.5), (1.5, 2.5, 2.5))),
                    key = lambda found: found.fun)
        assert torn.times == pytest.approx(least.fun, rel = 0.015)

    def testItScalesWithTheStrengthAndThePressure(self, torn):

        again = leastTear(scroll(), np.full((360, 320), 2.0 * STRENGTH), 0.5 * PRESSURE)
        assert again.times == pytest.approx(4.0 * torn.times, rel = 1e-9)

    def testItReadsEitherWayRound(self, torn):

        plain = scroll()
        flipped = scroll(axial = -plain.axial[::-1], metal = plain.metal[::-1], opened = plain.opened[::-1], flange = plain.flange[::-1],
                         gasSide = plain.gasSide[::-1], starts = plain.starts[::-1], bore = plain.bore * [-1.0, 1.0],
                         shell = plain.shell * [-1.0, 1.0])
        turned = leastTear(flipped, np.full((360, 320), STRENGTH), PRESSURE)
        assert turned.times == pytest.approx(torn.times, rel = 1e-3) and turned.path[:, 0] == pytest.approx(-torn.path[:, 0], abs = 0.2)

    def testNothingSwingsWhereTheWallRunsOn(self):

        assert leastTear(scroll(gasSide = np.ones(360, dtype = bool)), np.full((360, 320), STRENGTH), PRESSURE) is None

    def testAFlangeAgainstTheClimbHoldsIt(self, torn):

        plain = scroll()
        x, r = np.meshgrid(plain.axial, plain.radial, indexing = 'ij')
        ring = (x >= EDGE) & (r < FLOOR + 3.5) & (plain.metal == 0.0)
        held = scroll(metal = np.where(ring, PITCH, plain.metal), flange = ring)
        found = leastTear(held, np.full((360, 320), STRENGTH), PRESSURE)
        assert found is None or found.times > 1.2 * torn.times
        # One that stands clear of it changes nothing
        ring = (x >= EDGE + 1.0) & (r < FLOOR + 1.0)
        clear = scroll(metal = np.where(ring, PITCH, plain.metal), flange = ring)
        assert leastTear(clear, np.full((360, 320), STRENGTH), PRESSURE).times == pytest.approx(torn.times, rel = 1e-9)

    def testTheOutlinesPointsDoNotSetIt(self):

        # A shell with a skirt, whose corners stand far apart, and a bore of 24 sides
        turn = np.linspace(0.0, 2.0 * math.pi, 25)
        bore = np.column_stack([BORE * np.sin(turn), CENTER - BORE * np.cos(turn)])
        shell = np.array([[-7.0, 3.8], [4.2, 3.8], [6.4, 7.0], [6.4, 12.0], [2.0, 15.4], [-3.0, 15.4], [-7.0, 12.0], [-7.0, 3.8]]) + [0.0, FLOOR]
        strength = np.full((360, 320), STRENGTH)
        few, many = (leastTear(scroll(bore = cut(bore, times), shell = cut(shell, times)), strength, PRESSURE).times for times in (1, 40))
        assert few == pytest.approx(many, rel = 2e-3)

#----------------------------------------------------------------------#
# -- Spreading -- #
#----------------------------------------------------------------------#

def clamped(place: float, folds: tuple) -> float:

    '''

    What the loads could be multiplied by for one way to spread, by hand: the ribs parted straight up at `place`, and the ring of the
    scroll's wall folded at three angles from its bottom [rad].

    The +x side is moved by a small length, the middle fold is put where it is as far from both others as it was, and the pressure's
    work is the change in the area inside the bore.

    '''

    small, middle = 1e-5, BORE + 0.5 * WALL

    def at(angles, radius: float) -> np.ndarray:

        return np.column_stack([radius * np.sin(angles), -radius * np.cos(angles)])

    A, Q, B = at(np.array(folds), middle)

    def moved(by: float) -> tuple:

        '''Where Q goes, and what each arc turns by.'''

        across = B - A - [by, 0.0]
        apart, one, two = np.linalg.norm(across), np.linalg.norm(Q - A), np.linalg.norm(Q - B)
        along = (apart**2 + one**2 - two**2) / (2.0 * apart)
        out, unit = math.sqrt(one**2 - along**2), across / apart
        side = math.copysign(1.0, np.cross(B - A, Q - A))
        there = A + [by, 0.0] + along * unit + side * out * np.array([-unit[1], unit[0]])
        angles = [np.angle(complex(*(after)) / complex(*(before))) for after, before in (
            (there - A - [by, 0.0], Q - A), (there - B, Q - B))]
        return there, angles

    def area(by: float) -> float:

        there, (first, second) = moved(by)
        bottom = math.asin(place / BORE) + np.array([0.0, 2.0 * math.pi])
        arcs = [at(np.linspace(*ends, 2001), BORE) for ends in zip((bottom[0], *folds), (*folds, bottom[1]))]
        turn = [np.array([[math.cos(angle), math.sin(angle)], [-math.sin(angle), math.cos(angle)]]) for angle in (first, second)]
        loop = np.vstack([arcs[0] + [by, 0.0], (arcs[1] - Q) @ turn[0] + there, (arcs[2] - Q) @ turn[1] + there, arcs[3]])
        return 0.5 * float(np.sum(loop[:, 0] * np.roll(loop[:, 1], -1) - np.roll(loop[:, 0], -1) * loop[:, 1]))

    first, second = (angle / small for angle in moved(small)[1])
    rows = np.linspace(FLOOR, CENTER - math.sqrt(BORE**2 - place**2), 4001)
    metal, wet = made(place, rows - 1e-9)
    resists = np.trapezoid(metal, rows) + PITCH * 0.25 * WALL**2 * (abs(first) + abs(first - second) + abs(second))
    pushed = np.trapezoid(wet, rows) + PITCH * (area(small) - area(-small)) / (2.0 * small)
    return STRENGTH * resists / (PRESSURE * pushed)

class TestSpreading:

    strength = np.full((360, 320), STRENGTH)

    def under(self, **changes) -> MouthSection:

        '''The scroll, with every surface up through the ribs under it and none round the climb's free end.'''

        return scroll(starts = np.where(np.abs(scroll().axial) < 0.5 * BORE, 0, 319), **changes)

    @pytest.fixture(scope = 'class')
    def spread(self):

        return leastSpread(self.under(), self.strength, PRESSURE, np.zeros(360))

    def testItIsTheMechanismWorkedByHand(self, spread):

        folds = np.arctan2(spread.folds[:, 0], CENTER - spread.folds[:, 1]) % (2.0 * math.pi)
        assert spread.way == 'spreading' and np.all(np.diff(folds) > 0.0) and np.ptp(spread.path[:, 0]) < 0.11
        # The raster starts half a cell into the wall, which is 1.3 percent of the metal there
        assert spread.times == pytest.approx(clamped(float(spread.path[-1, 0]), tuple(folds)), rel = 0.02)

    def testNoOtherFoldsTakeLess(self, spread):

        corner, back = math.asin(EDGE / (BORE + WALL)), 1.5 * math.pi

        def times(given) -> float:

            place, *folds = given
            if abs(place) > 0.4 * BORE or not corner < folds[0] < folds[1] - 0.1 < folds[2] - 0.2 < back - 0.2:
                return 1e3
            found = clamped(place, tuple(folds))
            return found if found > 0.0 else 1e3

        least = min((minimize(times, start, method = 'Nelder-Mead', options = {'maxiter': 600}) for start in (
            (0.0, 1.0, 3.0, 4.5), (0.0, 1.5, 2.5, 4.0), (1.0, 0.8, 2.0, 4.6))), key = lambda found: found.fun)
        assert spread.times == pytest.approx(least.fun, rel = 0.02)

    def testItScalesWithTheStrengthAndThePressure(self, spread):

        again = leastSpread(self.under(), 2.0 * self.strength, 0.5 * PRESSURE, np.zeros(360))
        assert again.times == pytest.approx(4.0 * spread.times, rel = 1e-6)

    def testItReadsEitherWayRound(self, spread):

        plain = scroll()
        flipped = self.under(axial = -plain.axial[::-1], metal = plain.metal[::-1], opened = plain.opened[::-1], flange = plain.flange[::-1],
                         gasSide = plain.gasSide[::-1], bore = plain.bore * [-1.0, 1.0], shell = plain.shell * [-1.0, 1.0])
        assert leastSpread(flipped, self.strength, PRESSURE, np.zeros(360)).times == pytest.approx(spread.times, rel = 0.01)

    def testALimitRulesItOutOrChangesNothing(self, spread):

        given = (self.under(), self.strength, PRESSURE, np.zeros(360))
        assert leastSpread(*given, under = 0.99 * spread.times) is None
        assert leastSpread(*given, under = 1.2 * spread.times).times == pytest.approx(spread.times, rel = 1e-6)

    def testAScrollHeldAtItsCrownDoesNotFold(self):

        plain = scroll()
        x, r = np.meshgrid(plain.axial, plain.radial, indexing = 'ij')
        held = self.under(metal = np.where((np.abs(x) < 2.0) & (r > CENTER + BORE), PITCH, plain.metal))
        assert leastSpread(held, self.strength, PRESSURE, np.zeros(360)) is None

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

    def testTheMouthsMarginsDoNotReadTheShell(self, engine, heavy):

        heavy.checkVoluteMouths()
        for name, margin in mouths(engine).items():
            assert mouths(heavy)[name].value == pytest.approx(margin.value, abs = 0.02)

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
        # The aft climb's wall stands on the gas wall at the tear already, which leaves it little room to thicken
        assert 0.0 <= after['inlet volute', 'yield'].value - before['inlet volute', 'yield'].value < 0.05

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
        assert len(ratios) == 28 and 0.79 < min(ratios.values()) and max(ratios.values()) < 1.08
        # The fold of a wall that also carries the pressure's tension is counted too strong, which shows where nothing else outweighs it
        assert {key[:3] for key, ratio in ratios.items() if ratio > 1.0} == {('NOVANozzle', 'outlet', 'neck')}

    def testTheWeakestPlaceOfEachScroll(self, compared):

        # The least of the slices round a scroll is what the part holds, and the least of the check's is its margin
        stretches = {}
        for entry in compared['slices']:
            stretches.setdefault((entry['engine'], entry['side'], entry['heldBy'], entry['inputs']), []).append(entry)
        assert len(stretches) == 10
        for found in stretches.values():
            solved, checked = (min(found, key = lambda entry: entry[key]) for key in ('solved', 'checked'))
            # Ribs that part cannot draw in along the cut, which resists more than the plain tension the check counts
            least = 0.82 if checked['way'] == 'spreading' else 0.87
            assert least < checked['checked'] / solved['solved'] < 1.08

    def testEveryEngineAsItShipsHoldsByTheSolverToo(self, compared):

        # The yield factor of safety is 1.10. With ribs and climbs of 1 mm both examples' mouths give way under their own pressure
        shipped = [entry for entry in compared['slices'] if entry['inputs'] == 'example']
        assert {(entry['engine'], entry['side']) for entry in shipped} == {
            ('novaSinglePass', 'inlet'), ('novaSinglePass', 'outlet'), ('methaloxBooster', 'outlet'), ('NOVANozzle', 'outlet')}
        assert min(entry['solved'] for entry in shipped) > 1.3 and min(entry['checked'] for entry in shipped) > 1.2
        thin = [entry for entry in compared['slices'] if entry['inputs'] == 'thin' and entry['clocking_deg'] == 30]
        assert len(thin) == 4 and max(entry['solved'] for entry in thin) < 1.0

    @pytest.mark.parametrize('name', ['novaSinglePass', 'methaloxBooster'])
    def testTheExamplesCarryTheInputsTheirSlicesWereDrawnWith(self, name):

        with open(os.path.join(repositoryRoot, 'src', 'NOVA', 'assets', 'examples', f'{name}.json'), encoding = 'utf-8') as handle:
            config = json.load(handle)
        inputs = ('infillThickness', 'ribSizing', 'ribMargin', 'climbWallThickness', 'voluteFOS', 'shellThickness', 'shellSizing', 'shellMargin')
        assert tuple(config.get(key) for key in inputs) == {
            'novaSinglePass': (2.0e-3, None, None, 3.0e-3, 1.5, 2.0e-3, 'sized', 0.02),
            'methaloxBooster': (1.0e-3, 'sized', 1.3, 3.0e-3, 2.5, 2.0e-3, 'sized', 0.05)}[name]

    def testAFinerMeshTakesLittleOffIt(self, compared):

        first = {f"{entry['engine']} {entry['side']} {entry['clocking_deg']}{', thicker' if entry['inputs'] == 'thicker' else ''}":
                 entry['solved'] for entry in compared['slices']
                 if (entry['heldBy'], entry['inputs']) in (('jacket', 'thin'), ('flange', 'thin'), ('neck', 'thicker'))}
        assert len(compared['finer']) == 3
        for name, sizes in compared['finer'].items():
            assert 0.95 < min(sizes.values()) / first[name] <= 1.0
