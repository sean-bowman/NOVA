# -- Tests: the Jacket Where Its Channels Open Into a Volute -- #

'''

Tests for the check across the channels' mouth: the least surface a part splits on, the ribs torn open from the scroll's bore, and the
widths of metal and coolant both are worked out on.

Parting is held to sections whose limit is a sum by hand. Tearing is held to the same mechanism written out for a round scroll on a
square climb, whose folds, areas and swept volume are found without the raster, and to the least of it over every tear. The widths are
held to a circle's own chords. The slices the check is compared with are finite elements of the fused part (`validation/partCut`).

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
from NOVA.voluteMouths import MouthSection, leastSplit, leastTear, openedRound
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

    '''The single-pass reference, with a volute at each end.'''

    return runConfiguration(tmp_path_factory.mktemp('mouths'), makeRadiativeExtension = False)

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

    def testNoOutlineRunsBackOverItself(self, engine, thicker):

        from NOVA.fusedPart import jacketSection

        for nozzle in (engine, thicker):
            loop = np.vstack([np.column_stack(piece)[:-1] for piece in jacketSection(nozzle)[1]])
            steps = np.roll(loop, -1, axis = 0) - loop
            steps = steps[np.linalg.norm(steps, axis = 1) > 1e-9]
            after = np.roll(steps, -1, axis = 0)
            turns = np.degrees(np.arccos(np.clip(np.sum(steps * after, axis = 1) / np.linalg.norm(steps, axis = 1)
                                                 / np.linalg.norm(after, axis = 1), -1.0, 1.0)))
            assert turns.max() < 150.0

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
        # The aft climb's wall stands on the gas wall at the tear already, which leaves it no room to thicken
        assert after['inlet volute', 'yield'].value == pytest.approx(before['inlet volute', 'yield'].value, abs = 0.01)

    def testAMouthUnderItsLoadIsWarnedOf(self, engine):

        harder = copy.copy(engine)
        harder.coolantInitialPressure, harder.coolantExitPressure = (3.0 * float(value) for value in (
            engine.coolantInitialPressure, engine.coolantExitPressure))
        _, summary, warning = voluteMouths.checkVoluteMouths(harder)
        assert 'least margin -' in summary and warning.count('the margin of safety is -') == 2
        assert warning.count('infillThickness') == warning.count('climbWallThickness') == 2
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

    def testTheCheckErrsToTheSafeSide(self, compared):

        ratios = {tuple(entry[key] for key in ('engine', 'side', 'heldBy', 'cured', 'clocking_deg')): entry['checked'] / entry['solved']
                  for entry in compared['slices']}
        assert len(ratios) == 22 and 0.80 < min(ratios.values()) and max(ratios.values()) < 1.03

    def testTheWeakestPlaceOfEachScrollIsCloser(self, compared):

        # The least of the slices round a scroll is what the part holds, and the least of the check's is its margin
        stretches = {}
        for entry in (one for one in compared['slices'] if not one['cured']):
            stretches.setdefault((entry['engine'], entry['side'], entry['heldBy']), []).append((entry['solved'], entry['checked']))
        assert len(stretches) == 6
        for found in stretches.values():
            solved, checked = (min(values) for values in zip(*found))
            assert 0.90 < checked / solved < 1.03

    def testTheCureIsTheSolversToo(self, compared):

        # Ribs of 2 mm and a wall of 3 under the climbs: from under its own pressure to over the factor of 1.10, by either
        cured = {entry['side']: entry for entry in compared['slices'] if entry['cured']}
        assert set(cured) == {'inlet', 'outlet'}
        for entry in cured.values():
            assert min(entry['solved'], entry['checked']) > 1.3 and entry['checked'] == pytest.approx(entry['solved'], rel = 0.02)

    def testAFinerMeshTakesLittleOffIt(self, compared):

        first = {f"{entry['engine']} {entry['side']} {entry['clocking_deg']}": entry['solved'] for entry in compared['slices']
                 if entry['heldBy'] in ('jacket', 'flange') and not entry['cured']}
        for name, sizes in compared['finer'].items():
            assert 0.95 < min(sizes.values()) / first[name] <= 1.0
