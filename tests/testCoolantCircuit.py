'''

Tests for the multi-pass coolant circuits in coolantCircuit.py.

The two passes are each the single-pass sizing march; what is held here is the coupling: the
passes' spans and counts, the return bends between them, the heat they take on together, the rib
heat one hands the other, and the accelerated outer iteration that solves them, against the plain
one.

Author: Sean Bowman

'''

import copy

import numpy as np
import pytest

from NOVA.channelGeometry import ChannelGeometryInputs
from NOVA.coolantCircuit import _Accelerator, passCounts, passStations, solveCoolantCircuit
from NOVA.errors import InvalidInputError
from NOVA.fluidProperties import fluidProps
from NOVA.regenThermal import RegenThermalContext, ribExchangeConductance

class TestTheCounts:

    def testEachDownChannelHasAnUpChannelToTurnInto(self):

        assert passCounts(60) == (60, 60, 2.0, 2.0)

    def testAJacketOfOneChannelIsRefused(self):

        with pytest.raises(InvalidInputError):
            passCounts(1)

class TestTheSpans:

    x = np.linspace(-0.2, 0.6, 81)
    r = 0.05 + np.where(x < 0.0, 0.5 * x**2, 0.25 * x)

    def testTwoPassesRunTheWholeJacket(self):

        down, up = passStations('twoPass', self.x, self.r, None)
        assert np.array_equal(down, up) and len(up) == 81

    def testAOneAndAHalfPassStartsDownAtItsInlet(self):

        down, up = passStations('oneAndHalfPass', self.x, self.r, None, inletAreaRatio = 3.0)
        throatRadius = self.r.min()
        assert (self.r[down[0]] / throatRadius)**2 >= 3.0 > (self.r[down[0] - 1] / throatRadius)**2
        assert down[-1] == 80 and len(up) == 81

    def testAnInletPastTheJacketIsRefused(self):

        with pytest.raises(InvalidInputError):
            passStations('oneAndHalfPass', self.x, self.r, None, inletAreaRatio = 50.0)

class TestTheRibConductance:

    def testItIsThreeResistancesInSeries(self):

        conductance = ribExchangeConductance(2.0e4, 3.0e4, 1.0e-4, 2.0e-4, 1.0e-3, 300.0)
        expected = 1.0 / (1.0 / (2.0e4 * 1.0e-4) + 1.0e-3 / (300.0 * 1.5e-4) + 1.0 / (3.0e4 * 2.0e-4))
        assert conductance == pytest.approx(expected, rel = 1e-14)

    def testItIsTheSameFromEitherSide(self):

        assert ribExchangeConductance(2.0e4, 3.0e4, 1.0e-4, 2.0e-4, 1.0e-3, 300.0) == pytest.approx(
            ribExchangeConductance(3.0e4, 2.0e4, 2.0e-4, 1.0e-4, 1.0e-3, 300.0), rel = 1e-14)

    def testNoFaceOrNoCoolantExchangesNothing(self):

        assert ribExchangeConductance(0.0, 3.0e4, 1.0e-4, 1.0e-4, 1.0e-3, 300.0) == 0.0
        assert ribExchangeConductance(2.0e4, 3.0e4, 0.0, 1.0e-4, 1.0e-3, 300.0) == 0.0

# -- Solved circuits on the reference jacket -- #

@pytest.fixture(scope = 'module')
def jacket(tmp_path_factory):

    from testDefectGuards import runConfiguration

    nozzle = runConfiguration(tmp_path_factory.mktemp('circuitBase'), regenTruncationType = 'er',
                              regenTruncationValue = 10.0, makeRadiativeExtension = False,
                              makeInletVolute = False, makeOutletVolute = False, filmCooling = False,
                              numCrossSections = 30, nChannel = 30)
    geometry = ChannelGeometryInputs(numCrossSections = 30, numCSPointsChannel = 24,
                                     nChannel = nozzle.nChannel, channelType = 'circle',
                                     hotWallThickness = nozzle.hotWallThickness,
                                     infillThickness = nozzle.infillThickness)
    thermal = RegenThermalContext(material = nozzle.material)
    return nozzle, copy.deepcopy(nozzle.channelSizingSolution), geometry, thermal

@pytest.fixture(scope = 'module')
def twoPass(jacket):

    _, base, geometry, thermal = jacket
    return solveCoolantCircuit(copy.deepcopy(base), geometry, thermal, 'twoPass', material = 'GRCop-42')

@pytest.fixture(scope = 'module')
def twoPassPlain(jacket):

    _, base, geometry, thermal = jacket
    return solveCoolantCircuit(copy.deepcopy(base), geometry, thermal, 'twoPass', material = 'GRCop-42',
                               accelerate = False)

@pytest.fixture(scope = 'module')
def twoPassApart(jacket):

    _, base, geometry, thermal = jacket
    return solveCoolantCircuit(copy.deepcopy(base), geometry, thermal, 'twoPass', material = 'GRCop-42',
                               ribExchange = False)

def coolantEnthalpy(coolant, temperature, pressure):

    return float(np.atleast_1d(fluidProps(coolant, 'TP', 'H', temperature, pressure))[0])

class TestTheLaidOutChannels:

    def testASinglePassLeavesTheInfillBetweenLeaningChannels(self, jacket):

        nozzle, *_ = jacket
        x, r, wrap = (np.asarray(values) for values in (nozzle.xChannelCenterline2D, nozzle.rChannelCenterline2D, nozzle.wrapAngles))
        # A station's lean is the turn round the axis that reaches it over the length along the wall
        cosine = np.cos(np.arctan2(r[1:] * np.abs(np.diff(wrap)), np.hypot(np.diff(x), np.diff(r))))
        rib = 2.0 * np.pi * r[1:] / nozzle.nChannel * cosine - 2.0 * np.asarray(nozzle.channelRadius)[1:]
        leaning = cosine < 0.995
        assert np.count_nonzero(leaning) > 5
        assert rib[leaning] == pytest.approx(np.full(np.count_nonzero(leaning), nozzle.infillThickness), rel = 0.06)

    def testTwoPassesAreSolvedStraightAsTheyAreBuilt(self, twoPass):

        for entry in (twoPass.down, twoPass.up):
            assert np.all(entry.state.dcrData['helixPath'] == 0.0)

class TestATwoPassJacket:

    def testTheFlowSplitsInTheRatioAskedFor(self, twoPass, jacket):

        _, base, _, _ = jacket
        assert twoPass.down.channelMassFlow * twoPass.down.channelCount == pytest.approx(base.coolantMassFlow, rel = 1e-14)
        assert twoPass.up.channelMassFlow * twoPass.up.channelCount == pytest.approx(base.coolantMassFlow, rel = 1e-14)

    def testTheTurnaroundIsChargedOnce(self, twoPass):

        down, up = twoPass.down.state, twoPass.up.state
        assert float(up.coolantInitialPressure) == pytest.approx(
            float(down.coolantExitPressure) - twoPass.turnaround.pressureDrop, rel = 1e-14)

    def testTheTurnKeepsTheCoolantsEnthalpy(self, twoPass, jacket):

        _, base, _, _ = jacket
        down, up = twoPass.down.state, twoPass.up.state
        before = coolantEnthalpy(base.coolant, float(down.coolantExitTemperature), float(down.coolantExitPressure))
        after = coolantEnthalpy(base.coolant, float(up.coolantInitialTemperature), float(up.coolantInitialPressure))
        assert after == pytest.approx(before, rel = 1e-6)

    def testTheCoolantTakesOnWhatTheWallPasses(self, twoPass, jacket):

        _, base, _, _ = jacket
        down, up = twoPass.down, twoPass.up
        wallHeat = (down.channelCount * np.sum(down.results['heatTransfer'])
                    + up.channelCount * np.sum(up.results['heatTransfer']))
        rise = base.coolantMassFlow * (
            coolantEnthalpy(base.coolant, twoPass.coolantExitTemperature, twoPass.coolantExitPressure)
            - coolantEnthalpy(base.coolant, float(base.coolantInitialTemperature), float(base.coolantInitialPressure)))
        downRib, upRib = twoPass.ribHeatBalance()
        assert rise == pytest.approx(wallHeat + downRib + upRib, rel = 2e-3)

    def testTheHeatFluxIsTheFilms(self, twoPass):

        # Side by side each channel has its share of the wall and not the share its own pass would leave it alone. The
        # gas works against the hot face's mean.
        for one in (twoPass.up, twoPass.down):
            results = {name: np.asarray(one.results[name], dtype = float)
                       for name in ('heatFlux', 'exhaustConvectiveHeatTransferCoef', 'drivingTemperature', 'meanWallTemperature')}
            film = results['exhaustConvectiveHeatTransferCoef'] * (results['drivingTemperature'] - results['meanWallTemperature'])
            assert results['heatFlux'] == pytest.approx(film, rel = 1e-3)

    def testTheRibHeatOnePassGainsTheOtherLoses(self, twoPass):

        downRib, upRib = twoPass.ribHeatBalance()
        assert abs(downRib) > 0.0
        assert downRib + upRib == pytest.approx(0.0, abs = 0.02 * abs(downRib))

    def testWithoutTheRibThePassesExchangeNothing(self, twoPassApart):

        downRib, upRib = twoPassApart.ribHeatBalance()
        assert downRib == 0.0 and upRib == 0.0
        assert twoPassApart.iterations == 1

    def testTheDownPassWarmsTowardTheTurnAndTheUpPassTowardTheInjector(self, twoPass):

        downTemperature = np.asarray(twoPass.down.results['temperature'])
        upTemperature = np.asarray(twoPass.up.results['temperature'])
        assert int(np.argmax(downTemperature)) == len(downTemperature) - 1
        assert int(np.argmax(upTemperature)) == 0

# -- The accelerated outer iteration -- #

def _upPass(temperature, coefficient = 2.0e4, radius = 1.0e-3) -> dict:

    '''An up pass as the down pass reads it, three stations of each field.'''

    return {'temperature': np.full(3, float(temperature)), 'coefficient': np.full(3, float(coefficient)),
            'radius': np.full(3, float(radius))}

class TestTheAccelerator:

    def testOnASteadyRatioOneStepAfterThePlainOneLandsOnTheFixedPoint(self):

        # G(x) = ratio x + (1 - ratio) settled at every station and in every field: the first pass
        # has no down pass to read, the second takes the plain step, and the third is exact
        settled = {'temperature': np.array([300.0, 250.0, 200.0]),
                   'coefficient': np.array([2.0e4, 3.0e4, 4.0e4]),
                   'radius':      np.array([1.0e-3, 1.2e-3, 1.5e-3])}
        ratio = 0.52

        def solveUp(fedIn):
            return {name: ratio * fedIn[name] + (1.0 - ratio) * settled[name] for name in fedIn}

        for accelerate in (True, False):
            accelerator = _Accelerator(accelerate)
            first = accelerator.next(None, solveUp({name: 0.5 * value for name, value in settled.items()}))
            second = accelerator.next(first, solveUp(first))
            third = accelerator.next(second, solveUp(second))
            for name, value in settled.items():
                assert np.allclose(second[name], solveUp(first)[name], rtol = 1e-15)
                assert np.allclose(third[name], value, rtol = 1e-12) == accelerate

    @staticmethod
    def primed() -> tuple:

        '''An accelerator past its first two passes, 100 K then 110 K, and the profile it fed on.'''

        accelerator = _Accelerator(True)
        first = accelerator.next(None, _upPass(100.0))
        return accelerator, accelerator.next(first, _upPass(110.0))

    def testAGrowingResidualOrAStepPastZeroTakesThePlainStep(self):

        accelerator, fedIn = self.primed()
        grown = _upPass(130.0)
        assert accelerator.next(fedIn, grown) is grown

        # The coolant halves its change a pass and settles at 120 K; a radius falling as far as
        # this one would cross zero on the same step
        accelerator, fedIn = self.primed()
        assert accelerator.next(fedIn, _upPass(115.0))['temperature'] == pytest.approx(np.full(3, 120.0))
        accelerator, fedIn = self.primed()
        shrunk = _upPass(115.0, radius = 0.2e-3)
        assert accelerator.next(fedIn, shrunk) is shrunk

def testTheAcceleratedAndThePlainIterationSettleTogether(twoPass, twoPassPlain):

    '''The accelerated outer iteration takes no more passes and settles within the tolerance of the plain one.'''

    assert twoPass.iterations <= twoPassPlain.iterations
    for accelerated, plain in ((twoPass.down, twoPassPlain.down), (twoPass.up, twoPassPlain.up)):
        for name in ('temperature', 'wallTemperature'):
            assert np.max(np.abs(np.asarray(accelerated.results[name]) - np.asarray(plain.results[name]))) < 0.05

# -- A one-and-a-half-pass jacket through the whole build -- #

ONEANDAHALF = dict(regenTruncationType = 'er', regenTruncationValue = 10.0, makeRadiativeExtension = False,
                   makeInletVolute = False, makeOutletVolute = True, filmCooling = False,
                   numCrossSections = 30, nChannel = 48, coolantCircuit = 'oneAndHalfPass',
                   coolantInletAreaRatio = 3.0)

@pytest.fixture(scope = 'module')
def oneAndAHalf(tmp_path_factory):

    from testDefectGuards import runConfiguration

    return runConfiguration(tmp_path_factory.mktemp('oneAndAHalf'), **ONEANDAHALF)

class TestAOneAndAHalfPassJacket:

    def testTheDownPassStartsAtTheInletManifold(self, oneAndAHalf):

        circuit = oneAndAHalf.coolantCircuitSolution
        xWall = np.asarray(oneAndAHalf.channelSizingSolution.xRegenNozzleTrimmed)
        assert circuit.down.stations[0] > int(np.argmin(oneAndAHalf.channelSizingSolution.rRegenNozzleTrimmed))
        assert circuit.down.stations[-1] == len(xWall) - 1 and len(circuit.up.stations) == len(xWall)

    def testTheJacketReportsTheUpPassItDraws(self, oneAndAHalf):

        circuit = oneAndAHalf.coolantCircuitSolution
        assert oneAndAHalf.coolantExitTemperature == pytest.approx(circuit.coolantExitTemperature, rel = 1e-14)
        assert np.allclose(oneAndAHalf.channelThermalResults['temperature'], circuit.up.results['temperature'])

    def testForwardOfTheInletTheUpChannelsHaveThePitchToThemselves(self, oneAndAHalf):

        circuit = oneAndAHalf.coolantCircuitSolution
        pitch = np.asarray(circuit.up.state.pitchChannelCount)
        assert np.all(pitch[:circuit.down.stations[0]] == 48) and np.all(pitch[circuit.down.stations] == 96)

class TestTheCircuitRefusals:

    def testAnUnequalFamilyRatioIsRefused(self, tmp_path):

        from testDefectGuards import runConfiguration

        with pytest.raises(InvalidInputError, match = 'equal in number'):
            runConfiguration(tmp_path, **{**ONEANDAHALF, 'passChannelRatio': 0.5})

    def testRectangularPassesAreRefused(self, tmp_path):

        from testDefectGuards import runConfiguration

        with pytest.raises(InvalidInputError, match = 'alternate circular'):
            runConfiguration(tmp_path, **{**ONEANDAHALF, 'channelType': 'rectangular', 'nChannel': 160})

class TestTheMultiPassGeometry:

    def testTheDownFamilySitsOneSlotFromTheUpChannel(self, oneAndAHalf):

        circuit = oneAndAHalf.coolantCircuitSolution
        slot = 2.0 * np.pi / (circuit.up.channelCount + circuit.down.channelCount)
        angle = np.arctan2(oneAndAHalf.zChannelDown, oneAndAHalf.yChannelDown).mean()
        assert angle == pytest.approx(slot, rel = 1e-2)
        # The family starts at the inlet manifold's station and runs to where the return bend starts
        from NOVA.geometryTools import parallelOffset
        state = circuit.down.state
        xCenter, _ = parallelOffset(np.asarray(state.xRegenNozzleTrimmed), np.asarray(state.rRegenNozzleTrimmed),
                                    oneAndAHalf.hotWallThickness + np.asarray(state.channelRadius))
        assert np.mean(oneAndAHalf.xChannelDown[:-1, 0]) == pytest.approx(xCenter[0], abs = 1e-9)
        assert oneAndAHalf.xChannelDown.shape[1] <= len(circuit.down.stations)

    def testTheShellClosesInTheLargerFamily(self, oneAndAHalf):

        circuit = oneAndAHalf.coolantCircuitSolution
        up = np.asarray(circuit.up.state.channelRadius)
        larger = up.copy()
        larger[circuit.down.stations] = np.maximum(up[circuit.down.stations], np.asarray(circuit.down.state.channelRadius))
        depth = np.hypot(np.asarray(oneAndAHalf.xNozzleShell) - oneAndAHalf.xRegenNozzleTrimmed,
                         np.asarray(oneAndAHalf.rNozzleShell) - oneAndAHalf.rRegenNozzleTrimmed)
        assert depth == pytest.approx(oneAndAHalf.hotWallThickness + 2.0 * larger + np.asarray(oneAndAHalf.shellThicknessTrimmed), rel = 1e-9)

    def testTheReturnBendJoinsEachFamilyOnItsLastSection(self, oneAndAHalf):

        bend = np.stack([oneAndAHalf.xReturnBend, oneAndAHalf.yReturnBend, oneAndAHalf.zReturnBend], axis = -1)
        up = np.stack([oneAndAHalf.xChannel[:, -1], oneAndAHalf.yChannel[:, -1], oneAndAHalf.zChannel[:, -1]], axis = -1)
        down = np.stack([oneAndAHalf.xChannelDown[:, -1], oneAndAHalf.yChannelDown[:, -1],
                         oneAndAHalf.zChannelDown[:, -1]], axis = -1)
        assert np.array_equal(bend[:, 0], up)
        assert np.array_equal(bend[:, -1], down) or np.array_equal(bend[:, -1], down[::-1])

    def testBothFamiliesEndTheBendsReachShortOfTheAftFace(self, oneAndAHalf):

        circuit = oneAndAHalf.coolantCircuitSolution
        xWall = np.asarray(circuit.down.state.xRegenNozzleTrimmed)
        rWall = np.asarray(circuit.down.state.rRegenNozzleTrimmed)
        arc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(xWall), np.diff(rWall)))])
        dense = np.linspace(0.0, arc[-1], 200001)
        wall = np.column_stack([np.interp(dense, arc, xWall), np.interp(dense, arc, rWall)])
        for x, y, z in ((oneAndAHalf.xChannel, oneAndAHalf.yChannel, oneAndAHalf.zChannel),
                        (oneAndAHalf.xChannelDown, oneAndAHalf.yChannelDown, oneAndAHalf.zChannelDown)):
            # Where the last section's center stands off the wall, along the wall
            center = np.array([np.mean(x[:-1, -1]), np.hypot(np.mean(y[:-1, -1]), np.mean(z[:-1, -1]))])
            foot = dense[np.argmin(np.linalg.norm(wall - center, axis = 1))]
            assert arc[-1] - foot == pytest.approx(circuit.turnaround.reach, abs = 1e-4)

    def testTheBendStaysInsideTheJacketsAftFace(self, oneAndAHalf):

        circuit = oneAndAHalf.coolantCircuitSolution
        xWall = np.asarray(circuit.down.state.xRegenNozzleTrimmed)
        rWall = np.asarray(circuit.down.state.rRegenNozzleTrimmed)
        # The aft face is the wall's last normal line; every point of the bend lies forward of it by
        # at least the end wall
        tangent = np.array([xWall[-1] - xWall[-2], rWall[-1] - rWall[-2]])
        tangent /= np.linalg.norm(tangent)
        points = np.column_stack([oneAndAHalf.xReturnBend.ravel(),
                                  np.hypot(oneAndAHalf.yReturnBend, oneAndAHalf.zReturnBend).ravel()])
        beyond = (points - [xWall[-1], rWall[-1]]) @ tangent
        assert beyond.max() <= -circuit.turnaround.endWallThickness * (1.0 - 1e-6)

def testASplitInAMultiPassJacketIsRefused(tmp_path):

    from testDefectGuards import runConfiguration

    with pytest.raises(InvalidInputError, match = 'split is not built'):
        runConfiguration(tmp_path, **{**ONEANDAHALF, 'channelSplitAreaRatio': 5.0})

def testEachOuterPassIsReportedAndTheReportChangesNothing(jacket, twoPassApart):

    '''Under a progress reporter the down and up passes are stages and each outer pass an iteration.'''

    from NOVA import progress

    _, base, geometry, thermal = jacket
    events = []
    with progress.reporting(events.append):
        circuit = solveCoolantCircuit(copy.deepcopy(base), geometry, thermal, 'twoPass', material = 'GRCop-42',
                                      ribExchange = False)

    stages = [(event['type'], event['path']) for event in events if event['type'] in ('stageStart', 'stageEnd')]
    iterations = [event for event in events if event['type'] == 'iteration']
    assert stages == [('stageStart', 'down'), ('stageEnd', 'down'), ('stageStart', 'up'), ('stageEnd', 'up')]
    assert [event['index'] for event in iterations] == [1] and iterations[0]['name'] == 'pass'

    metrics = iterations[0]['metrics']
    assert metrics['change'] is None
    assert metrics['upOutletTemperature'] == circuit.coolantExitTemperature
    assert metrics['downOutletTemperature'] == float(circuit.down.state.coolantExitTemperature)
    assert circuit.coolantExitTemperature == twoPassApart.coolantExitTemperature
    assert circuit.coolantExitPressure == twoPassApart.coolantExitPressure

def testEachOuterPassSendsAndKeepsWhereItLeftEachLeg(jacket):

    '''

    Every outer pass sends a profiles event after its iteration event, the down and up legs each
    with its stations' axial positions, metal hot wall and coolant, and the solution keeps the same
    passes; the last is the solved legs themselves.

    '''

    from NOVA import progress

    _, base, geometry, thermal = jacket
    events = []
    with progress.reporting(events.append):
        circuit = solveCoolantCircuit(copy.deepcopy(base), geometry, thermal, 'twoPass', material = 'GRCop-42')

    loop = [event for event in events if event['type'] in ('iteration', 'profiles')]
    assert [(event['type'], event['index']) for event in loop] == [
        (kind, index) for index in range(1, circuit.iterations + 1) for kind in ('iteration', 'profiles')]
    sent = [event for event in loop if event['type'] == 'profiles']
    assert all(event['path'] == '' and event['name'] == 'pass' for event in sent)
    assert sent[0]['metrics']['change'] is None and sent[-1]['metrics']['change'] == circuit.history[-1]

    kept = circuit.iterationProfiles
    assert [entry['index'] for entry in kept] == list(range(1, circuit.iterations + 1))
    for event, entry in zip(sent, kept):
        for sentLeg, keptLeg in zip(event['profiles'], entry['legs']):
            assert sentLeg['leg'] == keptLeg['leg']
            for name in ('x', 'wall', 'coolant'):
                assert sentLeg[name] == [float(value) for value in keptLeg[name]]
    for leg, solved in zip(kept[-1]['legs'], (circuit.down, circuit.up)):
        assert leg['leg'] == solved.name and leg['x'].size == len(solved.stations)
        assert np.array_equal(leg['coolant'], solved.results['temperature'])
        assert np.array_equal(leg['wall'], solved.results.get('metalWallTemperature', solved.results['wallTemperature']))
