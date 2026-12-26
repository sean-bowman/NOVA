'''

Tests for the ribs between the channels: how far a channel leans to fill its share of the wall, and ribs sized to their check.

The arithmetic is held to the statement it inverts: a rib at the ratio has the margin it was asked for in `ribMargins`, and
the widest channel in a pitch leaves that rib and no more. The sized jackets are measured off the wall they lie on, the pitch
less the channel, rather than off the check's own reading of them.

Author: Sean Bowman

'''

import numpy as np
import pytest

from NOVA.channelGeometry import ChannelGeometryInputs
from NOVA.channelSections import helicalSpacing
from NOVA.channelSizing import solveChannelRadii
from NOVA.errors import GeometricConstraintError
from NOVA.jacketRibs import leanCosine, ribBeside, ribRatio, widestChannel
from NOVA.regenThermal import RegenThermalContext
from NOVA.structuralMargins import SafetyFactors, channelRibs, ribMargins, worst
from testFlowDirection import STATIONS, barrelState, solveBarrel

PRESSURE = 1.2e7    # [Pa] the barrel's coolant inlet
LEAST = 3.0e-4      # [m] a rib thin enough for its load to decide it

def sizedBarrel(channelType: str = 'circle', **overrides):

    '''The barrel in a 1500 K limit no channel reaches, so every station takes the widest channel its rib allows.'''

    given = dict(channelType = channelType, channelSizingMode = 'thermal', infillThickness = LEAST, minChannelRadius = 3.0e-4,
                 minChannelWidth = 6.0e-4, channelHelixAngle = 30.0, channelAspectRatio = 1.0, maxChannelAspectRatio = 1.0,
                 ribSizing = 'sized', ribPressure = PRESSURE)
    given.update(overrides)
    state = barrelState('counterflow', **{name: value for name, value in given.items() if hasattr(barrelState('counterflow'), name)})
    geometry = ChannelGeometryInputs(
        numCrossSections = STATIONS, numCSPointsChannel = 24, nChannel = 60, channelType = channelType, hotWallThickness = 1.0e-3,
        infillThickness = LEAST, channelHelixAngle = 30.0, channelAspectRatio = 1.0, maxChannelAspectRatio = 1.0)
    return solveChannelRadii(state, geometry, RegenThermalContext(material = 'GRCop-42'))

def widthAndRib(solved, channelType: str) -> tuple:

    '''A barrel's channels and the metal between them, square to the channel and at the channels' centers [m].'''

    half = np.asarray(solved.channelRadius, dtype = float)
    if channelType == 'circle':
        pitch = np.asarray(solved.channelThermalResults['channelPitch']) * (0.091 + half) / 0.09
    else:
        pitch = helicalSpacing(np.full(STATIONS, 0.091), 60, 30.0 if channelType == 'helical' else 0.0)
    width = 2.0 * half
    return width, pitch - width

@pytest.fixture(scope = 'module')
def barrel():

    '''Sixty 4 mm channels on a barrel with 9.7 mm of wall for each.'''

    return solveBarrel('counterflow')

class TestALeaningChannel:

    def testItLeavesTheInfillSquareToItself(self, barrel):

        # The hot face each channel owns square to it, carried out to the channels' centers
        square = np.asarray(barrel.channelThermalResults['channelPitch']) * 0.093 / 0.09
        upright = 2.0 * np.pi * 0.093 / 60
        assert np.all(square < 0.6 * upright)
        assert square - 0.004 == pytest.approx(np.full(len(square), 0.001), rel = 1e-2)

    def testChannelsThatShareTheWallRunStraight(self):

        # Sixty channels of two passes: each owns its share of the wall, square to the meridian
        shared = solveBarrel('counterflow', nChannel = 30, pitchChannelCount = np.full(24, 60.0), channelMassFlow = 3.4 / 60)
        assert np.asarray(shared.channelThermalResults['channelPitch']) == pytest.approx(
            np.full(24, 2.0 * np.pi * 0.09 / 60), rel = 1e-9)
        assert np.all(shared.dcrData['helixPath'] == 0.0)

class TestTheRatio:

    @pytest.mark.parametrize('temperature', [40.0, 293.0, 700.0, 950.0])
    @pytest.mark.parametrize('margin', [0.0, 0.25])
    @pytest.mark.parametrize('material', ['GRCop-42', 'Inconel 718'])
    def testARibAtTheRatioHasTheMarginItWasAskedFor(self, temperature, margin, material):

        factors = SafetyFactors(1.2, 1.6)
        width = np.array([0.002, 0.012])
        rib = ribBeside(width, 0.0, ribRatio(PRESSURE, temperature, material, margin, factors))
        found = ribMargins(np.zeros(2), width, rib, PRESSURE, np.full(2, temperature), material, factors)
        assert worst(found).value == pytest.approx(margin, abs = 1e-9)

    def testARibIsNeverThinnerThanTheLeast(self):

        assert ribBeside(np.array([0.001, 0.02]), 0.001, 0.1) == pytest.approx([0.001, 0.002])

class TestTheWidestChannel:

    PITCH, LEAST = 0.010, 0.0004

    @pytest.mark.parametrize('ratio', [0.0, 0.05, 0.3])
    @pytest.mark.parametrize('separation', [0.0, 0.001, 0.003, 0.005])
    def testItLeavesItsRibAndNoMore(self, ratio, separation):

        def spare(width: float) -> float:

            '''What the pitch has over the channel and the ribs beside it [m]: the thinner of the two readings.'''

            opened = min(2.0 * width, width + separation)
            return min(self.PITCH - opened - ratio * opened, self.PITCH - width - separation - self.LEAST)

        width = float(widestChannel(self.PITCH, self.LEAST, ratio, separation))
        assert spare(width) == pytest.approx(0.0, abs = 1e-12)
        assert spare(1.001 * width) < 0.0 < spare(0.999 * width)

    @pytest.mark.parametrize('ratio', [0.0, 0.05, 0.3])
    @pytest.mark.parametrize('separation', [0.0, 0.001, 0.003])
    @pytest.mark.parametrize('width', [0.0010, 0.0025, 0.0035])
    def testAChannelLeansUntilItIsTheWidestInItsPitch(self, ratio, separation, width):

        cosine = float(leanCosine(width, self.PITCH, self.LEAST, ratio, separation))
        assert 0.0 < cosine < 1.0
        assert float(widestChannel(self.PITCH * cosine, self.LEAST, ratio, separation * cosine)) == pytest.approx(width, rel = 1e-9)

    def testAChannelThatFillsItsPitchStandsUpright(self):

        assert float(leanCosine(self.PITCH - self.LEAST, self.PITCH, self.LEAST)) == 1.0
        assert float(leanCosine(self.PITCH, self.PITCH, self.LEAST)) == 1.0

class TestASizedBarrel:

    @pytest.mark.parametrize('channelType', ['circle', 'rectangular', 'helical'])
    @pytest.mark.parametrize('margin', [0.0, 0.3])
    def testEveryRibMeetsTheMarginAndNoMore(self, channelType, margin):

        solved = sizedBarrel(channelType, ribMargin = margin)
        width, rib = widthAndRib(solved, channelType)
        root = np.asarray(solved.channelThermalResults['coldWallTemperature'], dtype = float)
        assert np.all(rib > 1.05 * LEAST)
        for station in range(STATIONS):
            found = ribMargins(np.zeros(1), width[station:station + 1], rib[station:station + 1], PRESSURE, root[station:station + 1], 'GRCop-42')
            assert worst(found).value == pytest.approx(margin, abs = 2e-3)
            assert worst(found).value >= margin

    def testAUniformRibIsTheInfillWhateverItCarries(self):

        solved = sizedBarrel(ribSizing = 'uniform')
        width, rib = widthAndRib(solved, 'circle')
        assert rib == pytest.approx(np.full(STATIONS, LEAST), rel = 1e-3)
        assert np.all(solved.channelRibRatio == 0.0)
        root = np.asarray(solved.channelThermalResults['coldWallTemperature'], dtype = float)
        assert worst(ribMargins(np.zeros(STATIONS), width, rib, PRESSURE, root, 'GRCop-42')).value < 0.0

    def testAManualChannelTooWideForItsRibIsRefused(self):

        # Between the widest the least rib allows and the widest the load's does
        widest = float(sizedBarrel(ribSizing = 'uniform').channelRadius[0])
        sized = float(sizedBarrel().channelRadius[0])
        between = 0.5 * (sized + widest)
        given = dict(channelSizingMode = 'manual', manualChannelProfile = between)
        assert np.all(np.asarray(sizedBarrel(ribSizing = 'uniform', **given).channelRadius) == pytest.approx(between))
        with pytest.raises(GeometricConstraintError, match = 'does not fit'):
            sizedBarrel(**given)

# -- Through the whole build -- #

ENGINE = dict(regenTruncationType = 'er', regenTruncationValue = 10.0, makeRadiativeExtension = False, makeInletVolute = False,
              makeOutletVolute = False, filmCooling = False, infillThickness = 5.0e-4, ribSizing = 'sized', ribMargin = 0.05)

@pytest.fixture(scope = 'module', params = ['split', 'twoPass'])
def engine(request, tmp_path_factory):

    '''A jacket whose channels split past an area ratio of three, and one of two passes.'''

    from testDefectGuards import runConfiguration

    given = {'split': dict(numCrossSections = 60, nChannel = 40, channelSplitAreaRatio = 3.0, channelSplitLength = 6.0),
             'twoPass': dict(numCrossSections = 30, nChannel = 40, coolantCircuit = 'twoPass')}[request.param]
    return runConfiguration(tmp_path_factory.mktemp('sizedRibs'), **ENGINE, **given)

class TestASizedJacket:

    def testItsRibsMeetTheMargin(self, engine):

        least = min(worst(ribMargins(np.zeros(len(entry['opened'])), entry['opened'], entry['rib'], float(engine.coolantInitialPressure),
                                     entry['temperature'], engine.material)).value for entry in channelRibs(engine))
        assert least == pytest.approx(0.05, abs = 5e-3)
        assert least >= 0.05 - 1e-6

    def testTheMetalBetweenItsChannelsIsWhatTheCheckReads(self, engine):

        # The channels as the export draws them: every channel at a station, round the wall and square to the lean
        from NOVA.structuralMargins import wallFamilies

        for family, entry in zip(wallFamilies(engine), channelRibs(engine)):
            stations = family['stations']
            middle = np.asarray(engine.rRegenNozzleTrimmed)[stations] + engine.hotWallThickness + 0.5 * family['width']
            pitch = family['pitch'] * middle / (middle - 0.5 * family['width'])
            blend = getattr(engine.channelSizingSolution, 'channelSplitBlend', None)
            alone = np.ones(len(stations), dtype = bool) if blend is None else np.asarray(blend)[stations] == 0.0
            measured = pitch - family['width']
            assert np.all(measured[alone] >= entry['rib'][alone] * (1.0 - 1e-3))
