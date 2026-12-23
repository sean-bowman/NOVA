# -- Jacket Shell Tests -- #

'''

The shell's thickness along the jacket: a uniform shell, a profile read off control points, and a shell
sized station by station to the ring check's margin.

The profile is a linear interpolation in a key `channelProfile` builds, so it is held to `numpy.interp`
on those keys and to its end clamps. A sized shell is held to the check it is sized against: every
station above the floor at the target margin, none below it, and its thickest station at the uniform
shell `jacketShellNeeded` finds, since each station carries its own load on its own shell. The
extension's push is held to the cone in closed form.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
from types import SimpleNamespace

# Third-party imports
import numpy as np
import pytest

# Local imports
from NOVA import jacketShell, structuralMargins
from NOVA.channelProfile import stationKeys
from NOVA.errors import InvalidInputError
from NOVA.fusedPart import thinnestShell
from NOVA.nozzleVolutes import shellAt

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def chamberAndNozzle(count: int = 41) -> SimpleNamespace:

    '''

    A jacket's stations from a 50 mm barrel through a 25 mm throat to a 75 mm exit, the gas at 6 MPa over
    the barrel and falling through the throat, and every input the ring check reads.

    '''

    axial = np.linspace(-0.15, 0.25, count)
    radius = np.where(axial < -0.05, 0.05, np.where(axial < 0.0, 0.025 + 0.025 * (axial / -0.05)**2, 0.025 + 0.2 * axial))
    pressure = np.where(axial < -0.05, 6.0e6, np.where(axial < 0.0, 6.0e6 - 2.7e6 * (1.0 + axial / 0.05), 3.3e6 * np.exp(-25.0 * axial)))
    wallTemperature = 600.0 + 300.0 * np.exp(-(axial / 0.02)**2)
    return SimpleNamespace(
        xRegenNozzleTrimmed = axial, rRegenNozzleTrimmed = radius, regenSectionNearWallPressureTrimmed = pressure,
        channelDepthTrimmed = np.full(count, 0.004), channelWallTemperature = wallTemperature, hotWallThickness = 0.001,
        coolantInitialPressure = 12.0e6, coolantInitialTemperature = 30.0, coolantExitTemperature = 250.0,
        material = 'GRCop-42', yieldFOS = 1.10, ultimateFOS = 1.40, pressureFOS = None, rExtension = None,
        extensionNearWallPressure = None, shellThickness = 0.001, shellSizing = 'sized', shellProfile = None,
        shellProfileKey = 'areaRatio', shellMargin = 0.0, nozzleScalingFactor = 0.025)

#----------------------------------------------------------------------#
# -- Reading a profile -- #
#----------------------------------------------------------------------#

class TestReadingAProfile:

    def testOneNumberIsAUniformShell(self):

        assert jacketShell.readShellProfile(0.003).tolist() == [[0.0, 0.003]]
        assert jacketShell.readShellProfile('0.003').tolist() == [[0.0, 0.003]]

    def testPairsReadAsListsOrAsText(self):

        points = [[-3.0, 0.004], [-1.5, 0.002]]
        assert jacketShell.readShellProfile(points).tolist() == points
        assert jacketShell.readShellProfile('[[-3, 0.004], [-1.5, 0.002]]').tolist() == points

    @pytest.mark.parametrize('entry, words', [('[[1, 0.002], [1, 0.003]]', 'rise'), ([[0.0, -0.002]], 'positive'),
                                              ('[[0, 0.002]', 'does not read'), ([[0.0, 0.002, 1.0]], 'pair'),
                                              (None, 'thickness or a list')])
    def testAnEntryThatIsNotAProfileIsRefused(self, entry, words):

        with pytest.raises(InvalidInputError, match = words):
            jacketShell.readShellProfile(entry)

#----------------------------------------------------------------------#
# -- The shell along the jacket -- #
#----------------------------------------------------------------------#

class TestTheShellAlongTheJacket:

    def testAUniformShellIsOneThicknessEverywhere(self):

        state = chamberAndNozzle()
        state.shellSizing, state.shellThickness = 'uniform', 0.002
        assert jacketShell.shellAlongJacket(state) == pytest.approx(np.full(41, 0.002), abs = 0.0)

    @pytest.mark.parametrize('keyName', ['areaRatio', 'jacketFraction'])
    def testAProfileIsLinearInItsKeyAndFlatOutsideItsPoints(self, keyName):

        state = chamberAndNozzle()
        keys = stationKeys(keyName, state.xRegenNozzleTrimmed, state.rRegenNozzleTrimmed, state.nozzleScalingFactor)
        points = [[keys[5], 0.004], [keys[30], 0.0015]]
        state.shellSizing, state.shellProfile, state.shellProfileKey = 'profile', points, keyName
        shell = jacketShell.shellAlongJacket(state)
        assert shell == pytest.approx(np.interp(keys, [keys[5], keys[30]], [0.004, 0.0015]), abs = 1e-15)
        assert shell[:6] == pytest.approx(np.full(6, 0.004)) and shell[30:] == pytest.approx(np.full(11, 0.0015))

    def testASizedShellMeetsItsMarginAtEveryStationAboveTheFloor(self):

        state = chamberAndNozzle()
        loads = structuralMargins.ringLoads(state)
        shell = jacketShell.shellAlongJacket(state)
        margins = structuralMargins.jacketStationMargins(**loads, shell = shell)
        above = shell > state.shellThickness
        assert above.any() and not above.all()
        assert np.all(shell >= state.shellThickness)
        assert margins[above] == pytest.approx(np.zeros(above.sum()), abs = 1e-9)
        assert np.all(margins[~above] >= 0.0)

    def testItsThickestStationIsTheUniformShellTheJacketNeeds(self):

        state = chamberAndNozzle()
        loads = structuralMargins.ringLoads(state)
        shell = jacketShell.shellAlongJacket(state)
        assert shell.max() == pytest.approx(structuralMargins.jacketShellNeeded(**loads, shell = state.shellThickness), rel = 1e-9)
        assert state.xRegenNozzleTrimmed[int(np.argmax(shell))] <= -0.05 + 1e-9, 'the barrel carries the most'

    def testAMarginAboveZeroThickensEveryStationThatWasSized(self):

        state = chamberAndNozzle()
        zero = jacketShell.shellAlongJacket(state)
        state.shellMargin = 0.2
        more = jacketShell.shellAlongJacket(state)
        loads = structuralMargins.ringLoads(state)
        above = more > state.shellThickness
        assert np.all(more >= zero) and np.all(more[zero > state.shellThickness] > zero[zero > state.shellThickness])
        assert structuralMargins.jacketStationMargins(**loads, shell = more)[above] == pytest.approx(np.full(above.sum(), 0.2), abs = 1e-9)

    def testUnderACoatingTheShellIsSizedToTheMetalsTemperature(self):

        bare = chamberAndNozzle()
        metal = np.asarray(bare.channelWallTemperature).copy()
        coated = chamberAndNozzle()
        coated.channelWallTemperature = metal + 1500.0
        coated.channelThermalResults = {'metalWallTemperature': metal}
        assert jacketShell.shellAlongJacket(coated) == pytest.approx(jacketShell.shellAlongJacket(bare), abs = 0.0)
        # On the coating's surface temperature the shell comes out thicker
        coated.channelThermalResults = None
        assert jacketShell.shellAlongJacket(coated).max() > 1.05 * jacketShell.shellAlongJacket(bare).max()

    def testAShellThatNoThicknessClosesStopsAtTheThickestTheCheckLooksFor(self):

        state = chamberAndNozzle()
        state.coolantInitialPressure = 400.0e6
        shell = jacketShell.shellAlongJacket(state)
        assert shell.max() == structuralMargins.thickestShell

    def testAnUnknownModeIsRefused(self):

        state = chamberAndNozzle()
        state.shellSizing = 'graded'
        with pytest.raises(InvalidInputError, match = 'shellSizing'):
            jacketShell.shellAlongJacket(state)

#----------------------------------------------------------------------#
# -- The ring check on a shell of one thickness per station -- #
#----------------------------------------------------------------------#

class TestTheRingCheck:

    def testAShellGivenPerStationChecksAsTheSameShellGivenOnce(self):

        loads = structuralMargins.ringLoads(chamberAndNozzle())
        once = structuralMargins.jacketMargins(**loads, shell = 0.002)
        each = structuralMargins.jacketMargins(**loads, shell = np.full(41, 0.002))
        assert [(margin.check, margin.mode, margin.value) for margin in once] == \
               [(margin.check, margin.mode, margin.value) for margin in each]

    def testEachStationIsCheckedOnItsOwnShell(self):

        loads = structuralMargins.ringLoads(chamberAndNozzle())
        shell = np.full(41, 0.002)
        shell[3] = 0.004
        thick = structuralMargins.jacketStationMargins(**loads, shell = np.full(41, 0.004))
        mixed = structuralMargins.jacketStationMargins(**loads, shell = shell)
        thin = structuralMargins.jacketStationMargins(**loads, shell = np.full(41, 0.002))
        assert mixed[3] == pytest.approx(thick[3], rel = 1e-12)
        assert np.delete(mixed, 3) == pytest.approx(np.delete(thin, 3), rel = 1e-12)

    def testTheExtensionsPushIsTheConesInClosedForm(self):

        radius = np.linspace(0.1, 0.3, 11)
        assert structuralMargins.extensionPush(radius, np.full(11, 2.0e4)) == pytest.approx(2.0e4 * math.pi * (0.3**2 - 0.1**2))
        assert structuralMargins.extensionPush(None, None) == 0.0

    def testWithNoDepthOnTheJacketsStationsThereIsNothingToCheck(self):

        state = chamberAndNozzle()
        state.channelDepthTrimmed = None
        assert structuralMargins.ringLoads(state) is None

#----------------------------------------------------------------------#
# -- What reads the shell -- #
#----------------------------------------------------------------------#

class TestWhatReadsTheShell:

    def testAVoluteReadsTheShellWhereItStands(self):

        state = SimpleNamespace(xRegenNozzleTrimmed = np.array([0.0, 0.1, 0.2]), shellThicknessTrimmed = np.array([0.004, 0.002, 0.002]),
                                shellThickness = 0.002)
        assert shellAt(state, 0.05) == pytest.approx(0.003)
        assert shellAt(state, -1.0) == pytest.approx(0.004)
        state.shellThicknessTrimmed = None
        assert shellAt(state, 0.05) == 0.002

    def testTheDatumBandIsRootedInTheThinnestShell(self):

        assert thinnestShell(SimpleNamespace(shellThicknessTrimmed = np.array([0.004, 0.0015, 0.002]), shellThickness = 0.002)) == 0.0015
        assert thinnestShell(SimpleNamespace(shellThicknessTrimmed = None, shellThickness = 0.002)) == 0.002

#----------------------------------------------------------------------#
# -- The configuration -- #
#----------------------------------------------------------------------#

class TestTheConfiguration:

    def shipped(self, **changes) -> dict:

        with open(os.path.join(repositoryRoot, 'src', 'NOVA', 'assets', 'NOVANozzle.json'), encoding = 'utf-8') as handle:
            config = json.load(handle)
        config.update(export = False, plotsEnabled = False, **changes)
        return config

    @pytest.mark.parametrize('changes, words', [({'shellSizing': 'graded'}, 'shellSizing'),
                                                ({'shellSizing': 'profile', 'shellProfile': '[[1, 0.002], [0, 0.003]]'}, 'rise'),
                                                ({'shellSizing': 'profile', 'shellProfile': [[0, 0.002]], 'shellProfileKey': 'x'},
                                                 'shellProfileKey'),
                                                ({'shellSizing': 'sized', 'shellMargin': -0.1}, 'shellMargin')])
    def testABadShellIsRefusedWhenTheConfigurationIsRead(self, changes, words):

        from NOVA import Nozzle

        with pytest.raises(InvalidInputError, match = words):
            Nozzle().setInputs(self.shipped(**changes))

    def testAConfigurationThatDoesNotSayIsAUniformShell(self):

        from NOVA import Nozzle

        config = {key: value for key, value in self.shipped().items() if not key.startswith('shell') or key == 'shellThickness'}
        nozzle = Nozzle()
        nozzle.setInputs(config)
        assert (nozzle.shellSizing, nozzle.shellProfile, nozzle.shellMargin) == ('uniform', None, 0.0)
