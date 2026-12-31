'''

Tests for guards that keep a configuration or a solve from carrying a wrong value forward.

Each of these was a defect: a null configuration value read as NaN past a default, a throat read
off the smallest station of a resampled wall, a friction march handed jacket temperatures
stretched over the bell by index, a coolant entrance length measured from the wrong end, a volute
wall sized on one alloy whatever the jacket was made of, a CEA lock that held only within one
process. The pipeline tests at the end run the solve itself, because the failures they guard
against only appeared in a full run.

The runs start from the single-pass NOVA reference in assets/examples/novaSinglePass.json, the
jacket these guards were written against, rather than the shipped configuration, so a change to
the shipped engine's cooling architecture does not change what any of them tests. Other test
modules build their full runs on the same helper.

Author: Sean Bowman

'''

import copy
import json
import os
import threading

import numpy as np
import pytest

from NOVA.boundaryLayer import wallTemperatureProfile
from NOVA.ceaInterface import _CEAOBJLOCK
from NOVA.channelProfile import signedAreaRatio
from NOVA.channelGeometry import ChannelGeometryInputs, generateCrossSections
from NOVA.characteristics import CharacteristicGas
from NOVA.contour import quasiOneDimensionalField
from NOVA.errors import InvalidInputError, VoluteGenerationError
from NOVA.geometryTools import (atThroat, sizedThroatRadius, throatAxialPosition, throatPoint, throatStationIndex,
                                throatWall)
from NOVA.materials import wallMaterialCurves
from NOVA.nozzleVolutes import solveRegenVolutes, voluteYieldStrength
from NOVA.radiativeCooling import RadiativeShell, radiativeNozzleExtension

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
referencePath = os.path.join(repositoryRoot, 'src', 'NOVA', 'assets', 'examples', 'novaSinglePass.json')

def reference() -> dict:

    '''The single-pass NOVA reference configuration, read fresh.'''

    with open(referencePath, encoding = 'utf-8') as handle:
        return json.load(handle)

class TestTheThroatOfASampledWall:

    def testTheSizedRadiusWinsOverAStationAboveIt(self):

        assert sizedThroatRadius([0.0508, 0.06, 0.08], 0.0505) == 0.0505

    def testAStationBelowTheSizedRadiusIsTheThroat(self):

        assert sizedThroatRadius([0.0500, 0.06], 0.0505) == 0.0500

    @pytest.mark.parametrize('scalingFactor', [None, float('nan'), 0.0])
    def testWithoutASizedRadiusTheSmallestStationIsTheThroat(self, scalingFactor):

        assert sizedThroatRadius([0.0508, 0.06], scalingFactor) == 0.0508

    # A wall resampled along its arc length: the smallest station sits 5 mm upstream of the throat
    # plane and 0.4 percent wider than the 50 mm throat
    offPlaneX = [-0.10, -0.005, 0.012, 0.10]                                     # [m]
    offPlaneR = [0.080, 0.0502, 0.0510, 0.070]                                   # [m]

    def testAWallAcrossThePlaneHasItsThroatOnThePlane(self):

        assert throatAxialPosition(self.offPlaneX, self.offPlaneR) == 0.0

    def testAWallThatDoesNotCrossThePlaneKeepsItsSmallestStation(self):

        assert throatAxialPosition([0.01, 0.02, 0.03], [0.06, 0.05, 0.07]) == 0.02
        assert throatAxialPosition([-0.10, -0.02], [0.08, 0.05]) == -0.02
        assert throatAxialPosition([-0.10, 0.05, 0.02], [0.08, 0.05, 0.06]) == 0.05
        assert throatAxialPosition([], []) is None
        assert throatAxialPosition([0.0, 0.1], [0.05]) is None

    def testTheThroatStationGoesOnThePlaneAtTheSizedRadius(self):

        x, r, throat = throatWall(self.offPlaneX, self.offPlaneR, 0.050)
        assert throat == 2 and x[throat] == 0.0 and r[throat] == 0.050
        assert list(np.delete(x, throat)) == self.offPlaneX and list(np.delete(r, throat)) == self.offPlaneR

    def testAStationOnThePlaneIsReplacedRatherThanDoubled(self):

        x, r, throat = throatWall([-0.10, 0.0, 0.10], [0.080, 0.0503, 0.070], 0.050)
        assert list(x) == [-0.10, 0.0, 0.10] and throat == 1 and r[throat] == 0.050

    def testAWallThatDoesNotCrossThePlaneComesBackAsGiven(self):

        x, r, throat = throatWall([0.01, 0.02, 0.03], [0.06, 0.05, 0.07], 0.040)
        assert list(x) == [0.01, 0.02, 0.03] and list(r) == [0.06, 0.05, 0.07] and throat == 1
        assert throatWall([-0.1, 0.1], [0.08, 0.07]) is None

    def testAWallWhoseSmallestStationIsFarFromThePlaneKeepsIt(self):

        # Laid out on another origin: the wall runs across x = 0, but its throat is at 0.20 m
        x, r = [-0.10, 0.0, 0.10, 0.20, 0.30], [0.09, 0.08, 0.06, 0.05, 0.07]
        assert throatAxialPosition(x, r) == 0.20
        assert throatStationIndex(x, r) == 3
        assert throatWall(x, r, 0.04)[2] == 3

    def testTheFirstStationPastThePlaneStartsTheDivergingSection(self):

        assert throatStationIndex(self.offPlaneX, self.offPlaneR) == 2
        assert throatStationIndex([-0.10, 0.0, 0.10], [0.080, 0.0503, 0.070]) == 1
        assert throatStationIndex([0.01, 0.02, 0.03], [0.06, 0.05, 0.07]) == 1

    def testTheStationOnTheThroatIsFoundWhereThereIsOne(self):

        assert throatPoint([-0.10, 0.0, 0.10], [0.080, 0.0503, 0.070]) == 1
        # None on the plane, a wall that ends short of it, and one laid out on another origin
        assert throatPoint(self.offPlaneX, self.offPlaneR) is None
        assert throatPoint([-0.10, -0.02, 0.0], [0.08, 0.05, 0.04]) is None
        assert throatPoint([-0.10, 0.0, 0.10, 0.20, 0.30], [0.09, 0.08, 0.06, 0.05, 0.07]) is None

    def testAQuantityAtTheThroatIsInterpolatedOntoThePlane(self):

        # The plane sits 5/17 of the way from the smallest station to the next
        assert atThroat(self.offPlaneX, self.offPlaneR, [1.0, 2.0, 3.0, 4.0]) == pytest.approx(
            2.0 + 5.0/17.0, rel = 1e-14)
        assert atThroat([0.01, 0.02, 0.03], [0.06, 0.05, 0.07], [1.0, 2.0, 3.0]) == 2.0

    def testTheAreaRatioKeyChangesSignAtThePlaneAgainstTheSizedThroat(self):

        key = signedAreaRatio(self.offPlaneR, self.offPlaneX, 0.050)
        assert key == pytest.approx([-(0.080/0.050)**2, -(0.0502/0.050)**2, (0.0510/0.050)**2,
                                     (0.070/0.050)**2], rel = 1e-14)

    def testTheOneDimensionalFieldIsSubsonicUpToThePlane(self):

        # The smallest station is upstream of the throat, so it takes the subsonic root
        field = quasiOneDimensionalField(self.offPlaneX, self.offPlaneR, CharacteristicGas(1.2, 600.0, 3400.0),
                                         7.0e6, throatRadius = 0.050, branch = 'auto')
        assert list(field['mach1D'] < 1.0) == [True, True, False, False]

class TestTheFrictionWallTemperature:

    def testTheJacketIsPlacedByAxialPositionNotByIndex(self):

        # A jacket over the first quarter of the wall, at a temperature that rises with x
        wallX = np.linspace(0.0, 1.0, 101)
        jacketX = np.linspace(0.0, 0.25, 11)
        jacketTemperature = 500.0 + 1000.0 * jacketX

        profile = wallTemperatureProfile(wallX, jacketX, jacketTemperature)

        inside = wallX <= 0.25
        assert np.allclose(profile[inside], 500.0 + 1000.0 * wallX[inside])
        # Past the jacket with no extension solution the last jacket value holds
        assert np.all(profile[~inside] == jacketTemperature[-1])

    def testTheExtensionCarriesItsOwnSolvedTemperature(self):

        wallX = np.linspace(0.0, 1.0, 101)
        jacketX = np.linspace(0.0, 0.25, 11)
        extensionX = np.linspace(0.25, 1.0, 31)
        extensionTemperature = np.full(31, 2200.0)

        profile = wallTemperatureProfile(wallX, jacketX, np.full(11, 600.0), extensionX,
                                         extensionTemperature)

        assert np.all(profile[wallX >= 0.25] == 2200.0)
        assert np.all(profile[wallX < 0.25] == 600.0)

    def testTheJacketHoldsUntilTheExtensionBegins(self):

        # The jacket's stations stop short of the joint, where the inlet interface turns the
        # channels off the wall; that stretch is still the jacket's wall
        wallX = np.linspace(0.0, 1.0, 101)
        jacketX = np.linspace(0.0, 0.20, 11)
        extensionX = np.linspace(0.25, 1.0, 31)

        profile = wallTemperatureProfile(wallX, jacketX, np.full(11, 600.0), extensionX,
                                         np.full(31, 2200.0))

        between = (wallX > 0.20) & (wallX < 0.25)
        assert between.any()
        assert np.all(profile[between] == 600.0)

class TestTheEntranceLengthInTheSizingMarch:

    def testOneStationInMarchOrderCountsFromTheInletAtTheFirstStation(self):

        # The sizing march hands its centerline over inlet first, filled to the station it is
        # solving and the one after it
        stations = 20
        geometry = ChannelGeometryInputs(numCrossSections = stations, numCSPointsChannel = 24,
                                         nChannel = 60, channelType = 'circle',
                                         hotWallThickness = 1.0e-3, infillThickness = 1.0e-3)
        z = np.linspace(0.0, 0.2, stations)
        x, y = np.full(stations, 0.06), np.zeros(stations)
        station = 7
        x[station + 2:], z[station + 2:] = 0.0, 0.0
        radius = np.full(stations, 0.002)

        single = generateCrossSections(geometry, x, y, z, radius, 'circle', i = station)

        spacing = 0.2 / (stations - 1)
        assert single['distanceFromInlet'][0] == pytest.approx((station + 1) * spacing, rel = 1e-12)

class TestTheVoluteWallStrength:

    @pytest.mark.parametrize('material', ['GRCop-42', 'Inconel 718', 'CuCrZr'])
    def testItIsTheJacketAlloysOwnYieldCurve(self, material):

        curves = wallMaterialCurves(material)
        expected = float(np.interp(400.0, curves['temperatureK'], curves['yieldStrength']))

        assert voluteYieldStrength(material, 400.0) == expected

    def testAStrongerAlloyAllowsAThinnerWall(self):

        assert voluteYieldStrength('Inconel 718', 293.15) > voluteYieldStrength('GRCop-42', 293.15)

class TestTheCeaLock:

    def testItIsReentrantInOneThread(self):

        with _CEAOBJLOCK:
            with _CEAOBJLOCK:
                assert _CEAOBJLOCK._depth == 2
        assert _CEAOBJLOCK._depth == 0

    def testItExcludesASecondThread(self):

        entered = []

        def other():
            with _CEAOBJLOCK:
                entered.append(True)

        with _CEAOBJLOCK:
            thread = threading.Thread(target = other)
            thread.start()
            thread.join(timeout = 0.3)
            assert entered == []
        thread.join(timeout = 5.0)
        assert entered == [True]

class TestTheExtensionDrive:

    def testAnUnphysicalDrivingTemperatureIsRefused(self):

        stations = 21
        recovery = np.linspace(2600.0, 1900.0, stations)
        recovery[3] = -164.0
        shell = RadiativeShell(thermalConductivity = 45.0, thickness = 5.0e-4,
                               innerEmissivity = 0.0, outerEmissivity = 0.8, gasEmissivity = 0.0)

        with pytest.raises(InvalidInputError, match = 'no gas can be'):
            radiativeNozzleExtension(
                shell, np.linspace(0.0, 0.6, stations), np.linspace(0.10, 0.32, stations),
                np.linspace(2.6, 3.8, stations), np.linspace(1500.0, 900.0, stations), recovery,
                chamberPressure = 6.895e6, characteristicVelocity = 2300.0, exhaustGamma = 1.20,
                exhaustGasConstant = 520.0, exhaustMolecularWeight = 16.0, throatRadius = 0.05,
                throatRadiusOfCurvature = 0.04)

class TestACoatedWallsMargin:

    '''The limit is on the metal; a barrier coating's surface runs hotter by design.'''

    @staticmethod
    def report(capsys, metal, surface):

        from types import SimpleNamespace
        from NOVA.channelSizing import reportSizingResult

        state = SimpleNamespace(channelRadius = np.full(4, 2.0e-3), maxWallTemperature = 900.0,
                                coolantInitialPressure = 13.8e6, coolantExitPressure = 13.0e6,
                                coolantExitTemperature = 330.0, channelSizingMode = 'manual',
                                channelSplitBlend = None, numCrossSections = 4, nChannel = 90)
        reportSizingResult(state, {'wallTemperature': surface, 'metalWallTemperature': metal})
        return capsys.readouterr().out

    def testTheMarginIsReadOffTheMetal(self, capsys):

        metal = np.array([600.0, 725.0, 700.0, 650.0])
        out = self.report(capsys, metal, metal + 1500.0)

        assert 'peak hot wall 725.0 K at station 1, -175.0 K against the 900.0 K limit' in out
        assert 'coating surface peaks at 2225.0 K' in out

    def testAnUncoatedWallPrintsNoCoatingLine(self, capsys):

        wall = np.array([600.0, 725.0, 700.0, 650.0])

        assert 'coating' not in self.report(capsys, wall, wall.copy())

class TestNullConfigurationValues:

    def testANullReadsAsUnsetAndTakesTheDefault(self, tmp_path, monkeypatch):

        from NOVA import Nozzle
        monkeypatch.setattr(Nozzle, '_getOutputRoot', lambda self: str(tmp_path))

        config = reference()
        for key in ('filmCoolingModel', 'filmCoolantMixtureRatio', 'filmEntrainmentMultiplier',
                    'extensionSinkTemperature', 'extensionOuterViewFactor', 'extensionAtmosphere',
                    'gasSideAxialModel', 'coolantRoughnessModel', 'maxVoluteBore', 'gammaModel'):
            config[key] = None

        nozzle = Nozzle()
        nozzle.setInputs(inputsPath = config)

        assert nozzle.filmCoolingModel == 'hatchPapell'
        assert nozzle.filmCoolantMixtureRatio == 0.0
        assert nozzle.filmEntrainmentMultiplier == 3.5
        assert nozzle.extensionSinkTemperature == 0.0
        assert nozzle.extensionOuterViewFactor == 1.0
        assert nozzle.extensionAtmosphere == 'inert'
        assert nozzle.gasSideAxialModel == 'uniform'
        assert nozzle.coolantRoughnessModel == 'dippreySabersky'
        assert nozzle.maxVoluteBore == 0.15
        assert nozzle.gammaModel == 'chamber'

# -- Full runs -- #

def runConfiguration(directory, **overrides):

    '''Run the single-pass reference nozzle with overrides into a directory and return the solved Nozzle.'''

    from NOVA import Nozzle

    config = reference()
    config.update({'plotsEnabled': False, 'export': False, 'filename': 'guard',
                   'plumeAmbientPressure': None, 'plumeFieldReach': None,
                   'numCrossSections': 24, 'numCSPointsChannel': 24, 'numCSVolute': 24,
                   'numCSPointsVolute': 24})
    config.update(overrides)
    path = os.path.join(str(directory), 'guard.json')
    with open(path, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(config, handle)

    # The output root is patched on the class for the length of the run rather than on a subclass,
    # because an export pickles the Nozzle and a class defined in here cannot be pickled
    original = Nozzle._getOutputRoot
    Nozzle._getOutputRoot = lambda self: str(directory)
    try:
        nozzle = Nozzle()
        nozzle.generateNozzle(configPath = path)
    finally:
        Nozzle._getOutputRoot = original
    return nozzle

def stlVertices(path: str) -> np.ndarray:

    '''Every facet corner of a binary STL, in facet order, as an (n, 3) array [file units].'''

    record = np.dtype([('normal', '<f4', 3), ('corners', '<f4', (3, 3)), ('attribute', '<u2')])
    with open(path, 'rb') as handle:
        handle.seek(84)
        facets = np.fromfile(handle, dtype = record)
    return facets['corners'].reshape(-1, 3).astype(float)

@pytest.fixture(scope = 'module')
def outletOnly(tmp_path_factory):

    directory = tmp_path_factory.mktemp('outletOnly')
    return runConfiguration(directory, makeInletVolute = False, makeOutletVolute = True,
                            makeRadiativeExtension = False, export = True), directory

class TestTheOutletOnlyBuild:

    def testItExportsWithoutAnInletVolute(self, outletOnly):

        nozzle, directory = outletOnly
        written = os.listdir(nozzle.dataFolder)

        assert nozzle.inletVolute is None
        assert any(name.endswith('OutletVolute.stl') for name in written)
        assert any(name.endswith('Performance.json') for name in written)

    def testItWritesEveryBodyToStep(self, outletOnly):

        nozzle, _ = outletOnly
        written = set(os.listdir(nozzle.dataFolder))

        for body in ('HotWall', 'Jacket', 'Channel', 'OutletVolute', 'OutletVoluteShell', 'OutletShroud'):
            assert f'guard{body}.step' in written

    def testItsGeometryFilesShareOneFrameInMillimeters(self, outletOnly):

        nozzle, _ = outletOnly
        folder = nozzle.dataFolder
        channel = stlVertices(os.path.join(folder, 'guardChannel.stl'))
        volute = stlVertices(os.path.join(folder, 'guardOutletVolute.stl'))
        contour = np.loadtxt(os.path.join(folder, 'guardHotWallRegenContour.txt'))

        # NOVA's (x, y, z) [m] lands at (-x, -y, z) [mm] in every file
        expected = np.array([-nozzle.xChannel[0, 0], -nozzle.yChannel[0, 0], nozzle.zChannel[0, 0]]) * 1e3
        np.testing.assert_allclose(channel[0], expected, rtol = 1e-6)
        np.testing.assert_allclose(contour[0], [-nozzle.xRegenNozzle[0] * 1e3, 0.0,
                                                nozzle.rRegenNozzle[0] * 1e3])

        # So the channel runs into its volute in the files as it does in the solve: its forward end
        # lies inside the volute's axial span, and it lies outside the hot wall. The wall between
        # two stations is taken as the lower of their radii, since a chord across the throat's
        # curve sits above the wall.
        assert volute[:, 0].min() <= channel[:, 0].max() <= volute[:, 0].max()
        wall = np.loadtxt(os.path.join(folder, 'guardHotWallUntruncatedContour.txt'))
        stations = np.clip(np.searchsorted(-wall[:, 0], -channel[:, 0]), 1, len(wall) - 1)
        wallRadius = np.minimum(wall[stations - 1, 2], wall[stations, 2])
        assert np.all(np.hypot(channel[:, 1], channel[:, 2]) > wallRadius)

    def testItsStepBodiesReadBackWhole(self, outletOnly):

        pytest.importorskip('OCP')
        from NOVA import exports, stepWriter
        from testStepWriter import Kernel, expectedMessages, revolvedMeasures

        nozzle, _ = outletOnly
        kernel = Kernel()
        paths = sorted(os.path.join(nozzle.dataFolder, name) for name in os.listdir(nozzle.dataFolder)
                       if name.endswith('.step'))
        for path in paths:
            shape, messages = kernel.read(path)
            assert kernel.valid(shape) and messages <= expectedMessages, path
            # Every body but the hot wall closes into one solid
            assert kernel.count(shape, kernel.solid) == (0 if path.endswith('HotWall.step') else 1), path

        # The jacket is one solid whose volume is Pappus's on the profiles it was written from
        outline = exports.jacketOutline(nozzle.xRegenNozzleTrimmed, nozzle.rRegenNozzleTrimmed,
                                        nozzle.xNozzleShell, nozzle.rNozzleShell)
        volume, _ = revolvedMeasures([stepWriter.fitProfileSpline(a * 1e3, r * 1e3) for a, r in outline])
        shape, messages = kernel.read(os.path.join(nozzle.dataFolder, 'guardJacket.step'))

        assert not messages
        assert kernel.count(shape, kernel.solid) == 1 and kernel.count(shape, kernel.face) == 4
        assert kernel.volume(shape) == pytest.approx(volume, rel = 1e-8)

    def testItsVoluteShellHoldsItsPassageClear(self, outletOnly):

        pytest.importorskip('OCP')
        from testStepWriter import Kernel

        nozzle, _ = outletOnly
        kernel = Kernel()
        shape, _ = kernel.read(os.path.join(nozzle.dataFolder, 'guardOutletVoluteShell.step'))
        outer, inner = kernel.shells(shape)
        thinnest = float(np.min(nozzle.outletVolute.wallThickness)) * 1e3     # [mm]

        # The shell stands the sized thickness off the passage along its normal at every grid
        # point. Between sections the cubic fit rounds the ring's tongue, where the area law kinks,
        # and the fitted wall there comes 1.7 per cent under at this run's 24 sections. An offset
        # in each section's plane also thins it by the cosine of the passage's lean, to 0.969 of
        # the sized wall here, which the bound refuses (docs/structuralGeometryRoadmap.md, Where
        # NOVA stands)
        assert 0.975 * thinnest < kernel.gap(outer, inner) <= thinnest + 1e-6

    def testAScrollPastTheBoreLimitIsRefused(self, outletOnly):

        nozzle, _ = outletOnly
        state = copy.deepcopy(nozzle.regenVoluteState())
        state.makeInletVolute, state.maxVoluteBore = 'on', 0.005

        with pytest.raises(VoluteGenerationError) as refusal:
            solveRegenVolutes(state)
        assert refusal.value.context['failureMode'] == 'throatBeyondLimit'

    def testAScrollGrownIntoTheWallIsRefused(self, outletOnly):

        nozzle, _ = outletOnly
        state = copy.deepcopy(nozzle.regenVoluteState())
        state.makeInletVolute, state.inletVoluteAlignment = 'on', 'o'

        with pytest.raises(VoluteGenerationError) as refusal:
            solveRegenVolutes(state)
        assert refusal.value.context['failureMode'] == 'scrollInsideWall'

def testAConeRunsTheWholeContourWithoutAnExtension(tmp_path):

    nozzle = runConfiguration(tmp_path, divergingSectionType = 'cone', regenTruncationType = 'none',
                              makeCoolingChannels = False, makeInletVolute = False,
                              makeOutletVolute = False, makeRadiativeExtension = True,
                              filmCooling = False)

    assert len(nozzle.xRegenNozzle) == nozzle.numCrossSections
    assert nozzle.xExtension is None or len(nozzle.xExtension) == 0
    assert nozzle.performance is not None

def testVolutesAskedForWithoutChannelsAreNeitherBuiltNorWritten(tmp_path):

    '''

    A volute is grown onto the cooling channels. With the channels off and both volutes asked for,
    the run builds none, writes its outputs without a volute surface, and has no volute figure:
    the export and the figure read the built volute, not the flag that asks for one, so neither
    reaches for a mesh that was never made.

    '''

    from NOVA.figures import volutesFigure

    nozzle = runConfiguration(tmp_path, divergingSectionType = 'cone', regenTruncationType = 'none',
                              makeCoolingChannels = False, makeInletVolute = True, makeOutletVolute = True,
                              makeRadiativeExtension = False, filmCooling = False, export = True)
    written = os.listdir(nozzle.dataFolder)

    assert (nozzle.makeInletVolute, nozzle.makeOutletVolute) == ('on', 'on')
    assert nozzle.inletVolute is None and nozzle.outletVolute is None
    assert any(name.endswith('Performance.json') for name in written)
    assert not any('Volute' in name for name in written)
    assert volutesFigure(nozzle) is None

def testAChamberTooNarrowForItsConvergingArcsIsRefused(tmp_path):

    # The chamber fillet and the throat arc would overlap and fold the wall back on itself
    with pytest.raises(InvalidInputError, match = 'too narrow'):
        runConfiguration(tmp_path, chamberDiameter = 0.105, makeCoolingChannels = False,
                         makeInletVolute = False, makeOutletVolute = False, makeRadiativeExtension = False,
                         filmCooling = False)
