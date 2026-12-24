# -- Extension Stiffening Rings: Shell, Rings, Layout and Wiring -- #

'''

The rings that hold a radiation-cooled extension round (`NOVA.extensionRings`).

The formulas are held to the tests and the finite elements in validation/extensionRings, and the pieces with closed
solutions to those: a ring alone under a pressure over part of the way round, a long radiating fin, the section of a
blade on a strip. The layout is held to what it promises: bays with one margin, the fewest rings that hold, a wall it
names thick enough to be held when it refuses one.

'''

# Standard library imports
import importlib.util
import json
import math
import os
import sys
from types import SimpleNamespace

# Third-party imports
import numpy as np
import pytest

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(repositoryRoot, 'src'))
sys.path.insert(0, repositoryRoot)

# Local imports
from NOVA import Nozzle, extensionRings as rings    # noqa: E402
from NOVA.errors import InvalidInputError           # noqa: E402
from NOVA.materials import shellCurves              # noqa: E402
from novaGui.analysis import resultRows             # noqa: E402

def shippedConfig(**changes) -> dict:

    with open(os.path.join(repositoryRoot, 'src', 'NOVA', 'assets', 'NOVANozzle.json'), encoding = 'utf-8') as handle:
        return json.load(handle) | changes

def script(name: str):

    '''A validation script as a module.'''

    path = os.path.join(repositoryRoot, 'validation', 'extensionRings', f'{name}.py')
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def bell(**changes) -> dict:

    '''A half-meter extension with a pressure that falls through the separation inside it.'''

    share = np.linspace(0.0, 1.0, 60)
    given = dict(axial = 0.2 + 0.6 * share, radius = 0.30 + 0.17 * share * (1.6 - 0.6 * share), thickness = 1.5e-3,
                 temperature = 850.0 + 490.0 * share, pressure = 150e3 * 0.3 ** share, machNumber = 3.0 + 0.9 * share, material = 'C103')
    return given | changes

@pytest.fixture(scope = 'module')
def ringed():

    return rings.stiffenExtension(**bell())

@pytest.fixture(scope = 'module')
def engine(tmp_path_factory, request):

    '''The shipped chamber with no jacket and its bell radiation-cooled from area ratio 10, on a 1.5 mm shell.'''

    folder = str(tmp_path_factory.mktemp('rings'))
    original, Nozzle._getOutputRoot = Nozzle._getOutputRoot, lambda self: folder
    request.addfinalizer(lambda: setattr(Nozzle, '_getOutputRoot', original))
    nozzle = Nozzle()
    nozzle.generateNozzle(configPath = shippedConfig(
        filename = 'rings', divergingSectionType = 'cone', regenTruncationType = 'er', regenTruncationValue = 10.0,
        makeCoolingChannels = False, makeInletVolute = False, makeOutletVolute = False, filmCooling = False, makeRadiativeExtension = True, extensionThickness = 1.5e-3, extensionRings = True,
        plotsEnabled = False, fusedPart = False, export = True))
    return nozzle

class TestTheShellBetweenRings:

    def testItIsHeldToThe1934Collapses(self):

        '''One of the 36 cylinders falls under the design pressure, by 1 percent, and the theory runs through the middle of them.'''

        found = script('collapseTests').shells()
        assert len(found['rows']) == 36
        assert found['designLeast'] == pytest.approx(0.990, abs = 0.005)
        assert sum(row['test'] < row['design'] for row in found['rows']) == 1
        assert found['theoryMean'] == pytest.approx(1.11, abs = 0.02) and found['theorySpread'] < 0.12

    def testNoFramedCylinderFallsUnderWhatItIsGiven(self):

        found = script('collapseTests').frames()
        assert len(found['rows']) == 20 and found['least'] >= 1.0

    def testAShortBayYieldsAndALongOneBuckles(self):

        long = rings.bayPressure(2.0, 0.5, 1e-3, 70e9, 1e12)
        assert long == pytest.approx(0.92 * 0.75 * 70e9 / (4.0 * 500.0**2.5), rel = 1e-6)
        assert rings.bayPressure(1e-4, 0.5, 1e-3, 70e9, 140e6) == pytest.approx(140e6 * 1e-3 / 0.5, rel = 1e-3)

    def testBendingTakesTheLesserKnockdown(self):

        '''A thin shell's cylinder knockdown is under the cone's 0.41, a thick one's over it.'''

        theory = math.pi * 70e9 * 1e-3**2 * 0.5 / math.sqrt(3.0 * (1.0 - 0.09))
        assert rings.bendingMoment(0.5, 1.0, 1e-3, 70e9) == pytest.approx(theory * 0.41, rel = 1e-6)
        assert rings.bendingMoment(1.0, 1.0, 5e-4, 70e9) < 0.41 * math.pi * 70e9 * 25e-8 / math.sqrt(2.73)

    def testTheElementsRepeatTheClosedSolutions(self):

        found = script('ringedShell').known()
        assert found['cylinder']['finiteElement'] == pytest.approx(found['cylinder']['donnell'], rel = 0.005)
        assert found['ring']['finiteElement'] == pytest.approx(found['ring']['levy'], rel = 0.005)

    def testTheRecordedElementsAreCoveredByTheAllowance(self):

        path = os.path.join(repositoryRoot, 'validation', 'extensionRings', 'results', 'ringedShell.json')
        with open(path, encoding = 'utf-8') as handle:
            found = json.load(handle)
        assert max(value for case in found['engines'] for value in case['ringStress']['ratio']) <= rings.bendingAllowance
        assert min(case['buckling']['ratio'] for case in found['engines']) > 1.0
        assert min(case['ratio'] for case in found['bays']) > 1.0

class TestTheLoad:

    def testTheSeparationPressure(self):

        '''Schmucker's equation 13 at Mach 3 and 4.'''

        assert rings.separationRatio(3.0) == pytest.approx(4.64**-0.64) and rings.separationRatio(4.0) == pytest.approx(6.52**-0.64)

    def testAPlaceTheExhaustNeverReachesCarriesTheSeparatedShare(self):

        load, reached = rings.wallLoad([60e3, 30e3, 10e3, 60e3], [3.5, 3.8, 4.2, 4.2], 101325.0)
        assert list(reached) == [True, False, False, False]
        assert load[0] == pytest.approx(101325.0 * (1.0 - 5.58**-0.64)) and load[2] == pytest.approx(0.3 * 101325.0)

    def testTheSideLoadFollowsTheJ2S(self):

        '''Calibrated on this engine: the shape of the rise and the fall to nothing at full flow are what is held.'''

        found = script('collapseTests').sideLoad()
        mean = found['computed']['0.4']
        for at in ('45.5', '48.5', '51'):
            assert mean[at] == pytest.approx(found['measured'][at], rel = 0.15)
        assert 1.0 < mean['peak'] / max(found['measured'].values()) < 1.6
        assert found['computed']['1.0']['peak'] == pytest.approx(2.5 * mean['peak'])

    def testNothingPushesInVacuum(self):

        found = rings.stiffenExtension(**bell(ambient = 0.0))
        assert not found.rings and not found.margins and found.neededThickness is None and found.sideForce == 0.0

class TestARing:

    def testABladeOnAStrip(self):

        '''A blade over its own width of shell is one rectangle.'''

        area, centroid, second = rings.ringSection(4e-3, 18e-3, 2e-3, 4e-3)
        assert (area, centroid, second) == (pytest.approx(80e-6), pytest.approx(10e-3), pytest.approx(4e-3 * 20e-3**3 / 12.0))

    def testARingAloneBendsAsTheClosedSumHasIt(self):

        '''With next to no shell the moment is the patch's own, 2 q R^2 / pi times the sum of sin(n b) / n (n^2 - 1).'''

        shell = rings._Shell(**{key: value for key, value in bell().items() if key != 'material'}, ambient = 101325.0,
                             curves = shellCurves('C103'), factors = rings.SafetyFactors(), sideForce = None)
        shell.setThickness(1e-9)
        shell.pressure = np.zeros_like(shell.pressure)
        station, second, radius = 900, 1e-7, float(shell.radius[900])
        moment = shell.ovaling([station], [(second, radius)], 1.0)[0]
        arcs = np.linspace(0.05, 0.5 * np.pi, 400)[:, None]
        orders = np.arange(2, 400)
        most = float(np.max(np.sum(2.0 / np.pi * np.sin(orders * arcs) / (orders * (orders**2 - 1.0)), axis = 1)))
        given = rings.bendingAllowance * rings.suddenness * float(shell.line[station]) * radius**2
        assert most == pytest.approx(0.1283, abs = 1e-4)
        assert moment == pytest.approx(most * given, rel = 0.01)

    def testTheShellTakesMostOfIt(self, ringed):

        '''On a real shell a ring carries a small part of what it would alone.'''

        ring = max(ringed.rings, key = lambda one: one.moment)
        assert 0.0 < ring.moment < 0.5 * 0.1283 * 2.6 * 1.1 * ringed.sideForce / (2.0 * ring.radius) * ring.radius**2

    def testALongFinFollowsItsClosedSolution(self):

        '''T^-1.5 grows as 1.5 sqrt(2 a / 5) z in a long fin that sees nothing.'''

        height, width = 0.4, 2e-3
        z, temperature = rings.finProfile(1300.0, height, width, 42.0, 0.7, 0.0, 801)
        rate = 2.0 * 0.7 * rings.stefanBoltzmann / (42.0 * width)
        exact = (1300.0**-1.5 + 1.5 * math.sqrt(0.4 * rate) * z) ** (-2.0 / 3.0)
        near = z < 0.1
        assert np.max(np.abs(temperature[near] / exact[near] - 1.0)) < 0.01

    def testAStubStaysAtTheShellsTemperature(self):

        assert rings.finProfile(1300.0, 1e-3, 5e-3, 42.0, 0.7)[1][-1] == pytest.approx(1300.0, rel = 5e-3)

class TestTheLayout:

    def testItHolds(self, ringed):

        assert len(ringed.rings) >= 2 and min(margin.value for margin in ringed.margins) >= 0.0
        assert {margin.model for margin in ringed.margins} == {'extensionRings'}

    def testOneRingFewerDoesNot(self, ringed):

        fewer = rings.stiffenExtension(**bell(count = len(ringed.rings) - 1))
        assert min(margin.value for margin in fewer.margins) < 0.0

    def testTheLastRingEndsTheShell(self, ringed):

        last = ringed.rings[-1]
        assert last.axial + 0.5 * last.width == pytest.approx(0.8)

    def testTheBaysShareOneMargin(self):

        given = bell()
        shell = rings._Shell(**{key: value for key, value in given.items() if key != 'material'}, ambient = 101325.0,
                             curves = shellCurves('C103'), factors = rings.SafetyFactors(), sideForce = None)
        ends, _ = shell.divide(4)
        used = [float(load[end - start - 1] / capacity[end - start - 1]) for start, end in zip(ends[:-1], ends[1:])
                for capacity, load in (shell.baysFrom(start),)]
        assert len(used) == 4 and max(used) / min(used) < 1.05

    def testATooThinShellIsRefusedWithTheWallThatWouldDo(self):

        thin = rings.stiffenExtension(**bell(thickness = 5e-4))
        assert not thin.rings and thin.neededThickness > 5e-4
        assert rings.stiffenExtension(**bell(thickness = thin.neededThickness)).rings

    def testAGivenWidthOrHeightIsKept(self):

        wide = rings.stiffenExtension(**bell(width = 4e-3))
        assert {ring.width for ring in wide.rings} == {4e-3} and min(margin.value for margin in wide.margins) >= 0.0
        tall = rings.stiffenExtension(**bell(height = 40e-3))
        assert {ring.height for ring in tall.rings} == {40e-3} and min(margin.value for margin in tall.margins) >= 0.0

    def testALargerSideLoadTakesMoreMetal(self, ringed):

        assert rings.stiffenExtension(**bell(sideForce = 3.0 * ringed.sideForce)).ringMass > ringed.ringMass

    def testTheOutlineClosesOnTheMetalItWeighs(self, ringed):

        for piece, after in zip(ringed.outline, ringed.outline[1:] + ringed.outline[:1]):
            assert (piece[0][-1], piece[1][-1]) == (pytest.approx(after[0][0], abs = 1e-12), pytest.approx(after[1][0], abs = 1e-12))
        loop = np.vstack([np.column_stack(piece)[:-1] for piece in ringed.outline])
        axial, radial = loop.T
        ahead, beside = np.roll(axial, -1), np.roll(radial, -1)
        volume = abs(np.sum((ahead - axial) * (radial**2 + radial * beside + beside**2))) * math.pi / 3.0
        assert 8850.0 * volume == pytest.approx(ringed.shellMass + ringed.ringMass, rel = 2e-3)

    def testItIsWrittenAsOneSolid(self, ringed, tmp_path):

        from NOVA.stepWriter import writeRevolvedSolid

        written = writeRevolvedSolid(str(tmp_path / 'extension.step'), ringed.stepOutline(), name = 'Extension')
        # A foot, three faces a ring and the next foot, less the last ring's aft face, with the bore and the two ends
        assert len(written['pieces']) == 4 * len(ringed.rings) - 1 + 3

class TestTheMaterial:

    def testC103IsItsDataSheetAtBothTemperatures(self):

        curves = shellCurves('C103')
        for celsius, strength, ultimate in ((20.0, 276e6, 386e6), (1093.0, 124e6, 172e6)):
            assert curves['yieldStrength'](celsius + 273.15) == pytest.approx(strength)
            assert curves['tensileStrength'](celsius + 273.15) == pytest.approx(ultimate)
        assert curves['elasticModulus'](1473.15) == pytest.approx(64e9)

    def testAWallAlloyServesAndALaminateDoesNot(self):

        assert float(shellCurves('Inconel 718')['yieldStrength'](300.0)) > 5e8
        assert shellCurves('Inconel 718')['hottest'] > 900.0
        with pytest.raises(KeyError, match = 'no strength against temperature'):
            shellCurves('C/SiC')

class TestTheWiring:

    def testTheyAreOffUnlessAskedFor(self):

        config = shippedConfig()
        assert config['extensionRings'] is False and config['extensionStartPressure'] == 101325.0

    def testAnOldConfigurationBuildsNone(self):

        nozzle = Nozzle()
        nozzle.setInputs(inputsPath = {key: value for key, value in shippedConfig().items()
                                       if not key.startswith('extensionRing') and key not in ('extensionStartPressure', 'extensionSideLoad')})
        assert nozzle.extensionRings == 'off' and nozzle.extensionStartPressure == 101325.0
        assert (nozzle.extensionRingCount, nozzle.extensionRingWidth, nozzle.extensionSideLoad) == (None, None, None)

    @pytest.mark.parametrize('key, value', [
        ('extensionRings', 'yes'), ('extensionRingCount', 0), ('extensionRingCount', 2.5), ('extensionRingWidth', 0.0),
        ('extensionRingHeight', -1.0), ('extensionStartPressure', -1.0), ('extensionSideLoad', -5.0), ('extensionMaterial', 'C/SiC')])
    def testABadValueIsNamed(self, key, value):

        with pytest.raises(InvalidInputError, match = key):
            Nozzle().setInputs(inputsPath = shippedConfig(**{'makeRadiativeExtension': True, 'extensionRings': True, key: value}))

    def testRingsWantAnExtension(self):

        with pytest.raises(InvalidInputError, match = 'makeRadiativeExtension'):
            Nozzle().setInputs(inputsPath = shippedConfig(makeRadiativeExtension = False, extensionRings = True))

class TestAnEngine:

    '''An uncooled run whose bell past the truncation is a radiation-cooled extension with rings.'''

    def testItsRingsEndAtTheExit(self, engine):

        found = engine.extensionRingSolution
        assert found.rings and found.axial[-1] == pytest.approx(float(engine.xExtension[-1]))
        assert found.radius[-1] == pytest.approx(float(engine.rExtension[-1])) and found.thickness == engine.extensionThickness

    def testItsMarginsAreTheRuns(self, engine):

        margins = [margin for margin in engine.structuralMargins if margin.model == 'extensionRings']
        assert margins == engine.extensionRingSolution.margins and min(margin.value for margin in margins) >= 0.0

    def testAShellHotterThanItsAlloyWasMeasuredIsNamed(self, engine, monkeypatch):
        monkeypatch.setattr(engine, 'extensionStartPressure', 2e4)
        wall = np.asarray(engine.radiativeExtensionSolution.extensionWallTemperature)
        said = {}
        for peak in (1600.0, 1700.0):
            monkeypatch.setattr(engine, 'radiativeExtensionSolution', SimpleNamespace(
                extensionWallTemperature = wall + peak - wall.max()))
            found, _, said[peak] = rings.checkExtensionRings(engine)
            assert found.rings
        assert said[1600.0] is None
        assert '1644 K, the hottest it was measured at' in said[1700.0]

    def testItsFilesAndItsReportCarryThem(self, engine):

        written = set(os.listdir(engine.dataFolder))
        assert {'ringsExtension.step', 'ringsExtension.stl'} <= written
        rows = dict(resultRows(engine)[1])
        found = dict(rows['Extension rings'])
        assert found['Rings'].strip() == str(len(engine.extensionRingSolution.rings))
