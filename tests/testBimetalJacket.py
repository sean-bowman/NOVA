# -- Jacket of a Second Alloy Tests -- #

'''

A copper liner in a jacket of another alloy (`bimetalJacket`): the store's data for it, the ring on three ligaments, the
mismatch, the bond and the inputs.

The change of length is held to the source's own equation and to a second source's coefficient, the bond's strength to the
table it came from, and the ring and the bond to sums worked out by hand. Where the second alloy is the liner's own, every check
gives what it gives for one alloy. The finite elements' record (validation/pitchSection/results/bimetal.json) is held to its
closed forms and the checks to it.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os

# Third-party imports
import numpy as np
import pytest

# Local imports
from NOVA import jacketShell, materials, structuralMargins
from NOVA.bimetalJacket import bondMargins, checkCloseout, interfaceCurve, linerMismatch, readShellMaterial
from NOVA.errors import InvalidInputError
from testJacketShell import chamberAndNozzle

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
liner, jacket = 'GRCop-42', 'Inconel 718 deposited'

#----------------------------------------------------------------------#
# -- The store -- #
#----------------------------------------------------------------------#

class TestChangeOfLength:

    @pytest.mark.parametrize('name', [*materials.availableWallMaterials(), *materials.availableShellMaterials()])
    def testItIsZeroAtRoomTemperatureAndRisesThroughIt(self, name):

        assert materials.thermalStrain(name, 293.15) == pytest.approx(0.0, abs = 1e-12)
        strain = materials.thermalStrain(name, np.linspace(20.0, 900.0, 200))
        assert np.all(np.diff(strain) >= -1e-9) and strain[0] < 0.0 < strain[-1]

    @pytest.mark.parametrize('temperature', [77.0, 111.0, 500.0, 900.0])
    def testTheLinersIsTheReportsEquation(self, temperature):

        # NASA/CR-2000-210055, eq. 22, in percent
        said = [-0.3287 + 2.265e-4 * T**1.285 for T in (temperature, 293.15)]
        assert 100.0 * materials.thermalStrain(liner, temperature) == pytest.approx(said[0] - said[1], abs = 1e-9)

    def testTheLinersMeanCoefficientIsTheSecondSources(self):

        # NASA/TP-2020-5005040, Fig. 10: 19.2e-6 1/K from room temperature to 1000 degC
        assert materials.thermalStrain(liner, 1273.15) / 980.0 == pytest.approx(19.2e-6, rel = 0.005)

    @pytest.mark.parametrize('temperature', [573.15, 773.15, 973.15, 1173.15])
    def testItIsTheAlloysOwnWhereThatIsMeasured(self, temperature):

        curves = materials.wallMaterialCurves(liner)
        own = float(np.interp(temperature, curves['temperatureK'], curves['cte']))
        assert materials.thermalStrain(liner, temperature) / (temperature - 293.15) == pytest.approx(own, rel = 0.012)

    def testColdTheLinerIsTheShorter(self):

        assert 100.0 * linerMismatch(liner, jacket, 20.0) == pytest.approx(-0.0857, abs = 0.0005)
        assert 100.0 * linerMismatch(liner, jacket, 90.0) == pytest.approx(-0.0453, abs = 0.0005)
        assert linerMismatch(liner, jacket, 600.0) > 0.0
        assert linerMismatch(liner, liner, 77.0) == 0.0

    @pytest.mark.parametrize('name, words', [('GRCop-42', 'GRCop-84'), ('Inconel 625 deposited', 'Inconel 718'), ('NARloy-Z', 'OFHC'),
                                             ('Inconel 718', 'NIST'), ('AlSi10Mg', 'held')])
    def testEachSaysWhatItRestsOn(self, name, words):

        assert words in materials.thermalStrainSource(name)

class TestDepositedAlloys:

    @pytest.mark.parametrize('name, yields, breaks, stretches', [('Inconel 625 deposited', 410.0, 721.0, 44.0),
                                                                 ('Inconel 718 deposited', 1029.0, 1263.1, 18.6)])
    def testTheirStrengthsAreTheBars(self, name, yields, breaks, stretches):

        curves = materials.wallMaterialCurves(name)
        assert 1e-6 * np.interp(293.15, curves['temperatureK'], curves['yieldStrength']) == pytest.approx(yields, rel = 1e-6)
        assert 1e-6 * materials.ultimateStrength(name, 293.15) == pytest.approx(breaks, rel = 1e-6)
        assert np.interp(293.15, curves['temperatureK'], curves['elongation']) == pytest.approx(stretches, rel = 1e-6)

    @pytest.mark.parametrize('name', ['Inconel 625', 'Inconel 718'])
    def testOnlyTheStrengthsAreTheirOwn(self, name):

        wrought, laid = materials.wallMaterialCurves(name), materials.wallMaterialCurves(name + ' deposited')
        for key in ('thermalConductivity', 'cte', 'density', 'elasticModulus'):
            assert np.array_equal(wrought[key], laid[key]), key
        ratio = laid['yieldStrength'] / wrought['yieldStrength']
        assert np.ptp(ratio) < 1e-12 and ratio.max() < 1.0
        assert materials.ultimateStrength(name, 293.15) > materials.ultimateStrength(name + ' deposited', 293.15)

    def testTheyAreOfferedForAJacketAndNotForAWall(self):

        offered = materials.availableShellMaterials()
        assert offered[:2] == ['Inconel 625 deposited', 'Inconel 718 deposited']
        assert not {'Inconel 625 deposited', 'Inconel 718 deposited'} & set(materials.availableWallMaterials())
        assert materials.resolveWallMaterialName('inconel 718 ded') == 'Inconel 718 deposited'

class TestBondStrength:

    def testAtRoomTemperatureItIsTheTables(self):

        yields, breaks, shears = materials.bondStrength(liner, jacket, 293.15)
        # The table's 192.6 MPa is over the liner's own yield, which the joint cannot hold more than
        assert yields == pytest.approx(min(192.6e6, structuralMargins.strengths(liner, 293.15)[0]))
        assert breaks == pytest.approx(319.3e6)
        assert shears == pytest.approx(319.3e6 / math.sqrt(3.0))
        assert shears < 220e6                       # measured in single shear

    def testHotItWeakensAsTheLinerDoes(self):

        for temperature in (400.0, 600.0, 900.0):
            found, own = materials.bondStrength(liner, 'Inconel 625', temperature), structuralMargins.strengths(liner, temperature)
            assert found[0] <= own[0] * (1.0 + 1e-12)
            assert found[1] / own[1] == pytest.approx(319.3e6 / structuralMargins.strengths(liner, 293.15)[1])

    @pytest.mark.parametrize('pair', [('NARloy-Z', jacket), ('OFHC Copper', 'Inconel 625'), (liner, '316L')])
    def testAPairNobodyMeasuredHasNone(self, pair):

        assert materials.bondStrength(*pair, 293.15) is None and materials.bondSource(*pair) is None

    def testItNamesItsSource(self):

        assert 'NTRS 20210018594' in materials.bondSource(liner, jacket)

#----------------------------------------------------------------------#
# -- The ring -- #
#----------------------------------------------------------------------#

def ring(**changes) -> list:

    '''A plain station, so its strength can be added up by hand.'''

    given = dict(axial = np.array([0.0, 0.01]), gasRadius = np.full(2, 0.1), gasPressure = np.full(2, 5e6), channelDepth = np.full(2, 0.004),
                 hotWallTemperature = np.full(2, 700.0), hotWall = 0.001, shell = np.full(2, 0.003), coolantPressure = 12e6,
                 shellTemperature = 293.15, material = liner)
    return structuralMargins.jacketMargins(**(given | changes))

class TestRing:

    def testItsStrengthIsThreeLigamentsTogether(self):

        for k, margin in enumerate(ring(shellMaterial = jacket, closeout = 0.0008)):
            hot, cold, laid = (structuralMargins.strengths(*each)[k] for each in ((liner, 700.0), (liner, 293.15), (jacket, 293.15)))
            assert margin.strength == pytest.approx((hot * 1.0 + cold * 0.8 + laid * 2.2) / 4.0)

    def testAnAlloyThatIsTheLinersOwnChangesNothing(self):

        for one, two in zip(ring(), ring(shellMaterial = liner, closeout = 0.0008)):
            assert (two.stress, two.strength, two.value) == pytest.approx((one.stress, one.strength, one.value), rel = 1e-12)

    def testTheStressIsTheSameUnderEitherAlloy(self):

        assert [margin.stress for margin in ring(shellMaterial = jacket, closeout = 0.001)] == [margin.stress for margin in ring()]

    def testASizedShellMeetsItsMarginAndIsThinner(self):

        state = chamberAndNozzle()
        state.shellThickness = 0.0006
        one = jacketShell.shellAlongJacket(state)
        state.shellMaterial, state.closeoutThickness = 'Inconel 625 deposited', 0.0005
        two = jacketShell.shellAlongJacket(state)
        margins = structuralMargins.jacketStationMargins(**structuralMargins.ringLoads(state), shell = two)
        assert margins.min() == pytest.approx(0.0, abs = 1e-3) and np.all(margins >= -1e-3)
        assert np.all(two <= one + 1e-9) and two.max() < 0.7 * one.max()

    def testTheBodiesOnTheJacketAreItsAlloy(self):

        state = chamberAndNozzle()
        assert structuralMargins.shellMaterialOf(state) == liner
        state.shellMaterial = jacket
        assert structuralMargins.shellMaterialOf(state) == jacket

#----------------------------------------------------------------------#
# -- The bond -- #
#----------------------------------------------------------------------#

def bond(**changes) -> list:

    given = dict(axial = [0.0], radius = [0.1], hollow = [0.0], opened = [0.003], rib = [0.0015], depth = [0.003], coolantPressure = 12e6,
                 hotWallTemperature = [293.15], temperature = 293.15, hotWall = 0.001, closeout = 0.001, liner = liner, jacket = jacket)
    return bondMargins(**(given | changes))

class TestBond:

    def testOverARibItIsTheRibsPullAndTheLiners(self):

        yields, breaks, shears = bond()
        own = structuralMargins.strengths(liner, 293.15)
        assert yields.stress == pytest.approx(12e6 * 2.0)
        assert breaks.stress == pytest.approx(12e6 * 2.0 + own[1] * 0.002 / 0.1 * 3.0)
        assert shears.stress == pytest.approx(own[0] / math.sqrt(3.0))
        assert [margin.strength for margin in (yields, breaks, shears)] == pytest.approx(materials.bondStrength(liner, jacket, 293.15))
        assert [margin.factor for margin in (yields, breaks, shears)] == [1.10, 1.5, 1.10]

    def testAHollowWallPullsMore(self):

        flat, hollow = (bond(hollow = [value])[1].stress for value in (0.0, 5.0))
        own = structuralMargins.strengths(liner, 293.15)[1]
        assert hollow - flat == pytest.approx(5.0 * own * (0.002 + 0.003 / 3.0) * 3.0)

    def testItIsReadAtItsWorstStation(self):

        two = bond(axial = [0.0, 0.2], radius = [0.1] * 2, hollow = [0.0] * 2, opened = [0.003, 0.004], rib = [0.0015] * 2, depth = [0.003] * 2,
                   hotWallTemperature = [293.15] * 2)
        assert 'x = 200 mm' in two[0].check and two[0].stress == pytest.approx(12e6 * 4.0 / 1.5)

    def testAPairNobodyMeasuredHasNoMargin(self):

        assert bond(liner = 'NARloy-Z') is None

#----------------------------------------------------------------------#
# -- The inputs -- #
#----------------------------------------------------------------------#

class TestInputs:

    @pytest.mark.parametrize('entry', [None, '', float('nan'), 'GRCop-42', 'grcop42'])
    def testNoneAndTheLinersOwnAreOneAlloy(self, entry):

        assert readShellMaterial(entry, liner) is None

    def testANameIsReadAsTheStoreHasIt(self):

        assert readShellMaterial('inconel 718 ded', liner) == jacket

    @pytest.mark.parametrize('entry', ['OFHC Copper', 'unobtainium'])
    def testAnyOtherIsRefused(self, entry):

        with pytest.raises(InvalidInputError, match = 'Inconel 625 deposited'):
            readShellMaterial(entry, liner)

    def testTheJacketNeedsRoomOverTheCloseout(self):

        checkCloseout(None, 0.005, 0.002)
        checkCloseout(jacket, 0.001, 0.002)
        for closeout in (0.002, 0.003, 0.0):
            with pytest.raises(InvalidInputError):
                checkCloseout(jacket, closeout, 0.002)

    def testTheBondIsOverTheCloseout(self):

        state = chamberAndNozzle()
        state.closeoutThickness = 0.0007
        # Over the barrel the wall is level, so the bond is straight out from it
        axial, radius = interfaceCurve(state)
        assert radius[1] == pytest.approx(0.05 + 0.001 + 0.004 + 0.0007) and axial[1] == pytest.approx(state.xRegenNozzleTrimmed[1])
        longer = np.column_stack(interfaceCurve(state, beyond = 0.03))
        assert longer[0] == pytest.approx([axial[0] - 0.03, radius[0]]) and len(longer) == len(axial) + 2
        assert np.linalg.norm(longer[-1] - longer[-2]) == pytest.approx(0.03)

#----------------------------------------------------------------------#
# -- The finite elements' record -- #
#----------------------------------------------------------------------#

class TestTheFiniteElements:

    @pytest.fixture(scope = 'class')
    def record(self):

        with open(os.path.join(repositoryRoot, 'validation', 'pitchSection', 'results', 'bimetal.json'), encoding = 'utf-8') as handle:
            return json.load(handle)

    def testTheSolverHoldsToTheClosedForms(self, record):

        assert max(record['closedForms'].values()) < 1e-12
        rings = record['rings']
        assert max(abs(entry['error_percent']) for entry in (*rings['stress'].values(), rings['collapse'])) < 0.2

    def testTheSectionOutlastsItsChecks(self, record):

        over = [entry['limit'] / min(entry['nova'][name] for name in ('ringLimit', 'wallLimit', 'ribLimit')) for entry in record['sections']]
        assert len(over) == 25 and 1.14 < min(over) and max(over) < 1.77

    def testNoMoreCrossesTheBondThanTheCheckCounts(self, record):

        for entry in record['sections']:
            onYield, onUltimate, shear = entry['bond']
            assert 1e7 < entry['pull'] < 0.96 * onUltimate['stress'] and entry['shear'] < 0.46 * shear['stress']
            assert entry['pull'] < 0.3 * onYield['strength']
        # The ribs' pull alone is passed at the throat, where the channels are narrowest
        assert [round(1e3 * entry['axial']) for entry in record['sections'] if entry['pull'] > entry['bond'][0]['stress']] == [-23]

    def testTheMeshIsFineEnough(self, record):

        coarse, fine = record['studies']
        assert fine['elements'] > 3 * coarse['elements'] and coarse['limit'] == pytest.approx(fine['limit'], rel = 0.005)

    def testTheChecksAreTheOnesItWasReadAgainst(self, record):

        # The record's margins come off a solved engine; the bond's strengths in them are the store's
        assert [entry['strength'] for entry in record['sections'][0]['bond']] == pytest.approx(materials.bondStrength(liner, jacket, 293.15))
