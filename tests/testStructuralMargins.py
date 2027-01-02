# -- Structural Margin Tests -- #

'''

The factors of safety, the strengths and the closed forms a structural margin is made of, and a feed
line's margins on an engine.

The references are outside NOVA wherever one exists: NASA-STD-5012C's Table 1 and AFSPCMAN 91-710's
Table 12.3 for the factors, KTA 3201.2's equations for the bend and the stress indices, and for the
joint the finite-element limit pressures of plain tees that Lee, Ryu, Kim and Yoon fitted (17th European
Conference on Fracture, 2008, eq. 1), beside NOVA's own limit analysis in validation/lineJoint. A roofed
section's frame analysis is held to the plane-strain finite-element solution in validation/roofBending,
whose solver is held to Lame's thick cylinder. The printed alloy's yield is held to its table.

Author: Sean Bowman

'''

# Standard library imports
import copy
import glob
import json
import math
import os
import pickle
import warnings
from types import SimpleNamespace

# Third-party imports
import numpy as np
import pytest

# Local imports
from NOVA import feedLines, printPreparation, roofCrown, structuralMargins
from NOVA.materials import availableWallMaterials, sampleWallMaterial, ultimateStrength, ultimateStrengthSource
from NOVA.structuralMargins import Margin, SafetyFactors
from NOVA.Volute import toroidalCrotchFactor
from testFeedLines import built
from testJacketShell import chamberAndNozzle

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
psi = 6894.757

#----------------------------------------------------------------------#
# -- Factors and margins -- #
#----------------------------------------------------------------------#

class TestTheFactors:

    def testTheDefaultsAreTheStandards(self):

        # NASA-STD-5012C, Table 1, metallic structures: net section yield, and ultimate
        assert (SafetyFactors().onYield, SafetyFactors().onUltimate) == (1.10, 1.40)

    @pytest.mark.parametrize('inches, factor', [(3.0, 1.5), (2.01, 1.5), (2.0, 2.5), (1.5, 2.5), (1.49, 4.0), (0.25, 4.0)])
    def testASmallLineTakesAPressurizedSystemsFactor(self, inches, factor):

        # Table 1 gives 1.50 under pressure, and note 4 sends a line of 2 in or less to a pressurized
        # system's: AFSPCMAN 91-710 volume 3, Table 12.3
        assert structuralMargins.pressureFactor(inches * 0.0254) == factor

    def testAFactorThatIsGivenIsTaken(self):

        assert structuralMargins.pressureFactor(0.01, SafetyFactors(onPressure = 3.0)) == 3.0
        assert structuralMargins.pressureFactor(None, SafetyFactors(onPressure = 3.0)) == 3.0

    def testABodyThatIsNotALineTakesTheEnginesFactor(self):

        # Table 1, ultimate under pressure in a test configuration, for a volute or the jacket
        assert structuralMargins.pressureFactor(None) == 1.5

    def testAMarginIsTheStandardsRatio(self):

        margin = Margin('inlet line', 'wall under pressure', 'yield', 100.0e6, 220.0e6, 1.1, 'lineMargins')
        assert margin.value == pytest.approx(1.0)
        assert margin.label == 'Inlet line, wall under pressure, yield'
        worse = Margin('inlet line', 'joint under pressure', 'yield', 250.0e6, 220.0e6, 1.1, 'lineMargins')
        assert worse.value == pytest.approx(-0.2)
        assert structuralMargins.worst([margin, worse]) is worse and structuralMargins.worst([]) is None

    def testTheAllowableIsTheLeastOfWhatTheFactorsAllow(self):

        factors = SafetyFactors()
        allow = lambda bore, **other: structuralMargins.pressureAllowable(
            bore, **{**dict(yieldStrength = 200.0e6, ultimate = 360.0e6, factors = factors, sizingFactor = 1.5), **other})
        assert allow(0.06) == pytest.approx(200.0e6 / 1.5)
        # 4.0 on ultimate governs a small line
        assert allow(0.02) == pytest.approx(90.0e6)
        # A volute factor under the standard's own does not lower it
        assert allow(0.06, sizingFactor = 1.0) == pytest.approx(200.0e6 / 1.1)
        assert allow(0.02, ultimate = None) == pytest.approx(200.0e6 / 1.5)

class TestTheStrengths:

    def testTheSourcesValues(self):

        assert ultimateStrength('GRCop-42', 294.25) == pytest.approx(52.3e3 * psi, rel = 1e-3)
        assert ultimateStrength('Inconel 718', 294.25) == pytest.approx(198.0e3 * psi, rel = 1e-3)
        assert ultimateStrength('Inconel 718', 922.04) == pytest.approx(160.0e3 * psi, rel = 1e-3)
        # The EUROfusion handbook's fit for solution annealed and aged CuCrZr
        assert ultimateStrength('CuCrZr', 273.15 + 250.0) == pytest.approx((413.45 - 0.42631 * 250.0) * 1e6, rel = 1e-3)

    def testAnAlloyWithNoSourceHasNone(self):

        assert ultimateStrength('AlSi10Mg', 293.15) is None and ultimateStrengthSource('AlSi10Mg') is None
        assert structuralMargins.strengths('AlSi10Mg', 293.15) == (pytest.approx(230.0e6), None)

    @pytest.mark.parametrize('material', availableWallMaterials())
    def testAnUltimateStandsOverItsYieldAtRoomTemperature(self, material):

        ultimate = ultimateStrength(material, 293.15)
        if ultimate is not None:
            assert ultimate > sampleWallMaterial(material, 293.15)['yieldStrength']
            source, (low, high) = ultimateStrengthSource(material)
            assert len(source) > 20 and low <= 25.0 <= max(high, 25.0)

    def testItIsHeldOutsideItsRange(self):

        assert ultimateStrength('GRCop-42', 20.0) == ultimateStrength('GRCop-42', 77.5)
        assert ultimateStrength('316L', 900.0) == 485.0e6

    def testGRCopYieldsAsThePrintedAlloyDoes(self):

        # The manufacturer's table for the printed alloy: 25.8 ksi at 70 degF, 24.0 at 392 degF, read linearly
        yieldAt = lambda celsius: structuralMargins.strengths('GRCop-42', 273.15 + celsius)[0]
        assert yieldAt(25.0) == pytest.approx(np.interp(25.0, [70.0 / 1.8 - 32.0 / 1.8, 200.0], [25.8e3 * psi, 24.0e3 * psi]),
                                              rel = 1e-4)
        assert yieldAt(200.0) == pytest.approx(24.0e3 * psi, rel = 1e-4)
        # NASA measured 25.1 and 25.0 ksi on L-PBF and HIP bars (AIAA-2019-4228, Table 3)
        assert yieldAt(25.0) / psi == pytest.approx(25.1e3, rel = 0.03)
        # Where the table runs over NASA's wrought curve, the wrought one is kept
        assert yieldAt(800.0) == pytest.approx(31.2e6)

#----------------------------------------------------------------------#
# -- The wall -- #
#----------------------------------------------------------------------#

class TestTheWall:

    @pytest.mark.parametrize('ratio', [1.02, 1.1, 1.5])
    def testItsStressIsTheThickCylindersMean(self, ratio):

        '''The mean hoop stress in a thick cylinder's wall, with the mean squeeze through it.'''

        inner, outer = 0.02, 0.02 * ratio
        radius = np.linspace(inner, outer, 20001)
        # Lame's hoop stress. The squeeze through the wall falls from p to nothing, p / 2 in the mean
        hoop = 12.0e6 * inner**2 / (outer**2 - inner**2) * (1.0 + outer**2 / radius**2)
        assert structuralMargins.wallStress(12.0e6, 2.0 * inner, outer - inner) == pytest.approx(
            np.trapezoid(hoop, radius) / (outer - inner) + 6.0e6, rel = 1e-6)

    def testABendIsTheStandardsIntrados(self):

        # KTA 3201.2, eq. A 4-9, in millimeters and megapascals
        p, d, s, r = 12.0, 50.0, 3.0, 75.0
        expected = p * d / (2 * s) * (2 * r - 0.5 * d) / (2 * r - d - s) + p / 2
        assert structuralMargins.wallStress(p * 1e6, d * 1e-3, s * 1e-3, r * 1e-3) == pytest.approx(expected * 1e6)
        # With a thin wall it is the factor the volute carries
        thin = structuralMargins.wallStress(1e6, 0.05, 1e-7, 0.075) / structuralMargins.wallStress(1e6, 0.05, 1e-7)
        assert thin == pytest.approx(toroidalCrotchFactor(0.05, 0.075), rel = 1e-4)

    @pytest.mark.parametrize('bend', [None, 0.06, 0.075, 0.15])
    def testTheWallForAStressCarriesIt(self, bend):

        wall = structuralMargins.wallFor(12.0e6, 0.05, 133.0e6, bend)
        assert structuralMargins.wallStress(12.0e6, 0.05, wall, bend) == pytest.approx(133.0e6)

    def testWhatNoWallHolds(self):

        with pytest.raises(ValueError, match = 'no wall holds'):
            structuralMargins.wallFor(12.0e6, 0.05, 5.0e6)
        with pytest.raises(ValueError, match = 'round a bend'):
            structuralMargins.wallFor(60.0e6, 0.05, 80.0e6, 0.05)

    @pytest.mark.parametrize('turn', [0.0, 45.0, 120.0])
    def testPressureDoesNotBendALine(self, turn):

        '''

        Whatever the route, the pressure on the piece beyond a cut sums to p A along the line at the cut,
        through its middle: no moment.

        '''

        path = feedLines.route((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (-1.0, 0.0, 0.0), 30.0, turn, 50.0, 0.05, 0.06, 0.08)
        radius = 0.02
        grid = np.stack(feedLines.tube(path, radius, path.length, count = 361), axis = -1)
        s = np.linalg.norm(np.diff(grid[:-1].mean(axis = 0), axis = 0), axis = 1)
        cut = int(np.argmax(np.concatenate([[0.0], np.cumsum(s)]) > 0.04))
        beyond = grid[:, cut:]
        # Each quad's area vector and middle, then the closed end's
        a, b, c, d = beyond[:-1, :-1], beyond[1:, :-1], beyond[1:, 1:], beyond[:-1, 1:]
        area, middle = 0.5 * np.cross(c - a, d - b), 0.25 * (a + b + c + d)
        center, along = beyond[:-1, 0].mean(axis = 0), None
        last = beyond[:-1, -1].mean(axis = 0)
        outward = np.sign(np.einsum('ijk,ijk->ij', area, middle - beyond[:-1].mean(axis = 0)[None, :-1]).mean())
        force = outward * area.sum(axis = (0, 1)) + np.pi * radius**2 * path.arrive
        moment = outward * np.cross(middle - center, area).sum(axis = (0, 1)) + np.cross(last - center, np.pi * radius**2 * path.arrive)
        along = np.cross(beyond[1, 0] - center, beyond[90, 0] - center)
        along *= np.sign(along @ path.leave) / np.linalg.norm(along)
        assert force == pytest.approx(np.pi * radius**2 * along, abs = 2e-3 * np.pi * radius**2)
        assert np.linalg.norm(moment) < 2e-3 * np.pi * radius**2 * path.length

#----------------------------------------------------------------------#
# -- The joint -- #
#----------------------------------------------------------------------#

def publishedLimit(r: float, t: float, R: float, T: float) -> float:

    '''

    Limit pressure over yield strength of a plain tee, branch r by t on a run R by T, mean radii (Lee et
    al., 2008, eqs. 1 and 2, fitted to finite-element limit analyses for R/T of 5 to 20).

    '''

    A, B, C = r / R, 2.0 * R / T, t / T
    Q = -(0.4603 * A + 0.1525) * (C - 1.0)**2 + 1.015 * B**-0.297 * (A - 0.52)**4 + 1.127 * B**-0.0505
    f1, f2, k = 1.0 + A**4 / 3.0, 0.5 * np.pi * (1.0 - 3.0 / 16.0 * A**2), 1.0 / (1.0 + C**3)
    g = (1.0 - C / (A * B))**2
    h1 = 1.0 + (0.145 * k * A * math.sqrt(B) * f2 + 0.3185 * A**2 * f1) * g
    h2 = 0.175 * k * A * math.sqrt(B) * g * f2
    return min(Q / math.sqrt(0.25 - 0.5 * h1 + h1**2 + 0.79 * h2**2), 2.0 / math.sqrt(3.0) * C / A, 2.0 / math.sqrt(3.0)) * T / R

def limitLoads() -> dict:

    '''NOVA's own limit analyses, as validation/lineJoint records them.'''

    with open(os.path.join(repositoryRoot, 'validation', 'lineJoint', 'results', 'limitLoads.json'), encoding = 'utf-8') as handle:
        return json.load(handle)

class TestTheJoint:

    def testTheBalanceByHand(self):

        # 10 MPa in a 50 mm bore with a 5 mm wall and a 30 mm bore with a 3 mm wall
        alongA, alongB = math.sqrt(55.0 * 5.0), math.sqrt(33.0 * 3.0)
        metal = 5.0 * alongA + 3.0 * alongB + 15.0
        opened = 25.0 * (15.0 + 3.0 + alongA) + 15.0 * (alongB + 5.0)
        assert structuralMargins.junctionStress(10.0e6, 0.05, 0.005, 0.03, 0.003) == pytest.approx(1e7 * (opened / metal + 0.5))

    def testItIsThePublishedWorkedExamples(self):

        '''

        Stikvoort's worked example, a 273 mm nozzle in a 1600 mm shell at a 150 MPa design stress. With its
        pad and a nozzle length a quarter longer its arithmetic gives the 2.25 MPa it states; without
        either, the balance is `junctionStress`.

        '''

        def allowed(nozzleFactor: float, pad: float) -> float:

            outer, shell, nozzle, neck = 1600.0, 12.0, 273.0, 13.2
            along, up = math.sqrt((outer - shell) * shell), nozzleFactor * math.sqrt((nozzle - neck) * neck)
            opened = 0.5 * (outer - 2.0 * shell) * (along + 0.5 * nozzle) + 0.5 * (nozzle - 2.0 * neck) * (up + shell)
            metal = shell * along + (up + shell) * neck + pad
            return 150.0 / (opened / metal + 0.5)

        assert allowed(1.25, 0.75 * 72.0 * 12.0) == pytest.approx(2.25, abs = 0.005)
        assert allowed(1.0, 0.0) == pytest.approx(150.0 / structuralMargins.junctionStress(1.0, 1.576, 0.012, 0.2466, 0.0132))

    def testItIsTheSameFromEitherBore(self):

        assert structuralMargins.junctionStress(1e7, 0.05, 0.005, 0.03, 0.003) == pytest.approx(
            structuralMargins.junctionStress(1e7, 0.03, 0.003, 0.05, 0.005))

    @pytest.mark.parametrize('slenderness', [5.0, 10.0, 20.0])
    @pytest.mark.parametrize('ratio', [0.4, 0.6, 0.7, 0.8, 1.0])
    def testItErrsToTheSafeSideOfThePublishedLimits(self, slenderness, ratio):

        '''The stress the balance gives over the one a tee's limit pressure implies: 1.12 to 1.26, of which 1.155 is Tresca over von Mises.'''

        for branchWall in (ratio, 1.0):
            run, branch = slenderness, ratio * slenderness
            stress = structuralMargins.junctionStress(1.0, 2.0 * run - 1.0, 1.0, 2.0 * branch - branchWall, branchWall)
            assert 1.11 < stress * publishedLimit(branch, branchWall, run, 1.0) < 1.27

    def testTheWallAJointNeeds(self):

        wall = structuralMargins.junctionWall(12.0e6, 0.05, 0.0024, 0.031, 0.0015, 133.0e6)
        assert wall > 0.0024
        assert structuralMargins.junctionStress(12.0e6, 0.05, wall, 0.031, 0.0015) == pytest.approx(133.0e6, rel = 1e-6)
        # One with metal to spare keeps the line's own wall
        assert structuralMargins.junctionWall(12.0e6, 0.05, 0.010, 0.031, 0.008, 133.0e6) == 0.010
        with pytest.raises(ValueError, match = 'at the joint'):
            structuralMargins.junctionWall(100.0e6, 0.05, 0.02, 0.031, 0.001, 101.0e6)

    def testTheLimitAnalysisReproducesWhatIsKnown(self):

        loads = limitLoads()
        cylinder = loads['cylinder']
        size = cylinder['case']
        exact = 2.0 / math.sqrt(3.0) * math.log(1.0 + size['lineWall'] / size['lineRadius'])
        assert cylinder['limitPressure'] == pytest.approx(exact, rel = 5e-3)
        for name in ('teeA', 'teeB', 'teeC'):
            size = loads[name]['case']
            published = publishedLimit(size['scrollRadius'] + 0.5 * size['scrollWall'], size['scrollWall'],
                                       size['lineRadius'] + 0.5 * size['lineWall'], size['lineWall'])
            assert loads[name]['limitPressure'] == pytest.approx(published, rel = 0.05)

    @pytest.mark.parametrize('name', ['inletPlain', 'inletJoint', 'outletPlain', 'outletJoint', 'narrowJoint'])
    def testItErrsToTheSafeSideOfNovasJoint(self, name):

        '''

        Every joint NOVA draws holds at least the pressure its stress reaches yield at: the balance's, or
        the scroll's own wall's where that is the larger, as it is beside a narrow line.

        '''

        load = limitLoads()[name]
        size = load['case']
        balance = structuralMargins.junctionStress(1.0, 2.0 * size['lineRadius'], size.get('jointWall', size['lineWall']),
                                                   2.0 * size['scrollRadius'], size['scrollWall'])
        scroll = structuralMargins.wallStress(1.0, 2.0 * size['scrollRadius'], size['scrollWall'])
        assert max(balance, scroll) * load['limitPressure'] > 1.0
        assert (scroll > balance) == (name == 'narrowJoint')

    def testANarrowLinesJointIsNoWeakerThanItsScroll(self):

        size, load = limitLoads()['narrowJoint']['case'], limitLoads()['narrowJoint']['limitPressure']
        alone = 2.0 / math.sqrt(3.0) * math.log(1.0 + size['scrollWall'] / size['scrollRadius'])
        assert load == pytest.approx(alone, rel = 0.01)

#----------------------------------------------------------------------#
# -- A line's margins -- #
#----------------------------------------------------------------------#

yieldStrength, ultimate = 199.6e6, 360.0e6

class TestALine:

    def testUnderPressureItsWallAndItsJointMeetWhatTheyAreSizedTo(self):

        line = built(allowable = 133.0e6)
        margins = structuralMargins.lineMargins(line, yieldStrength, ultimate)
        assert {(margin.check, margin.mode) for margin in margins} == {
            (check, mode) for check in ('wall under pressure', 'joint under pressure') for mode in ('yield', 'ultimate')}
        for margin in margins:
            assert margin.stress == pytest.approx(133.0e6, rel = 1e-6)
            # A 44 mm line is under 2 in, so its factor on ultimate is 2.5
            assert margin.factor == (1.1 if margin.mode == 'yield' else 2.5)

    def testASmallLinesJointIsHeldToItsScroll(self):

        '''A 20 mm line takes 4.0 on ultimate, which the scroll beside its joint, sized by the volute's factor, does not meet.'''

        line = built(bore = 0.02, allowable = 90.0e6)
        joint = [margin for margin in structuralMargins.lineMargins(line, yieldStrength, ultimate) if margin.check == 'joint under pressure']
        scroll = structuralMargins.wallStress(line.wallPressure, line.scrollBore, line.scrollWall)
        assert scroll > 90.0e6 and all(margin.stress == pytest.approx(scroll) for margin in joint)
        assert min(margin.value for margin in joint) < 0.0

    def testWithNoUltimateThereAreMarginsOnYieldAlone(self):

        assert {margin.mode for margin in structuralMargins.lineMargins(built(), yieldStrength, None)} == {'yield'}

    def testALoadIsCheckedAtEverySection(self):

        straight = structuralMargins.lineMargins(built(), yieldStrength, ultimate, moment = 100.0)
        bent = structuralMargins.lineMargins(built(turn = 45.0), yieldStrength, ultimate, moment = 100.0)
        loaded = lambda margins: {margin.check for margin in margins if 'load' in margin.check}
        assert loaded(straight) == {'wall under load', 'joint under load'}
        assert loaded(bent) == {'wall under load', 'joint under load', 'bend under load'}

    @pytest.mark.parametrize('turn', [0.0, 60.0])
    def testAtItsMomentCapacityTheLeastMarginIsZero(self, turn):

        line = built(turn = turn)
        moment, section = structuralMargins.lineMomentCapacity(line, yieldStrength, ultimate)
        margins = structuralMargins.lineMargins(line, yieldStrength, ultimate, moment = moment)
        least = structuralMargins.worst([margin for margin in margins if 'load' in margin.check])
        assert moment > 0.0 and least.value == pytest.approx(0.0, abs = 1e-9) and least.check == f'{section} under load'

    def testAStraightPipeInBending(self):

        # B1 = 0.5 and B2 = 1: half the pressure's hoop and the bending of a tube
        bore, wall = 0.05, 0.003
        outer = bore + 2.0 * wall
        bending = 500.0 * 0.5 * outer / (np.pi / 64.0 * (outer**4 - bore**4))
        assert structuralMargins.lineLoadStress('wall', 10.0e6, bore, wall, 0.0, 500.0, 0.2) == pytest.approx(
            0.5 * 10.0e6 * outer / (2.0 * wall) + bending)
        # A force bends by its arm and pulls by its size
        metal = 0.25 * np.pi * (outer**2 - bore**2)
        assert structuralMargins.lineLoadStress('wall', 0.0, bore, wall, 2500.0, 0.0, 0.2) == pytest.approx(bending + 2500.0 / metal)

    def testTheIndicesRoundABend(self):

        # KTA 3201.2, eqs. 8.4-34 and 8.4-35: h = 4 s R / d_m^2, B1 = 0.4 h - 0.1 and B2 = 1.3 / h^(2/3)
        h = 4.0 * 3.0 * 75.0 / 53.0**2
        assert structuralMargins.bendIndices(0.05, 0.003, 0.075) == (pytest.approx(0.4 * h - 0.1), pytest.approx(1.3 / h**(2.0 / 3.0)))
        assert structuralMargins.bendIndices(0.05, 0.05, 0.5) == (0.5, 1.0)

    def testAForceWorksThroughItsArm(self):

        line = built(length = 0.2)
        stresses = {}
        for margin in structuralMargins.lineMargins(line, yieldStrength, ultimate, force = 100.0):
            stresses[margin.check] = margin.stress
        arm = line.length + line.jointOffset
        asMoment = structuralMargins.lineMargins(line, yieldStrength, ultimate, moment = 100.0 * arm)
        joint = next(margin for margin in asMoment if margin.check == 'joint under load')
        # The pull itself is all that is left between the two
        assert 0.0 < stresses['joint under load'] - joint.stress < 1.0e6

    @pytest.mark.parametrize('name', ['inletAlongScroll', 'inletAcrossScroll', 'outletAlongScroll', 'outletAcrossScroll'])
    def testTheJointsIndexErrsToTheSafeSide(self, name):

        '''The moment at which the index brings the joint to yield, against the one the limit analysis collapses it at.'''

        load = limitLoads()[name]
        size = load['case']
        bore, wall, pressure = 2.0 * size['lineRadius'], size['jointWall'], size['pressure']
        joint = max(structuralMargins.junctionStress(pressure, bore, wall, 2.0 * size['scrollRadius'], size['scrollWall']),
                    structuralMargins.wallStress(pressure, 2.0 * size['scrollRadius'], size['scrollWall']))
        still, one = (structuralMargins.lineLoadStress('joint', pressure, bore, wall, 0.0, moment, 0.0, jointStress = joint)
                      for moment in (0.0, 1.0))
        assert load['limitMoment'] > (1.0 - still) / (one - still)

#----------------------------------------------------------------------#
# -- A roofed section -- #
#----------------------------------------------------------------------#

def roofReadings() -> dict:

    with open(os.path.join(repositoryRoot, 'validation', 'roofBending', 'results', 'roofSection.json'), encoding = 'utf-8') as handle:
        return json.load(handle)

def fine(cases: list) -> list:

    return [case for case in cases if case['size'] < 0.2 * case['wall']]

def frameAt(case: dict) -> tuple:

    """The frame's stress over the pressure, without the credit, at each of the solution's stations, and its greatest."""

    wall, limit = case['wall'], math.radians(case['overhangAngle'])
    membrane, moment = structuralMargins.roofFrame(wall, case['overhangAngle'])
    stress = membrane / wall + 6.0 * np.abs(moment) / wall**2
    count, flat = 1500, (1.0 + 0.5 * wall) * math.tan(limit)
    # The centerline's apex stands half a wall's tan(limit) back along the flat from the bore's
    places = [(reading['fromApex'] * math.tan(limit) + 0.5 * wall * math.tan(limit)) / flat * (count - 1)
              for reading in case['readings']]
    return np.interp(places, np.arange(count), stress[:count]), float(stress.max())

class TestARoof:

    def testAPlainCircleCarriesItsPressureInMembrane(self):

        membrane, moment = structuralMargins.roofFrame(0.1, 0.0)
        assert membrane == pytest.approx(np.ones_like(membrane), abs = 1e-5)
        assert np.abs(moment).max() < 1e-9

    def testTheSolverReproducesLame(self):

        for ring in fine(roofReadings()['rings']):
            assert ring['hoopAtBore'] == pytest.approx(ring['lameAtBore'], rel = 1e-3)
            assert ring['hoopMean'] == pytest.approx(ring['lameMean'], rel = 1e-4)

    def testTheSolutionIsConvergedInTheMesh(self):

        cases = roofReadings()['roofs']
        for wall in {case['wall'] for case in cases}:
            coarse, finer = sorted((case for case in cases if case['wall'] == wall), key = lambda case: -case['size'])
            assert finer['worst'] == pytest.approx(coarse['worst'], rel = 0.07)

    def testTheFrameFollowsTheSolutionAlongAThinWall(self):

        case = next(case for case in fine(roofReadings()['roofs']) if case['wall'] == 0.1)
        frame, _ = frameAt(case)
        for reading, value in zip(case['readings'], frame):
            solution = abs(reading['membrane']) + abs(reading['bendingAtBore'])
            # Mid-flat the bending changes sign and is small, so there the comparison is against the wall's peak
            assert abs(value - solution) <= (0.05 * solution if solution > 0.25 * case['worst'] else 0.02 * case['worst'])

    def testReadAtTheApexTheFrameErrsToTheSafeSide(self):

        for case in fine(roofReadings()['roofs']):
            _, greatest = frameAt(case)
            assert case['worst'] <= greatest <= 1.5 * case['worst']

    def testASizedRoofHoldsItsStress(self):

        pressure, allowable = 12.0e6, 120.0e6
        ratio = structuralMargins.roofWallRatio(pressure, allowable, 45.0)
        assert structuralMargins.roofStress(pressure, 0.02, ratio * 0.02, 45.0) == pytest.approx(allowable, rel = 1e-6)
        assert structuralMargins.roofStress(pressure, 0.02, 1.2 * ratio * 0.02, 45.0) < allowable
        with pytest.raises(ValueError, match = 'no roofed wall'):
            structuralMargins.roofWallRatio(pressure, 0.52 * pressure, 45.0)

class TestATaperedCrown:

    '''The wall that thickens toward the roof's apex (`roofCrown`), against validation/roofBending/taperedCrown.py's record.'''

    @pytest.fixture(scope = 'class')
    def study(self):

        with open(os.path.join(repositoryRoot, 'validation', 'roofBending', 'results', 'taperedCrown.json'), encoding = 'utf-8') as handle:
            return json.load(handle)

    def testItsCutsReadTheSolutionsStress(self):

        for case in fine(roofReadings()['roofs']):
            thickness, membrane, moment = (values[1:201] for values in roofCrown.cutForces(case['wall'], 45.0, 45.0))
            stress = np.abs(membrane) / thickness + 6.0 * np.abs(moment) / thickness**2
            for reading in case['readings']:
                if reading['fromApex'] > 0.03:
                    cut = np.interp(reading['fromApex'], np.linspace(0.0, 1.0, 200), stress)
                    solution = abs(reading['membrane']) + abs(reading['bendingAtBore'])
                    assert cut == pytest.approx(solution, rel = 0.03 if case['wall'] == 0.5 else 0.01)

    def testTheForcesBalanceTheBore(self):

        # At the bottom of the ring the cut carries what is left of the pressure across the axis
        for side, angle in ((0.1, 60.0), (0.3, 50.0)):
            thickness, membrane, moment = roofCrown.cutForces(side, angle, 45.0)
            assert membrane[0] + membrane[-1] == pytest.approx(1.0 + math.sqrt(2.0), rel = 1e-3)
            assert thickness[-1] == pytest.approx(side)
            assert thickness[0] == pytest.approx((1.0 + side) / math.cos(math.radians(angle)) - math.sqrt(2.0))

    def testTheTableHoldsBetweenItsPoints(self, study):

        for case in study['between']:
            force, moment = roofCrown.apexForces(case['side'], case['shellAngle'], case['limit'])
            assert force == pytest.approx(case['force'], rel = 3e-4)
            assert moment == pytest.approx(case['moment'], rel = 5e-3)

    def testTheCollapseSolverReproducesAThickCylinder(self, study):

        for ring in study['rings']:
            assert ring['exact'] == pytest.approx(2.0 / math.sqrt(3.0) * math.log(1.0 + ring['wall']))
            assert ring['collapse'] == pytest.approx(ring['exact'], rel = 2e-3)

    def testEverySizedSectionCollapsesWellPastItsDesignPressure(self, study):

        for case in study['collapse']:
            assert case['collapse'] == pytest.approx(case['collapseCoarse'], rel = 0.04)
            assert case['collapseOverDesign'] > (1.35 if case['crown'] == 'tapered' else 2.4)
            if case['crown'] == 'tapered':
                assert roofCrown.sizeCrown(1.0, case['allowableOverPressure'], case['limit']) == pytest.approx(
                    (case['side'], case['shellAngle']), rel = 1e-3)

    def testASizedCrownHoldsItsStressInLessMetal(self):

        pressure, allowable = 12.0e6, 120.0e6
        side, angle = roofCrown.sizeCrown(pressure, allowable, 45.0)
        assert roofCrown.crownStress(pressure, 0.02, side * 0.02, angle, 45.0) == pytest.approx(allowable, rel = 1e-3)
        uniform = structuralMargins.roofWallRatio(pressure, allowable, 45.0)
        assert roofCrown.roofShape('uniform', pressure, allowable, 45.0) == (uniform, 45.0)
        assert roofCrown.metalArea(side, angle, 45.0) < 0.6 * roofCrown.metalArea(uniform, 45.0, 45.0)

    def testAreaIsTheDrawnSections(self):

        from NOVA import printPreparation

        turns = np.linspace(0.0, 2.0 * np.pi, 4001)[:-1]

        def area(radius, angle):

            x, r, _ = printPreparation.roofSection(radius * np.cos(turns), 10.0 + radius * np.sin(turns), 1.0, angle)
            return 0.5 * abs(np.dot(x, np.roll(r, -1)) - np.dot(r, np.roll(x, -1)))

        assert area(1.2, 60.0) - area(1.0, 45.0) == pytest.approx(roofCrown.metalArea(0.2, 60.0, 45.0), rel = 1e-4)

    def testLoadsAndLimitsItCannotHoldAreRefused(self):

        with pytest.raises(ValueError, match = 'overhang limits from 30 to 60'):
            roofCrown.sizeCrown(1.0, 10.0, 25.0)
        with pytest.raises(ValueError, match = 'no tapered roof'):
            roofCrown.sizeCrown(1.0, 1.2, 45.0)

    def testAVoluteWithASteeperShellIsReadOnIt(self):

        from types import SimpleNamespace

        scroll = SimpleNamespace(hydraulicDiameter = np.array([0.04, 0.03]), wallThickness = np.array([0.004, 0.003]),
                                 sectionBendRadius = np.array([0.12, 0.115]), roofShellAngle = 62.0)
        margins = structuralMargins.voluteMargins('outlet volute', scroll, 10.0e6, 180.0e6, 360.0e6, roofAngle = 45.0)
        roof = [margin for margin in margins if margin.check == 'roof under pressure']
        assert roof[0].stress == pytest.approx(roofCrown.crownStress(10.0e6, 0.02, 0.004, 62.0, 45.0), rel = 1e-6)

class TestAPointedArch:

    '''The pointed arch that would replace the flat roof, as validation/roofBending/pointedArch.py recorded it.'''

    @pytest.fixture(scope = 'class')
    def study(self):

        with open(os.path.join(repositoryRoot, 'validation', 'roofBending', 'results', 'pointedArch.json'), encoding = 'utf-8') as handle:
            return json.load(handle)

    def testNoArchOfASmallerRadiusMeetsTheBoreAndTheLimit(self, study):

        assert study['smallestArchRadius'] == pytest.approx(1.0 / (1.0 - math.sin(math.radians(study['overhangAngle']))))

    def testItsFlatRoofIsTheOneNovaSizes(self, study):

        flat = next(case for case in study['frame'] if case['archRadius'] is None)
        assert flat['sizedWall'] == pytest.approx(structuralMargins.roofWallRatio(1.0, study['allowableOverPressure'],
                                                                                  study['overhangAngle']), rel = 1e-6)

    def testTheFrameSizesEveryArchThickerThanTheFlatRoof(self, study):

        flat, *arches = sorted(study['frame'], key = lambda case: -1.0 if case['archRadius'] is None else 1.0 / case['archRadius'])
        assert all(arch['sizedWall'] > flat['sizedWall'] for arch in arches)
        walls = [arch['sizedWall'] for arch in arches]
        assert walls == sorted(walls), 'the smaller the arch radius, the thicker its wall'

    def testTheSolutionFindsEveryArchCarryingMoreThanTheFlatRoof(self, study):

        for case in study['solution']:
            if case['archRadius'] is not None:
                flat = next(other for other in study['solution']
                            if other['archRadius'] is None and other['wall'] == case['wall'] and other['size'] == case['size'])
                assert case['largest'] > 1.1 * flat['largest']

#----------------------------------------------------------------------#
# -- A volute and its skirt -- #
#----------------------------------------------------------------------#

class TestAVolute:

    def scroll(self):

        from types import SimpleNamespace

        return SimpleNamespace(hydraulicDiameter = np.array([0.04, 0.03, 0.02]), wallThickness = np.array([0.003, 0.0025, 0.002]),
                               sectionBendRadius = np.array([0.12, 0.115, 0.11]))

    def testItsWallIsTheMeanStressAtTheCrotch(self):

        margins = structuralMargins.voluteMargins('outlet volute', self.scroll(), 10.0e6, 180.0e6, 360.0e6)
        expected = max(structuralMargins.wallStress(10.0e6, d, s, r) for d, s, r in zip([0.04, 0.03, 0.02], [0.003, 0.0025, 0.002],
                                                                                         [0.12, 0.115, 0.11]))
        assert {(margin.check, margin.mode, margin.factor) for margin in margins} == {
            ('wall under pressure', 'yield', 1.1), ('wall under pressure', 'ultimate', 1.5)}
        assert all(margin.stress == pytest.approx(expected) for margin in margins)

    def testARoofAddsItsCheck(self):

        margins = structuralMargins.voluteMargins('outlet volute', self.scroll(), 10.0e6, 180.0e6, 360.0e6, roofAngle = 45.0)
        roof = [margin for margin in margins if margin.check == 'roof under pressure']
        assert len(roof) == 2 and roof[0].stress == pytest.approx(structuralMargins.roofStress(10.0e6, 0.02, 0.003, 45.0))

    def testASkirtIsCheckedOnStrain(self):

        from NOVA.materials import wallMaterialCurves

        curves = wallMaterialCurves('GRCop-42')
        [margin] = structuralMargins.skirtMargins('outlet skirt', 'GRCop-42', 250.0, (30.0, 250.0))
        strain = max(curves['cte']) * 220.0
        assert (margin.quantity, margin.factor) == ('strain', 2.08)
        assert margin.stress == pytest.approx(strain)
        # Both temperatures lie under the store's range, where its elongation is held at its first value
        assert margin.value == pytest.approx(curves['elongation'][0] / 100.0 / (2.08 * strain) - 1.0)

    @pytest.mark.parametrize('stiffness', [0.1, 1.0, 10.0])
    def testTheSkirtsStrainBoundsTwoRingsTiedTogether(self, stiffness):

        # Two rings joined so they share a radius, one at 220 K over the other: each ring's own strain,
        # from equilibrium of the force between them, is a share of the free mismatch and never more
        expansion, spread = 17.0e-6, 220.0
        first = expansion * spread / (1.0 + stiffness)
        second = expansion * spread * stiffness / (1.0 + stiffness)
        assert first + second == pytest.approx(expansion * spread)
        [margin] = structuralMargins.skirtMargins('inlet skirt', 'GRCop-42', 30.0, (30.0, 250.0))
        assert max(first, second) <= margin.stress

#----------------------------------------------------------------------#
# -- The jacket -- #
#----------------------------------------------------------------------#

class TestTheJacket:

    def testAPlainCylinderCarriesItsGasPressureRound(self):

        hoop, along, radial = structuralMargins.jacketStresses([0.0, 0.1], [0.1, 0.1], [5.0e6, 5.0e6], [0.0, 0.0], 0.001, 0.002, 0.0)
        assert hoop == pytest.approx(5.0e6 * 0.1 / 0.003)
        assert along == pytest.approx([0.0, 0.0]) and radial == pytest.approx([0.0, 0.0])

    def testTheCoolantInTheCutChannelAddsItsShare(self):

        plain, _, _ = structuralMargins.jacketStresses([0.0, 0.1], [0.1, 0.1], [5.0e6, 5.0e6], [0.0, 0.0], 0.001, 0.002, 12.0e6)
        cut, _, radial = structuralMargins.jacketStresses([0.0, 0.1], [0.1, 0.1], [5.0e6, 5.0e6], [0.008, 0.008], 0.001, 0.002, 12.0e6)
        assert cut - plain == pytest.approx(12.0e6 * 0.008 / 0.003)
        assert radial == pytest.approx(-6.0e6)

    def testAWideningNozzlePushesItsJacketForward(self):

        # A cone at one pressure: the push on everything downstream is p pi (r_exit^2 - r^2), in compression
        x, r = np.linspace(0.0, 0.5, 11), np.linspace(0.1, 0.3, 11)
        _, along, _ = structuralMargins.jacketStresses(x, r, np.full(11, 1.0e5), np.zeros(11), 0.001, 0.002, 0.0, beyond = 500.0)
        push = 1.0e5 * math.pi * (0.3**2 - r**2) + 500.0
        assert along == pytest.approx(-push / (2.0 * math.pi * (r + 0.001) * 0.003))

    def testItsStrengthIsBothLigamentsTogether(self):

        args = ([0.0, 0.1], [0.1, 0.1], [5.0e6, 5.0e6], [0.008, 0.008])
        margins = structuralMargins.jacketMargins(*args, [293.15, 293.15], 0.001, 0.002, 12.0e6, 293.15, 'GRCop-42')
        yieldStrength, ultimate = structuralMargins.strengths('GRCop-42', 293.15)
        assert [(margin.mode, margin.factor) for margin in margins] == [('yield', 1.1), ('ultimate', 1.5)]
        assert margins[0].strength == pytest.approx(yieldStrength) and margins[1].strength == pytest.approx(ultimate)
        hot = structuralMargins.jacketMargins(*args, [800.0, 800.0], 0.001, 0.002, 12.0e6, 293.15, 'GRCop-42')
        assert hot[0].strength == pytest.approx((structuralMargins.strengths('GRCop-42', 800.0)[0] + 2.0 * yieldStrength) / 3.0)

    def testTheShellItNeedsBringsItsMarginToZero(self):

        args = ([0.0, 0.1], [0.1, 0.1], [6.0e6, 6.0e6], [0.008, 0.008], [600.0, 600.0], 0.001)
        rest = (12.0e6, 293.15, 'GRCop-42')
        shell = structuralMargins.jacketShellNeeded(*args, 0.002, *rest)
        assert shell > 0.002
        least = min(margin.value for margin in structuralMargins.jacketMargins(*args, shell, *rest))
        assert least == pytest.approx(0.0, abs = 1e-6)
        assert structuralMargins.jacketShellNeeded(*args, 0.01, *rest) == 0.01

#----------------------------------------------------------------------#
# -- The hot wall -- #
#----------------------------------------------------------------------#

class TestTheHotWall:

    @pytest.fixture(scope = 'class')
    def study(self):

        with open(os.path.join(repositoryRoot, 'validation', 'hotWall', 'results', 'ligament.json'), encoding = 'utf-8') as handle:
            return json.load(handle)

    @pytest.mark.parametrize('width', [2.0, 5.0, 12.0])
    def testSharpCornersAreTheFixedBeam(self, width):

        # Roark, both ends fixed under a uniform load: M = p w^2 / 12 at the ends, so 6 M / t^2 = w^2 / 2
        bending, shear = structuralMargins.ligamentRatio(width)
        assert bending == pytest.approx(0.5 * width**2, rel = 1e-5)
        assert shear == pytest.approx(0.5 * width, rel = 1e-12)

    def testEveryCircleHasAnAnswer(self):

        # At a circle's edge the arc's height is the root of a difference that is zero but for rounding. Over these widths
        # the difference rounds under zero with a 64 bit Windows Python, and the rest look for others
        widths = [10.465023509645366, 4.006891103610226, 7.244171662111661, *np.random.default_rng(2).uniform(2.0, 20.0, 3000)]
        ratios = np.array([structuralMargins.ligamentRatio(float(width), 0.5 * float(width), 41) for width in widths])
        assert np.all(np.isfinite(ratios))
        order = np.argsort(widths)
        assert np.all(np.diff(ratios[order], axis = 0) > 0.0)

    def testADeepCircleTendsToJefferysFace(self):

        # Jeffery (1921): 4 a^2 / (d^2 - a^2) on the free face over the hole, d = a + t
        def short(radius):

            return structuralMargins.ligamentRatio(2.0 * radius, radius, 20001)[0] / (4.0 * radius**2 / (1.0 + 2.0 * radius)) - 1.0

        assert short(2000.0) == pytest.approx(0.0, abs = 0.01)
        assert abs(short(2000.0)) < abs(short(200.0)) < abs(short(20.0))

    def testTheSolverIsJefferys(self, study):

        fine = [case for case in study['jeffery'] if case['size'] == 0.125]
        assert len(fine) == 2
        for case in fine:
            assert case['exact'] == pytest.approx(4.0 * case['radius']**2 / (1.0 + 2.0 * case['radius']))
            assert abs(case['error']) < 0.0012

    def testTheBeamIsOnTheSafeSideOfTheSolution(self, study):

        cases = study['circles'] + study['rectangles']
        ratios = [structuralMargins.ligamentRatio(case['width'], case['corner'])[0] / case['worst'] for case in cases]
        assert len(ratios) == 16 and 1.14 < min(ratios) and max(ratios) < 2.65

    def margins(self, **changes):

        inputs = {**dict(axial = [0.0, 0.1], width = [0.004, 0.006], corner = 0.0, hotWall = 0.001, gasPressure = [5.0e6, 1.0e6],
                         coolantPressure = 6.0e6, wallTemperature = [800.0, 500.0], coldest = 100.0, material = 'GRCop-42'), **changes}
        return structuralMargins.hotWallMargins(**inputs)

    def testEachLoadIsReadAtItsWorstStation(self):

        onYield, onUltimate, onStrain = self.margins()
        # 5 MPa over a 6 mm span: 18 p on a sharp beam, less the 1.5 credit
        assert onYield.stress == pytest.approx(5.0e6 * 18.0 / 1.5, rel = 1e-5)
        assert onYield.strength == pytest.approx(structuralMargins.strengths('GRCop-42', 500.0)[0])
        assert (onYield.factor, onUltimate.factor, onStrain.factor) == (1.10, 1.5, 2.08)
        assert onStrain.stress == pytest.approx(2.0 * 19.0e-6 * 700.0) and onStrain.check.endswith('x = 0 mm')
        assert onStrain.strength == pytest.approx(0.2014, abs = 1e-4)
        assert self.margins(corner = 0.001)[2].stress == pytest.approx(structuralMargins.strainGathers * onStrain.stress)

    def testAShortSpanIsReadInShear(self):

        onYield = self.margins(width = [0.001, 0.001], gasPressure = [0.0, 0.0])[0]
        assert onYield.stress == pytest.approx(6.0e6)

    def testNoLoadIsNoLimit(self):

        margins = self.margins(gasPressure = [6.0e6, 6.0e6], wallTemperature = [100.0, 100.0])
        assert all(np.isfinite(margin.value) and margin.value > 10.0 for margin in margins)

    @pytest.mark.parametrize('family, width, corner', [('circle', 0.004, 0.002), ('helical', 0.002, 0.0005), ('rectangular', None, 0.0005)])
    def testEachFamilysSpan(self, family, width, corner):

        engine = SimpleNamespace(channelDepthTrimmed = np.full(5, 0.004), channelType = family, channelAspectRatio = 2.0, nChannel = 60,
                                 channelCornerRadius = 0.0005, infillThickness = 0.001, hotWallThickness = 0.001,
                                 xRegenNozzleTrimmed = np.linspace(0.0, 0.1, 5), rRegenNozzleTrimmed = np.full(5, 0.05))
        found, corners = structuralMargins.channelSpans(engine)
        assert found == pytest.approx(np.full(5, 2.0 * math.pi * 0.051 / 60 - 0.001 if width is None else width))
        assert corners == pytest.approx(np.full(5, corner))

    def testTheMetalUnderACoatingIsRead(self):

        state = chamberAndNozzle()
        state.channelType = 'circle'
        bare = structuralMargins.checkHotWall(state)[0]
        state.channelThermalResults = {'metalWallTemperature': np.full(41, 400.0)}
        coated = structuralMargins.checkHotWall(state)[0]
        assert coated[-1].stress < bare[-1].stress
        # The ring reads the same metal
        assert structuralMargins.ringLoads(state)['hotWallTemperature'] == pytest.approx(np.full(41, 400.0), abs = 0.0)

    def testANegativeMarginIsAWarning(self):

        state = chamberAndNozzle()
        state.channelType, state.hotWallThickness, state.channelDepthTrimmed = 'circle', 0.0003, np.full(41, 0.012)
        _, summary, warning = structuralMargins.checkHotWall(state)
        assert 'Hot wall: least margin -' in summary and 'thicker hot wall' in warning

#----------------------------------------------------------------------#
# -- The ribs, and the jacket's section in finite elements -- #
#----------------------------------------------------------------------#

def splitJacket(**changes):

    '''A plain cylinder of 30 circles 6 mm across that split in two over its middle.'''

    blend = np.array([0.0, 0.0, 0.25, 0.5, 1.0, 1.0])
    return SimpleNamespace(**{**dict(
        channelDepthTrimmed = np.full(6, 0.006), channelType = 'circle', nChannel = 30, infillThickness = 0.001, hotWallThickness = 0.001,
        xRegenNozzleTrimmed = np.linspace(0.0, 0.1, 6), rRegenNozzleTrimmed = np.full(6, 0.08), channelSplitBlend = blend,
        channelThermalResults = {'wallTemperature': np.full(6, 700.0), 'coldWallTemperature': np.full(6, 600.0)}), **changes})

class TestThePartsCut:

    '''What the finite elements of the fused part say of the bodies checked one at a time (`validation/partCut`).'''

    @pytest.fixture(scope = 'class')
    def runs(self):

        found = {}
        for path in glob.glob(os.path.join(repositoryRoot, 'validation', 'partCut', 'results', '*.json')):
            with open(path, encoding = 'utf-8') as handle:
                found[os.path.splitext(os.path.basename(path))[0]] = json.load(handle)
        return found

    def testTheScrollOutlastsItsMouth(self, runs):

        '''With the jacket and the mouth kept elastic, the scroll carries every load tried.'''

        assert runs['sliceScroll']['collapse']['times'] == pytest.approx(2.5)

    def testTheLineTakesNothingOffTheMouth(self, runs):

        '''The wedge with the outlet's line in it collapses at its mouth, over the slices on the same neck.'''

        slices = [entry['solved'] for entry in runs['mouths']['slices'] if entry['engine'] == 'NOVANozzle' and entry['heldBy'] == 'neck']
        assert len(slices) == 3 and max(slices) < runs['wedge']['collapse']['times'] < 1.1 * min(slices)

    def testHardeningCarriesTheSinglePassPastYield(self, runs):

        '''At its own pressure the thin mouth strains as far as the alloy stretches, the shipped engine's a few percent.'''

        def strain(run):
            return np.interp(1.0, run['collapse']['timesSolved'], run['collapse']['plasticStrain'])

        assert strain(runs['singlePassHardening']) == pytest.approx(0.29, abs = 0.02)
        assert strain(runs['sliceHardening']) < 0.05

    def testTheLinesCrotchIsUnderItsBound(self, runs):

        '''The factor times the wall's stress bounds the line's fillet and the aft one, and not the forward one on the neck.'''

        allowable = 177.61 / 1.5
        for run in (runs['wedge'], runs['wedgeFine']):
            over = {entry['name']: entry['principal_MPa'] / (entry['factor'] * allowable) for entry in run['pressure']}
            assert over['outlet line blend'] < 0.65 and over['outlet volute aft blend'] < 0.45
            assert 1.3 < over['outlet volute forward blend'] < 1.5

class TestTheRibs:

    @pytest.fixture(scope = 'class')
    def sections(self):

        with open(os.path.join(repositoryRoot, 'validation', 'pitchSection', 'results', 'jacket.json'), encoding = 'utf-8') as handle:
            return json.load(handle)

    def testTheRibCarriesWhatTheChannelOpens(self):

        onYield, onUltimate = structuralMargins.ribMargins([0.0, 0.1], [0.004, 0.009], [0.001, 0.0015], 8.0e6, [500.0, 300.0], 'GRCop-42')
        assert onYield.stress == pytest.approx(8.0e6 * 6.0) and onYield.check.endswith('x = 100 mm')
        assert (onYield.factor, onUltimate.factor, onYield.model) == (1.10, 1.5, 'ribMargins')
        assert onYield.strength == pytest.approx(structuralMargins.strengths('GRCop-42', 300.0)[0])

    def testARibBetweenCirclesIsReadAtTheirMiddle(self):

        only, = structuralMargins.channelRibs(splitJacket(channelSplitBlend = None))
        assert only['opened'] == pytest.approx(np.full(6, 0.006), abs = 0.0)
        assert only['rib'] == pytest.approx(np.full(6, 2.0 * math.pi * 0.084 / 30 - 0.006))
        assert only['temperature'] == pytest.approx(np.full(6, 600.0), abs = 0.0)
        # The packing leaves no rib under infillThickness
        assert structuralMargins.channelRibs(splitJacket(channelSplitBlend = None, infillThickness = 0.02))[0]['rib'].min() == 0.02

    def testASplittingChannelPullsOnOneRib(self):

        only, = structuralMargins.channelRibs(splitJacket())
        parent = 2.0 * math.pi * 0.084 / 30
        assert only['opened'] == pytest.approx([0.006, 0.006, 0.006 + 0.125 * parent, 0.006 + 0.25 * parent, 0.012, 0.012])
        assert only['opened'] + only['rib'] == pytest.approx(np.full(6, parent))

    @pytest.mark.parametrize('angle', [0.0, 40.0])
    def testAHelixsRibIsWhatItsSpacingLeaves(self, angle):

        engine = splitJacket(channelType = 'helical', channelAspectRatio = 1.5, channelCornerRadius = 0.0005, channelSplitBlend = None,
                             channelHelixAngle = angle)
        only, = structuralMargins.channelRibs(engine)
        assert only['opened'] == pytest.approx(np.full(6, 0.004))
        spacing = 2.0 * np.pi * 0.081 * np.cos(np.radians(angle)) / 30
        assert only['rib'] == pytest.approx(np.full(6, spacing - 0.004))

    def testWithoutASolvedJacketThereAreNone(self):

        assert structuralMargins.channelRibs(splitJacket(channelThermalResults = None)) is None
        assert structuralMargins.channelRibs(splitJacket(channelDepthTrimmed = None)) is None

    def testTheSolversLimitIsThePlainRings(self, sections):

        assert abs(sections['ringLimit']['error_percent']) < 0.01

    def testTheLeastOfTheChecksErrsToTheSafeSide(self, sections):

        # The ring, the hot wall's bending and the ribs, each on the hot wall's own temperature, against all three in one solution
        ratios = [entry['limit'] / entry['closedAtThisTemperature'] for entry in sections['sections']]
        assert len(ratios) == 29 and 1.0 < min(ratios) and max(ratios) < 1.8

    def testTheBellCollapsesWithItsRibs(self, sections):

        bell = [entry for entry in sections['sections'] if entry['axial'] > 0.2]
        assert len(bell) == 19
        for entry in bell:
            assert entry['nova']['ribLimit'] < min(entry['nova']['ringLimit'], entry['nova']['wallLimit'])
        ratios = [entry['limit'] / entry['nova']['ribLimit'] for entry in bell]
        assert 1.1 < min(ratios) and max(ratios) < 1.25

    def testTheStrainARoundChannelGathers(self, sections):

        # Over the free mismatch at the section's own wall temperature
        inlet, gathered = 30.0, []
        hotter = [study for study in sections['studies'] if study['coolantFilm'] < 1.0]
        assert len(hotter) == 1 and hotter[0]['gasSide'] > 900.0
        for entry in sections['sections'] + hotter:
            free = entry['nova']['freeStrain'] * (entry['gasSide'] - inlet) / (entry['nova']['gasSide'] - inlet)
            assert entry['strain'] < 1.1 * free
            gathered.append(entry['strainLargest'] / free)
        assert max(gathered) == pytest.approx(structuralMargins.strainGathers, abs = 0.05)

#----------------------------------------------------------------------#
# -- On the engine -- #
#----------------------------------------------------------------------#

def ringWithBending(nozzle, shell) -> np.ndarray:

    '''

    The ring's margin on yield at every station with the hot wall's bending taken out of its share.

    A rectangular section under a moment m and a force n, each over its own limit, yields through at
    m + n^2 = 1, so the bending the coolant puts in the hot wall leaves it sqrt(1 - m) of its strength
    for the ring's force.

    '''

    loads, spans = structuralMargins.ringLoads(nozzle), structuralMargins.channelSpans(nozzle)
    wall, factor = loads['hotWall'], loads['factors'].onYield
    hot = np.array([structuralMargins.strengths(loads['material'], value)[0] for value in loads['hotWallTemperature']])
    cold = structuralMargins.strengths(loads['material'], loads['shellTemperature'])[0]
    bending = np.array([structuralMargins.ligamentRatio(float(width / wall), float(corner / wall))[0] for width, corner in zip(*spans)])
    moment = factor * (loads['coolantPressure'] - loads['gasPressure']) * bending / 1.5 / hot
    stresses = structuralMargins.jacketStresses(loads['axial'], loads['gasRadius'], loads['gasPressure'], loads['channelDepth'],
                                                wall, shell, loads['coolantPressure'], loads['beyond'])
    strength = (hot * wall * np.sqrt(np.clip(1.0 - moment, 0.0, None)) + cold * shell) / (wall + shell)
    return strength / (factor * np.ptp(np.vstack(stresses), axis = 0)) - 1.0

class TestOnTheEngine:

    @pytest.fixture(scope = 'class')
    def volutes(self):

        '''The shipped engine's volute build, its jacket solved once.'''

        from NOVA import Nozzle

        nozzle = Nozzle()
        with open(os.path.join(repositoryRoot, 'src', 'NOVA', 'assets', 'NOVANozzle.json'), encoding = 'utf-8') as handle:
            config = json.load(handle)
        config.update(plotsEnabled = False, export = False, fusedPart = 'off', makePlume = False)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            nozzle.generateNozzle(configPath = config)
        return nozzle

    def built(self, nozzle, **changes):

        for key, value in {**dict(inletLineFitting = 'grayloc', outletLineFitting = 'grayloc', inletLineForce = 0.0, inletLineMoment = 0.0,
                                  outletLineForce = 0.0, outletLineMoment = 0.0, pressureFOS = None), **changes}.items():
            setattr(nozzle, key, value)
        nozzle.generateRegenVolutes()
        return nozzle

    def testWithNoLineTheBodiesAreChecked(self, volutes):

        bodies = {margin.body for margin in volutes.structuralMargins}
        assert bodies == {'jacket', 'hot wall', 'inlet manifold', 'outlet volute', 'inlet skirt', 'outlet skirt'}

    def testASkirtEndsClearOfTheJacket(self, volutes):

        # The jacket falls toward the axis under the inlet manifold's forward side, so the skirt ends where
        # the section stands off the jacket's outside by the crevice's width, and leaves the rest of it alone
        def shell(nozzle) -> np.ndarray:

            x, y, z = (getattr(nozzle, f'{axis}InletVoluteShell') for axis in 'xyz')
            return 1e3 * np.stack([x, np.hypot(y, z)], axis = -1).astype(float)

        def off(point: np.ndarray, line: np.ndarray) -> float:

            return float(np.linalg.norm(point - printPreparation._nearest(point, line)[0]))

        plain = copy.copy(volutes)
        plain.inletVoluteSkirt = 'off'
        plain.generateRegenVolutes()
        outside = 1e3 * np.column_stack([volutes.xNozzleShell, volutes.rNozzleShell]).astype(float)
        ends = []
        for before, after in zip(shell(plain), shell(volutes)):
            onSection = np.array([off(point, before) < 1e-6 for point in after])
            clear = np.array([off(point, outside) for point in after])
            above = after[:, 1] > np.interp(after[:, 0], *outside[np.argsort(outside[:, 0])].T)
            # From the apex down the roof's inner face to the last point still on the section. The build runs toward -x
            apex = int(np.argmin(after[:, 0]))
            inward = 1 if after[(apex + 2) % 40, 1] < after[(apex - 2) % 40, 1] else -1
            walk = [(apex + inward * k) % 40 for k in range(20)]
            end = next(a for a, b in zip(walk, walk[1:]) if not onSection[b])
            assert above[end]
            ends.append(clear[end])
        # The outside is not quite parallel to the middle line the width is measured square to
        assert np.allclose(ends, 1e3 * printPreparation.creviceWidth, rtol = 0.1)

    def testTheRibsAreCheckedOnce(self, volutes):

        ribs = [margin for margin in volutes.structuralMargins if margin.model == 'ribMargins']
        assert [margin.mode for margin in ribs] == ['yield', 'ultimate']
        # The ribs are sized to the check, so the least of them meets it and has nothing over
        assert volutes.ribSizing == 'sized' and 0.0 <= ribs[0].value < 0.01
        _, summary, warning = structuralMargins.checkRibs(volutes)
        assert 'Jacket ribs: least margin +' in summary and warning is None

    def testARibUnderItsLoadIsWarnedOf(self, volutes):

        harder = copy.copy(volutes)
        harder.coolantInitialPressure = 1.2 * volutes.coolantInitialPressure
        _, summary, warning = structuralMargins.checkRibs(harder)
        assert 'Jacket ribs: least margin -' in summary and 'ribSizing' in warning and 'infillThickness' in warning

    def testTheRoofedWallsAreSizedToTheVolutesFactor(self, volutes):

        roofs = [margin for margin in volutes.structuralMargins if margin.check == 'roof under pressure' and margin.mode == 'yield']
        assert len(roofs) == 2
        for margin in roofs:
            assert margin.value == pytest.approx(float(volutes.voluteFOS) / 1.1 - 1.0, rel = 1e-4)
        outlet = volutes.outletVolute
        ratio, angle = roofCrown.roofShape(volutes.voluteRoofWall, float(volutes.coolantExitPressure),
                                           roofs[0].strength / float(volutes.voluteFOS), 45.0)
        assert volutes.voluteRoofWall == 'tapered' and outlet.roofShellAngle == pytest.approx(angle)
        assert float(outlet.wallThickness[0]) == pytest.approx(ratio * 0.5 * float(outlet.hydraulicDiameter[0]), rel = 1e-6)

    def testTheShippedShellIsSizedToItsLoad(self, volutes):

        jacket = [margin for margin in volutes.structuralMargins if margin.model == 'jacketMargins']
        assert volutes.shellMargin > 0.0
        assert min(margin.value for margin in jacket) == pytest.approx(volutes.shellMargin, abs = 1e-9)
        shell = np.asarray(volutes.shellThicknessTrimmed, dtype = float)
        assert shell.min() == float(volutes.shellThickness)
        # The slack puts the thickest station over the uniform shell that just closes the margin
        assert float(volutes.shellThickness) < volutes.jacketShellNeeded < shell.max() < 1.05 * volutes.jacketShellNeeded

    def testTheShippedShellsSlackCoversTheHotWallsBending(self, volutes):

        shell = np.asarray(volutes.shellThicknessTrimmed, dtype = float)
        assert np.all(ringWithBending(volutes, shell) >= 0.0)
        # A shell sized with no slack comes up short by about 0.015
        bare = structuralMargins.jacketShellProfile(**structuralMargins.ringLoads(volutes), floor = float(volutes.shellThickness))
        assert ringWithBending(volutes, bare).min() == pytest.approx(-0.0146, abs = 5e-4)

    def testTheShippedHotWallHoldsOnTheChannelsItWasBuiltWith(self, volutes):

        wall = [margin for margin in volutes.structuralMargins if margin.body == 'hot wall']
        assert [(margin.mode, margin.quantity) for margin in wall] == [('yield', 'stress'), ('ultimate', 'stress'), ('ultimate', 'strain')]
        assert structuralMargins.worst(wall).value > 0.0
        width, corner = structuralMargins.channelSpans(volutes)
        assert width == pytest.approx(2.0 * corner) and len(width) == len(volutes.xRegenNozzleTrimmed)

    def testTheJacketsOutlineStandsOnTheShellAtEachStation(self, volutes):

        depth = np.hypot(np.asarray(volutes.xNozzleShell) - volutes.xRegenNozzleTrimmed,
                         np.asarray(volutes.rNozzleShell) - volutes.rRegenNozzleTrimmed)
        assert depth == pytest.approx(volutes.hotWallThickness + np.asarray(volutes.channelDepthTrimmed)
                                      + np.asarray(volutes.shellThicknessTrimmed), rel = 1e-9)

    def testBothLinesHold(self, volutes):

        with warnings.catch_warnings(record = True) as caught:
            warnings.simplefilter('always')
            nozzle = self.built(volutes)
        assert not [warning for warning in caught if 'margin' in str(warning.message) or 'ultimate' in str(warning.message)]
        lines = [margin for margin in nozzle.structuralMargins if margin.body.endswith('line')]
        assert {margin.body for margin in lines} == {'inlet line', 'outlet line'}
        assert structuralMargins.worst(lines).value >= 0.0
        # The jacket's own margins survive the volutes' build
        assert any(margin.body == 'jacket' for margin in nozzle.structuralMargins)
        # A joint is never thinner than its line, whatever the scroll's wall carries
        for line in (nozzle.inletLine, nozzle.outletLine):
            assert line.jointWall >= line.wallThickness and line.momentCapacity > 0.0

    def testAnEngineBuiltTwiceCarriesOneSetOfMargins(self, volutes):

        first = len(self.built(volutes).structuralMargins)
        assert len(self.built(volutes).structuralMargins) == first

    def testTooMuchLoadIsAWarning(self, volutes):

        with pytest.warns(UserWarning, match = 'Inlet line, joint under load, .*margin of safety is -0'):
            self.built(volutes, inletLineMoment = 600.0)

    def testALargerFactorThickensTheLine(self, volutes):

        thin = self.built(volutes).outletLine
        # Each scroll is sized by the volute's factor, 3.0 on ultimate, which 4.0 asks more of
        with pytest.warns(UserWarning, match = 'roof under pressure, ultimate'):
            thick = self.built(volutes, pressureFOS = 4.0).outletLine
        assert thick.wallThickness > 1.3 * thin.wallThickness
        walls = [margin for margin in volutes.structuralMargins if margin.check == 'wall under pressure' and margin.body.endswith('line')]
        assert structuralMargins.worst(walls).value == pytest.approx(0.0, abs = 1e-6)

#----------------------------------------------------------------------#
# -- On the examples -- #
#----------------------------------------------------------------------#

# Each example's thinnest shell given [mm], the margin it is sized to [-], and the shell that makes [mm]
exampleShells = {'novaSinglePass': (2.0, 0.02, 2.00, 3.94), 'methaloxBooster': (2.0, 0.05, 2.00, 11.88),
                 'hydroloxVulcain': (2.0, 0.07, 2.04, 16.15), 'ssmeNozzle': (7.5, 0.02, 7.50, 32.91),
                 'keroloxF1': (5.0, 0.09, 5.00, 31.92)}

@pytest.mark.parametrize('name', list(exampleShells))
class TestTheExamples:

    def shipped(self, name) -> dict:

        with open(os.path.join(repositoryRoot, 'src', 'NOVA', 'assets', 'examples', f'{name}.json'), encoding = 'utf-8') as handle:
            return json.load(handle)

    def solved(self, name):

        '''

        The example's solved nozzle from the cooling showcase's runs. They are local outputs and not in the
        repository, so the test is skipped without one, or where its inputs are not the example's.

        '''

        stem = os.path.join(repositoryRoot, 'featureShowcase', 'coolingRuns', name)
        if not os.path.isfile(stem + '.pkl') or not os.path.isfile(stem + '.json'):
            pytest.skip(f'{name}.pkl is a local showcase run and is not in this checkout')
        with open(stem + '.json', encoding = 'utf-8') as handle:
            run = json.load(handle)
        # What the showcase sets for itself, none of which the jacket reads
        own = ('_title', '_comment', 'plotsEnabled', 'export', 'plumeAmbientPressure', 'plumeFieldReach', 'filename')
        config = self.shipped(name)
        if {key: run.get(key) for key in config if key not in own} != {key: config[key] for key in config if key not in own}:
            pytest.skip(f'{name}.pkl was solved with other inputs than the example has')
        with open(stem + '.pkl', 'rb') as handle:
            return pickle.load(handle)

    def testItsShellIsSizedToItsRing(self, name):

        config, (floor, margin, _, _) = self.shipped(name), exampleShells[name]
        assert (config['shellSizing'], config['shellThickness'], config['shellMargin']) == ('sized', pytest.approx(1e-3 * floor), margin)

    def testItsJacketHoldsEveryLoad(self, name):

        nozzle, (_, margin, thinnest, thickest) = self.solved(name), exampleShells[name]
        shell = np.asarray(nozzle.shellThicknessTrimmed, dtype = float)
        assert (1e3 * shell.min(), 1e3 * shell.max()) == (pytest.approx(thinnest, abs = 0.02), pytest.approx(thickest, abs = 0.02))
        held = [entry for entry in nozzle.structuralMargins if entry.body in ('jacket', 'hot wall')]
        assert {entry.body for entry in held} == {'jacket', 'hot wall'} and structuralMargins.worst(held).value >= 0.0
        ring = structuralMargins.jacketStationMargins(**structuralMargins.ringLoads(nozzle), shell = shell)
        assert ring.min() == pytest.approx(margin, abs = 1e-6)
        # The slack covers the hot wall's bending between the channels
        assert np.all(ringWithBending(nozzle, shell) >= 0.0)
