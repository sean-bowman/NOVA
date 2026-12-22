# -- Structural Margin Tests -- #

'''

The factors of safety, the strengths and the closed forms a structural margin is made of, and a feed
line's margins on an engine.

The references are outside NOVA wherever one exists: NASA-STD-5012C's Table 1 and AFSPCMAN 91-710's
Table 12.3 for the factors, KTA 3201.2's equations for the bend and the stress indices, and for the
joint the finite-element limit pressures of plain tees that Lee, Ryu, Kim and Yoon fitted (17th European
Conference on Fracture, 2008, eq. 1), beside NOVA's own limit analysis in validation/lineJoint.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import warnings

# Third-party imports
import numpy as np
import pytest

# Local imports
from NOVA import feedLines, structuralMargins
from NOVA.materials import availableWallMaterials, sampleWallMaterial, ultimateStrength, ultimateStrengthSource
from NOVA.structuralMargins import Margin, SafetyFactors
from NOVA.Volute import toroidalCrotchFactor
from testFeedLines import built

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
# -- On the engine -- #
#----------------------------------------------------------------------#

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

    def testWithNoLineThereIsNothingToCheck(self, volutes):

        assert volutes.structuralMargins is None

    def testBothLinesHold(self, volutes):

        with warnings.catch_warnings(record = True) as caught:
            warnings.simplefilter('always')
            nozzle = self.built(volutes)
        assert not [warning for warning in caught if 'margin' in str(warning.message) or 'ultimate' in str(warning.message)]
        assert {margin.body for margin in nozzle.structuralMargins} == {'inlet line', 'outlet line'}
        assert structuralMargins.worst(nozzle.structuralMargins).value >= 0.0
        for line in (nozzle.inletLine, nozzle.outletLine):
            assert line.jointWall > line.wallThickness and line.momentCapacity > 0.0

    def testAnEngineBuiltTwiceCarriesOneSetOfMargins(self, volutes):

        first = len(self.built(volutes).structuralMargins)
        assert len(self.built(volutes).structuralMargins) == first

    def testTooMuchLoadIsAWarning(self, volutes):

        with pytest.warns(UserWarning, match = 'Inlet line, joint under load, .*margin of safety is -0'):
            self.built(volutes, inletLineMoment = 600.0)

    def testALargerFactorThickensTheLine(self, volutes):

        thin = self.built(volutes).outletLine
        # The scroll beside each joint is sized by the volute's factor, 2.7 on ultimate, which 4.0 asks more of
        with pytest.warns(UserWarning, match = 'joint under pressure, ultimate'):
            thick = self.built(volutes, pressureFOS = 4.0).outletLine
        assert thick.wallThickness > 1.3 * thin.wallThickness
        walls = [margin for margin in volutes.structuralMargins if margin.check == 'wall under pressure']
        assert structuralMargins.worst(walls).value == pytest.approx(0.0, abs = 1e-6)
