# -- Interface Flange Tests -- #

'''

The flanges a cooled jacket bolts to its injector and to an extension by (`NOVA.boltedJoint`,
`NOVA.interfaceFlanges`).

The flange method is held to a published worked example of ASME VIII-1 Appendix 2, its bolts to
NASA-STD-5020B's equations written out here, and its drawing to closed forms: Pappus's theorem for the
volume, distances measured off the engine's own passages for the clearances. The finite-element record in
validation/interfaceFlange is read back against today's method.

The kernels are optional, and the tests that use them skip without them.

Author: Sean Bowman

'''

import json
import math
import os
import sys
import warnings

import numpy as np
import pytest

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(repositoryRoot, 'src'))

from NOVA import Nozzle, boltedJoint, fusedPart, interfaceFlanges
from NOVA.boltedJoint import Bolts, FlangeRing, RibbedWall, chooseSeal, sizeJoint
from NOVA.errors import InvalidInputError
from NOVA.exports import exportFrame, voluteArrays
from NOVA.fusedPart import PartBodies, Revolved, Swept
from NOVA.structuralMargins import SafetyFactors
from novaGui.analysis import resultRows

from testDefectGuards import runConfiguration
from testFusedPart import ENGINE
from testPrintPreparation import annulus, innerRadius, length, outerRadius, shippedConfig, tube

needsKernels = pytest.mark.skipif(not fusedPart.kernelsInstalled(), reason = 'the cad extra is not installed')

inch, psi, lbf = 0.0254, 6894.757, 4.4482216          # [m], [Pa], [N]

#----------------------------------------------------------------------#
# -- The flange method -- #
#----------------------------------------------------------------------#

class TestTheWorkedExample:

    '''Pressure Vessel Engineering, "Loads on Flanges", pages 12 to 14: a 16 inch integral flange at 100 psi.'''

    ring = FlangeRing(bore = 16.0 * inch, outside = 22.0 * inch, thickness = 1.75 * inch, hubBack = 0.75 * inch,
                      hubSmall = 0.75 * inch, hubLength = 0.375 * inch, boltCircle = 20.25 * inch, sealCircle = 17.138 * inch)

    def testItsShapeFactorsComeBack(self):

        found = boltedJoint.flangeFactors(self.ring)
        for name, printed in (('F', 0.909), ('V', 0.550), ('f', 1.0), ('T', 1.765), ('U', 6.877), ('Y', 6.258), ('Z', 3.246), ('L', 1.047)):
            assert found[name] == pytest.approx(printed, abs = 0.013 * printed), name
        assert found['d'] / inch**3 == pytest.approx(24.360, rel = 5e-3)
        assert found['e'] * inch == pytest.approx(0.262, abs = 1e-3)

    def testItsLoadsAndMomentsComeBack(self):

        # The bolts pull with W bolted up and with the least the gasket asks, Wm1, under pressure
        found = boltedJoint.flangeMoments(self.ring, 100.0 * psi, 172984.0 * lbf, firingClamp = 32941.0 * lbf)
        assert found['onBore'] / lbf == pytest.approx(20106.0, rel = 1e-4)
        # The example writes pi/4 as 0.785 for the whole and 0.7854 for the bore, which the difference carries
        assert found['hydrostatic'] / lbf == pytest.approx(23055.0, rel = 1e-3)
        assert found['onFace'] / lbf == pytest.approx(2949.0, abs = 1e-3 * 23055.0)
        assert [arm / inch for arm in found['arms']] == pytest.approx([1.750, 1.841, 1.556], abs = 1e-3)
        assert found['firing'] / (lbf * inch) == pytest.approx(55998.0, rel = 1e-3)
        assert found['boltedUp'] / (lbf * inch) == pytest.approx(269196.0, rel = 1e-3)

    @pytest.mark.parametrize('moment, hub, radial, tangential, index', [
        (269196.0, 28577.0, 8454.0, 6943.0, 0.452), (55998.0, 5945.0, 1759.0, 1444.0, 0.094)])
    def testItsStressesAndRigidityComeBack(self, moment, hub, radial, tangential, index):

        found = boltedJoint.flangeStresses(self.ring, moment * lbf * inch)
        assert found['hub'] / psi == pytest.approx(hub, rel = 1e-3)
        assert found['radial'] / psi == pytest.approx(radial, rel = 2e-3)
        assert found['tangential'] / psi == pytest.approx(tangential, rel = 5e-3)
        assert boltedJoint.rotationIndex(self.ring, moment * lbf * inch, 27.9e6 * psi) == pytest.approx(index, abs = 1e-3)

class TestTheMethod:

    def testTheHubFactorsMeetTheAppendixsConstantsAtOneThickness(self):

        for taper in (0.1, 0.35, 1.0, 1.6):
            assert boltedJoint.hubFactors(1.0001, taper) == pytest.approx((0.908920, 0.550103, 1.0), rel = 5e-3)
        # A hub that thickens is stiffer than its shell alone, and V falls
        assert np.all(np.diff([boltedJoint.hubFactors(ratio, 1.0)[1] for ratio in (1.0, 1.2, 2.0, 3.0, 5.0)]) < 0.0)

    def testAShellOverFullRibsIsTheThickCylinder(self):

        wall = RibbedWall(shell = 2e-3, depth = 4e-3, share = 1.0)
        assert wall.center == pytest.approx(3e-3) and wall.inertia == pytest.approx(6e-3**3 / 12.0)
        bending, shear = wall.stresses(100.0, 0.1)
        assert bending == pytest.approx(6.0 * 100.0 / 6e-3**2)
        # The parallel axis theorem by hand, ribs over a quarter of the way round
        wall = RibbedWall(shell = 2.0, depth = 8.0, share = 0.25)
        assert wall.center == pytest.approx((2.0 * 1.0 + 2.0 * 6.0) / 4.0)
        assert wall.inertia == pytest.approx(2.0**3 / 12.0 + 2.0 * 2.5**2 + 0.25 * 8.0**3 / 12.0 + 2.0 * 2.5**2)

    def testAnEndLoadAddsItsTensionToTheWall(self):

        ring = TestTheWorkedExample.ring
        bare, loaded = (boltedJoint.flangeStresses(ring, 1e4, endLoad = load) for load in (0.0, 1e5))
        middle = 0.5 * (ring.bore + ring.hubSmall)
        assert loaded['hub'] - bare['hub'] == pytest.approx(1e5 / (2.0 * math.pi * middle * ring.hubSmall))
        assert loaded['radial'] == bare['radial']

    def testAThickRingTurnsAsARigidOne(self):

        # The plate's slope falls with the cube of the thickness and is nothing beside a stout ring's turn
        ring = TestTheWorkedExample.ring
        rigid = math.radians(0.3) * boltedJoint.rotationIndex(ring, 1.0, 1.0)
        assert boltedJoint.plateTurn(ring, 1.0, 1.0) < 0.15 * rigid
        thin = FlangeRing(**{**ring.__dict__, 'thickness': 0.5 * ring.thickness})
        assert boltedJoint.plateTurn(thin, 1.0, 1.0) == pytest.approx(8.0 * boltedJoint.plateTurn(ring, 1.0, 1.0))

    def testFarBoltsLoadTheRingHarder(self):

        assert boltedJoint.spacingFactor(0.03, 0.01, 0.02) == 1.0
        assert boltedJoint.spacingFactor(0.16, 0.01, 0.02) == pytest.approx(2.0)
        assert boltedJoint.widestSpacing(0.01, 0.02) == pytest.approx(0.26)

class TestTheFiniteElementRecord:

    '''validation/interfaceFlange/results against the method as it stands.'''

    @pytest.fixture(scope = 'class')
    def record(self):

        with open(os.path.join(repositoryRoot, 'validation', 'interfaceFlange', 'results', 'flangeSection.json'),
                  encoding = 'utf-8') as handle:
            return json.load(handle)

    def testTheMethodIsTheOneRecorded(self, record):

        ring = FlangeRing(2.0, 2.4, 0.06, 0.02, 0.01, math.sqrt(0.02), 2.24, 2.08)
        kept = record['plain']['thin shell, hub 2, long']
        assert boltedJoint.flangeStresses(ring, 1.0)['effective'] == pytest.approx(kept['effective']['method'], rel = 1e-9)
        turn = math.radians(0.3) * boltedJoint.rotationIndex(ring, 1.0, 1.0) + boltedJoint.plateTurn(ring, 1.0, 1.0)
        assert turn == pytest.approx(kept['turn']['method'], rel = 1e-9)

    def testTheStressItSizesByIsNoMoreThanFivePercentUnder(self, record):

        ratios = {name: row['effective']['ratio'] for cases in record.values() for name, row in cases.items()}
        assert min(ratios.values()) > 0.95
        # The metal in the drawn back, which the method leaves out, shows as a stress the method overstates
        assert all(row['effective']['ratio'] > 1.2 for row in record['drawn'].values())
        # A ring turns at the most by the allowance farther than the method finds
        assert min(row['turn']['ratio'] for cases in record.values() for row in cases.values()) > 1.0 / boltedJoint.turnAllowance

    def testTheWallsStressHoldsWhereTheHubIsLong(self, record):

        for name in ('thin shell, one thickness', 'thin shell, hub 2, long', 'thin shell, hub 3, long', 'thin shell, hub 4, longer'):
            assert record['plain'][name]['wallStress']['ratio'] == pytest.approx(1.0, abs = 0.025), name
        for name, row in record['ribbed'].items():
            assert row['wallStress']['ratio'] == pytest.approx(1.0, abs = 0.03), name

#----------------------------------------------------------------------#
# -- Bolts and seals -- #
#----------------------------------------------------------------------#

class TestTheJoint:

    def testTheBoltsPullWhatTheStandardLeavesThem(self):

        bolts = Bolts.named('M10', 'A453 660', 12)
        area = 0.25 * math.pi * (10.0 - 0.9382 * 1.5)**2 * 1e-6
        assert bolts.area == pytest.approx(area) and area == pytest.approx(58.0e-6, rel = 1e-3)
        assert bolts.preload == pytest.approx(0.65 * 585e6 * area)
        assert (bolts.most, bolts.least) == pytest.approx((1.25 * bolts.preload, 0.95 * 0.75 * bolts.preload))
        assert bolts.tapDrill == pytest.approx(8.5e-3)

    def testAStrongPartTakesTheLeastEngagementAndAWeakOneMore(self):

        bolts = Bolts.named('M10', 'A453 660', 12)
        assert bolts.engagement(1000e6) == pytest.approx(15e-3)
        needed = bolts.engagement(170e6)
        sheared = 0.5 * math.pi * 10e-3 * needed * 170e6 / math.sqrt(3.0)
        assert needed > 15e-3 and sheared == pytest.approx(bolts.area * 585e6)

    def testTheMarginsAreTheStandardsEquations(self):

        joint = sizeJoint(0.18, 5.5e-3, 0.18, 6.9e6, 110e6, 170e6, 125e9)
        margins = {(margin.check, margin.mode): margin for margin in joint.margins('flange', 170e6, 230e6, SafetyFactors())}
        bolts, load = joint.bolts, joint.loads['hydrostatic'] / joint.bolts.count
        assert load == pytest.approx(0.25 * math.pi * joint.seal.outside**2 * 6.9e6 / bolts.count)
        parting = margins['faces parting', 'separation']
        clamp = bolts.least - joint.seal.load / bolts.count
        assert parting.value == pytest.approx(clamp / (1.15 * 1.40 * load) - 1.0) and parting.value >= 0.0
        # Whichever comes first: the bolt yields with the faces shut, or carries the whole load alone
        yielding = margins['tension over the greatest preload', 'yield']
        parts = bolts.most / (1.0 - joint.share)
        capacity = (585e6 * bolts.area if parts < (585e6 * bolts.area - bolts.most) / joint.share
                    else (585e6 * bolts.area - bolts.most) / joint.share)
        assert yielding.value == pytest.approx(capacity / (1.10 * load) - 1.0)
        assert all(margin.value >= 0.0 for margin in margins.values())

    def testTheRingIsTheThinnestThatHolds(self):

        asked = dict(bore = 0.18, shell = 5.5e-3, clear = 0.18, pressure = 6.9e6, allowable = 110e6, yieldStrength = 170e6, modulus = 125e9)
        joint = sizeJoint(**asked)
        thinner = sizeJoint(**asked, size = joint.bolts.size, count = joint.bolts.count, thickness = joint.ring.thickness - 1e-3)
        assert joint.effective <= 110e6 and joint.rotation <= 1.0
        assert thinner.effective > 110e6 or thinner.rotation > 1.0
        for name in boltedJoint.boltSizes()[2:]:
            try:
                assert sizeJoint(**asked, size = name).metalArea >= joint.metalArea * (1.0 - 1e-9), name
            except InvalidInputError:
                continue

    @pytest.mark.parametrize('change', [{'pressure': 10e6}, {'axialForce': 8e4}, {'bendingMoment': 5e3}, {'allowable': 80e6}])
    def testAHarderLoadTakesMoreMetal(self, change):

        asked = dict(bore = 0.18, shell = 7e-3, clear = 0.18, pressure = 6.9e6, allowable = 110e6, yieldStrength = 170e6, modulus = 125e9)
        assert sizeJoint(**{**asked, **change}).metalArea > sizeJoint(**asked).metalArea

    def testAMomentPullsAsTheForceAtTheSealsCircle(self):

        ring = TestTheWorkedExample.ring
        bent = boltedJoint.flangeMoments(ring, 0.0, 1e6, bendingMoment = 100.0)['onBore']
        assert bent == pytest.approx(4.0 * 100.0 / ring.sealCircle)

    def testTheGlandsAreTheirCatalogs(self):

        ring = chooseSeal('cRing', 0.186)
        # Technetics' 0.125 in C-ring: a groove 0.100 deep, on a seal the pressure holds against its outside
        rows = {row['section']: row for row in boltedJoint._catalog()['cRing']['sections']}
        assert (ring.depth, ring.width) == pytest.approx((rows['0.125']['depth'] * inch, rows['0.125']['width'] * inch))
        assert ring.outside == pytest.approx(0.186 + 2.0 * ring.width) and ring.load > 0.0
        rubber = chooseSeal('oRing', 0.186)
        assert rubber.size is not None and rubber.load == 0.0 and rubber.outside - 2.0 * rubber.width >= 0.186 - 1e-9

    def testWhatIsNotHeldIsRefused(self):

        for call in (lambda: chooseSeal('cRing', 0.2, '0.300'), lambda: Bolts.named('M7', 'A453 660', 8),
                     lambda: Bolts.named('M8', 'wood', 8)):
            with pytest.raises(InvalidInputError):
                call()
        with pytest.raises(InvalidInputError, match = 'No bolt circle'):
            sizeJoint(0.18, 5.5e-3, 0.18, 60e6, 110e6, 170e6, 125e9)

#----------------------------------------------------------------------#
# -- The drawing -- #
#----------------------------------------------------------------------#

def box(low: float, high: float, inside: float, outside: float) -> np.ndarray:

    '''A rectangle's corners, (axial, radial) [mm].'''

    return np.array([(low, inside), (high, inside), (high, outside), (low, outside)])

class TestHollows:

    '''A jacket with a ring at one end, and a volute's shell standing over the space behind the ring.'''

    loop = [(np.array([a[0], b[0]]), np.array([a[1], b[1]])) for a, b in
            zip([(0, 50), (100, 50), (100, 80), (80, 80), (80, 60), (0, 60)], [(100, 50), (100, 80), (80, 80), (80, 60), (0, 60), (0, 50)])]
    gas = interfaceFlanges._GasLine(np.array([0.0, 100.0]), np.array([50.0, 50.0]))

    def hollow(self, *sections) -> float:

        return interfaceFlanges._Raster(self.loop, self.gas, (0.0, 102.0), 95.0).hollow(list(sections))

    def testAnOpenPlaceIsNone(self):

        assert self.hollow() == 0.0
        # A shell clear of the ring by more than the gap powder leaves through
        assert self.hollow(box(40.0, 75.0, 70.0, 90.0)) == 0.0

    def testAShellThatReachesTheRingShutsOneIn(self):

        # From the wall at 40 mm to the ring at 80, under a shell 10 mm off the jacket
        assert self.hollow(box(40.0, 81.0, 70.0, 90.0), box(40.0, 45.0, 59.0, 71.0)) == pytest.approx(35.0 * 10.0, rel = 0.05)

    def testAGapTooNarrowForPowderCountsAsShut(self):

        assert self.hollow(box(40.0, 79.0, 70.0, 90.0), box(40.0, 45.0, 59.0, 71.0)) > 200.0

    def testTheFineRasterFindsASliver(self):

        # A quarter of a millimeter of air under a shell that touches the ring and the wall
        raster = interfaceFlanges._Raster(self.loop, self.gas, (30.0, 90.0), 82.0, interfaceFlanges.fineCell)
        found = raster.hollow([box(40.0, 81.0, 60.25, 90.0), box(40.0, 45.0, 59.0, 61.0)], 0.0)
        assert found == pytest.approx(35.0 * 0.25, rel = 0.25) and found > interfaceFlanges.largestSliver

def flangedAnnulus() -> tuple:

    '''The print tests' annulus with a collar on its forward end: the closed outline and the joint.'''

    joint = sizeJoint(2e-3 * (outerRadius - 4.0), 4e-3, 2e-3 * outerRadius, 1e6, 110e6, 170e6, 125e9)
    # The outline as a jacket's runs: its gas side first, toward -X, then its end there, its outside and the other end
    gasSide, *rest = annulus().pieces
    joined = [(axial[::-1], radial[::-1]) for axial, radial in (gasSide, *rest[::-1])]
    walk = interfaceFlanges._walk(joined, 1.0)
    gas = interfaceFlanges._GasLine(np.array([0.0, length]), np.array([innerRadius, innerRadius]))
    path = interfaceFlanges._drawn(walk, 1.0, gas, innerRadius, joint.ring, length, 0.75, 1.0, 0.0)
    return joined, path, joint

class TestOnACurve:

    @pytest.mark.parametrize('outward', [1.0, -1.0])
    def testTheFootAndTheRestOfTheOutlineStayOnIt(self, outward):

        '''A jacket whose outside is an arc of a circle, its stations 15 degrees and half a millimeter of sagitta apart.'''

        joined = self.arc()
        shell = joined[2]
        low, high = shell[0][0], shell[0][-1]
        # A plate on one end whose back comes straight down on the arc, 11 degrees short of its top
        end, foot = (high if outward > 0.0 else low), 60.0 * math.sin(math.radians(11.0)) * outward
        on = 60.0 + 60.0 * math.cos(math.radians(11.0))
        path = [(np.array([end, end]), np.array([80.0, 140.0])), (np.array([end, foot]), np.array([140.0, 140.0])),
                (np.array([foot, foot]), np.array([140.0, on]))]
        landed, covered, rest = interfaceFlanges._landed(joined, path, outward)
        assert [landed[-1][0][-1], landed[-1][1][-1]] == pytest.approx([foot, on], abs = 0.005)
        off = lambda piece: np.abs(np.hypot(piece[0], np.asarray(piece[1]) - 60.0) - 60.0).max()
        assert off([0.5 * (values[1:] + values[:-1]) for values in shell]) > 0.5
        curved = [piece for piece in fusedPart.drawnPieces(interfaceFlanges.joinFlange(joined, path, outward), 0.005) if len(piece[0]) > 2]
        assert len(curved) == 1 and off(curved[0]) < 0.015
        # What the flange covers and what it leaves are the whole arc
        ends = [np.array(piece)[0, [0, -1]] for piece in (covered[-1], rest[0])]
        assert ends[0][1] == pytest.approx(ends[1][0]) == landed[-1][0][-1]
        assert sorted((ends[0][0], ends[1][1])) == pytest.approx([low, high])

    def arc(self) -> tuple:

        '''The arc's stations and a jacket's outline round them.'''

        angle = np.radians(np.arange(140.0, 39.0, -15.0))
        shell = (60.0 * np.cos(angle), 60.0 + 60.0 * np.sin(angle))
        low, high = shell[0][0], shell[0][-1]
        return [(np.array([high, low]), np.array([80.0, 80.0])), (np.array([low, low]), np.array([80.0, shell[1][0]])), shell,
                (np.array([high, high]), np.array([shell[1][-1], 80.0]))]

    @pytest.mark.parametrize('slant', [90.0, 45.0, 24.0, 10.0])
    def testAFlangeOnTheCurveStaysWhereItIsAtAnySlant(self, slant):

        joined = self.arc()
        axial, radial = fusedPart.drawnPieces(joined[2:3], 1e-6)[0]
        for degrees in np.arange(3.0, 13.0, 0.5):
            # A place on the curve through the stations, and the way outward from it at the slant to the curve there
            foot = np.array([60.0 * math.sin(math.radians(degrees)), 0.0])
            foot[1] = float(np.interp(foot[0], axial, radial))
            turn = math.radians(slant - degrees)
            before = foot + 20.0 * np.array([math.cos(turn), math.sin(turn)])
            path = [(np.array([joined[0][0][0], before[0]]), np.array([80.0, before[1]])), tuple(np.column_stack([before, foot]))]
            landed, *_ = interfaceFlanges._landed(joined, path, 1.0)
            assert [landed[-1][0][-1], landed[-1][1][-1]] == pytest.approx(foot, abs = 1e-3)

    def testAFlangeThatCrossesItOnTheWayIsRefused(self):

        joined = self.arc()
        axial, radial = fusedPart.drawnPieces(joined[2:3], 1e-6)[0]
        # Through the arc from its forward side to a place on its other side
        foot = np.array([-20.0, float(np.interp(-20.0, axial, radial))])
        before = np.array([50.0, foot[1]])
        path = [(np.array([joined[0][0][0], before[0]]), np.array([80.0, before[1]])), tuple(np.column_stack([before, foot]))]
        with pytest.raises(ValueError, match = 'does not end on'):
            interfaceFlanges.joinFlange(joined, path, 1.0)

    def testAFlangeThatEndsOffItIsRefused(self):

        joined, path, _ = flangedAnnulus()
        short = [*path[:-1], (np.asarray(path[-1][0]), np.r_[path[-1][1][:-1], path[-1][1][-1] + 2.0])]
        with pytest.raises(ValueError, match = 'does not end on'):
            interfaceFlanges.joinFlange(joined, short, 1.0)

@needsKernels
class TestOnAnAnnulus:

    def testBothKernelsCutTheFlangeTheyAreGiven(self, tmp_path):

        joined, path, joint = flangedAnnulus()
        closing = [(axial[::-1], radial[::-1]) for axial, radial in interfaceFlanges._landed(joined, path, 1.0)[1][::-1]]
        meters = [(-1e-3 * axial, 1e-3 * radial) for axial, radial in path + closing]
        flange = interfaceFlanges.InterfaceFlange('injector', 'collar', joint, -1e-3 * length, 0.75e-3, 300.0, meters[:len(path)], meters, 10e-3)
        trims = [Swept(f'{name} {k}', np.stack(exportFrame(*hole), axis = -1))
                 for name, holes in (('hole', flange.boltHoles()), ('tip', flange.holeTips())) for k, hole in enumerate(holes)]
        channel = tube(3.0, (20.0, 50.0, 0.0), (length - 20.0, 50.0, 0.0))
        bodies = PartBodies('flanged', [Revolved('annulus', interfaceFlanges.joinFlange(joined, path, 1.0))], [channel], copies = 6,
                            trims = trims)
        report = fusedPart.buildPart(bodies, str(tmp_path / 'part'))
        volume = (np.pi * (outerRadius**2 - innerRadius**2) * length - 6.0 * np.pi * 9.0 * (length - 40.0) + 1e9 * flange.volume)
        # Each cone starts a little narrower than its hole and leaves a step a hundredth of its radius wide
        assert report['volume_mm3'] == pytest.approx(volume, rel = 2e-5)
        assert sorted(report['checks']['eulerCharacteristics']['exact']) == [0] + [2] * 6
        # Standing on its aft end, the holes open upward and nothing under the ring's back needs a support: all
        # that does is the flat end of each sealed channel
        assert {group['body'] for group in report['print']['groups']} == {'channel'}

    def testTheHolesPrintWithTheFaceOnThePlate(self):

        from NOVA import printPreparation

        joined, path, joint = flangedAnnulus()
        meters = [(-1e-3 * axial, 1e-3 * radial) for axial, radial in path]
        flange = interfaceFlanges.InterfaceFlange('injector', 'collar', joint, -1e-3 * length, 0.75e-3, 300.0, meters, meters, 10e-3)
        channel = tube(3.0, (20.0, 50.0, 0.0), (length - 20.0, 50.0, 0.0))

        def flagged(tips: list) -> int:

            trims = [Swept(f'hole {k}', np.stack(exportFrame(*hole), axis = -1)) for k, hole in enumerate(flange.boltHoles() + tips)]
            mesh = fusedPart.MeshPart(PartBodies('flanged', [Revolved('annulus', interfaceFlanges.joinFlange(joined, path, 1.0))],
                                                 [channel], copies = 6, trims = trims))
            # A limit under the hole's width, so that a flat end is one the process cannot span
            settings = printPreparation.PrintSettings(tilt = 180.0, unsupportedHole = 4.0)
            groups = printPreparation.checkPrint(mesh, settings)[0]['groups']
            return sum(group['regions'] for group in groups if 'hole' in str(group['body']))

        assert flagged([]) == joint.bolts.count
        assert flagged(flange.holeTips()) == 0

#----------------------------------------------------------------------#
# -- On an engine -- #
#----------------------------------------------------------------------#

@pytest.fixture(scope = 'module')
def engine(tmp_path_factory):

    '''

    A one-and-a-half-pass engine: a volute in the way at the injector, a plain face at the extension.

    The scroll's wall is thin enough to leave a gap over the neck, which a cone run straight down would shut in.

    '''

    return runConfiguration(tmp_path_factory.mktemp('flangedEngine'), export = True, voluteFOS = 1.5,
                            **{**ENGINE, 'injectorFlange': True, 'extensionFlange': True, 'injectorFlangeForce': 2.0e4})

class TestAnEngine:

    def testEachEndTakesTheShapeThatFitsIt(self, engine):

        flanges = engine.interfaceFlanges
        assert {end: flange.shape for end, flange in flanges.items()} == {'injector': 'neck', 'extension': 'collar'}
        # The neck's bore is the chamber's, and its load the gas's over the seal with the force given
        ring, joint = flanges['injector'].joint.ring, flanges['injector'].joint
        assert ring.bore == pytest.approx(engine.chamberDiameter, rel = 1e-6)
        assert joint.loads['hydrostatic'] == pytest.approx(0.25 * math.pi * ring.sealCircle**2 * engine.chamberPressure + 2.0e4)
        # The collar's seal and bolts stand outside the shell
        shell = 2.0 * float(engine.rNozzleShell[-1])
        assert flanges['extension'].joint.seal.outside > shell

    def testTheirMarginsAreTheRuns(self, engine):

        found = [margin for margin in engine.structuralMargins if margin.model == 'interfaceFlange']
        assert {margin.body.split()[0] for margin in found} == {'injector', 'extension'}
        assert min(margin.value for margin in found) >= 0.0
        assert all(flange.joint.rotation <= 1.0 for flange in engine.interfaceFlanges.values())

    def testNothingComesNearAPassageOrTheMatingFace(self, engine):

        neck = engine.interfaceFlanges['injector']
        shell = np.asarray(voluteArrays(engine, 'OutletVoluteShell')[0])
        assert float(shell.min()) - neck.face >= interfaceFlanges.faceClearance - 1e-9
        passages = 1e-3 * interfaceFlanges._passages(engine)
        for flange in engine.interfaceFlanges.values():
            # From each passage's points to the hole's own axis and its bottom, cone and all
            depth = np.abs(-passages[:, 0] - flange.face)
            out = np.abs(passages[:, 1] - 0.5 * flange.joint.ring.boltCircle)
            bottom = flange.holeDepth + interfaceFlanges.tipDepth * flange.holeRadius
            clearance = np.hypot(np.maximum(out - flange.holeRadius, 0.0), np.maximum(depth - bottom, 0.0))
            assert clearance.min() >= interfaceFlanges.passageClearance - 1e-6, flange.end

    def testThePartsOutlineClosesWithNoHollowBehindTheRing(self, engine):

        bodies = fusedPart.partBodies(engine)
        pieces = bodies.metal[0].pieces
        for (axial, radial), (nextAxial, nextRadial) in zip(pieces, pieces[1:] + pieces[:1]):
            assert np.hypot(axial[-1] - nextAxial[0], radial[-1] - nextRadial[0]) < 1e-6
        gas = interfaceFlanges._GasLine.of(engine)
        cuts = interfaceFlanges._shellCuts(engine)
        neck = engine.interfaceFlanges['injector']
        reach = (-1e3 * neck.axialRange[1] - 60.0, -1e3 * neck.printedFace + 2.0)

        def hollow(loop: list) -> float:

            # On the fine cells: a coarse cell can close a gap a ball only just passes
            raster = interfaceFlanges._Raster(loop, gas, reach, 200.0, interfaceFlanges.fineCell)
            return max(raster.hollow(cut) for cut in cuts[::3])

        assert hollow(pieces) < 0.5 * interfaceFlanges.narrowGap**2
        # The cone alone, run down to the neck, would shut one in under the volute
        joined = fusedPart.jacketSection(engine)[1]
        cone = interfaceFlanges._drawn(interfaceFlanges._walk(joined, 1.0), 1.0, gas, None, neck.joint.ring, -1e3 * neck.face,
                                       1e3 * neck.stock, 1.0, 1e3 * neck.joint.ring.hubSmall)
        assert hollow(interfaceFlanges.joinFlange(joined, cone, 1.0)) > 0.5 * interfaceFlanges.narrowGap**2

    @needsKernels
    def testTheMeshPartIsOneBodyWithTheHolesCut(self, engine):

        bodies = fusedPart.partBodies(engine)
        mesh = fusedPart.MeshPart(bodies)
        assert len(mesh.networks()) == 1
        holes = sum(flange.joint.bolts.count for flange in engine.interfaceFlanges.values())
        assert sum('flange hole' in body.name for body in bodies.trims) == 2 * holes
        # The passages' surface is the one it has without flanges, two less for each channel, and the outside is a
        # ring's still: no handle joins the flange to the volute round a gap
        assert sorted(mesh.surfaces()) == [-2 * engine.nChannel, 0]

    def testItsFilesAndItsReportCarryThem(self, engine):

        written = set(os.listdir(engine.dataFolder))
        assert {f'guard{end}Flange.{kind}' for end in ('Injector', 'Extension') for kind in ('step', 'stl')} <= written
        rows = dict(resultRows(engine)[1])
        assert {'Injector flange', 'Extension flange'} <= {label for label, _ in rows['Interface flanges']}
        from NOVA.figures import volutesFigure
        without = dict(engine.interfaceFlanges)
        count = len(volutesFigure(engine).data)
        engine.interfaceFlanges = {}
        try:
            assert count == len(volutesFigure(engine).data) + 4
        finally:
            engine.interfaceFlanges = without

    def testAStandoffAndAThicknessAreKept(self, engine, monkeypatch):

        before = engine.interfaceFlanges['injector']
        front = float(np.min(engine.xNozzleWall))
        monkeypatch.setattr(engine, 'injectorFlangeStandoff', front - before.face + 0.03)
        monkeypatch.setattr(engine, 'flangeThickness', 0.06)
        moved = interfaceFlanges.buildInterfaceFlange(engine, 'injector')
        assert moved.face == pytest.approx(before.face - 0.03) and moved.joint.ring.thickness == pytest.approx(0.06)

    def testANeckTheGasWouldMeltIsLeftOut(self, engine, monkeypatch):

        # Something 30 mm past the end that a collar cannot stand clear of, and nothing cooling a neck round it
        reach = interfaceFlanges._reach
        monkeypatch.setattr(interfaceFlanges, '_reach', lambda *given: reach(*given) + 30.0)
        with pytest.warns(UserWarning, match = 'left out.*no coolant behind it'):
            assert interfaceFlanges.buildInterfaceFlange(engine, 'extension') is None

    def testAnEndTheChannelsOpenThroughTakesNone(self, engine, monkeypatch):

        monkeypatch.setattr(fusedPart, '_opensAt', lambda *given: True)
        with pytest.warns(UserWarning, match = 'left out.*volute has to gather them'):
            assert interfaceFlanges.buildInterfaceFlange(engine, 'extension') is None

    def testARingThatTakesTheVoluteInWholeShutsNothingIn(self, engine, monkeypatch):

        # Its back comes down past the throat, so there is metal all round the scroll and nothing between them
        monkeypatch.setattr(engine, 'flangeBoltSize', 'M24')
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            flange = interfaceFlanges.buildInterfaceFlange(engine, 'extension')
        shell = np.stack(exportFrame(*voluteArrays(engine, 'InletVoluteShell')))
        back = 1e3 * np.column_stack(flange.path[-1]) * [-1.0, 1.0]
        # The back runs in at 45 degrees, from its edge to its foot
        assert (shell[0] + np.hypot(shell[1], shell[2])).max() < back.sum(axis = 1).min()

    def testARingThatShutsAHollowInWhereverItsBackEndsSaysSo(self, engine, monkeypatch):

        # A scroll like a hood, closed at the injector's end and open over the bell, where the ring's back shuts it
        hood = np.array([(-90.0, 122.0), (330.0, 122.0), (330.0, 60.0), (335.0, 60.0), (335.0, 127.0), (-90.0, 127.0)])
        monkeypatch.setattr(interfaceFlanges, '_shellCuts', lambda nozzle: [[hood]])
        with pytest.warns(UserWarning, match = 'shuts in a hollow with the volute'):
            assert interfaceFlanges.buildInterfaceFlange(engine, 'extension') is not None

    def testBoltsThatReachAPassageAreRefused(self, engine, monkeypatch):

        monkeypatch.setattr(interfaceFlanges, 'passageClearance', 30e-3)
        with pytest.warns(UserWarning, match = 'left out.*bolt holes would come within'):
            assert interfaceFlanges.buildInterfaceFlange(engine, 'extension') is None

def testTheFinRunsFromItsBaseToTheGas():

    def tip(length: float) -> float:

        return interfaceFlanges.finTemperature(3000.0, 2000.0, 400.0, 300.0, 3e-3, length)

    assert tip(0.0) == pytest.approx(400.0) and tip(10.0) == pytest.approx(3000.0)
    m = math.sqrt(2000.0 / (300.0 * 3e-3))
    assert tip(0.02) == pytest.approx(3000.0 - 2600.0 / math.cosh(0.02 * m))

#----------------------------------------------------------------------#
# -- Configuration -- #
#----------------------------------------------------------------------#

class TestTheConfiguration:

    def testNoneIsAskedForUnlessNamed(self):

        config = {key: value for key, value in shippedConfig().items() if 'lange' not in key or 'Line' in key}
        nozzle = Nozzle()
        nozzle.setInputs(inputsPath = config)
        assert (nozzle.injectorFlange, nozzle.extensionFlange) == ('off', 'off')
        assert (nozzle.flangeSeal, nozzle.flangeBoltGrade, nozzle.flangeBoltSize, nozzle.flangeBoltCount) == ('cRing', 'A453 660', None, None)

    @pytest.mark.parametrize('key, value', [
        ('flangeSeal', 'gasket'), ('flangeSealSection', '0.3'), ('flangeBoltSize', 'M7'), ('flangeBoltGrade', '8.8'),
        ('flangeBoltCount', 3), ('flangeBoltCount', 12.5), ('flangeThickness', -1.0), ('injectorFlangeStandoff', 0.0),
        ('injectorFlangeForce', -5.0), ('extensionFlangeMoment', -5.0), ('injectorFlange', 'yes')])
    def testABadValueIsNamed(self, key, value):

        with pytest.raises(InvalidInputError, match = key):
            Nozzle().setInputs(inputsPath = shippedConfig(**{'injectorFlange': True, key: value}))

    def testAFlangeWantsAJacket(self):

        with pytest.raises(InvalidInputError, match = 'extensionFlange'):
            Nozzle().setInputs(inputsPath = shippedConfig(extensionFlange = True, makeCoolingChannels = False))
