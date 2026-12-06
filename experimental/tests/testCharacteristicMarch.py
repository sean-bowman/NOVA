# -- NOVA Experimental: Characteristic Plume March -- #

'''

The plume march on the characteristics (`experimental/plumeMarch.py`): its boundary, axis and
same-family points, the march itself, its wavelength against Prandtl (1904), its own mass
conservation, and the overexpanded lip with the Mach disk.

The interior point it shares with the station march and the nozzle solve is held to the nozzle
solver exactly in `tests/testPlumeMarch.py`.

'''

import numpy as np
import pytest

from NOVA.gasDynamics import machFromPressureRatio, prandtlMeyerAngle
from NOVA.plume import (PlumeFlow, PlumePoint, fullyExpandedDiameter, plumeExitLine, prandtlCellCoefficient,
                        shockCellLength)
from plumeMarch import (advancePlumeFront, plumeAxisPoint, plumeCornerFan, plumeFreeBoundaryPoint, plumeMachDisk,
                        plumeMassFlux, plumeNearAxisPoint, plumeSameFamilyPoint, solvePlumeMarch)

GAMMA, GAS_CONSTANT, STAGNATION_TEMPERATURE, STAGNATION_PRESSURE = 1.22, 480.0, 3500.0, 1.0e7

@pytest.fixture
def flow():
    return PlumeFlow(GAMMA, GAS_CONSTANT, STAGNATION_TEMPERATURE, STAGNATION_PRESSURE)

#--------------------------------------------------------------------------------------------------------------------------#
# -- Boundary conditions -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testFreeBoundaryHoldsAmbientPressureAndReturnsTheAngle(flow):
    '''
    The defining property of the free boundary, and the one thing a wall does not do. Pressure is
    prescribed and the flow angle is the unknown, which is the reverse of the nozzle condition.
    '''
    ambient = 101325.0
    boundaryMach = flow.machFromStaticPressure(ambient)
    inner = PlumePoint(0.90, 0.30, 4.20, np.radians(8.0), flow)
    previous = PlumePoint(0.895, 0.42, boundaryMach, np.radians(14.0), flow, 'boundary')

    point = plumeFreeBoundaryPoint(flow, inner, previous, boundaryMach)

    assert point is not None
    assert flow.staticPressure(point.mach) == pytest.approx(ambient, rel = 1e-12)
    assert point.mach == pytest.approx(boundaryMach, rel = 1e-12)
    assert point.x > inner.x and point.r > 0.0
    assert point.flowAngle != previous.flowAngle, 'the angle is solved for, not carried over'

def testAxisPointHoldsSymmetry(flow):
    '''On the center line the flow angle is zero and the radius is zero, by symmetry.'''
    point = plumeAxisPoint(flow, PlumePoint(0.90, 0.05, 4.30, np.radians(3.0), flow))

    assert point is not None
    assert point.r == 0.0
    assert point.flowAngle == 0.0
    assert point.x > 0.90
    assert point.mach > 1.0

def testNearAxisPointStaysRegularAsTheRadiusFalls(flow):
    '''
    The first-family source term carries dr / r and is singular on the axis, which is why this
    process exists. Its answer has to settle rather than blow up as the parent approaches zero.
    '''
    results = []
    for radius in (1e-3, 1e-5, 1e-7, 1e-9):
        axis = PlumePoint(0.90, 0.0, 4.30, 0.0, flow)
        second = PlumePoint(0.90 + radius, radius, 4.32, np.radians(1.0), flow)
        point = plumeNearAxisPoint(flow, axis, second)
        assert point is not None, f'failed at parent radius {radius}'
        assert np.isfinite(point.mach) and point.mach > 1.0
        results.append(point.mach)

    assert max(results) - min(results) < 0.05, f'not settling: {results}'

def testCornerFanTurnsFromTheWallStateToAmbient(flow):
    '''
    The lip fan is centerd: every ray leaves the same point and they differ only in how far
    through the Prandtl-Meyer turn they sit.
    '''
    lip = PlumePoint(0.90, 0.40, 3.00, np.radians(10.0), flow)
    boundaryMach = 4.0
    fan = plumeCornerFan(flow, lip, boundaryMach, numRays = 20)

    assert len(fan) == 21
    assert all(ray.x == lip.x and ray.r == lip.r for ray in fan), 'the fan is centerd at the lip'
    assert fan[0].mach == pytest.approx(lip.mach)
    assert fan[-1].mach == pytest.approx(boundaryMach)
    assert fan[0].flowAngle == pytest.approx(lip.flowAngle)

    expected = lip.flowAngle + (prandtlMeyerAngle(boundaryMach, GAMMA)
                                - prandtlMeyerAngle(lip.mach, GAMMA))
    assert fan[-1].flowAngle == pytest.approx(expected, rel = 1e-12)
    assert all(a.flowAngle <= b.flowAngle for a, b in zip(fan[:-1], fan[1:])), 'turning is monotone'

#--------------------------------------------------------------------------------------------------------------------------#
# -- The exit plane handover -- #
#--------------------------------------------------------------------------------------------------------------------------#

def syntheticSeed(wallAngleDeg = 14.0, wallMach = 4.0, axisMach = 4.8, lipRadius = 0.4,
                  exitX = 1.0):
    '''A linear exit profile: angle rising with radius, Mach falling, as a contoured exit gives.'''
    radii = np.linspace(0.0, lipRadius, 40)
    fraction = radii / lipRadius
    return {'scalingFactor': 1.0, 'exitX': exitX, 'exitRadius': lipRadius,
            'xMesh': [np.full_like(radii, exitX)], 'rMesh': [radii],
            'flowAngleMesh': [np.radians(wallAngleDeg) * fraction],
            'machMesh': [axisMach + (wallMach - axisMach) * fraction],
            'gasConstant': GAS_CONSTANT, 'stagnationTemperature': STAGNATION_TEMPERATURE,
            'stagnationPressure': STAGNATION_PRESSURE}

#--------------------------------------------------------------------------------------------------------------------------#
# -- The march -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testMarchProducesAMonotoneBoundaryFromTheExitPlane(flow):
    '''
    A short march, checked for the properties every longer one depends on: the boundary starts at
    the lip, advances downstream, holds ambient pressure, and never crosses the axis.
    '''
    line = plumeExitLine(flow, syntheticSeed(wallAngleDeg = 0.0, wallMach = 3.0, axisMach = 3.0),
                         numPoints = 60)
    ambient = flow.staticPressure(3.0) / 1.5
    net = solvePlumeMarch(flow, line, ambient, numRays = 20, maxLines = 60, lineLimit = 200)

    boundary = net['boundary']
    assert len(boundary) > 10
    assert net['boundaryMach'] > 3.0, 'an underexpanded jet accelerates past the exit Mach'
    assert boundary[0].x == pytest.approx(line[0].x)
    assert boundary[0].r == pytest.approx(line[0].r)

    xs = [point.x for point in boundary]
    assert all(b >= a - 1e-12 for a, b in zip(xs[:-1], xs[1:])), 'the boundary advances downstream'
    assert all(point.r > 0.0 for point in boundary), 'and never reaches the axis'
    assert all(point.mach == pytest.approx(net['boundaryMach'], rel = 1e-9)
               for point in boundary[1:]), 'ambient pressure is held all along it'
    assert all(point.r >= 0.0 for point in net['nodes'])

def testMarchRefusesWithoutAnInitialLine(flow):
    net = solvePlumeMarch(flow, [], 101325.0)
    assert net['stop'] == 'noInitialLine'

def testMarchRefusesAnInitialLineThatCrossesTheAxisAtAnAngle(flow):
    '''
    A uniform Mach number at one flow angle is an easy line to write and is not a solution: it puts
    that angle on the center line, where symmetry forbids it. Marched anyway it costs 4.5 percent
    of the mass flow at two degrees and 70 at eight, against 0.11 and 0.36 for the conical source
    flow that is the exact exit of a conical nozzle. The march applies the axis condition to every
    line it builds and now applies it to the one it is handed.
    '''
    ambient = flow.staticPressure(3.0) / 1.05
    radii = np.linspace(1.0, 0.0, 41)

    angled = [PlumePoint(0.0, float(r), 3.0, np.radians(5.0), flow, 'exit') for r in radii]
    assert solvePlumeMarch(flow, angled, ambient, numRays = 20,
                           maxLines = 40)['stop'] == 'initialLineNotSymmetric'

    straight = [PlumePoint(0.0, float(r), 3.0, 0.0, flow, 'exit') for r in radii]
    assert solvePlumeMarch(flow, straight, ambient, numRays = 20,
                           maxLines = 40)['stop'] != 'initialLineNotSymmetric'

def testTheAxisConditionOnlyAppliesAtTheAxis(flow):
    '''
    A line that stops short of the center line carries whatever angle the flow has there, and is
    not refused for it. Only a point on the axis has to be straight.
    '''
    ambient = flow.staticPressure(3.0) / 1.05
    radii = np.linspace(1.0, 0.4, 25)
    offAxis = [PlumePoint(0.0, float(r), 3.0, np.radians(5.0), flow, 'exit') for r in radii]

    assert solvePlumeMarch(flow, offAxis, ambient, numRays = 20,
                           maxLines = 40)['stop'] != 'initialLineNotSymmetric'

#--------------------------------------------------------------------------------------------------------------------------#
# -- Coalescence of crossing characteristics -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testSameFamilyPointClosesForRealCrossingsAndRefusesDistantOnes(flow):
    """
    Two properties of the coalescence solver, and the second matters as much as the first.

    Closing the pair by subtracting the two first-family relations would be singular whenever the
    parents carry nearly the same state, which neighbouring points on a line almost always do. The
    report closes it with the general-point algebra instead, whose denominator is a sum, so a
    genuine crossing between similar states is solvable.

    A vanishing convergence is a different matter. Two rays a ten-thousandth of a degree apart
    meet thousands of jet radii downstream, which is not a coalescence and must not be reported as
    one. The corrector diverges on those and the point is refused, which is the behavior wanted.
    """
    inner = PlumePoint(0.900, 0.300, 4.000, np.radians(8.0), flow)

    for delta in (1e-1, 1e-2):
        outer = PlumePoint(0.902, 0.310, 4.000 - delta, np.radians(8.0) - delta, flow)
        assert (inner.flowAngle + inner.machAngle) > (outer.flowAngle + outer.machAngle)
        merged = plumeSameFamilyPoint(flow, inner, outer)
        assert merged is not None, f'a real crossing was refused at a state gap of {delta}'
        assert merged.mach > 1.0 and np.isfinite(merged.mach)
        assert merged.x > max(inner.x, outer.x), 'a coalescence lies downstream of its parents'

    for delta in (1e-4, 1e-6):
        outer = PlumePoint(0.902, 0.310, 4.000 - delta, np.radians(8.0) - delta, flow)
        assert plumeSameFamilyPoint(flow, inner, outer) is None,             f'a crossing many jet radii away was reported as coalescence at {delta}'

def testCoalescenceFiresWhenDrivenButIsNotCalibrated(flow):
    """
    The detector is wired in and does fire. What it does not do is fire the right number of times.

    Its rate does not follow the pressure ratio in any dependable way: on this exit condition the
    merges per line come out 1.20 at Pe/Pa 1.5, 0.62 at 5 and 1.56 at 20, which is not the
    monotone rise compression strength would demand. The crossing test underneath is resolution
    dependent, so neighbouring characteristics on a refined line cross locally under any
    convergence at all. This records that it runs, and that its count is not yet a physical
    quantity.
    """
    line = plumeExitLine(flow, syntheticSeed(wallAngleDeg = 0.0, wallMach = 3.0, axisMach = 3.0),
                         numPoints = 80)
    net = solvePlumeMarch(flow, line, flow.staticPressure(3.0) / 1.5, numRays = 30,
                          maxLines = 200, lineLimit = 200, shocks = True)

    assert len(net['shock']) > 0, 'driving it has to reach the coalescence path'
    assert all(point.kind == 'shock' for point in net['shock'])
    assert all(point.mach > 1.0 and np.isfinite(point.mach) for point in net['shock'])
    assert all(point.r >= 0.0 for point in net['shock'])

def testMarchDoesNotDriveCoalescenceByDefault(flow):
    '''
    Off by default, and deliberately. The crossing test is resolution dependent and currently
    costs more than it buys on the one case that validates against Prandtl.
    '''
    line = plumeExitLine(flow, syntheticSeed(wallAngleDeg=0.0, wallMach=3.0, axisMach=3.0),
                         numPoints=60)
    net = solvePlumeMarch(flow, line, flow.staticPressure(3.0) / 1.5, numRays=20, maxLines=80)
    assert net['shock'] == []

#--------------------------------------------------------------------------------------------------------------------------#
# -- The wavelength, against Prandtl -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testShockCellPeriodMatchesPrandtl(flow):
    '''
    The primary wavelength is the axial period between successive crests of the jet boundary, not
    twice the distance from the lip to the first one. Those are different quantities and the
    difference is not small: the first crest sits about ten per cent further out than half a
    period, because the lip fan throws the boundary wide before the pattern settles.

    Measured as a period, against Prandtl (1904), the march agrees to well under a per cent at a
    parallel exit close to design. That is the regime Prandtl's linearised result is derived for,
    and it is the only place the two are comparable.
    '''

    exitMach, ratio = 3.0, 1.05
    radii = np.linspace(1.0, 0.0, 140)
    line = [PlumePoint(0.0, radius, exitMach, 0.0, flow, 'exit') for radius in radii]

    net = solvePlumeMarch(flow, line, flow.staticPressure(exitMach) / ratio,
                          numRays = 40, maxLines = 1600, lineLimit = 250)
    boundary = net['boundary']
    xs = np.array([point.x for point in boundary])
    rs = np.array([point.r for point in boundary])

    stagnationOverStatic = (1.0 + 0.5 * (GAMMA - 1.0) * exitMach ** 2) ** (GAMMA / (GAMMA - 1.0))
    jetMach = machFromPressureRatio(stagnationOverStatic * ratio, GAMMA)
    expected = shockCellLength(fullyExpandedDiameter(2.0, exitMach, jetMach, GAMMA), jetMach,
                               prandtlCellCoefficient)

    window = max(5, rs.size // 200)
    smoothed = np.convolve(rs, np.ones(window) / window, mode = 'same')
    crests = []
    for index in range(window, smoothed.size - window - 1):
        if smoothed[index] >= smoothed[index - window:index].max() \
                and smoothed[index] > smoothed[index + 1:index + 1 + window].max():
            if not crests or xs[index] - xs[crests[-1]] > 0.4 * expected:
                crests.append(index)

    assert len(crests) >= 2, 'the march has to resolve two crests to have a period at all'
    period = float(np.diff(xs[crests]).mean())
    error = 100.0 * (period - expected) / expected
    lipToFirst = 2.0 * xs[crests[0]]
    naiveError = 100.0 * (lipToFirst - expected) / expected

    # This march is kept short so the test stays quick, so it averages the earliest cells only.
    # TR R-6 separates the primary wavelength from the secondary one and records that the two
    # differ, which is visible here: over the first few cells the period lands about five per cent
    # under Prandtl, and carrying the march out to fourteen crests brings the mean to within 0.4.
    assert abs(error) < 8.0, f'period {period:.3f} against Prandtl {expected:.3f}, {error:+.1f} %'

    # The finding that matters, and why the earlier measure misled. This holds at any march
    # length, where the absolute error does not.
    assert abs(error) < abs(naiveError), \
        f'period {error:+.1f} % should beat lip-to-first-crest {naiveError:+.1f} %'
    assert lipToFirst > period, 'lip to first crest overstates the period'

def testLineLengthStaysBounded(flow):
    '''
    Every line places an interior point against each entry of its parent and then adds its own
    boundary point, so left alone the lines grow by one per line. At thousands of points each the
    march slows until the center line stops advancing. Holding the length fixed is what lets it
    run far enough to see a period at all.
    '''
    radii = np.linspace(1.0, 0.0, 140)
    line = [PlumePoint(0.0, radius, 3.0, 0.0, flow, 'exit') for radius in radii]
    limit = 200
    net = solvePlumeMarch(flow, line, flow.staticPressure(3.0) / 1.05, numRays = 40,
                          maxLines = 600, lineLimit = limit)

    lengths = [len(one) for one in net['lines']]
    assert max(lengths) <= limit + 2, f'lines grew to {max(lengths)} against a budget of {limit}'
    assert len(net['lines']) == 600, 'a bounded line length has to let the march reach its budget'

#--------------------------------------------------------------------------------------------------------------------------#
# -- Conservation, the check that needs no reference -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testMassFluxIsExactOnAUniformStream(flow):
    '''
    A line across a uniform axial stream carries rho V pi R^2, which is the one case the integral
    can be checked against arithmetic rather than against itself.
    '''
    mach, radius = 3.0, 0.4
    line = [PlumePoint(0.0, r, mach, 0.0, flow, 'exit')
            for r in np.linspace(radius, 0.0, 400)]
    expected = flow.density(mach) * flow.velocity(mach) * np.pi * radius ** 2

    assert plumeMassFlux(flow, line) == pytest.approx(expected, rel = 1e-4)

def testMassFluxIsIndifferentToTheLineItIsMeasuredOn(flow):
    '''
    The same stream cut by a slanted line has to carry the same flux, since the normal component
    falls exactly as the area of revolution grows. This is what makes it usable on a characteristic
    line, which is never a plane.
    '''
    mach, radius = 3.0, 0.4
    straight = [PlumePoint(0.0, r, mach, 0.0, flow, 'exit')
                for r in np.linspace(radius, 0.0, 400)]
    slanted = [PlumePoint(0.6 * (radius - r), r, mach, 0.0, flow, 'exit')
               for r in np.linspace(radius, 0.0, 400)]

    assert plumeMassFlux(flow, slanted) == pytest.approx(plumeMassFlux(flow, straight), rel = 1e-4)

def testMarchReportsItsOwnMassDrift(flow):
    '''
    Every line spans the jet, so every line carries the whole mass flow. The march measures its
    own departure from that and reports it, which is the only quality number available at an
    operating point with nothing to compare against.
    '''
    radii = np.linspace(1.0, 0.0, 140)
    line = [PlumePoint(0.0, radius, 3.0, 0.0, flow, 'exit') for radius in radii]
    net = solvePlumeMarch(flow, line, flow.staticPressure(3.0) / 1.05, maxLines = 400,
                          lineLimit = 250)

    assert net['referenceFlux'] > 0.0
    assert len(net['fluxSamples']) >= 3
    assert np.isfinite(net['massDriftWorst']) and np.isfinite(net['massDriftFinal'])
    assert abs(net['massDriftWorst']) < 0.5, \
        f'a parallel exit should conserve tightly, got {net["massDriftWorst"]:+.3f} %'

def testMassDriftGrowsWithExitDivergence(flow):
    '''
    The drift is not noise: it tracks the parameter that breaks the march. A parallel exit holds
    to a few hundredths of a per cent and a bell-like divergence loses a per cent or more, which
    is why a solve is worth gating on it.
    '''
    radii = np.linspace(1.0, 0.0, 140)
    drifts = []
    for wallAngleDeg in (0.0, 14.0):
        angle = np.radians(wallAngleDeg)
        line = [PlumePoint(0.0, radius, 3.0, angle * radius, flow, 'exit') for radius in radii]
        line[-1] = PlumePoint(0.0, 0.0, 3.0, 0.0, flow, 'exit')
        net = solvePlumeMarch(flow, line, flow.staticPressure(3.0) / 1.05, maxLines = 400,
                              lineLimit = 250)
        drifts.append(abs(net['massDriftWorst']))

    assert drifts[1] > 4.0 * drifts[0], f'drift did not track exit divergence: {drifts}'

def testFrontAdvanceRefusesACharacteristicFront(flow):
    '''
    The front cannot be seeded from the march's own lines. Those are first-family characteristics,
    so neighbouring points are joined by the characteristic the advance would cross against its
    neighbour's, and the intersection returns a point already on the front. This records why the
    obvious way of building a front does not work.
    '''
    radii = np.linspace(1.0, 0.0, 140)
    line = [PlumePoint(0.0, radius, 3.0, 0.0, flow, 'exit') for radius in radii]
    net = solvePlumeMarch(flow, line, flow.staticPressure(3.0) / 1.05, maxLines = 300,
                          lineLimit = 250)
    spanning = [one for one in net['lines'] if one[0].r <= 1e-9]
    assert spanning, 'the march has to reach the axis for this to be testable'

    front = spanning[-1]
    # Neighbouring points lie along the first-family direction over most of the line, which is
    # the degeneracy. Measured as the fraction of pairs whose spacing follows that direction.
    aligned = 0
    for inner, outer in zip(front[:-1], front[1:]):
        alongFront = np.arctan2(outer.r - inner.r, outer.x - inner.x)
        if abs(alongFront - (inner.flowAngle + inner.machAngle)) < np.radians(1.0):
            aligned += 1
    assert aligned > 0.5 * (len(front) - 1),         f'only {aligned} of {len(front) - 1} pairs lie along the characteristic'

    # The advance does not fail on such a front so much as fail to go anywhere: the new points
    # land essentially on the old ones, because that is what crossing a characteristic with itself
    # returns. Progress is measured rather than assumed.
    current, before = list(front), front[-1].x
    for _ in range(5):
        current = advancePlumeFront(flow, current, net['boundaryMach'])
        if current is None:
            break
    if current is not None:
        travelled = current[-1].x - before
        assert travelled < 0.05 * front[-1].r,             f'the boundary moved {travelled:.4f} in five steps, so the front was not degenerate'

#--------------------------------------------------------------------------------------------------------------------------#
# -- The overexpanded lip, and the Mach disk -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testMarchSolvesAnOverexpandedJet(flow):
    '''
    An overexpanded lip turns the flow inward, which is the same fan run with a falling Mach
    number. Refusing these outright excluded sea-level operation of any vacuum-optimized nozzle.
    '''
    radii = np.linspace(1.0, 0.0, 140)
    line = [PlumePoint(0.0, radius, 3.0, 0.0, flow, 'exit') for radius in radii]
    net = solvePlumeMarch(flow, line, flow.staticPressure(3.0) / 0.9, maxLines = 200,
                          lineLimit = 200)

    assert net['lines'], 'an overexpanded jet has to produce a net'
    assert net['boundaryMach'] < 3.0, 'the flow is compressed, so the boundary Mach falls'
    assert net['lipShockDeflection'] > 0.0, 'and the lip turns inward through a shock'
    assert net['lipStagnationRatio'] < 1.0
    assert net['lipStagnationRatio'] > 0.99, 'which at this pressure ratio is weak'
    assert all(point.r > 0.0 for point in net['boundary'])

def testPerfectlyExpandedJetIsRefused(flow):
    '''Matched, there is no wave structure to solve and none is invented.'''
    radii = np.linspace(1.0, 0.0, 60)
    line = [PlumePoint(0.0, radius, 3.0, 0.0, flow, 'exit') for radius in radii]
    net = solvePlumeMarch(flow, line, flow.staticPressure(3.0), maxLines = 40)
    assert net['stop'] == 'perfectlyExpanded'
    assert net['lines'] == []

def testMachDiskIsAbsentFromAShockFreeNet(flow):
    '''
    A disk is a shock, and this net carries none, so a mildly off-design jet must report no disk
    rather than invent one. How close the core came is reported either way.
    '''
    radii = np.linspace(1.0, 0.0, 140)
    line = [PlumePoint(0.0, radius, 3.0, 0.0, flow, 'exit') for radius in radii]
    net = solvePlumeMarch(flow, line, flow.staticPressure(3.0) / 1.05, maxLines = 300,
                          lineLimit = 200)

    disk = plumeMachDisk(flow, net)
    assert disk['present'] is False
    assert disk['minimumAxisMach'] > 1.05
    assert 'supersonic' in disk['reason']

def testMachDiskIsFoundWhenTheCoreDecelerates(flow):
    '''
    The criterion itself, on a field built to trip it: the disk sits at the first center-line
    station that falls to near sonic, and its diameter spans to the triple point, the radius at
    which the flow is supersonic again.
    '''
    nodes = [PlumePoint(x, 0.0, max(1.02, 3.0 - x), 0.0, flow)
             for x in np.linspace(0.0, 2.5, 80)]
    nodes += [PlumePoint(2.05, radius, 1.02 if radius < 0.3 else 2.0, 0.0, flow)
              for radius in np.linspace(0.05, 1.0, 20)]

    disk = plumeMachDisk(flow, {'nodes': nodes})
    assert disk['present'] is True
    assert disk['x'] == pytest.approx(1.962, abs = 0.05)
    assert disk['diameter'] > 0.0, 'the triple point has to be found for a diameter to exist'
    assert disk['upstreamMach'] > disk['minimumAxisMach']
