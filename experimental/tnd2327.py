# -- Free-Jet Characteristic Net of NASA TN D-2327 -- #

'''

The free-jet characteristic net of NASA TN D-2327, *Comparisons of Experimental Free-jet
Boundaries with Theoretical Results Obtained with the Method of Characteristics*, Andrews,
Craidon, Dennard and Vick, Langley Research Center, June 1964, Appendices A and C.

The net solves a jet from a supplied exit Mach number and wall angle, independent of any nozzle.
NOVA's plume interior does not use it: the product solves the interior with the station march in
`NOVA.stationMarch`. It is kept here as a validated transcription, which the studies in this
directory drive at operating points well outside any envelope, to map where the formulation
breaks down. `README.md` beside this file records what has been corrected against the report's
FORTRAN and what is still wrong.

Validation:
    `experimental/tests/testFreeJetNet.py` holds the net against the report: the leading
    characteristic's worked case, and the boundary Mach number and lip turning angle tabulated for
    three nozzles. Inside the mildly underexpanded envelope its first shock cell runs long
    against Prandtl (1904) by 3.9 to 10.0 percent; outside it the error grows, as recorded beside
    `plumeFieldMinPressureRatio` in `NOVA.plume`.

The studies call the net by shorter names (`Gas`, `Point`, `generalPoint` and the rest), bound at
the end of this module to the same objects.

Author: Sean Bowman

'''

import bisect
import math

import numpy as np

from NOVA.gasDynamics import machFromPressureRatio, prandtlMeyerAngle

#--------------------------------------------------------------------------------------------------------------------------#
# -- Free-jet characteristic net -- #
#--------------------------------------------------------------------------------------------------------------------------#

# The plume interior, solved rather than correlated, by the method of characteristics of NASA
# TN D-2327 (Andrews, Craidon, Dennard and Vick, 1964), Appendices A and C. This carries the
# nozzle-interior solver past the exit plane, where the outer boundary stops being a wall and
# becomes a free constant-pressure streamline.
#
# Equation numbers refer to that report. Sign conventions follow it: the net is built BELOW the
# center line, so y <= 0, theta is negative where the flow turns away from the axis, and mu is
# positive. The scheme is a lattice, point to point, and does not iterate. Point C on
# second-family line j comes from A, point i of line j-1, and B, point i-1 of line j.
#
# The envelope the net was measured over is written beside `plumeFieldMinPressureRatio` in
# NOVA.plume.

class PlumeGas:
    '''Calorically perfect gas. W is velocity over the limiting velocity, as in TN D-2327.'''

    def __init__(self, gamma):
        self.gamma = gamma

    def nu(self, mach):
        '''Prandtl-Meyer angle, eq (A5). The module function is the single implementation.'''
        return prandtlMeyerAngle(mach, self.gamma)

    def machFromNu(self, target):
        low, high = 1.0 + 1e-12, 1.0e6
        for _ in range(200):
            mid = 0.5 * (low + high)
            if self.nu(mid) < target:
                low = mid
            else:
                high = mid
        return 0.5 * (low + high)

    def machAngle(self, mach):
        '''Eq (A4).'''
        return math.asin(1.0 / mach)

    def W(self, mach):
        '''Velocity ratio V / V_limiting.'''
        half = 0.5 * (self.gamma - 1.0)
        return math.sqrt(half * mach**2 / (1.0 + half * mach**2))

    def machFromW(self, W):
        '''Inverse of W(mach); equivalent to eq (C12) followed by (C13).'''
        half = 0.5 * (self.gamma - 1.0)
        value = W * W
        if value >= 1.0:
            return math.inf
        return math.sqrt(value / (half * (1.0 - value)))

    def muFromW(self, W):
        '''Eq (C12).'''
        half = 0.5 * (self.gamma - 1.0)
        argument = half * (1.0 / (W * W) - 1.0)
        if argument >= 1.0:
            return math.pi / 2
        return math.asin(math.sqrt(argument))

    def pressureRatio(self, mach):
        '''p / p_total.'''
        return (1.0 + 0.5 * (self.gamma - 1.0) * mach**2)**(-self.gamma / (self.gamma - 1.0))

    def machFromPressureRatio(self, ratio):
        '''Mach for p / p_total. The module function is written the other way up.'''
        return machFromPressureRatio(1.0 / ratio, self.gamma)

class PlumeNode:
    __slots__ = ('x', 'y', 'theta', 'mach', 'mu', 'W', 'kind')

    def __init__(self, x, y, theta, mach, gas, kind='general'):
        self.x, self.y, self.theta, self.mach = x, y, theta, mach
        self.mu = gas.machAngle(mach)
        self.W = gas.W(mach)
        self.kind = kind

    def __repr__(self):
        return (f'PlumeNode({self.kind} x={self.x:.4f} y={self.y:.4f} '
                f'th={math.degrees(self.theta):.3f} M={self.mach:.4f})')

def _lA(point):
    '''
    Eq (C9), the first-family axisymmetric source coefficient. Transcribed from the FORTRAN
    subroutine GENL: FLA = (B3*SIN(GTA)*D4)/B4 with B3 = sin(mu), D4 = tan(mu), B4 = cos(th+mu).

    No point type is exempt. Corner rays carry the lip coordinates (0, -r_j) on every card, as
    punched by the corner expansion ray program P-5433, so the source is integrated over the full
    ray length on the first line and over the local segment thereafter.
    '''
    return (math.sin(point.mu) * math.sin(point.theta) * math.tan(point.mu)
            / math.cos(point.theta + point.mu))

def _mB(point, sameFamily=False):
    '''Eq (C10), or (C24) when both rays belong to the first family.'''
    denominator = math.cos(point.theta + point.mu) if sameFamily else math.cos(point.theta - point.mu)
    return math.sin(point.mu) * math.sin(point.theta) * math.tan(point.mu) / denominator

def _thetaC(A, B, xC, lA, mB):
    '''Eq (C8). Also used for the same-family point with mB from (C24).'''
    numerator = (-A.W - A.W * (-A.theta * math.tan(A.mu) + (lA / A.y) * (xC - A.x))
                 + B.W + B.W * (B.theta * math.tan(B.mu) + (mB / B.y) * (xC - B.x)))
    return numerator / (A.W * math.tan(A.mu) + B.W * math.tan(B.mu))

def _WC(A, thetaC, xC, lA):
    '''Eq (C11).'''
    return A.W + A.W * (math.tan(A.mu) * (thetaC - A.theta) + (lA / A.y) * (xC - A.x))

def _finish(gas, x, y, theta, W, kind):
    mach = gas.machFromW(W)
    if not math.isfinite(mach) or mach <= 1.0:
        return None
    point = PlumeNode(x, y, theta, mach, gas, kind)
    point.W = W
    point.mu = gas.muFromW(W)
    return point

def _interpolate(gas, left, right, weight):
    """Linear blend of two points on a line; W carries the state, mach and mu follow from it."""
    x = left.x + (right.x - left.x) * weight
    y = left.y + (right.y - left.y) * weight
    theta = left.theta + (right.theta - left.theta) * weight
    W = left.W + (right.W - left.W) * weight
    return _finish(gas, x, y, theta, W, 'inserted')

def freeJetRefineLine(gas, line, fraction=0.10, limit=800):
    """
    Insert points where a line has stretched.

    Characteristics absorbed at the jet boundary leave the net coarser than they found it, and
    nothing in a plain point-to-point march puts that resolution back. Left alone the lines decay
    until each step spans a large fraction of the jet, at which point the linearized source term
    in eq (C11) is no longer valid over a step and the solution degrades.

    A segment is split when it is longer than `fraction` of the local radius, which holds the
    step small compared with the length scale the axisymmetric source terms vary over. `limit`
    caps the count: a line that is only ever added to grows without bound, and since every line is
    walked point by point against the one before it, the march would then cost the square of the
    number of lines. Refinement simply stops at the cap rather than thinning the line, because
    dropping points from a lattice breaks the point-to-point correspondence the scheme rests on.

    The local radius is floored at a small part of the line's own radial extent. Taken literally
    it goes to zero on the axis, and the splitting then packs thousands of points into the last
    fraction of a percent of the jet radius. A line built against an A array like that spends
    every point it has crawling beside the axis, never reaches the boundary, and the march stops.
    The source terms do not need that resolution there: the term is l_A (x_C - x_A) / y_A, and the
    step in x collapses in proportion to y as the axis is approached, so the quotient stays
    bounded.
    """
    if len(line) < 2:
        return line

    floor = 0.02 * max(abs(point.y) for point in line)
    refined = [line[0]]
    for left, right in zip(line[:-1], line[1:]):
        span = math.hypot(right.x - left.x, right.y - left.y)
        scale = max(abs(left.y), abs(right.y), floor, 1e-9)
        splits = int(span / (fraction * scale))
        if splits > 0 and len(refined) + splits < limit:
            for index in range(1, splits + 1):
                inserted = _interpolate(gas, left, right, index / (splits + 1.0))
                if inserted is not None:
                    refined.append(inserted)
        refined.append(right)
    return refined

def freeJetGeneralPoint(gas, A, B):
    '''First-family point A, second-family point B. Eqs (C3), (C4), (C8), (C11).'''
    slopeA = math.tan(A.theta + A.mu)
    slopeB = math.tan(B.theta - B.mu)
    if abs(slopeA - slopeB) < 1e-14:
        return None
    xC = (A.x * slopeA - A.y + B.y - B.x * slopeB) / (slopeA - slopeB)      # (C3)
    yC = (xC - A.x) * slopeA + A.y                                          # (C4)
    if xC < max(A.x, B.x) - 1e-9:
        return None
    lA, mB = _lA(A), _mB(B)
    thetaC = _thetaC(A, B, xC, lA, mB)                                      # (C8)
    return _finish(gas, xC, yC, thetaC, _WC(A, thetaC, xC, lA), 'general')   # (C11)

def freeJetSameFamilyPoint(gas, A, B):
    '''Two first-family rays crossing: the internal shock. Eqs (C23), (C24).'''
    slopeA = math.tan(A.theta + A.mu)
    slopeB = math.tan(B.theta + B.mu)
    if abs(slopeA - slopeB) < 1e-14:
        return None
    xC = (A.x * slopeA - A.y + B.y - B.x * slopeB) / (slopeA - slopeB)      # (C23)
    yC = (xC - A.x) * slopeA + A.y                                          # (C4)
    lA, mB = _lA(A), _mB(B, sameFamily=True)                                # (C24)
    thetaC = _thetaC(A, B, xC, lA, mB)
    return _finish(gas, xC, yC, thetaC, _WC(A, thetaC, xC, lA), 'shock')

def freeJetBoundaryPoint(gas, A, B):
    '''
    A is the previous boundary point, so line AC is a STREAMLINE, not a characteristic.
    Boundary Mach is constant, so W_C = W_A and mu_C = mu_A. Eqs (C18)-(C20).
    '''
    slopeA = math.tan(A.theta)
    slopeB = math.tan(B.theta - B.mu)
    if abs(slopeA - slopeB) < 1e-14:
        return None
    xC = (A.x * slopeA - A.y + B.y - B.x * slopeB) / (slopeA - slopeB)      # (C18)
    yC = (xC - A.x) * slopeA + A.y                                          # (C19)
    mB = _mB(B)
    WC = A.W
    thetaC = B.theta + (-(WC - B.W) / B.W + mB * (xC - B.x) / B.y) / math.tan(B.mu)   # (C20)
    point = PlumeNode(xC, yC, thetaC, A.mach, gas, 'boundary')
    point.W, point.mu = WC, A.mu
    return point

def freeJetNearAxisPoint(gas, A, B):
    '''
    PlumeNode one off the center line, subroutine OFCNT. B lies on the center line, so y_B = 0 and
    theta_B = 0 and the B-side source term m_B dx_B / y_B is 0/0. Eq (C27) drops it entirely:
    GTC = (-GWA - GWA*C1 + GWB)/(GWA*D1 + GWB*D2), with D1 = tan(mu_A) and D2 = tan(mu_B).
    '''
    slopeA = math.tan(A.theta + A.mu)
    slopeB = -math.tan(B.mu)
    if abs(slopeA - slopeB) < 1e-14:
        return None
    xC = (A.x * slopeA - A.y - B.x * slopeB) / (slopeA - slopeB)            # (C3), y_B = 0
    yC = (xC - A.x) * slopeA + A.y                                          # (C4)
    if xC < max(A.x, B.x) - 1e-9:
        return None
    lA = _lA(A)
    c1 = -A.theta * math.tan(A.mu) + lA * (xC - A.x) / A.y
    thetaC = (-A.W - A.W * c1 + B.W) / (A.W * math.tan(A.mu) + B.W * math.tan(B.mu))   # (C27)
    return _finish(gas, xC, yC, thetaC, _WC(A, thetaC, xC, lA), 'nearAxis')

def freeJetCenterLineTarget(gas, A):
    '''
    Where A's first-family characteristic reaches the axis, subroutine CENTL.

    Returned as a bare (x, mu, W) triple rather than a point because the march does not jump
    straight to it. The approach is taken in thirds, and the intermediate stations are states on
    the axis that no single CENTL call produces.
    '''
    slopeA = math.tan(A.theta + A.mu)
    if abs(slopeA) < 1e-14:
        return None
    xC = A.x - A.y / slopeA                                                 # (C28)
    if xC < A.x - 1e-9:
        return None
    lA = _lA(A)
    WC = _WC(A, 0.0, xC, lA)                                                # (C11) with theta_C = 0
    mach = gas.machFromW(WC)
    if not math.isfinite(mach) or mach <= 1.0:
        return None
    return xC, gas.muFromW(WC), WC                                          # (C12)

def freeJetCenterLinePoint(gas, A):
    '''y = 0 and theta = 0 by symmetry. Eq (C28), then the general-point relations.'''
    target = freeJetCenterLineTarget(gas, A)
    if target is None:
        return None
    xC, _, WC = target
    return _finish(gas, xC, 0.0, 0.0, WC, 'centerLine')

def _freeJetCrossed(x, y, xMin, xMax, yMin, yMax, first, second, slope, intercept):
    '''
    Subroutine CROSS. Decides whether one candidate same-family point is a real crossing.

    Three conditions, in the order the listing applies them: the candidate lies inside the box
    spanning the points that produced it, the two rays are converging rather than diverging, and
    the candidate lies beyond the second-family line through the last point placed on the line
    being built. The sense of that last test flips with the sign of the line's slope.
    '''
    if not (yMin < y < yMax):
        return False
    if not (xMin < x < xMax):
        return False
    if (first.theta + first.mu) - (second.theta + second.mu) > 0.0:
        return False
    residual = y - slope * x
    return residual <= intercept if slope < 0.0 else residual >= intercept

def freeJetCrossing(gas, aPoints, index, reference):
    '''
    Subroutine TEST, which decides where the internal shock forms.

    Three candidate shock points are built from the consecutive first-family pairs starting at
    `index`, each by eqs (C23) and (C24), and each is put to CROSS against a box spanning those
    four A points and the last point placed on the current line. Where more than one qualifies,
    the one nearest the station the search began from wins, per statements 740, 760, 770 and 780.

    Returns the offset of the pair that crosses and the shock point it produces, or None when the
    characteristics are still diverging and the flow is smooth.
    '''
    if index + 3 >= len(aPoints):
        return None

    # The second-family characteristic leaving the last point on the line. A candidate has to sit
    # beyond it, or it belongs to a line already computed rather than to this one.
    slope = math.tan(reference.theta - reference.mu)
    intercept = reference.y - reference.x * slope

    box = [reference] + aPoints[index:index + 4]
    xMin = min(point.x for point in box)
    xMax = max(point.x for point in box)
    yMin = min(point.y for point in box)
    yMax = max(point.y for point in box)

    saved = aPoints[index + 1].x
    best = None
    for offset in range(3):
        A, B = aPoints[index + offset], aPoints[index + offset + 1]
        # CROSS rejects diverging rays, and that test needs only the two A points. Applying it
        # before eqs (C23) and (C24) rather than after skips the solve for every pair in a smooth
        # expansion, which is nearly all of them.
        if (A.theta + A.mu) - (B.theta + B.mu) > 0.0:
            continue
        candidate = freeJetSameFamilyPoint(gas, A, B)
        if candidate is None:
            continue
        if not _freeJetCrossed(candidate.x, candidate.y, xMin, xMax, yMin, yMax, A, B, slope, intercept):
            continue
        distance = abs(candidate.x - saved)
        if best is None or distance < best[0]:
            best = (distance, offset, candidate)

    return None if best is None else (best[1], best[2])

def freeJetLeadingCharacteristic(gas, exitMach, thetaN, nozzleRadius, numPoints=60):
    '''
    Points along the leading characteristic, Appendix A. Working below the center line, the lip
    is at y = -nozzleRadius.

    Contoured nozzle (thetaN = 0): parallel exit flow, so the leading characteristic is the
    straight Mach line from the lip.

    Conical nozzle (thetaN > 0): radial source flow, so it is curved and follows (A2), (A3),
    (A6). The Mach number at the center line comes from (A1).
    '''
    if abs(thetaN) < 1e-12:
        machEnd = exitMach
        muN = gas.machAngle(exitMach)
        length = nozzleRadius / math.tan(muN)
        return [PlumeNode(length * (i / (numPoints - 1)),
                      -nozzleRadius * (1.0 - i / (numPoints - 1)),
                      0.0, exitMach, gas, 'leading')
                for i in range(numPoints)]

    # Conical nozzle: radial (source) flow. Eq (A1) fixes the Mach number where the leading
    # characteristic meets the center line.
    nuCenter = gas.nu(exitMach) + 2.0 * thetaN                              # (A1)
    machEnd = gas.machFromNu(nuCenter)
    exponent = (gas.gamma + 1.0) / (4.0 * (gas.gamma - 1.0))

    def logRadius(mach):
        '''Natural log of (A2) without the constant.'''
        return (exponent * np.log(1.0 + (2.0 / (gas.gamma - 1.0)) / mach**2)
                + np.log(mach) / (gas.gamma - 1.0))

    # In the source-flow region the Mach line makes angle mu with the radial flow direction, so
    # d(phi) = -tan(mu) d(ln R) along the leading characteristic. Integrating this from the lip
    # reaches phi = 0 at exactly the Mach number (A1) predicts, which is the check that the
    # geometry here is the one the report intends.
    machSamples = np.linspace(exitMach, machEnd, 20001)
    phi = np.empty_like(machSamples)
    phi[0] = thetaN
    for i in range(1, machSamples.size):
        midMach = 0.5 * (machSamples[i] + machSamples[i - 1])
        phi[i] = phi[i - 1] - math.tan(math.asin(1.0 / midMach)) * (
            logRadius(machSamples[i]) - logRadius(machSamples[i - 1]))
    phi[-1] = 0.0

    # The lip sits at radial distance R_N = r_j / sin(thetaN) from the virtual source apex, so
    # that (A6) places it at y = -r_j.
    radiusLip = nozzleRadius / math.sin(thetaN)
    constant = radiusLip / np.exp(logRadius(exitMach))

    points = []
    indices = np.linspace(0, machSamples.size - 1, numPoints).round().astype(int)
    for index in indices:
        mach = float(machSamples[index])
        angle = float(phi[index])
        radius = constant * np.exp(logRadius(mach))
        x = radius * math.cos(angle) - radiusLip * math.cos(thetaN)             # (A3)
        y = -radius * abs(math.sin(angle))                                    # (A6)
        points.append(PlumeNode(x, y, -angle, mach, gas, 'leading'))
    points[-1] = PlumeNode(points[-1].x, 0.0, 0.0, machEnd, gas, 'leading')
    return points

def freeJetCornerRays(gas, exitMach, thetaN, nozzleRadius, boundaryMach, numRays=40):
    '''
    Centerd expansion fan at the lip. All rays share the lip location; the state steps from the
    exit condition to the jet-boundary condition. Initial turning angle alpha_N = nu_1 - nu_N +
    theta_N, as given in the body of the report.
    '''
    # The first card is the exit state itself. It duplicates the leading characteristic
    # and is never used as a source point, but it keeps the A array index-aligned with
    # the C array exactly as the FORTRAN does (NA is incremented before the first GENL).
    machSteps = np.linspace(exitMach, boundaryMach, numRays + 1)
    rays = []
    for mach in machSteps:
        turning = gas.nu(mach) - gas.nu(exitMach)
        theta = -(turning + thetaN)          # below the center line: turning away from the axis
        rays.append(PlumeNode(0.0, -nozzleRadius, theta, mach, gas, 'cornerRay'))
    return rays

def solveFreeJetNet(gas, exitMach, thetaN, nozzleRadius, ambientOverTotal,
             numRays=30, numLeading=40, maxLines=4000, refine=True, shocks=True,
             lineLimit=800, initialLine=None):
    '''
    Build the free-jet characteristic net.

    Marching, per TN D-2327 p.37: a second-family (downward sloping) line is computed from each
    given point on the leading characteristic until its boundary point is reached. PlumeNode C on
    line j at index i takes A from line j-1 at index i, and B from line j at index i-1. For the
    first line the A points are the corner expansion rays, which all share the lip location.

    Once the leading characteristic is exhausted the net has reached the axis and each line
    instead starts on the center line. That approach is sub-stepped in thirds, and the first-family
    characteristics are watched for crossings, which are the internal shock.

    `initialLine` replaces the leading characteristic with an explicit data line, ordered from the
    lip to the axis. Appendix A builds that line from a source flow of half-angle `thetaN`, which
    suits a conical nozzle and badly misrepresents a contoured one: for the worked LOX/LH2 case it
    puts Mach 8.10 on the axis where the nozzle solution has 4.81, and every line of the march
    starts from that. Passing the exit plane of the characteristic mesh instead removes the
    assumption. `exitMach` and `thetaN` are then read from the first point of the line.

    Returns a dict with the lines, the boundary polyline, the center-line points and the shock.
    '''
    boundaryMach = gas.machFromPressureRatio(ambientOverTotal)
    if initialLine is None:
        leading = freeJetLeadingCharacteristic(gas, exitMach, thetaN, nozzleRadius,
                                               numPoints=numLeading)
    else:
        if len(initialLine) < 3:
            raise ValueError('initialLine needs at least three points, lip to axis')
        leading = list(initialLine)
        # The lip fan expands the wall streamline, so the corner rays start from the state at the
        # wall rather than from a one-dimensional average across the exit.
        exitMach = leading[0].mach
        thetaN = -leading[0].theta
    rays = freeJetCornerRays(gas, exitMach, thetaN, nozzleRadius, boundaryMach, numRays=numRays)

    lipTurn = gas.nu(boundaryMach) - gas.nu(exitMach) + thetaN
    boundaryOrigin = PlumeNode(0.0, -nozzleRadius, -lipTurn, boundaryMach, gas, 'boundary')

    lines = []
    boundary = [boundaryOrigin]
    centerLine = []
    shock = []
    stop = 'maxLines'

    # The A array for line j is the complete line j-1: its start point, its general points and
    # its boundary point, per MOVE C ARRAY (DO 125 I=1,LINE).
    previous = list(rays)
    starts = list(leading[1:])
    startIndex = 0

    boundaryX = [boundaryOrigin.x]
    boundaryY = [boundaryOrigin.y]

    # The center-line march is sub-stepped in thirds, statements 700, 740 and 760. Jumping
    # straight to where the source characteristic meets the axis puts the next line's first
    # off-axis point a rounding error away from the axis, and CENTL from there advances almost
    # nothing, so the net stalls after a single shock cell. Instead the center line takes two
    # steps of a third holding the source point, then lands the true CENTL point on the third and
    # releases the source point forward by one. `cellPhase` is the report's ICELL, cycling 3, 2, 1.
    cellPhase = 3
    deltaX = deltaMu = deltaW = 0.0
    axisPoint = leading[-1]
    centerX, centerMu, centerW = axisPoint.x, axisPoint.mu, axisPoint.W

    while len(lines) < maxLines:
        sourceIndex = 1
        if startIndex < len(starts):
            start = starts[startIndex]
            startIndex += 1
        else:
            if len(previous) < 3:
                stop = 'centerLineExhausted'
                break

            if cellPhase == 3:
                target = freeJetCenterLineTarget(gas, previous[1])
                if target is None:
                    stop = 'centerLineFailed'
                    break
                deltaX = (target[0] - centerX) / 3.0
                deltaMu = (target[1] - centerMu) / 3.0
                deltaW = (target[2] - centerW) / 3.0
                centerX, centerMu, centerW = centerX + deltaX, centerMu + deltaMu, centerW + deltaW
                cellPhase = 2
            elif cellPhase == 2:
                centerX, centerMu, centerW = centerX + deltaX, centerMu + deltaMu, centerW + deltaW
                cellPhase = 1
            else:
                target = freeJetCenterLineTarget(gas, previous[1])
                if target is None:
                    stop = 'centerLineFailed'
                    break
                centerX, centerMu, centerW = target
                # The true CENTL point releases the source point forward, so the line advances.
                sourceIndex = 2
                cellPhase = 3

            start = _finish(gas, centerX, 0.0, 0.0, centerW, 'centerLine')
            if start is None:
                stop = 'centerLineFailed'
                break
            # Over a sub-step the report carries mu as its own interpolated quantity rather than
            # recovering it from W, so the two disagree slightly until the cycle closes on CENTL.
            start.mu = centerMu
            centerLine.append(start)

        line = [start]
        generals = []
        anchor = previous[-1]
        anchorSlope = math.tan(anchor.theta)

        def outside(point):
            '''
            True once a point has passed through the jet boundary. Inside the region already
            solved the boundary is the computed polyline; beyond it the boundary continues along
            the streamline leaving the anchor, eq (C19). Extrapolating that streamline upstream
            instead would place it above every interior point and end the line immediately.

            The polyline lookup is a bisection rather than np.interp because this runs once per
            point of every line, and np.interp rebuilds an array from the boundary list on each
            call, which turns the march into an O(n^2) walk over a boundary that only grows.
            '''
            if point.x > boundaryX[-1]:
                return point.y < anchor.y + (point.x - anchor.x) * anchorSlope
            slot = bisect.bisect_right(boundaryX, point.x)
            if slot == 0:
                return point.y < boundaryY[0]
            if slot >= len(boundaryX):
                return point.y < boundaryY[-1]
            leftX, rightX = boundaryX[slot - 1], boundaryX[slot]
            span = rightX - leftX
            if span <= 0.0:
                return point.y < boundaryY[slot]
            weight = (point.x - leftX) / span
            return point.y < boundaryY[slot - 1] + weight * (boundaryY[slot] - boundaryY[slot - 1])

        # CENTL and OFCNT take the same A entry, and the general loop continues from the next
        # one. Starting the loop earlier would hand it an A point upstream of the new center-line
        # start, whose characteristic never reaches the line being built.
        #
        # The A array is walked by index rather than iterated, because TEST may splice a shock
        # point into it: two first-family rays that cross are replaced by the single same-family
        # point they produce, which removes a wave from the net exactly as statement 726 does.
        aPoints = list(previous)
        index = sourceIndex
        while index < len(aPoints) - 1:
            B = line[-1]
            if shocks and len(line) > 1:
                crossing = freeJetCrossing(gas, aPoints, index, B)
                if crossing is not None:
                    offset, shockPoint = crossing
                    aPoints[index + offset + 1] = shockPoint
                    del aPoints[index + offset]
                    shock.append(shockPoint)
                    continue

            A = aPoints[index]
            C = freeJetNearAxisPoint(gas, A, B) if abs(B.y) < 1e-9 else freeJetGeneralPoint(gas, A, B)
            if C is None or C.y > 0.0 or outside(C):
                break
            generals.append(C)
            line.append(C)
            index += 1

        if not generals:
            stop = 'lineCollapsed'
            break

        bp = freeJetBoundaryPoint(gas, anchor, generals[-1])
        if bp is None or bp.x < anchor.x - 1e-12:
            stop = 'boundaryPointFailed'
            break
        line.append(bp)
        boundary.append(bp)
        boundaryX.append(bp.x)
        boundaryY.append(bp.y)
        lines.append(line)
        previous = freeJetRefineLine(gas, line, limit=lineLimit) if refine else line

    return {
        'boundaryMach': boundaryMach, 'lipTurn': lipTurn,
        'leading': leading, 'rays': rays, 'lines': lines,
        'boundary': boundary, 'centerLine': centerLine, 'shock': shock, 'stop': stop,
        'nodes': [p for ln in lines for p in ln],
    }

def freeJetInitialLine(gas, seed, numPoints = 200):
    '''

    The nozzle exit plane, as a data line the free-jet march can start from.

    Appendix A of TN D-2327 constructs its leading characteristic from a source flow, which
    assumes the exit plane diverges uniformly at the wall angle. A contoured nozzle is built to
    do the opposite: the flow is straightened toward the axis, so the exit is strongly
    non-uniform and the source-flow line is nowhere near it. Taking the mesh column at the exit
    plane replaces the assumption with the solution already in hand.

    Ordering and signs follow the report. The line runs from the lip to the axis, lengths are in
    units of the lip radius, y is negative below the center line, and theta is negative where the
    flow turns away from the axis.

    Parameters:
    -----------
    gas : PlumeGas
    seed : dict
        As returned by `NOVA.plume.plumeCharacteristicSeed`.
    numPoints : int
        Points to resample the column onto. More of them lets the march start more lines.

    Returns:
    --------
    list of PlumeNode, or None when the mesh carries no usable column at the exit plane.

    '''
    required = ('scalingFactor', 'exitX', 'exitRadius', 'xMesh', 'rMesh',
                'flowAngleMesh', 'machMesh')
    if any(seed.get(key) is None for key in required):
        return None
    scale = seed['scalingFactor']
    exitX = seed['exitX']
    lipRadius = seed['exitRadius']
    if not lipRadius or not scale:
        return None
    # The column is normalized on its own outermost point rather than on the reported exit radius.
    # The mesh is curvilinear, so the column gathered within a tolerance of the exit station can
    # reach a percent or so beyond the lip, and a first point outside the jet boundary ends the
    # march on the line it starts.

    radii, angles, machs = [], [], []
    for xBlock, rBlock, angleBlock, machBlock in zip(seed['xMesh'], seed['rMesh'],
                                                     seed['flowAngleMesh'], seed['machMesh']):
        x = np.asarray(xBlock, dtype = float).ravel() * scale
        r = np.asarray(rBlock, dtype = float).ravel() * scale
        angle = np.asarray(angleBlock, dtype = float).ravel()
        mach = np.asarray(machBlock, dtype = float).ravel()
        keep = np.isfinite(x) & np.isfinite(r) & np.isfinite(angle) & np.isfinite(mach)
        # A tolerance rather than an exact station, because the mesh is curvilinear and its last
        # column is not a straight line of constant x.
        keep &= np.abs(x - exitX) < 0.02 * max(exitX, lipRadius)
        if keep.any():
            radii.append(r[keep])
            angles.append(angle[keep])
            machs.append(mach[keep])

    if not radii:
        return None
    radii = np.concatenate(radii)
    angles = np.concatenate(angles)
    machs = np.concatenate(machs)
    if radii.size < 5:
        return None

    # Lip first, axis last, and one sample per radius so the resampling is single valued.
    order = np.argsort(-radii)
    radii, angles, machs = radii[order], angles[order], machs[order]
    unique = np.concatenate([[True], np.diff(radii) < 0.0])
    radii, angles, machs = radii[unique], angles[unique], machs[unique]
    if radii.size < 5 or machs.min() <= 1.0:
        return None

    # Resample onto an even radial grid running from the lip to the axis. np.interp needs an
    # increasing abscissa, so the sampling is done on radius ascending and then reversed.
    outermost = radii.max()
    sampled = np.linspace(0.0, outermost, numPoints)
    angleAt = np.interp(sampled, radii[::-1], angles[::-1])
    machAt = np.interp(sampled, radii[::-1], machs[::-1])

    line = []
    for radius, angle, mach in zip(sampled[::-1], angleAt[::-1], machAt[::-1]):
        if mach <= 1.0:
            continue
        line.append(PlumeNode(0.0, -radius / outermost, -abs(angle), mach, gas, 'leading'))
    if len(line) < 5:
        return None

    # The march expects its data line to terminate on the axis, where symmetry fixes the angle.
    line[-1] = PlumeNode(line[-1].x, 0.0, 0.0, line[-1].mach, gas, 'leading')
    return line

#--------------------------------------------------------------------------------------------------------------------------#
# -- The studies' names -- #
#--------------------------------------------------------------------------------------------------------------------------#

Gas = PlumeGas
Point = PlumeNode
generalPoint = freeJetGeneralPoint
boundaryPoint = freeJetBoundaryPoint
sameFamilyPoint = freeJetSameFamilyPoint
nearAxisPoint = freeJetNearAxisPoint
centerLinePoint = freeJetCenterLinePoint
centerLineTarget = freeJetCenterLineTarget
sameFamilyCrossing = freeJetCrossing
leadingCharacteristic = freeJetLeadingCharacteristic
cornerRays = freeJetCornerRays
refineLine = freeJetRefineLine
solveNet = solveFreeJetNet
