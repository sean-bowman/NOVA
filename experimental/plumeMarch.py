# -- Plume March: The Nozzle Characteristics Solution Continued Past the Lip -- #

'''

The plume interior marched on the characteristics, continuing NOVA's nozzle solution past the lip.

Inside the nozzle the outer boundary is a wall and the contour prescribes the flow angle; past the
lip it is a free streamline at ambient pressure and the angle falls out. Nothing else changes, so
the march adds a free boundary point, an axis point, a point beside the axis, a corner fan at the
lip and a same-family point where characteristics of one family cross, and reuses the interior
point, `NOVA.plume.plumeInteriorPoint`, which carries the same compatibility relations as the
contour solver.

NOVA's plume interior does not use this march. It lets the mesh choose its data line, and on a
mildly underexpanded jet that line rotates onto a characteristic and the march stalls; the product
solves on prescribed stations instead, in `NOVA.stationMarch`, whose docstring measures the stall.
The march is kept here as the reference the station march was localized against and as a
primitive for the studies in this directory.

Validation:
    `experimental/tests/testCharacteristicMarch.py` holds the shock cell period of a parallel exit
    near design against Prandtl (1904), mass flux exact on a uniform stream, and the march's own
    mass drift. Its divergence trend contradicts NASA TR R-6 (-24.6 percent by five degrees
    against a small effect), which `stationMarchFigures.py` documents; it is not validated as a
    plume solver.

Author: Sean Bowman

'''

import bisect
import math

import numpy as np

from NOVA.gasDynamics import prandtlMeyerAngle
from NOVA.plume import (PlumeFlow, PlumePoint, _leftRunningTerm, _reciprocalVelocitySlope, _rightRunningTerm,
                        obliqueShockState, plumeInteriorPoint)

# How near the center line a point has to be for the symmetry condition to apply to it, and how
# much flow angle it may carry there. The march builds every line to cross the axis straight, and
# an initial line that does not is refused rather than marched: see `solvePlumeMarch`.
centerLineRadiusTolerance = 1e-9
centerLineAngleTolerance = np.radians(1e-6)

def plumeAxisPoint(flow: PlumeFlow, second: PlumePoint, tolerance: float = 1e-8,
                   maxIterations: int = 20) -> PlumePoint:

    '''

    Point where a second-family characteristic reaches the center line.

    Symmetry fixes the flow angle at zero, so the single compatibility relation along that
    characteristic determines the velocity rather than the angle.

    '''
    rightAngle = second.flowAngle - second.machAngle
    workingMach = None
    xIntersection = None

    for _ in range(maxIterations):
        slopeRight = math.tan(rightAngle)
        if abs(slopeRight) < 1e-14:
            return None
        previousX = xIntersection
        xIntersection = second.x - second.r / slopeRight
        if xIntersection < second.x - 1e-12:
            return None

        rightTerm = _rightRunningTerm(second)
        slopeTwo = _reciprocalVelocitySlope(second)
        # theta_C = 0 in the second-family relation, solved for the velocity.
        velocity = second.velocity \
                   + (second.flowAngle + (rightTerm / second.r) * (0.0 - second.r)) / slopeTwo
        mach = flow.machFromVelocity(velocity)
        if not math.isfinite(mach) or mach <= 1.0:
            return None
        workingMach = mach

        if previousX is not None and abs(xIntersection - previousX) \
                <= tolerance * max(abs(xIntersection), 1e-12):
            break
        rightAngle = 0.5 * ((second.flowAngle - second.machAngle) + (0.0 - math.asin(1.0 / mach)))

    if workingMach is None:
        return None
    return PlumePoint(xIntersection, 0.0, workingMach, 0.0, flow, 'axis')

def plumeNearAxisPoint(flow: PlumeFlow, axisPoint: PlumePoint, second: PlumePoint,
                       tolerance: float = 1e-8, maxIterations: int = 20) -> PlumePoint:

    """

    First point off the center line, where the first-family parent sits on the axis.

    The axisymmetric source term carries dr / r, which is singular there, so the first-family
    relation cannot be applied as written. The nozzle solver meets the same problem at the axis
    and answers it the same way: drop the singular term and close the pair as a small linear
    system in flow angle and velocity. This is the direct solution of the two rows that
    `axisymmetricMethodOfCharacteristics` assembles and reduces.

        theta - (n1 / 2) V           = -(n1 V1) / 2
        -theta / (n1 + n2) +   V     = P

    with P collecting the second-family relation, which is regular because that parent is off the
    axis.

    """
    leftAngle = axisPoint.flowAngle + axisPoint.machAngle
    rightAngle = second.flowAngle - second.machAngle
    workingMach, workingAngle, workingR = None, None, None
    xIntersection = None

    for _ in range(maxIterations):
        slopeLeft, slopeRight = math.tan(leftAngle), math.tan(rightAngle)
        if abs(slopeLeft - slopeRight) < 1e-14 or second.r <= 0.0:
            return None
        previousX = xIntersection
        xIntersection = (second.r - axisPoint.r - second.x * slopeRight
                         + axisPoint.x * slopeLeft) / (slopeLeft - slopeRight)
        rIntersection = axisPoint.r + (xIntersection - axisPoint.x) * slopeLeft
        if rIntersection < 0.0:
            return None

        slopeOne = _reciprocalVelocitySlope(axisPoint)
        slopeTwo = _reciprocalVelocitySlope(second)
        rightTerm = _rightRunningTerm(second)
        collected = (1.0 / (slopeOne + slopeTwo))                     * (axisPoint.velocity * slopeOne + second.velocity * slopeTwo
                       + (rightTerm / second.r) * (rIntersection - second.r)
                       + second.flowAngle)

        denominator = 1.0 - slopeOne / (2.0 * (slopeOne + slopeTwo))
        if abs(denominator) < 1e-14:
            return None
        flowAngle = 0.5 * slopeOne * (collected - axisPoint.velocity) / denominator
        velocity = collected + flowAngle / (slopeOne + slopeTwo)
        mach = flow.machFromVelocity(velocity)
        if not math.isfinite(mach) or mach <= 1.0:
            return None

        workingMach, workingAngle, workingR = mach, flowAngle, rIntersection
        if previousX is not None and abs(xIntersection - previousX)                 <= tolerance * max(abs(xIntersection), 1e-12):
            break
        machAngle = math.asin(1.0 / mach)
        leftAngle = 0.5 * ((axisPoint.flowAngle + axisPoint.machAngle) + (flowAngle + machAngle))
        rightAngle = 0.5 * ((second.flowAngle - second.machAngle) + (flowAngle - machAngle))

    if workingMach is None or workingR is None:
        return None
    if xIntersection < max(axisPoint.x, second.x) - 1e-9 or workingR < 0.0:
        return None
    return PlumePoint(xIntersection, workingR, workingMach, workingAngle, flow, 'nearAxis')

def plumeFreeBoundaryPoint(flow: PlumeFlow, first: PlumePoint, previous: PlumePoint,
                           boundaryMach: float, tolerance: float = 1e-8,
                           maxIterations: int = 20) -> PlumePoint:

    '''

    Point on the free jet boundary, the one process the nozzle march has no equivalent of.

    A wall prescribes the flow angle and leaves the pressure to the solution. A free boundary is
    the reverse: static pressure equals ambient all along it, so the Mach number is fixed and it
    is the flow angle that the solution returns. The boundary is a streamline, so the new point
    lies where the first-family characteristic arriving from inside meets the streamline leaving
    the previous boundary point.

    Parameters:
    -----------
    first : PlumePoint
        The interior point whose left-running characteristic reaches the boundary.
    previous : PlumePoint
        The boundary point upstream of this one, which the streamline leaves.
    boundaryMach : float
        Mach number of an isentropic expansion to ambient pressure, constant along the boundary.

    '''
    boundaryVelocity = flow.velocity(boundaryMach)
    leftAngle = first.flowAngle + first.machAngle
    streamAngle = previous.flowAngle
    workingAngle, workingR = None, None
    xIntersection = None

    for _ in range(maxIterations):
        slopeLeft, slopeStream = math.tan(leftAngle), math.tan(streamAngle)
        if abs(slopeLeft - slopeStream) < 1e-14:
            return None
        previousX = xIntersection
        xIntersection = (previous.r - first.r - previous.x * slopeStream + first.x * slopeLeft) \
                        / (slopeLeft - slopeStream)
        rIntersection = first.r + (xIntersection - first.x) * slopeLeft
        if rIntersection <= 0.0 or first.r <= 0.0:
            return None

        leftTerm = _leftRunningTerm(first)
        slopeOne = _reciprocalVelocitySlope(first)
        flowAngle = first.flowAngle + slopeOne * (boundaryVelocity - first.velocity) \
                    - (leftTerm / first.r) * (rIntersection - first.r)
        workingAngle, workingR = flowAngle, rIntersection

        if previousX is not None and abs(xIntersection - previousX) \
                <= tolerance * max(abs(xIntersection), 1e-12):
            break
        machAngle = math.asin(1.0 / boundaryMach)
        leftAngle = 0.5 * ((first.flowAngle + first.machAngle) + (flowAngle + machAngle))
        streamAngle = 0.5 * (previous.flowAngle + flowAngle)

    if workingAngle is None or workingR is None:
        return None
    if xIntersection < first.x - 1e-9 or workingR <= 0.0:
        return None
    return PlumePoint(xIntersection, workingR, boundaryMach, workingAngle, flow, 'boundary')

def plumeSameFamilyPoint(flow: PlumeFlow, inner: PlumePoint, outer: PlumePoint,
                         tolerance: float = 1e-8, maxIterations: int = 20) -> PlumePoint:

    """

    Two first-family characteristics crossing, which is where the internal shock forms.

    Compression waves reflected from the jet boundary travel inward and steepen. Where one
    overtakes the one ahead of it the characteristics cross, the solution would otherwise become
    multivalued, and the physical answer is that they have coalesced. This merges the pair into
    the point they meet at: TN D-2327's solution case 3, its `SAMFM`.

    Only two things change from the interior point. The outer ray is followed along its
    first-family slope rather than its second-family one, eq (C23), and its source coefficient
    takes the first-family denominator, eq (C24). The closure on flow angle and velocity is the
    interior one unchanged, which is what the report does and what keeps it conditioned: closing
    it instead by subtracting the two relations is singular whenever the parents carry nearly the
    same state, which adjacent points on a line almost always do.

    This is a coalescence, not a fitted shock. No Rankine-Hugoniot jump is applied and the net
    stays isentropic, which is the assumption the whole formulation rests on. That holds while the
    shock is weak, because entropy rise is third order in shock strength, and degrades as it
    strengthens.

    """
    innerAngle = inner.flowAngle + inner.machAngle
    outerAngle = outer.flowAngle + outer.machAngle
    workingMach, workingAngle, workingR = None, None, None
    xIntersection = None

    for _ in range(maxIterations):
        slopeInner, slopeOuter = math.tan(innerAngle), math.tan(outerAngle)
        if abs(slopeInner - slopeOuter) < 1e-14 or inner.r <= 0.0 or outer.r <= 0.0:
            return None
        previousX = xIntersection
        xIntersection = (outer.r - inner.r - outer.x * slopeOuter + inner.x * slopeInner)                         / (slopeInner - slopeOuter)
        rIntersection = inner.r + (xIntersection - inner.x) * slopeInner
        if rIntersection < 0.0:
            return None

        # Both source coefficients take the first-family denominator, eqs (C9) and (C24).
        innerTerm, outerTerm = _leftRunningTerm(inner), _leftRunningTerm(outer)
        slopeOne = _reciprocalVelocitySlope(inner)
        slopeTwo = _reciprocalVelocitySlope(outer)

        velocity = (1.0 / (slopeOne + slopeTwo))                    * (inner.velocity * slopeOne + outer.velocity * slopeTwo
                      + (innerTerm / inner.r) * (rIntersection - inner.r)
                      + (outerTerm / outer.r) * (rIntersection - outer.r)
                      + outer.flowAngle - inner.flowAngle)
        mach = flow.machFromVelocity(velocity)
        if not math.isfinite(mach) or mach <= 1.0:
            return None

        fromInner = inner.flowAngle + slopeOne * (velocity - inner.velocity)                     - (innerTerm / inner.r) * (rIntersection - inner.r)
        fromOuter = outer.flowAngle - slopeTwo * (velocity - outer.velocity)                     + (outerTerm / outer.r) * (rIntersection - outer.r)
        flowAngle = 0.5 * (fromInner + fromOuter)

        workingMach, workingAngle, workingR = mach, flowAngle, rIntersection
        if previousX is not None and abs(xIntersection - previousX)                 <= tolerance * max(abs(xIntersection), 1e-12):
            break
        machAngle = math.asin(1.0 / mach)
        innerAngle = 0.5 * ((inner.flowAngle + inner.machAngle) + (flowAngle + machAngle))
        outerAngle = 0.5 * ((outer.flowAngle + outer.machAngle) + (flowAngle + machAngle))

    if workingMach is None or workingR is None:
        return None
    if xIntersection < max(inner.x, outer.x) - 1e-9 or workingR < 0.0:
        return None
    return PlumePoint(xIntersection, workingR, workingMach, workingAngle, flow, 'shock')

def _plumeCrossed(x, r, xMin, xMax, rMin, rMax, inner, outer, slope, intercept) -> bool:

    '''

    Whether one candidate coalescence point is a crossing this line owns, subroutine CROSS.

    Three conditions in the order the listing applies them: the candidate lies inside the box
    spanning the points that produced it, the two rays are converging rather than diverging, and
    it lies beyond the second-family line through the last point placed on the line being built.

    '''
    if not (rMin < r < rMax) or not (xMin < x < xMax):
        return False
    # Converging: walking outward, the inner ray must be no shallower than the one ahead of it.
    if (inner.flowAngle + inner.machAngle) - (outer.flowAngle + outer.machAngle) < 0.0:
        return False
    residual = r - slope * x
    return residual <= intercept if slope < 0.0 else residual >= intercept

def plumeShockCrossing(flow: PlumeFlow, aPoints: list, index: int, reference: PlumePoint,
                       coalescenceRange: float = None):

    '''

    Where the internal shock forms on this line, subroutine TEST.

    Three candidates are built from the consecutive first-family pairs starting at `index` and
    each is put to `_plumeCrossed`. Where more than one qualifies the nearest to the station the
    search began from wins, which is the selection statements 740, 760, 770 and 780 make.

    The box the report draws round the candidates does not discriminate at high resolution. It
    spans four neighboring points of the previous line and one point of the current one, so its
    axial extent is set by the line spacing while its radial extent shrinks as the line is
    refined. Two almost parallel characteristics then appear to cross inside it even though they
    would not meet for many jet radii, and every such false merge deletes a wave the net needed.
    `coalescenceRange` is the physical scale that fixes it: a crossing only counts as coalescence
    if it happens within that distance of the parents, which the caller sets from the local jet
    radius rather than from the mesh.

    Returns the offset of the pair that crosses and the point it coalesces to, or None while the
    characteristics are still diverging and the flow is smooth.

    '''
    if index + 3 >= len(aPoints):
        return None

    # The candidate has to lie beyond the characteristic the march is building along, or it
    # belongs to a line already computed. That is the report's second family; mirrored above the
    # center line it is the first, so the slope is theta + mu rather than theta - mu.
    slope = math.tan(reference.flowAngle + reference.machAngle)
    intercept = reference.r - reference.x * slope

    box = [reference] + aPoints[index:index + 4]
    xMin = min(point.x for point in box)
    xMax = max(point.x for point in box)
    rMin = min(point.r for point in box)
    rMax = max(point.r for point in box)

    saved = aPoints[index + 1].x
    best = None
    for offset in range(3):
        inner, outer = aPoints[index + offset], aPoints[index + offset + 1]
        # The convergence test needs only the two parents, so applying it before the solve skips
        # the work for every pair in a smooth expansion, which is nearly all of them.
        if (inner.flowAngle + inner.machAngle) - (outer.flowAngle + outer.machAngle) < 0.0:
            continue
        candidate = plumeSameFamilyPoint(flow, inner, outer)
        if candidate is None:
            continue
        if coalescenceRange is not None                 and candidate.x - max(inner.x, outer.x) > coalescenceRange:
            continue
        if not _plumeCrossed(candidate.x, candidate.r, xMin, xMax, rMin, rMax,
                             inner, outer, slope, intercept):
            continue
        distance = abs(candidate.x - saved)
        if best is None or distance < best[0]:
            best = (distance, offset, candidate)

    return None if best is None else (best[1], best[2])

def plumeMassFlux(flow: PlumeFlow, line: list) -> float:

    """

    Mass flow through a characteristic line [kg/s].

    Every line of the march spans the jet from the center line to the free boundary, so every one
    of them carries the whole mass flow and they must all carry the same. Checking that needs
    nothing external, which makes it the one measure of solution quality available at any
    operating point, including those with no correlation to compare against.

    Integrates rho (V . n) over the line, with n the segment normal and the area element the
    surface of revolution, 2 pi r ds, by the trapezoidal rule along each segment.

    """
    total = 0.0
    for first, second in zip(line[:-1], line[1:]):
        deltaX, deltaR = second.x - first.x, second.r - first.r
        length = math.hypot(deltaX, deltaR)
        if length <= 0.0:
            continue
        normalX, normalR = deltaR / length, -deltaX / length
        for point in (first, second):
            through = point.velocity * (math.cos(point.flowAngle) * normalX
                                        + math.sin(point.flowAngle) * normalR)
            total += 0.5 * flow.density(point.mach) * through                      * 2.0 * math.pi * max(point.r, 0.0) * length
    return abs(total)

def plumeMachDisk(flow: PlumeFlow, net: dict, sonicThreshold: float = 1.05) -> dict:

    """

    Locate the Mach disk in a solved plume field.

    Taken from the solution rather than from a correlation. The disk is where the center-line flow
    can no longer stay supersonic, so its station is the first on the axis at which the Mach number
    falls to one, and its radius is found by scanning outward from there to the triple point, the
    radial station where the flow is again sonic. That is the procedure the coflowing-jet study
    (arXiv 2608.18923) applies to an inviscid characteristics field, and it needs no scaling law.

    Whether a disk forms at all is the regular against Mach reflection question, and the classical
    answer is the detachment condition: where the turning the flow must accomplish on the axis
    exceeds what an attached oblique shock can deliver at the local Mach number, the reflection
    cannot be regular and carries a disk. `obliqueShockDeflection` already returns zero at exactly
    that point, so it is reused rather than restated.

    Exactly sonic is not a state this net can hold: every node is supersonic by construction, and
    a center line that truly reached Mach one would end the march rather than record it. So the
    test is made against `sonicThreshold`, a Mach number close enough to one that the core is
    plainly about to fail, and `minimumAxisMach` is always reported so a caller can see how near it
    came rather than only whether it crossed.

    Returns a dict with `present`, and when present the axial station, diameter and the Mach number
    just ahead of the disk. A net with no shock in it will not usually decelerate its core that
    far, and reporting no disk is then the right answer: a disk appears above a nozzle pressure
    ratio of roughly 3.5 and it is a shock, which this net does not carry.

    """
    absent = {'present': False, 'x': float('nan'), 'diameter': float('nan'),
              'upstreamMach': float('nan'), 'minimumAxisMach': float('nan'),
              'reason': 'the core stays supersonic on the axis'}
    nodes = net.get('nodes') or []
    if not nodes:
        return dict(absent, reason = 'no solved field')

    axis = sorted((point for point in nodes if point.r <= 1e-9), key = lambda point: point.x)
    if len(axis) < 3:
        return dict(absent, reason = 'the march did not reach the center line')

    minimumAxisMach = min(point.mach for point in axis)
    absent = dict(absent, minimumAxisMach = minimumAxisMach)
    sonic = next((point for point in axis if point.mach <= sonicThreshold), None)
    if sonic is None:
        return absent

    # Triple point: scan outward just behind the disk for the radius at which the flow is sonic
    # again. The slip line leaves that point, and the disk spans twice its radius.
    # The scan window is a length, taken from the radial extent of the field, rather than a
    # fraction of the axial station, which would collapse near the lip and sprawl far downstream.
    extent = max((point.r for point in nodes), default = 0.0)
    window = 0.25 * extent if extent > 0.0 else 0.0
    station = [point for point in nodes if sonic.x < point.x <= sonic.x + window]
    triple = next((point for point in sorted(station, key = lambda point: point.r)
                   if point.mach > sonicThreshold), None)
    diameter = 2.0 * triple.r if triple is not None else float('nan')
    upstream = max((point.mach for point in axis if point.x < sonic.x), default = float('nan'))
    return {'present': True, 'x': sonic.x, 'diameter': diameter, 'upstreamMach': upstream,
            'minimumAxisMach': minimumAxisMach,
            'reason': f'the center line fell to Mach {sonic.mach:.3f}'}

def plumeCornerFan(flow: PlumeFlow, lip: PlumePoint, boundaryMach: float,
                   numRays: int = 40) -> list:

    '''

    Centerd expansion fan at the lip, where the wall boundary condition becomes a free one.

    The wall stops constraining the flow at the lip, so it turns through a Prandtl-Meyer expansion
    from the wall state to the ambient pressure. Every ray shares the lip position and they differ
    only in how far through the turn they sit, which is what makes the fan centered.

    '''
    lipNu = prandtlMeyerAngle(lip.mach, flow.gamma)
    machSteps = np.linspace(lip.mach, boundaryMach, numRays + 1)
    fan = []
    for mach in machSteps:
        if mach <= 1.0:
            continue
        turning = prandtlMeyerAngle(mach, flow.gamma) - lipNu
        fan.append(PlumePoint(lip.x, lip.r, mach, lip.flowAngle + turning, flow, 'cornerRay'))
    return fan

def solvePlumeMarch(flow: PlumeFlow, initialLine: list, ambientPressure: float,
                    numRays: int = 40, maxLines: int = 3000,
                    refineFraction: float = 0.10, lineLimit: int = 600,
                    shocks: bool = False, shockRange: float = 0.25) -> dict:

    '''

    March the characteristics net from the nozzle exit plane out into the plume.

    `shocks` drives the coalescence of crossing same-family characteristics and defaults off. It
    behaves correctly in one respect, firing more often as the pressure ratio rises: 0.3 merges
    per line at Pe/Pa 1.5, 0.95 at 5 and 1.5 at 20. But the crossing test it rests on is
    resolution dependent. Neighboring characteristics on a refined line cross locally under any
    convergence at all, so the detector fires on weak compression that would not coalesce for many
    jet radii, and each false merge deletes a wave. On a parallel exit at Pe/Pa 1.5, where the
    reflected compressions have not coalesced and the pattern is genuinely isentropic, it cuts the
    march from 3 790 lines to 119. Detecting a true envelope needs a criterion that does not scale
    with mesh spacing, and until there is one this stays off by default.

    `numRays` sets how finely the lip fan is discretized, and the right value is not settled. On a
    uniform exit line held at fourteen degrees, mass drift falls from 7.2 percent at forty rays to
    1.2 at a hundred and twenty and barely moves again by three hundred and sixty. On the exit
    plane of an actual contoured nozzle it goes the other way: a hundred and twenty rays cut the
    march from three hundred and thirty-nine lines to thirty-nine. The default stays at forty
    because that is what the real handover tolerates, and the disagreement between the two is
    unexplained rather than resolved.

    Structure follows TN D-2327 p.37 in NOVA's sign convention, where r is positive above the
    center line. Each line is a first-family characteristic running from a start point outward
    until it reaches the free boundary. Point C at index i on line j takes its second-family
    neighbor from index i of line j-1 and its first-family neighbor from index i-1 of line j.
    Start points come from the exit plane, lip first.

    Returns a dict with the lines, the boundary streamline and why the march stopped.

    '''
    if not initialLine or len(initialLine) < 3:
        return {'lines': [], 'boundary': [], 'nodes': [], 'shock': [], 'stop': 'noInitialLine',
                'boundaryMach': 0.0, 'referenceFlux': 0.0, 'fluxSamples': [],
                'massDriftWorst': float('nan'), 'massDriftFinal': float('nan')}

    boundaryMach = flow.machFromStaticPressure(ambientPressure)
    lip = initialLine[0]

    # An overexpanded lip turns the flow inward. Strictly that turn is an oblique shock, and this
    # takes it as an isentropic compression instead, which is the same fan machinery run with a
    # falling Mach number. The approximation is measured rather than assumed: at exit Mach 3 the
    # isentropic turn matches the shock turn to 0.2 percent down to Pe/Pa 0.6 and 0.8 percent at
    # 0.4, and the stagnation pressure the shock would cost is 1.3 and 7.4 percent there. Below
    # about 0.4 the nozzle separates internally anyway, by the Summerfield criterion, and no
    # attached plume model applies. Both numbers are returned so a caller can judge.
    lipPressure = flow.staticPressure(lip.mach)
    shockDeflection, shockMach, stagnationRatio = 0.0, lip.mach, 1.0
    if ambientPressure > lipPressure:
        shockDeflection, shockMach, stagnationRatio = obliqueShockState(
            lip.mach, flow.gamma, ambientPressure / lipPressure)

    # The initial line has to satisfy the condition every line the march builds satisfies: the
    # flow crosses the center line straight. A uniform Mach number at a constant nonzero flow
    # angle does not, and it is an easy line to write by hand, so it is refused rather than
    # marched. Measured on a Mach 3 exit at Pe/Pa 1.05, marching one costs 4.5 percent of the mass
    # flow at two degrees and 70 at eight, against 0.11 and 0.36 for the conical source flow that
    # is the exact exit of a conical nozzle. The exit plane of a contoured nozzle comes from the
    # characteristic mesh through `plumeExitLine` and satisfies this already.
    axisPoint = min(initialLine, key = lambda point: abs(point.r))

    refusal = None
    if abs(boundaryMach - lip.mach) < 1e-9:
        refusal = 'perfectlyExpanded'
    elif boundaryMach <= 1.0 or not math.isfinite(boundaryMach):
        refusal = 'boundarySubsonic'
    elif ambientPressure > lipPressure and shockDeflection <= 0.0:
        refusal = 'shockDetached'
    elif abs(axisPoint.r) <= centerLineRadiusTolerance \
            and abs(axisPoint.flowAngle) > centerLineAngleTolerance:
        refusal = 'initialLineNotSymmetric'
    if refusal is not None:
        return {'lines': [], 'boundary': [], 'nodes': [], 'shock': [], 'stop': refusal,
                'boundaryMach': boundaryMach, 'referenceFlux': 0.0, 'fluxSamples': [],
                'massDriftWorst': float('nan'), 'massDriftFinal': float('nan'),
                'lipShockDeflection': shockDeflection, 'lipStagnationRatio': stagnationRatio}

    fan = plumeCornerFan(flow, lip, boundaryMach, numRays = numRays)
    boundaryOrigin = PlumePoint(lip.x, lip.r, boundaryMach, fan[-1].flowAngle, flow, 'boundary')

    lines, boundary, shock = [], [boundaryOrigin], []
    referenceFlux = plumeMassFlux(flow, initialLine)
    fluxSamples = []
    boundaryX, boundaryR = [boundaryOrigin.x], [boundaryOrigin.r]
    previous = list(fan)
    starts = list(initialLine[1:])
    startIndex = 0
    stop = 'maxLines'

    # Once the exit plane stops supplying start points the net has reached the axis, and every
    # further line has to start there instead. Stepping straight to where the source
    # characteristic meets the axis stalls the march, because the first point off the axis on the
    # previous line sits a rounding error away from it and the axis then advances by almost
    # nothing. TN D-2327 sub-steps that approach in thirds, holding the source point for two
    # passes and releasing it forward on the third; `cellPhase` is its ICELL, cycling 3, 2, 1.
    axisSource = initialLine[-1]
    axisX, axisMach = axisSource.x, axisSource.mach
    cellPhase = 3
    deltaX = deltaMach = 0.0

    def outsideBoundary(point):
        '''
        Past the jet boundary. Inside the solved range the boundary is the computed polyline.

        Downstream of the last boundary point there is no boundary to test against, so points
        there are left to the boundary point solve, which carries the streamline properly. The
        line is bounded anyway by the length of the array it marches against. In practice the
        branch is almost never taken, since interior points land upstream of the boundary the
        previous line placed.
        '''
        if point.x > boundaryX[-1]:
            return False
        slot = bisect.bisect_right(boundaryX, point.x)
        if slot <= 0:
            return point.r > boundaryR[0]
        if slot >= len(boundaryX):
            return point.r > boundaryR[-1]
        span = boundaryX[slot] - boundaryX[slot - 1]
        if span <= 0.0:
            return point.r > boundaryR[slot]
        weight = (point.x - boundaryX[slot - 1]) / span
        return point.r > boundaryR[slot - 1] + weight * (boundaryR[slot] - boundaryR[slot - 1])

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
                target = plumeAxisPoint(flow, previous[1])
                if target is None:
                    stop = 'axisPointFailed'
                    break
                deltaX = (target.x - axisX) / 3.0
                deltaMach = (target.mach - axisMach) / 3.0
                axisX, axisMach = axisX + deltaX, axisMach + deltaMach
                cellPhase = 2
            elif cellPhase == 2:
                axisX, axisMach = axisX + deltaX, axisMach + deltaMach
                cellPhase = 1
            else:
                target = plumeAxisPoint(flow, previous[1])
                if target is None:
                    stop = 'axisPointFailed'
                    break
                axisX, axisMach = target.x, target.mach
                # The true axis point releases the source forward, so the march advances.
                sourceIndex = 2
                cellPhase = 3
            if axisMach <= 1.0 or not math.isfinite(axisMach):
                stop = 'axisPointFailed'
                break
            start = PlumePoint(axisX, 0.0, axisMach, 0.0, flow, 'axis')

        line = [start]
        interiors = []
        anchor = boundary[-1]
        # The A array is walked by index rather than iterated, because a coalescence splices into
        # it: two first-family rays that cross are replaced by the single point they merge to,
        # which removes a wave from the net.
        aPoints = previous
        copied = False
        index = sourceIndex
        while index < len(aPoints):
            first = line[-1]
            if shocks and len(line) > 1:
                crossing = plumeShockCrossing(flow, aPoints, index, first,
                                              coalescenceRange = shockRange * anchor.r)
                if crossing is not None:
                    offset, merged = crossing
                    if not copied:
                        aPoints, copied = list(previous), True
                    aPoints[index + offset + 1] = merged
                    del aPoints[index + offset]
                    shock.append(merged)
                    continue
            second = aPoints[index]
            # A line that starts on the center line needs the singular treatment for its first
            # step, because the first-family source term is dr / r with r zero at the parent.
            if first.r <= 1e-12:
                point = plumeNearAxisPoint(flow, first, second)
            else:
                point = plumeInteriorPoint(flow, first, second)
            if point is None or outsideBoundary(point):
                break
            interiors.append(point)
            line.append(point)
            index += 1

        if not interiors:
            stop = 'lineCollapsed'
            break

        edge = plumeFreeBoundaryPoint(flow, interiors[-1], anchor, boundaryMach)
        if edge is None or edge.x < anchor.x - 1e-12:
            stop = 'boundaryPointFailed'
            break
        line.append(edge)
        boundary.append(edge)
        boundaryX.append(edge.x)
        boundaryR.append(edge.r)
        lines.append(line)
        # Sampled rather than measured on every line: the integral costs about as much as building
        # the line, and the drift is smooth enough that a few dozen samples describe it. Only lines
        # that start on the axis span the jet and are comparable with the exit plane.
        if line[0].r <= 1e-9 and len(lines) % max(1, maxLines // 40) == 0:
            fluxSamples.append((len(lines), plumeMassFlux(flow, line)))
        previous = _refinePlumeLine(flow, line, refineFraction, lineLimit)
        if len(previous) > lineLimit:
            previous = _resamplePlumeLine(flow, previous, lineLimit)

    # Mass drift is the solver's report on itself: worst and final departure from the flux
    # crossing the exit plane, in percent, carrying no reference outside the solution.
    # A short march may never hit a sampling interval, and a solve with no quality number is worse
    # than a slow one, so the last line that spans the jet is always measured.
    spanning = [one for one in lines if one and one[0].r <= 1e-9]
    if spanning and (not fluxSamples or fluxSamples[-1][0] != len(lines)):
        fluxSamples.append((len(lines), plumeMassFlux(flow, spanning[-1])))
    drifts = [100.0 * (flux - referenceFlux) / referenceFlux
              for _, flux in fluxSamples] if referenceFlux > 0.0 else []
    return {'lines': lines, 'boundary': boundary, 'fan': fan, 'shock': shock,
            'nodes': [point for ln in lines for point in ln],
            'boundaryMach': boundaryMach, 'stop': stop,
            'referenceFlux': referenceFlux, 'fluxSamples': fluxSamples,
            'massDriftWorst': max(drifts, key = abs) if drifts else float('nan'),
            'massDriftFinal': drifts[-1] if drifts else float('nan'),
            'lipShockDeflection': shockDeflection, 'lipStagnationRatio': stagnationRatio}

def advancePlumeFront(flow: PlumeFlow, front: list, boundaryMach: float) -> list:

    """

    Step a whole data line one increment downstream.

    The march computes one characteristic at a time, from a start point out to the boundary. That
    leaves the center line trailing far behind the boundary, because a line started on the axis
    reaches the boundary in one pass while the axis advances by a single step, and the solved
    region comes out as a wedge rather than a slab. It also needs a rule for where each new line
    starts, which is what the center-line restart and its sub-stepping in thirds exist to supply.

    Advancing the front removes both. Every point moves together:

        the axis point       from the second-family characteristic leaving front[1]
        interior points      from the first family at front[i] and the second at front[i + 1]
        the boundary point   from the first family at the outermost new point, against the
                             streamline leaving the old boundary point

    The pairs at either end are skipped because they are degenerate: the boundary point already
    sits on the first-family characteristic of its inner neighbor, so crossing the two again
    returns it unchanged. That costs the front one point per step, which the refinement puts back.

    `front` runs from the axis outward, index 0 on the center line and the last point on the free
    boundary. Returns the new front, or None when it cannot be completed.

    """
    if len(front) < 4:
        return None

    # Both end pairs are degenerate and are handled by their own processes instead. The boundary
    # point was computed as the intersection of the first-family characteristic from its inner
    # neighbor with the boundary streamline, so it already lies on that characteristic and
    # crossing the two again returns the same point. The axis point is the mirror of that.
    axis = plumeAxisPoint(flow, front[1])
    if axis is None:
        return None
    advanced = [axis]

    for index in range(1, len(front) - 2):
        inner, outer = front[index], front[index + 1]
        if inner.r <= 1e-12:
            point = plumeNearAxisPoint(flow, inner, outer)
        else:
            point = plumeInteriorPoint(flow, inner, outer)
        if point is None:
            return None
        advanced.append(point)

    if len(advanced) < 3:
        return None
    # Both parents come from the old line. Crossing a characteristic leaving a point on the new
    # line against a streamline leaving the old boundary mixes the two, and the intersection walks
    # upstream as the outer region loses a point a step: the advance then stalls at eleven steps
    # having carried the boundary half a lip radius. From the old line it reaches fifty four.
    edge = plumeFreeBoundaryPoint(flow, front[-2], front[-1], boundaryMach)
    if edge is None or edge.x < front[-1].x - 1e-12:
        return None
    advanced.append(edge)
    return advanced

def _resamplePlumeLine(flow: PlumeFlow, line: list, count: int) -> list:

    """

    Hold a data line to a fixed number of points.

    Each line carries one more point than the one before it, because it places an interior point
    against every entry of its parent and then adds its own boundary point. Left alone that grows
    without bound: the lines reach thousands of points, every one is walked against its parent,
    and the march slows until the center line advances by a ten-thousandth of a jet radius per
    line and stops. The report avoids this by counting the line length down rather than up,
    statements 302 and 404, so its net coarsens as it marches.

    Coarsening is not wanted here, since resolution is what the refinement exists to protect. The
    line is redistributed evenly along its own arc length instead, which caps the count, holds the
    resolution fixed and makes the cost per line constant. Both ends are kept exactly because they
    carry the axis and the boundary.

    Redistribution also fixes the spacing near the axis, where the march otherwise leaves its
    first point a rounding distance out and the next center-line point then advances by about that
    much. The count is never raised: interpolated points satisfy no characteristic relation, and
    padding a short line with them destabilises the march that reads it.

    """
    if len(line) < 3 or count < 3:
        return line

    xs = np.array([point.x for point in line])
    rs = np.array([point.r for point in line])
    distance = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(xs), np.diff(rs)))])
    if distance[-1] <= 0.0:
        return line
    machs = np.array([point.mach for point in line])
    angles = np.array([point.flowAngle for point in line])

    sampled = np.linspace(0.0, distance[-1], count)
    resampled = []
    for target in sampled:
        mach = float(np.interp(target, distance, machs))
        if mach <= 1.0:
            continue
        resampled.append(PlumePoint(float(np.interp(target, distance, xs)),
                                    float(np.interp(target, distance, rs)),
                                    mach,
                                    float(np.interp(target, distance, angles)),
                                    flow, 'resampled'))
    if len(resampled) < 3:
        return line
    resampled[0], resampled[-1] = line[0], line[-1]
    return resampled

def _refinePlumeLine(flow: PlumeFlow, line: list, fraction: float, limit: int) -> list:

    '''

    Put back the resolution a line loses as characteristics are absorbed at the boundary.

    A segment is split when it spans more than `fraction` of the local radius, with the radius
    floored at a small part of the line's own extent so the criterion does not collapse on the
    axis. Refinement stops at `limit` rather than thinning the line, because dropping points
    breaks the point-to-point correspondence the scheme rests on.

    '''
    if len(line) < 2:
        return line
    floor = 0.02 * max(point.r for point in line)
    refined = [line[0]]
    for left, right in zip(line[:-1], line[1:]):
        span = math.hypot(right.x - left.x, right.r - left.r)
        scale = max(left.r, right.r, floor, 1e-12)
        splits = int(span / (fraction * scale))
        if splits > 0 and len(refined) + splits < limit:
            for index in range(1, splits + 1):
                weight = index / (splits + 1.0)
                mach = left.mach + (right.mach - left.mach) * weight
                if mach <= 1.0:
                    continue
                refined.append(PlumePoint(
                    left.x + (right.x - left.x) * weight,
                    left.r + (right.r - left.r) * weight,
                    mach,
                    left.flowAngle + (right.flowAngle - left.flowAngle) * weight,
                    flow, 'inserted'))
        refined.append(right)
    return refined
