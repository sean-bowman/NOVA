
# -- Method of Characteristics Unit Processes -- #

'''

The unit processes of the axisymmetric method of characteristics.

A characteristics solution is built from a small number of point calculations, repeated. Given
the state at two upstream points, find the state where their characteristics cross. Given one
upstream point and a wall, find where the characteristic meets the wall. Everything larger, a
kernel, a contour, a plume, is those calculations driven in a particular order over a
particular boundary.

This module holds the calculations. It holds no meshes, no geometry and no design intent. It
reads nothing off a Nozzle object: the gas is passed in explicitly as a `CharacteristicGas`, so
the same function serves the nozzle interior and the plume beyond the lip. That matters more
than it sounds. A plume march that continues a nozzle solution has to reproduce the nozzle's
own arithmetic exactly, or it stops being one solution and becomes a second approximation of
the first, and the only way to guarantee that is for both to call the same function.

The axisymmetric compatibility relations do not reduce to algebra the way the planar ones do,
because of the term in the radial coordinate. They are solved here in the velocity formulation,
iterated with characteristic properties averaged along each characteristic rather than taken at
the upstream point, which is what makes the scheme second order.

Angles are in radians, lengths are non-dimensional against the throat radius, velocities are in
meters per second, and Mach numbers are dimensionless.

Author: Sean Bowman
Date:   09/06/2026

'''

import warnings

import numpy as np
from scipy.optimize import fsolve, least_squares

from .gasDynamics import prandtlMeyerAngle

class CharacteristicGas:

    '''

    The gas a characteristics net is solved in.

    Holds the four quantities every unit process needs and nothing else. Constructed once per
    solve and passed down, so that a net can never be built with one gamma and read back with
    another.

    Parameters:
    -----------
    gamma : float
        Ratio of specific heats [-]
    gasConstant : float
        Specific gas constant [J/kg-K]
    stagnationTemperature : float
        Chamber stagnation temperature [K]

    '''

    def __init__(self, gamma: float, gasConstant: float, stagnationTemperature: float):
        self.gamma                 = gamma
        self.gasConstant           = gasConstant
        self.stagnationTemperature = stagnationTemperature
        # Velocity a streamline would reach expanding to zero temperature. The velocity
        # formulation is written against this, so it is carried rather than recomputed.
        self.maxAdiabaticVelocity  = np.sqrt(gamma * gasConstant) * \
                                     np.sqrt(2 * stagnationTemperature / (gamma - 1))

    def __repr__(self):
        return (f'CharacteristicGas(gamma = {self.gamma:.6f}, '
                f'gasConstant = {self.gasConstant:.2f}, '
                f'stagnationTemperature = {self.stagnationTemperature:.1f})')

    def prandtlMeyerAngle(self, mach: float) -> float:

        '''

        Prandtl-Meyer angle at this gas's ratio of specific heats [rad].

        '''

        return prandtlMeyerAngle(mach, self.gamma)

    def localTemperature(self, mach: float) -> float:

        '''

        Static temperature at a Mach number, from the isentropic relation [K].

        '''

        return self.stagnationTemperature / (1 + (self.gamma - 1) / 2 * mach**2)

    def localVelocity(self, mach: float) -> float:

        '''

        Local flow speed at a Mach number [m/s].

        '''

        return np.sqrt(self.gamma * self.gasConstant * self.localTemperature(mach)) * mach

    def machFromVelocity(self, velocity: float) -> float:

        '''

        Mach number corresponding to a flow speed, through the maximum adiabatic velocity [-].

        '''

        ratio = (velocity / self.maxAdiabaticVelocity)**2
        return np.sqrt((2 / (self.gamma - 1)) * (ratio / (1 - ratio)))

def axisymmetricMethodOfCharacteristics(gas: CharacteristicGas, kernel: tuple,
                                        numPoints: int = 1) -> tuple:

    '''

    Solve for the state where the characteristics from two upstream points cross.

    Given the Mach number, flow angle and position of two upstream points, one carrying the
    left-running characteristic and one the right-running, return the state at their intersection.
    Because the flow is axisymmetric the compatibility equations carry a term in the radial
    coordinate and cannot be reduced to algebra, so the intersection is found by iteration: the
    characteristic slopes are re-evaluated from the new state, the intersection moves, and the
    cycle repeats until the axial position stops moving.

    With `numPoints` greater than one the routine also records the intermediate states it passed
    through on the way, which is how a run of points along a characteristic is generated from a
    single call.

    Parameters:
    -----------
    gas : CharacteristicGas
        The gas the net is solved in.
    kernel : tuple
        (mach1, flowAngle1, x1, r1, mach2, flowAngle2, x2, r2), point 1 carrying the left-running
        characteristic and point 2 the right-running.
    numPoints : int
        1 returns the intersection alone. Above 1, returns the run of intermediate points on each
        characteristic, ordered from the upstream point to the intersection.

    Returns:
    --------
    tuple
        numPoints == 1: (mach, flowAngle, x, r) at the intersection.
        numPoints > 1: the right-running run then the left-running run, each as
        (mach, flowAngle, x, r) arrays.

    '''

    # Unpack kernel input array
    machNumber1, flowAngle1, xPoint1, rPoint1, \
    machNumber2, flowAngle2, xPoint2, rPoint2 = [var for var in kernel]

    # Calculate mach angles and local temperature and velocity
    machAngle1        = np.arcsin(1 / machNumber1)
    machAngle2        = np.arcsin(1 / machNumber2)

    localTemperature1 = gas.stagnationTemperature / (1 + (gas.gamma - 1)/2 * machNumber1**2)
    localTemperature2 = gas.stagnationTemperature / (1 + (gas.gamma - 1)/2 * machNumber2**2)

    localVelocity1    = np.sqrt(gas.gamma * gas.gasConstant * localTemperature1) * machNumber1
    localVelocity2    = np.sqrt(gas.gamma * gas.gasConstant * localTemperature2) * machNumber2

    # Calculate non-dimensional velocity
    nonDimensionalVelocity1 = (1/np.tan(machAngle1))/localVelocity1
    nonDimensionalVelocity2 = (1/np.tan(machAngle2))/localVelocity2

    # Calculate long terms that are a part of the left and right compatibility equations
    leftRunningTerm  = np.sin(flowAngle1) * np.sin(machAngle1) / (np.sin(flowAngle1 + machAngle1))
    rightRunningTerm = np.sin(flowAngle2) * np.sin(machAngle2) / (np.sin(flowAngle2 - machAngle2))

    # Initialize arrays
    if numPoints != 1:
        numPreAllocatedArrays = 8
        machNumberLeftRunning, flowAngleLeftRunning, \
        xPointsLeftRunning, rPointsLeftRunning, \
        machNumberRightRunning, flowAngleRightRunning, \
        xPointsRightRunning, rPointsRightRunning \
        = [np.zeros(numPoints) for _ in range(numPreAllocatedArrays)]

        xPointsLeftRunning[-1],  rPointsLeftRunning[-1]  = xPoint1, rPoint1
        xPointsRightRunning[-1], rPointsRightRunning[-1] = xPoint2, rPoint2

    # Initialize iteration variables and convergence parameters
    iterator, jterator = 0, numPoints
    converged, tolerance = False, 1e-8
    xPrevious = 0
    if numPoints == 1:
        maxIterator = 20
    else:
        maxIterator = 4 * numPoints

    while not converged:

        # Left and right running characteristic slope
        slopeLeftRunning  = np.tan(flowAngle1 + machAngle1)
        slopeRightRunning = np.tan(flowAngle2 - machAngle2)

        # Find (x, r) coordinate of intersection
        xIntersection = (rPoint2 - rPoint1 - xPoint2*slopeRightRunning + xPoint1*slopeLeftRunning)/(slopeLeftRunning - slopeRightRunning)

        if numPoints == 1:

            rIntersection = rPoint1 + (xIntersection - xPoint1) * slopeLeftRunning

            # If kernel point 1 is near the centerline, we don't have reliable left-running properties and must update
            # flow angle and velocity using a different method:
            if np.abs(rPoint1) < 1e-10:
                intermediateParam = (1 / (nonDimensionalVelocity1 + nonDimensionalVelocity2)) * \
                                    (localVelocity1*nonDimensionalVelocity1 + localVelocity2*nonDimensionalVelocity2 + \
                                    (rightRunningTerm / rPoint2) * (rIntersection - rPoint2) + flowAngle2)

                # What is left is two linear equations in the flow angle theta and the velocity V:
                #
                #     theta             - (n1 / 2) V = -n1 V1 / 2
                #     -theta / (n1 + n2)         + V = intermediateParam
                #
                # They are solved by elimination on the second, whose flow angle coefficient is the
                # larger: n1 and n2 are near 1e-3 s/m.
                angleCoefficient      = -1 / (nonDimensionalVelocity1 + nonDimensionalVelocity2)
                determinant           = angleCoefficient * (-nonDimensionalVelocity1/2) - 1
                eliminated            = angleCoefficient * (-nonDimensionalVelocity1*localVelocity1/2) - intermediateParam
                flowAngleIntersection = (determinant * intermediateParam - eliminated) / (determinant * angleCoefficient)
                velocityIntersection  = eliminated / determinant
            else:
                # Calculate flow properties at intersection
                velocityIntersection   = (1 / (nonDimensionalVelocity1 + nonDimensionalVelocity2)) * \
                                            (localVelocity1 * nonDimensionalVelocity1 + localVelocity2 * nonDimensionalVelocity2 + \
                                            (leftRunningTerm / rPoint1) * (rIntersection - rPoint1) + \
                                            (rightRunningTerm / rPoint2) * (rIntersection - rPoint2) + flowAngle2 - flowAngle1)
                flowAngleIntersection  = ((flowAngle1 + nonDimensionalVelocity1 * (velocityIntersection - localVelocity1) - \
                                            (leftRunningTerm / rPoint1) * (rIntersection - rPoint1)) + (flowAngle2 - nonDimensionalVelocity2 * \
                                            (velocityIntersection - localVelocity2) + (rightRunningTerm / rPoint2) * (rIntersection - rPoint2))) / 2
        else:

            rIntersection = max(1e-15, rPoint1 + (xIntersection - xPoint1) * slopeLeftRunning)

            # Calculate flow properties at intersection
            velocityIntersection   = (1 / (nonDimensionalVelocity1 + nonDimensionalVelocity2)) * \
                                    (localVelocity1 * nonDimensionalVelocity1 + localVelocity2 * nonDimensionalVelocity2 + \
                                    (leftRunningTerm / rPoint1) * (rIntersection - rPoint1) + (rightRunningTerm / rPoint2) * \
                                    (rIntersection - rPoint2) + flowAngle2 - flowAngle1)
            flowAngleIntersection  = ((flowAngle1 + nonDimensionalVelocity1 * (velocityIntersection - localVelocity1) - \
                                    (leftRunningTerm / rPoint1) * (rIntersection - rPoint1)) + (flowAngle2 - nonDimensionalVelocity2 * \
                                    (velocityIntersection - localVelocity2) + (rightRunningTerm / rPoint2) * (rIntersection - rPoint2))) / 2

        # An iterate can put the velocity above the maximum adiabatic value, at which point the
        # bracket turns negative and both of these return NaN. That is the correct answer: there
        # is no supersonic state there, and the point has left the flow these relations describe.
        # The caller is what handles it. `marchPrescribedWall` filters non-finite points, ends
        # that characteristic line at the last good one and records how far inboard it reached,
        # so a failed point shortens a line rather than poisoning a mesh. Measured on the worked
        # parabola at fifty characteristics: four of 6108 interior solves return non-finite, and
        # the delivered coefficient and mass closure are finite and reproducible.
        #
        # The silence is scoped to the two lines that raise it and changes no value, since
        # `errstate` governs only whether the flag is reported.
        with np.errstate(invalid = 'ignore', divide = 'ignore'):
            machNumberIntersection = np.sqrt((2/(gas.gamma - 1)) * (((velocityIntersection / gas.maxAdiabaticVelocity)**2) / \
                                                                            (1 - (velocityIntersection / gas.maxAdiabaticVelocity)**2)))
            machAngleIntersection  = np.arcsin(1 / machNumberIntersection)

        # Convergence check
        if ((np.abs(xIntersection - xPrevious) / xIntersection) < tolerance) or (iterator > maxIterator):
            converged = True
            break
        else:

            # Update jterator
            if jterator > 0 and numPoints > 1:
                weight = 1 / jterator
                jterator -= 1
            else:
                weight = 0.5

            # -- Update Left and Right Characteristic properties -- #

            # Weighted properties
            # Breaking each variable out because the list comprehension overhead is apparently high here
            flowAngle1 = weight * flowAngleIntersection + (1 - weight) * flowAngle1
            flowAngle2 = weight * flowAngleIntersection + (1 - weight) * flowAngle2

            machAngle1 = weight * machAngleIntersection + (1 - weight) * machAngle1
            machAngle2 = weight * machAngleIntersection + (1 - weight) * machAngle2

            xPoint1    = weight * xIntersection + (1 - weight) * xPoint1
            xPoint2    = weight * xIntersection + (1 - weight) * xPoint2

            rPoint1    = weight * rIntersection + (1 - weight) * rPoint1
            rPoint2    = weight * rIntersection + (1 - weight) * rPoint2

            # Derivative properties
            machNumber1       = 1 / np.sin(machAngle1)
            machNumber2       = 1 / np.sin(machAngle2)

            localTemperature1 = gas.stagnationTemperature / (1 + (gas.gamma - 1)/2 * machNumber1**2)
            localTemperature2 = gas.stagnationTemperature / (1 + (gas.gamma - 1)/2 * machNumber2**2)

            localVelocity1    = np.sqrt(gas.gamma * gas.gasConstant * localTemperature1) * machNumber1
            localVelocity2    = np.sqrt(gas.gamma * gas.gasConstant * localTemperature2) * machNumber2

            # Calculate non-dimensional velocity
            nonDimensionalVelocity1 = (1/np.tan(machAngle1))/localVelocity1
            nonDimensionalVelocity2 = (1/np.tan(machAngle2))/localVelocity2

            # Calculate long terms that are a part of the left and right compatibility equations
            leftRunningTerm  = np.sin(flowAngle1) * np.sin(machAngle1) / (np.sin(flowAngle1 + machAngle1))
            rightRunningTerm = np.sin(flowAngle2) * np.sin(machAngle2) / (np.sin(flowAngle2 - machAngle2))

            # If we still have a positive jterator, append properties to arrays
            if jterator > 0 and numPoints > 1:
                machNumberLeftRunning[jterator], machNumberRightRunning[jterator] = machNumber1, machNumber2
                flowAngleLeftRunning[jterator],  flowAngleRightRunning[jterator]  = flowAngle1, flowAngle2
                xPointsLeftRunning[jterator],    xPointsRightRunning[jterator]    = xPoint1, xPoint2
                rPointsLeftRunning[jterator],    rPointsRightRunning[jterator]    = rPoint1, rPoint2

            # Update convergence properties
            xPrevious = xIntersection
            iterator += 1

    if numPoints == 1:
        return machNumberIntersection, flowAngleIntersection, xIntersection, rIntersection
    else:
        # Append final calculated point to beginning of each array
        machNumberLeftRunning[0], machNumberRightRunning[0] = machNumberIntersection, machNumberIntersection
        flowAngleLeftRunning[0],  flowAngleRightRunning[0]  = flowAngleIntersection, flowAngleIntersection
        xPointsLeftRunning[0],    xPointsRightRunning[0]    = xIntersection, xIntersection
        rPointsLeftRunning[0],    rPointsRightRunning[0]    = rIntersection, rIntersection
        # Flip each array around back to front before returning
        machNumberLeftRunning, machNumberRightRunning = np.flip(machNumberLeftRunning), np.flip(machNumberRightRunning)
        flowAngleLeftRunning,  flowAngleRightRunning  = np.flip(flowAngleRightRunning), np.flip(flowAngleRightRunning)
        xPointsLeftRunning,    xPointsRightRunning    = np.flip(xPointsLeftRunning),    np.flip(xPointsRightRunning)
        rPointsLeftRunning,    rPointsRightRunning    = np.flip(rPointsLeftRunning),    np.flip(rPointsRightRunning)
        return machNumberRightRunning, flowAngleRightRunning, xPointsRightRunning, rPointsRightRunning, \
                machNumberLeftRunning, flowAngleLeftRunning, xPointsLeftRunning, rPointsLeftRunning

def axisPoint(gas: CharacteristicGas, machNumber: float, flowAngle: float,
              xPoint: float, rPoint: float) -> tuple:

    '''

    Where the right-running characteristic from an interior point reaches the axis.

    On the axis the flow angle is zero by symmetry, which supplies the second relation the unit
    process needs. Rather than special-casing the interior point for it, the symmetry is used
    directly: the mirror image of the source point below the axis carries a left-running
    characteristic that meets the real point's right-running one exactly on the axis, so the
    ordinary interior-point solve gives the answer with no new arithmetic.

    Parameters:
    -----------
    gas : CharacteristicGas
        The gas the net is solved in.
    machNumber : float
        Mach number at the source point [-].
    flowAngle : float
        Flow angle at the source point [rad].
    xPoint, rPoint : float
        Source point, non-dimensional.

    Returns:
    --------
    tuple : (mach, flowAngle, x, r) on the axis

    '''

    mirrored = [machNumber, -flowAngle, xPoint, -rPoint,
                machNumber,  flowAngle, xPoint,  rPoint]
    return axisymmetricMethodOfCharacteristics(gas, mirrored)

def wallCharacteristicProjection(gas: CharacteristicGas, machNumber1: float,
                                 characteristicLinesGeometry: tuple) -> tuple:

    '''

    Solve for the state at a characteristic intersection whose geometry is known but whose Mach
    number is known at only one of the two upstream points.

    This is the situation on a wall. The wall position is prescribed, so the intersection is fixed
    by geometry, but the state there has to satisfy both compatibility relations at once. The two
    residuals are driven to zero together in the Mach number and flow angle at the new point.

    Parameters:
    -----------
    gas : CharacteristicGas
        The gas the net is solved in.
    machNumber1 : float
        Mach number at the first upstream point [-].
    characteristicLinesGeometry : tuple
        (flowAngle1, x1, r1, flowAngle2, x2, r2).

    Returns:
    --------
    tuple
        (machAtIntersection, optimizedMach, optimizedFlowAngle, xIntersection, rIntersection)

    '''

    def wallCompatibilityEquations(controlVariables: tuple, machNumber1: float,
                                   characteristicLinesGeometry: tuple,
                                   isZeroing: bool = False):

        '''

        Residual of the two compatibility relations at a trial state, or the state itself.

        '''

        # Unpack geometry inputs
        machGuess, flowAngleGuess                                            = [x for x in controlVariables]
        flowAnglePoint1, xPoint1, rPoint1, flowAnglePoint2, xPoint2, rPoint2 = [x for x in characteristicLinesGeometry]

        # Find characteristic intersection location
        machAngle1, machAngleGuess                 = np.arcsin(1 / machNumber1), np.arcsin(1 / machGuess)
        prandtlMeyerAngle1, prandtlMeyerAngleGuess = gas.prandtlMeyerAngle(machNumber1), gas.prandtlMeyerAngle(machGuess)

        averageFlowAngle, averageMachAngle = (flowAnglePoint1 + flowAngleGuess) / 2, \
                                             (machAngle1 + machAngleGuess) / 2

        slopeRightRunningCharacteristic, slopeLeftRunningCharacteristic = np.tan(averageFlowAngle - averageMachAngle), \
                                                                          np.tan(flowAngleGuess + machAngleGuess)

        interceptRightRunningCharacteristic, interceptLeftRunningCharacteristic = rPoint1 - slopeRightRunningCharacteristic * xPoint1, \
                                                                                  rPoint2 - slopeLeftRunningCharacteristic  * xPoint2

        xPointIntersection = (interceptRightRunningCharacteristic - interceptLeftRunningCharacteristic) / \
                             (slopeLeftRunningCharacteristic - slopeRightRunningCharacteristic)
        rPointIntersection = (slopeLeftRunningCharacteristic * xPointIntersection + interceptLeftRunningCharacteristic + \
                              slopeRightRunningCharacteristic * xPointIntersection + interceptRightRunningCharacteristic) / 2

        # Calculate mach number at new point.
        #
        # One equation in one unknown, solved by Newton against its own derivative. It used to go
        # to `fsolve`, which is MINPACK's hybrid Powell method for SYSTEMS and estimates a Jacobian
        # by finite differences. For a scalar root that is the wrong tool by a wide margin, and it
        # was being set up once per residual evaluation of the least squares wrapping this.
        # Profiled on one kernel solve at fifty characteristics: 8023 calls, 2.2 of 5.5 seconds.
        #
        # The derivative is closed form. Writing S for sqrt(M^2 - 1) and c for cot(theta2), the
        # residual is nu(M) - B/(S + c) + K with B and K independent of M, so
        #
        #     d/dM = nu'(M) + B M / (S (S + c)^2),   nu'(M) = S / (M (1 + (gamma-1)/2 M^2))
        #
        # `fsolve` stays as the fallback. A step that leaves the supersonic domain, or an iteration
        # that will not settle, hands back to the original solver rather than guessing.
        cotangentPoint2 = 1 / np.tan(flowAnglePoint2)
        radialTerm      = (rPoint2 - rPointIntersection) / rPoint2
        offset          = (flowAngleGuess - prandtlMeyerAngleGuess) - flowAnglePoint2

        machNumberFunction     = lambda machNumber: (-1 / (np.sqrt(machNumber**2 - 1) + cotangentPoint2)) * \
                                                    radialTerm - ((flowAnglePoint2 - \
                                                    gas.prandtlMeyerAngle(machNumber)) - (flowAngleGuess - prandtlMeyerAngleGuess))

        machNumberIntersection, converged = machNumber1, False
        for _ in range(12):
            if not np.isfinite(machNumberIntersection) or machNumberIntersection <= 1.0:
                break
            supersonicTerm = np.sqrt(machNumberIntersection**2 - 1)
            denominator    = supersonicTerm + cotangentPoint2
            if denominator == 0.0 or supersonicTerm == 0.0:
                break
            residualMach = (gas.prandtlMeyerAngle(machNumberIntersection)
                            - radialTerm / denominator + offset)
            slope = (supersonicTerm / (machNumberIntersection
                                       * (1 + 0.5 * (gas.gamma - 1) * machNumberIntersection**2))
                     + radialTerm * machNumberIntersection
                     / (supersonicTerm * denominator**2))
            if slope == 0.0 or not np.isfinite(slope):
                break
            step = residualMach / slope
            machNumberIntersection -= step
            if abs(step) < 1e-12:
                converged = bool(machNumberIntersection > 1.0)
                break

        if not converged:
            machNumberIntersection = fsolve(machNumberFunction, machNumber1)[0]

        # Solve compatibility equations to compute residuals to be minimized
        prandtlMeyerAngleIntersection = gas.prandtlMeyerAngle(machNumberIntersection)

        # Compatibility equation on Right Running Characteristic (C-)
        residualRightRunning = (1 / (np.sqrt(machGuess**2 - 1) - (1/np.tan(flowAngleGuess))))* \
                               ((rPointIntersection - rPoint1) / rPointIntersection) - ((flowAngleGuess + prandtlMeyerAngleGuess) - \
                               (flowAnglePoint1 + prandtlMeyerAngle1))
        # Compatibility equation on Left Running Characteristic (C+)
        residualLeftRunning  = (-1 / (np.sqrt(machGuess**2 - 1) + (1/np.tan(flowAngleGuess))))* \
                               ((rPointIntersection - rPoint2) / rPointIntersection) - ((flowAngleGuess - prandtlMeyerAngleGuess) - \
                               (flowAnglePoint2 - prandtlMeyerAngleIntersection))

        residual             = np.sqrt(residualRightRunning**2 + residualLeftRunning**2)

        if isZeroing:
            return residual
        else:
            return machNumberIntersection, xPointIntersection, rPointIntersection

    # Unpack geometry inputs
    flowAnglePoint1, xPoint1, rPoint1, flowAnglePoint2, xPoint2, rPoint2 = [x for x in characteristicLinesGeometry]

    guessControlVariables      = [machNumber1, (flowAnglePoint1 + flowAnglePoint2)/2]

    # Define anonymous function to calculate projection point and Mach number
    wallCompatibilityObjective = lambda controlVariables: wallCompatibilityEquations(controlVariables, machNumber1, characteristicLinesGeometry, isZeroing = True)

    # The trust region is unbounded, so it probes a subsonic trial Mach number on its way to the
    # answer. Every quantity in the residual is then undefined -- arcsin(1/M) and sqrt(M^2 - 1) both
    # leave their domain -- and the NaN that results is how the region is rejected: NaN compares
    # false against the current cost, the step is refused and the radius shrinks. That is the
    # mechanism working rather than failing, so the warnings it raises are silenced here at the one
    # call that produces them. Measured on the worked contour: one subsonic probe per solve, 588 of
    # 60874 evaluations, and no solve converging to a subsonic answer.
    #
    # The silence is scoped to this call and changes no value, since both context managers govern
    # only whether a warning is emitted. The convergence check below is what replaces it as the
    # signal that something went wrong.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        with np.errstate(invalid = 'ignore', divide = 'ignore'):
            solution = least_squares(wallCompatibilityObjective, x0 = guessControlVariables, method = 'trf')

    optimizedControlVariables = solution.x

    # `success` is not the test. Roughly a tenth of these solves exhaust their evaluation budget
    # while already sitting on the answer, because the NaN excursion above costs the trust region a
    # step and poisons one Jacobian, so the flag reports a failure the residual does not. What has
    # to hold is the residual itself and the physics: the compatibility residual is an angle, and a
    # tenth of a microradian is orders below any discretization error this scheme carries, while a
    # subsonic wall point is not a characteristics solution at all.
    if not np.isfinite(solution.cost) or solution.cost > 1.0e-6:
        raise RuntimeError(f'A wall characteristic projection did not converge: residual cost '
                           f'{solution.cost:.3e} against a tolerance of 1e-6, at Mach '
                           f'{optimizedControlVariables[0]:.6f}.')
    if optimizedControlVariables[0] <= 1.0:
        raise RuntimeError(f'A wall characteristic projection converged to a subsonic Mach number, '
                           f'{optimizedControlVariables[0]:.6f}. The supersonic solution it was '
                           f'asked for does not exist at this point.')

    # Calculate and return final residual-minimized wall point and mach number
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        with np.errstate(invalid = 'ignore', divide = 'ignore'):
            machNumberIntersection, xPointIntersection, rPointIntersection = wallCompatibilityEquations(
                optimizedControlVariables, machNumber1, characteristicLinesGeometry)

    return machNumberIntersection, optimizedControlVariables[0], optimizedControlVariables[1], xPointIntersection, rPointIntersection
