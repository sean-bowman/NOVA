'''

Tests for the characteristic unit process the plume interior shares with the nozzle solve: the
interior point, the exit plane handed over from the contour, and the compression at an
overexpanded lip.

The central test here is not an accuracy tolerance but an identity. The plume interior point and
the nozzle interior point are supposed to be the same physics, so the plume version is checked
against the compatibility relations, transcribed, and required to agree exactly on one pass. If
those two ever drift apart the plume stops being an extension of the contour solve and becomes a
second approximation of it, which is the failure this file exists to prevent.

The duplication is the point: the relations here are a fixture, not a helper.

That identity is a first-pass identity. Converged, the two solvers reach points about one per cent
apart, because they iterate differently. `tests/testCharacteristics.py` measures that difference
against the importable nozzle unit process and states its size.

The characteristic march built on this interior point, with its boundary, axis and shock points,
is a study in `experimental/plumeMarch.py`, tested in `experimental/tests/testCharacteristicMarch.py`.

'''

import numpy as np
import pytest

from NOVA.gasDynamics import prandtlMeyerAngle
from NOVA.plume import PlumeFlow, PlumePoint, plumeExitLine, plumeInteriorPoint

GAMMA, GAS_CONSTANT, STAGNATION_TEMPERATURE, STAGNATION_PRESSURE = 1.22, 480.0, 3500.0, 1.0e7

@pytest.fixture
def flow():
    return PlumeFlow(GAMMA, GAS_CONSTANT, STAGNATION_TEMPERATURE, STAGNATION_PRESSURE)

def nozzleInteriorRelations(machOne, angleOne, xOne, rOne, machTwo, angleTwo, xTwo, rTwo):
    '''
    Transcribed from `axisymmetricMethodOfCharacteristics`, single pass, numPoints == 1.

    Kept in the arithmetic style of the original rather than tidied, so that a reader comparing
    the two can do it line by line.
    '''
    muOne, muTwo = np.arcsin(1 / machOne), np.arcsin(1 / machTwo)
    temperatureOne = STAGNATION_TEMPERATURE / (1 + (GAMMA - 1) / 2 * machOne ** 2)
    temperatureTwo = STAGNATION_TEMPERATURE / (1 + (GAMMA - 1) / 2 * machTwo ** 2)
    velocityOne = np.sqrt(GAMMA * GAS_CONSTANT * temperatureOne) * machOne
    velocityTwo = np.sqrt(GAMMA * GAS_CONSTANT * temperatureTwo) * machTwo
    slopeOne = (1 / np.tan(muOne)) / velocityOne
    slopeTwo = (1 / np.tan(muTwo)) / velocityTwo
    leftTerm = np.sin(angleOne) * np.sin(muOne) / np.sin(angleOne + muOne)
    rightTerm = np.sin(angleTwo) * np.sin(muTwo) / np.sin(angleTwo - muTwo)

    slopeLeft, slopeRight = np.tan(angleOne + muOne), np.tan(angleTwo - muTwo)
    xIntersection = (rTwo - rOne - xTwo * slopeRight + xOne * slopeLeft) / (slopeLeft - slopeRight)
    rIntersection = rOne + (xIntersection - xOne) * slopeLeft

    velocity = (1 / (slopeOne + slopeTwo)) \
               * (velocityOne * slopeOne + velocityTwo * slopeTwo
                  + (leftTerm / rOne) * (rIntersection - rOne)
                  + (rightTerm / rTwo) * (rIntersection - rTwo) + angleTwo - angleOne)
    angle = ((angleOne + slopeOne * (velocity - velocityOne)
              - (leftTerm / rOne) * (rIntersection - rOne))
             + (angleTwo - slopeTwo * (velocity - velocityTwo)
                + (rightTerm / rTwo) * (rIntersection - rTwo))) / 2
    maxVelocity = np.sqrt(2 * GAMMA * GAS_CONSTANT * STAGNATION_TEMPERATURE / (GAMMA - 1))
    mach = np.sqrt((2 / (GAMMA - 1))
                   * ((velocity / maxVelocity) ** 2 / (1 - (velocity / maxVelocity) ** 2)))
    return xIntersection, rIntersection, mach, angle

#--------------------------------------------------------------------------------------------------------------------------#
# -- The identity that keeps the plume an extension of the nozzle solve -- #
#--------------------------------------------------------------------------------------------------------------------------#

@pytest.mark.parametrize('kernel', [
    (2.50, np.radians(6.0),  0.30, 0.10, 2.70, np.radians(11.0), 0.31, 0.14),
    (3.80, np.radians(2.0),  0.80, 0.05, 4.10, np.radians(9.0),  0.82, 0.20),
    (4.50, np.radians(0.5),  0.90, 0.02, 4.60, np.radians(13.0), 0.91, 0.40),
    (1.60, np.radians(12.0), 0.05, 0.04, 1.75, np.radians(15.0), 0.06, 0.07),
])
def testInteriorPointReproducesTheNozzleSolverExactly(flow, kernel):
    '''
    One pass of the plume interior point against one pass of the nozzle solver, on the same
    kernel. These are the same equations, so the only acceptable difference is none.
    '''
    reference = nozzleInteriorRelations(*kernel)
    first = PlumePoint(kernel[2], kernel[3], kernel[0], kernel[1], flow)
    second = PlumePoint(kernel[6], kernel[7], kernel[4], kernel[5], flow)
    computed = plumeInteriorPoint(flow, first, second, maxIterations = 1)

    assert computed is not None
    assert computed.x == reference[0]
    assert computed.r == reference[1]
    assert computed.mach == reference[2]
    assert computed.flowAngle == reference[3]

def testIteratingTheInteriorPointIsASmallCorrection(flow):
    '''
    The march iterates on averaged properties. That has to move the answer, or the corrector is
    doing nothing, and it has to move it slightly, or the step was too large to be trusted.
    '''
    first = PlumePoint(0.900, 0.300, 4.50, np.radians(6.0), flow)
    second = PlumePoint(0.905, 0.330, 4.55, np.radians(7.0), flow)
    onePass = plumeInteriorPoint(flow, first, second, maxIterations = 1)
    converged = plumeInteriorPoint(flow, first, second)

    assert onePass is not None and converged is not None
    assert converged.mach != onePass.mach, 'the corrector must do something'
    assert abs(converged.mach - onePass.mach) < 0.05
    assert abs(converged.flowAngle - onePass.flowAngle) < np.radians(0.5)

def testInteriorPointRefusesADivergingStep(flow):
    '''
    A step far larger than the local radius makes the corrector diverge. Returning None lets the
    march end the line cleanly instead of placing a point that is not a solution.
    '''
    first = PlumePoint(0.90, 0.02, 4.50, np.radians(0.5), flow)
    second = PlumePoint(0.91, 0.40, 4.60, np.radians(13.0), flow)
    assert plumeInteriorPoint(flow, first, second) is None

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

def testExitLineCarriesTheMeshAcrossUnchanged(flow):
    '''
    The handover has to preserve the nozzle solution rather than re-approximate it, and it stays
    dimensional so nothing is scaled on the way across.
    '''
    line = plumeExitLine(flow, syntheticSeed(), numPoints = 60)

    assert line is not None and len(line) > 10
    assert line[0].r == pytest.approx(0.4, rel = 1e-9), 'lip first'
    assert line[-1].r == 0.0, 'axis last'
    assert line[-1].flowAngle == 0.0
    assert line[0].mach == pytest.approx(4.0, rel = 1e-6)
    assert line[-1].mach == pytest.approx(4.8, rel = 1e-6)
    assert np.degrees(line[0].flowAngle) == pytest.approx(14.0, rel = 1e-6)
    assert all(point.x == pytest.approx(1.0) for point in line), 'the exit plane is one station'
    assert all(a.r >= b.r for a, b in zip(line[:-1], line[1:])), 'ordered lip to axis'

def testExitLineRefusesAnIncompleteSeed(flow):
    '''A conical contour carries no mesh, and a partial seed must not raise.'''
    assert plumeExitLine(flow, {}) is None
    assert plumeExitLine(flow, {'xMesh': [1]}) is None

#--------------------------------------------------------------------------------------------------------------------------#
# -- The overexpanded lip, and the Mach disk -- #
#--------------------------------------------------------------------------------------------------------------------------#

@pytest.mark.parametrize('pressureRatio, turnBound, stagnationBound', [
    (1.111, 0.01, 1.0e-3),
    (1.429, 0.02, 6.0e-3),
    (1.667, 0.05, 2.0e-2),
])
def testIsentropicCompressionTracksTheObliqueShock(flow, pressureRatio, turnBound,
                                                   stagnationBound):
    '''
    The overexpanded lip is taken as an isentropic compression rather than the oblique shock it
    really is. That is only allowed while the shock is weak, so the two are compared directly: the
    turning angles have to agree, and the stagnation pressure the shock would cost has to stay
    small. Both bounds tighten as the jet approaches design.
    '''
    from NOVA.gasDynamics import machFromPressureRatio
    from NOVA.plume import obliqueShockState
    exitMach = 3.0
    deflection, _, stagnationRatio = obliqueShockState(exitMach, GAMMA, pressureRatio)
    assert deflection > 0.0, 'an attached shock is needed for the comparison to mean anything'

    stagnationOverStatic = (1.0 + 0.5 * (GAMMA - 1.0) * exitMach ** 2) ** (GAMMA / (GAMMA - 1.0))
    compressedMach = machFromPressureRatio(stagnationOverStatic / pressureRatio, GAMMA)
    isentropicTurn = prandtlMeyerAngle(exitMach, GAMMA) - prandtlMeyerAngle(compressedMach, GAMMA)

    assert abs(isentropicTurn - deflection) / deflection < turnBound
    assert 1.0 - stagnationRatio < stagnationBound

def testObliqueShockStateDetaches(flow):
    '''Beyond what an attached shock can deliver, the state is refused rather than extrapolated.'''
    from NOVA.plume import obliqueShockState
    deflection, mach, ratio = obliqueShockState(1.5, GAMMA, 50.0)
    assert deflection == 0.0 and ratio == 1.0

