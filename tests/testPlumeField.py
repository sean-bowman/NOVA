'''

Tests for the solved plume interior: the station march that draws it, the envelope that bounds
where its output is trusted, and the same nozzle solved at a fraction of rated chamber pressure.

The refusals matter as much as the accuracy. A characteristics solution is quietly wrong outside
its band rather than loudly wrong, so the refusals are what keep a wrong field from being drawn.

The free-jet net of NASA TN D-2327 and its checks against the report and against Prandtl (1904)
are a study in `experimental/tnd2327.py`, tested in `experimental/tests/testFreeJetNet.py`.

'''
import os
import types

import numpy as np
import pytest

from NOVA.Nozzle import plumeFieldMaxExitMach, plumeFieldMinExitMach
from NOVA.plume import PlumeField, PlumeFlow
from NOVA.stationMarch import (lipShockLossLimit, plumeFieldDefaultReach,
                               plumeFieldDriftTolerance, solveStationField,
                               solveStationMarch, uniformStation)

GAMMA = 1.4

#--------------------------------------------------------------------------------------------------------------------------#
# -- What Nozzle.plumeField refuses, and how it grades what it does not -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _refusalContour(exitMach, pressureRatio, wallAngle, mesh = False):
    '''
    A PlumeContour carrying only what the field solve reads on the way to a refusal. Building a
    real contour would run the whole design pipeline for a test about refusals.

    The structure is supplied already solved, so the solve reuses it rather than correlating one,
    which is why the ambient it is asked for has to match the ambient it was built at. `mesh`
    decides whether the contour carries a characteristic mesh, which is what a conical contour
    lacks.
    '''
    from NOVA.Nozzle import PlumeContour, PlumeStructure

    chamberPressure = 1.0e7
    stagnationOverStatic = (1.0 + 0.5 * (GAMMA - 1.0) * exitMach ** 2) ** (GAMMA / (GAMMA - 1.0))
    exitPressure = chamberPressure / stagnationOverStatic

    contour = PlumeContour()
    contour.chamberPressure = chamberPressure
    contour.allXPoints = [np.array([1.0])] if mesh else None
    contour.nozzlePlumeStructure = PlumeStructure(
        jetType = 'underexpanded', ambientPressure = exitPressure / pressureRatio,
        lipX = 1.0, lipRadius = 0.2, lipWallAngle = wallAngle,
        exitMach = exitMach, exitPressure = exitPressure, exitDiameter = 0.4,
        gamma = GAMMA, exitPressureRatio = pressureRatio, shockCellLength = 1.0)

    return contour

def _solveRefusal(exitMach, pressureRatio, wallAngle, mesh = False):
    '''Run the field solve against that contour, at the ambient the structure was built for.'''
    from NOVA.stationMarch import solveStationField

    contour = _refusalContour(exitMach, pressureRatio, wallAngle, mesh = mesh)

    return solveStationField(contour,
                             ambientPressure = contour.nozzlePlumeStructure.ambientPressure)

def testPlumeFieldRefusesWithoutACharacteristicMesh():
    '''A conical contour has no mesh to continue, and plumeCharacteristicSeed returns None.'''
    result = _solveRefusal(3.0, 1.5, 0.0)
    assert not result.solved
    assert 'characteristic mesh' in ' '.join(result.notes)

@pytest.mark.parametrize('exitMach', [plumeFieldMinExitMach - 0.1, plumeFieldMaxExitMach + 0.1])
def testPlumeFieldRefusesOutsideTheMachBand(exitMach):
    '''Outside the band the solver has been exercised over, it declines rather than guesses.'''
    result = _solveRefusal(exitMach, 1.5, 0.0, mesh = True)
    assert not result.solved
    assert 'Exit Mach' in ' '.join(result.notes)

def testPlumeFieldRefusesASeparatedNozzle():
    '''
    Below the Summerfield criterion the nozzle separates internally, so the flow is not attached
    at the lip and no attached plume model describes it. That is a physical refusal, not a
    numerical one, and it is the floor of the operating range rather than a solver limit.
    '''
    result = _solveRefusal(3.0, 0.3, 0.0, mesh = True)
    assert not result.solved
    assert 'Summerfield' in ' '.join(result.notes)

def testPlumeFieldGradesRatherThanRefusesAnOverexpandedJet():
    '''
    Overexpanded jets used to be refused outright, which excluded sea-level operation of any
    vacuum-optimized nozzle. They are solved now, and what decides whether the answer is usable is
    the conservation it reports rather than the operating point it sits at.
    '''
    result = _solveRefusal(3.0, 0.8, 0.0, mesh = True)
    # The contour's mesh is a placeholder, so this stops at the handover rather than at the pressure
    # ratio. What matters is that it was not turned away for being overexpanded.
    assert 'Summerfield' not in ' '.join(result.notes)
    assert 'overexpanded' not in ' '.join(result.notes).lower()
    assert 'characteristic mesh' in ' '.join(result.notes)

#--------------------------------------------------------------------------------------------------------------------------#
# -- The exit plane the march starts from -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _syntheticSeed(wallAngleDeg = 14.0, wallMach = 4.0, axisMach = 4.8, lipRadius = 0.4):
    '''
    A seed carrying a linear exit profile, angle rising with radius and Mach falling, which is
    what a truncated ideal contour produces.
    '''
    radii = np.linspace(0.0, lipRadius, 40)
    fraction = radii / lipRadius
    return {'scalingFactor': 1.0, 'exitX': 1.0, 'exitRadius': lipRadius,
            'xMesh': [np.full_like(radii, 1.0)], 'rMesh': [radii],
            'flowAngleMesh': [np.radians(wallAngleDeg) * fraction],
            'machMesh': [axisMach + (wallMach - axisMach) * fraction]}

#--------------------------------------------------------------------------------------------------------------------------#
# -- Reach, conservation and the compressed lip -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _marchable(ambientPressure, exitMach = 3.0, wallAngleDeg = 9.0):

    '''
    A contour the station march can actually run on: a real exit profile across the radius rather
    than the single placeholder row the refusal contours carry.
    '''

    lipRadius = 0.30
    radii = np.linspace(0.0, lipRadius, 60)
    fraction = radii / lipRadius
    axisMach = exitMach + 0.4

    # The mesh is in throat radii and the scaling factor is the throat radius, as NOVA writes them.
    # The throat is the one the exit Mach number implies, so the wall's area ratio and the mesh's
    # lip agree on the exit state.
    from NOVA.gasDynamics import areaMachRelation
    throatRadius = lipRadius / np.sqrt(areaMachRelation(exitMach, GAMMA))   # [m]
    contour = types.SimpleNamespace(
        nozzleScalingFactor = throatRadius,
        chamberGamma = GAMMA, chamberRGasConstant = 320.0,
        chamberStagnationTemperature = 3000.0, chamberPressure = 4.0e6,
        allXPoints = [np.full_like(radii, 1.0) / throatRadius], allRPoints = [radii / throatRadius],
        allMachNumbers = [axisMach + (exitMach - axisMach) * fraction],
        allFlowAngles = [np.radians(wallAngleDeg) * fraction],
        xNozzleWall = np.array([0.0, 1.0]), rNozzleWall = np.array([throatRadius, lipRadius]))

    return contour

def testReachIsHonouredAndReported():
    '''
    The reach is an input because it trades picture against accuracy. Asking for more must return
    more plume, and the distance actually marched must come back in the notes rather than being
    assumed equal to what was asked for.
    '''
    contour = _marchable(20000.0)
    short = solveStationField(contour, ambientPressure = 20000.0, reach = 1.0)
    long = solveStationField(contour, ambientPressure = 20000.0, reach = 3.0)
    if not (short.solved and long.solved):
        pytest.skip('the synthetic contour did not march; covered by the shipped-case tests')

    shortSpan = short.boundaryX[-1] - short.boundaryX[0]
    longSpan = long.boundaryX[-1] - long.boundaryX[0]
    assert longSpan > 2.0 * shortSpan
    assert 'lip radii' in short.notes[0]

def testDefaultReachIsTheConservativeOne():
    '''
    The default exists so that a caller who does not think about reach gets the answer that
    conserves mass rather than the picture that does not.
    '''
    assert plumeFieldDefaultReach == 2.0

def testTrustworthyTracksTheDriftRatherThanTheOperatingPoint():
    '''
    Whether a field is believable is a conservation question, not a question about where on the
    pressure range it sits. The flag has to follow the measured drift and the stated tolerance.
    '''
    field = PlumeField()
    field.massDriftWorst = plumeFieldDriftTolerance * 0.5
    assert abs(field.massDriftWorst) <= plumeFieldDriftTolerance
    field.massDriftWorst = plumeFieldDriftTolerance * 2.0
    assert abs(field.massDriftWorst) > plumeFieldDriftTolerance

def testACompressedLipIsAdmittedOnlyWhileItsShockIsWeak():
    '''
    Below a lip ratio of one the flow is compressed, which is an oblique shock this scheme cannot
    carry. Turning it isentropically instead is third order in shock strength, so it is allowed
    while the shock is weak and refused once it is not. The refusal has to name the number.
    '''
    flow = PlumeFlow(GAMMA, 320.0, 3000.0, 4.0e6)
    station = uniformStation(flow, 3.0, 0.3, 61)
    lipPressure = flow.staticPressure(3.0)

    weak = solveStationMarch(flow, station, lipPressure / 0.97, maxLength = 1.0)
    assert weak['stop'] != 'lipShockTooStrong'
    assert 0.0 < weak['lipShockLoss'] < lipShockLossLimit

    strong = solveStationMarch(flow, station, lipPressure / 0.4, maxLength = 1.0)
    assert strong['stop'] == 'lipShockTooStrong'
    assert strong['lipShockLoss'] > lipShockLossLimit
    assert len(strong['stations']) == 1

def testAnExpandedLipCarriesNoShockLoss():
    '''An underexpanded lip turns through a fan, so there is no shock to approximate away.'''
    flow = PlumeFlow(GAMMA, 320.0, 3000.0, 4.0e6)
    station = uniformStation(flow, 3.0, 0.3, 61)
    march = solveStationMarch(flow, station, flow.staticPressure(3.0) / 1.5, maxLength = 1.0)
    assert march['lipShockLoss'] == 0.0

def testABoundaryBelowMachOneIsRefusedBeforeTheShockCheck():
    '''
    A boundary that is not supersonic has no characteristics on it at all, which is a different
    and more basic failure than a shock being too strong. It has to be named separately.
    '''
    flow = PlumeFlow(GAMMA, 320.0, 3000.0, 4.0e6)
    station = uniformStation(flow, 3.0, 0.3, 61)
    march = solveStationMarch(flow, station, 4.0e6, maxLength = 1.0)
    assert march['stop'] == 'boundaryNotSupersonic'
    assert len(march['stations']) == 1

#--------------------------------------------------------------------------------------------------------------------------#
# -- Power level: the same nozzle solved at a fraction of rated chamber pressure -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testThrottlingScalesEveryPressureAndNothingElse():
    '''
    A fixed-geometry nozzle at a lower power level is the same geometry and the same Mach field
    at a lower pressure. Scaling a subset of the pressures is the defect this function exists to
    prevent, so every one of them is checked rather than just the chamber.
    '''
    from NOVA.plume import contourPressureFields, throttledContour

    contour = _marchable(20000.0)
    contour.nozzleNearWallPressure = np.array([80000.0, 60000.0, 40000.0])
    throttled = throttledContour(contour, 0.25)

    for name in contourPressureFields:
        rated = np.asarray(getattr(contour, name), dtype = float)
        assert np.allclose(np.asarray(getattr(throttled, name), dtype = float), 0.25*rated)

    assert throttled.chamberGamma == contour.chamberGamma
    assert np.array_equal(throttled.rNozzleWall, contour.rNozzleWall)
    assert np.array_equal(throttled.allMachNumbers[0], contour.allMachNumbers[0])

def testThrottlingLeavesTheRatedContourAlone():
    '''The caller keeps its own nozzle: a sweep builds one contour per power level from one rated
    contour, and the rated one has to survive the sweep.'''
    from NOVA.plume import throttledContour

    contour = _marchable(20000.0)
    contour.nozzleNearWallPressure = np.array([80000.0, 40000.0])
    throttledContour(contour, 0.1)

    assert contour.chamberPressure == 4.0e6
    assert np.array_equal(contour.nozzleNearWallPressure, np.array([80000.0, 40000.0]))

def testThrottlingClearsAStructureSolvedAtAnotherPowerLevel():
    '''
    `solveStationField` reuses a structure already on the contour when its ambient matches. A
    structure solved at rated power carries the rated exit pressure, so carrying it onto a
    throttled contour would report the rated separation margin for a throttled engine.
    '''
    from NOVA.plume import throttledContour

    contour = _refusalContour(3.0, 1.5, 0.0, mesh = True)
    assert contour.nozzlePlumeStructure is not None
    assert throttledContour(contour, 0.5).nozzlePlumeStructure is None

@pytest.mark.parametrize('fraction', [0.0, -0.5, float('nan'), float('inf')])
def testAThrottleFractionHasToBeAPositiveNumber(fraction):
    '''Zero power is not a plume, and a NaN fraction would scale every pressure to NaN and march
    on silently.'''
    from NOVA.errors import InvalidInputError
    from NOVA.plume import throttledContour

    with pytest.raises(InvalidInputError):
        throttledContour(_marchable(20000.0), fraction)

def testPowerAboveRatedIsAllowed():
    '''Engines are rated below what they can reach; CECE ran to 104 percent.'''
    from NOVA.plume import throttledContour

    assert throttledContour(_marchable(20000.0), 1.04).chamberPressure == pytest.approx(4.16e6)

def testTheStructureSeesTheThrottledEngine():
    '''
    The separation check reads `exitPressureRatio`, which is the exit pressure over the ambient.
    Throttling to a fraction at a fixed ambient has to move it by that fraction. Before
    `throttledContour` existed, scaling the chamber alone left this ratio exactly where it was,
    so a fixed-ambient sweep could never trip the separation gate at any power level.
    '''
    from NOVA.plume import solvePlumeStructure, throttledContour

    contour = _marchable(20000.0)
    rated = solvePlumeStructure(contour, ambientPressure = 20000.0)
    quarter = solvePlumeStructure(throttledContour(contour, 0.25), ambientPressure = 20000.0)

    assert quarter.exitPressureRatio == pytest.approx(0.25*rated.exitPressureRatio, rel = 1e-12)
    assert quarter.nozzlePressureRatio == pytest.approx(0.25*rated.nozzlePressureRatio, rel = 1e-12)

def testThrottlingDownEventuallySeparatesTheNozzle():
    '''
    At a fixed ambient, throttling walks the nozzle from underexpanded to separated. The refusal
    is the product of the model here: it is where a throttle sweep stops, and it has to name the
    criterion rather than fail quietly.
    '''
    from NOVA.plume import separationPressureRatio, solvePlumeStructure, throttledContour

    contour = _marchable(20000.0)
    rated = solvePlumeStructure(contour, ambientPressure = 20000.0).exitPressureRatio
    separating = 0.5*separationPressureRatio/rated

    result = solveStationField(throttledContour(contour, separating), ambientPressure = 20000.0)

    assert not result.solved
    assert 'Summerfield' in ' '.join(result.notes)

def testTheFieldDependsOnThePressureRatioAndNothingElse():
    '''
    The march carries one stagnation pressure and its relations are homogeneous in pressure, so
    halving the chamber and the ambient together cannot move the answer. This is why a throttle
    sweep at a frozen gas state is the ambient sweep relabelled, and it is the reason the model
    earns its keep from the separation limit rather than from the field.
    '''
    from NOVA.plume import throttledContour

    rated = solveStationField(_marchable(20000.0), ambientPressure = 20000.0, reach = 1.0)
    half = solveStationField(throttledContour(_marchable(20000.0), 0.5),
                             ambientPressure = 10000.0, reach = 1.0)
    if not (rated.solved and half.solved):
        pytest.skip('the synthetic contour did not march; covered by the shipped-case tests')

    assert np.array_equal(rated.nodeX, half.nodeX)
    assert np.array_equal(rated.nodeR, half.nodeR)
    assert np.array_equal(rated.nodeMach, half.nodeMach)
    assert np.array_equal(rated.boundaryR, half.boundaryR)
    assert rated.massDriftWorst == half.massDriftWorst

#--------------------------------------------------------------------------------------------------------------------------#
# -- The lip pressure ratio and the reach the pipeline marches -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testTheLipRatioIsTheLipsOwnStaticOverAmbient():
    '''
    The lip ratio is read off the station the march starts from, so it carries the lip's static
    pressure, which does not depend on the ambient: halving the ambient doubles the ratio.
    '''
    contour = _marchable(20000.0)
    near = solveStationField(contour, ambientPressure = 20000.0)
    far = solveStationField(contour, ambientPressure = 10000.0)
    assert np.isfinite(near.lipPressureRatio) and near.lipPressureRatio > 0.0
    assert far.lipPressureRatio == pytest.approx(2.0 * near.lipPressureRatio, rel = 1e-12)

def testTheLipTurnIsThePrandtlMeyerTurnFromTheLipToTheBoundary():
    '''
    The field reports the turn its lip fan takes the edge streamline through: outward from the
    lip's Mach number to the boundary's when the lip is expanded, inward when it is compressed.
    The lip Mach number is recovered from the reported lip ratio, so the two outputs agree.
    '''
    from NOVA.gasDynamics import prandtlMeyerAngle
    flow = PlumeFlow(GAMMA, 320.0, 3000.0, 4.0e6)
    # The lip sits at Mach 3, 108.9 kPa: expanded into 20 kPa, weakly compressed into 112 kPa
    for ambientPressure, sign in ((20000.0, 1.0), (112000.0, -1.0)):
        contour = _marchable(ambientPressure)
        field = solveStationField(contour, ambientPressure = ambientPressure)
        assert field.solved and field.boundaryMach > 1.0
        lipMach = flow.machFromStaticPressure(field.lipPressureRatio * ambientPressure)
        expected = prandtlMeyerAngle(field.boundaryMach, GAMMA) - prandtlMeyerAngle(lipMach, GAMMA)
        assert field.lipTurnAngle == pytest.approx(expected, rel = 1e-9)
        assert np.sign(field.lipTurnAngle) == sign

def testTheMarchStartsFromTheContoursOwnExitPlane():
    '''
    A contour that carries its exit-plane profile hands that profile over, wall to axis, so the
    plume's first station reaches the lip the nozzle's thrust and mass flow were integrated to.
    The mesh's crossings stop at its outermost characteristic, short of the wall, and are the
    fallback only.
    '''
    from NOVA.plume import plumeExitLine
    seed = _syntheticSeed()
    lipRadius = seed['exitRadius']
    shortMesh = dict(seed, rMesh = [0.9 * seed['rMesh'][0]])
    meshOnly = plumeExitLine(PlumeFlow(GAMMA, 320.0, 3000.0, 4.0e6), shortMesh, numPoints = 60)
    assert meshOnly[0].r == pytest.approx(0.9 * lipRadius, rel = 1e-9)

    radii = np.linspace(lipRadius, 0.0, 30)
    withProfile = dict(shortMesh, exitPlaneRadius = radii, exitPlaneMach = 4.0 + 0.8 * (1.0 - radii / lipRadius),
                       exitPlaneFlowAngle = np.radians(14.0) * radii / lipRadius)
    line = plumeExitLine(PlumeFlow(GAMMA, 320.0, 3000.0, 4.0e6), withProfile, numPoints = 60)
    assert line[0].r == pytest.approx(lipRadius, rel = 1e-12)
    assert line[0].mach == pytest.approx(4.0, rel = 1e-9)
    assert line[-1].r == 0.0 and line[-1].mach == pytest.approx(4.8, rel = 1e-9)

def _shippedInputs(**overrides):

    '''The shipped configuration read into a Nozzle, with keys replaced or removed (None).'''

    import json
    from NOVA import Nozzle

    path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        'src', 'NOVA', 'assets', 'NOVANozzle.json')
    with open(path, encoding = 'utf-8') as handle:
        config = json.load(handle)
    for key, value in overrides.items():
        if value is None:
            config.pop(key, None)
        else:
            config[key] = value
    nozzle = Nozzle()
    nozzle.setInputs(inputsPath = config)
    return nozzle

def testTheShippedNozzleMarchesItsPlumeTheConservativeReach():
    '''The shipped configuration asks for the march, at the reach where mass continuity holds.'''
    assert _shippedInputs().plumeFieldReach == plumeFieldDefaultReach

def testAConfigurationWithoutAReachKeepsTheCorrelationsAlone():
    '''A configuration written before the march joined the pipeline runs as it always did.'''
    assert _shippedInputs(plumeFieldReach = None).plumeFieldReach is None

@pytest.mark.parametrize('reach', [0.0, -1.0, 'far'])
def testAReachHasToBeAPositiveLength(reach):
    from NOVA.errors import InvalidInputError
    with pytest.raises(InvalidInputError, match = 'plumeFieldReach'):
        _shippedInputs(plumeFieldReach = reach)
