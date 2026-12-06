# -- Tests for the Plume Structure Correlations -- #

'''

Validation and behavior tests for the plume correlations in src/NOVA/Nozzle.py.

Each correlation is checked against the source it was taken from, and against limiting cases
where the answer is known independently: the Tam and Tanna diameter must collapse to the exit
diameter at matched Mach number, the Prandtl-Meyer function must reproduce its published value
at Mach 2, and the oblique shock deflection must agree with the theta-beta-M relation solved
the other way round.

Sources are listed in docs/references_plumeStructure_2026-09-04.md.

Author: Sean Bowman
Date:   09/04/2026

'''

import numpy as np
import pytest

from NOVA.Nozzle import Nozzle
from NOVA.gasDynamics import machFromPressureRatio, prandtlMeyerAngle
from NOVA.plume import (fullyExpandedDiameter, machDiskDiameter, machDiskLocation,
                        machDiskLocationCoefficient, machDiskOnsetPressureRatio, machReflectionOnset,
                        machReflectionOnsetMach, machReflectionOnsetPressureRatio,
                        obliqueShockDeflection, packCellCoefficient, prandtlCellCoefficient,
                        regularReflectionLocation, shockCellLength, supersonicMachDiskDiameter,
                        supersonicMachDiskLocation)

# -- Elementary gas dynamics against published values -- #

def testPrandtlMeyerAgainstTables():

    '''

    nu(M) at gamma = 1.4 against standard compressible flow tables: 26.380 deg at M = 2,
    49.757 deg at M = 3, 0 at M = 1.

    '''

    assert np.degrees(prandtlMeyerAngle(2.0, 1.4)) == pytest.approx(26.380, abs = 0.01)
    assert np.degrees(prandtlMeyerAngle(3.0, 1.4)) == pytest.approx(49.757, abs = 0.01)
    assert prandtlMeyerAngle(1.0, 1.4) == 0.0
    assert prandtlMeyerAngle(0.5, 1.4) == 0.0

def testPrandtlMeyerMonotone():

    angles = [prandtlMeyerAngle(m, 1.4) for m in np.linspace(1.01, 6.0, 60)]
    assert np.all(np.diff(angles) > 0)

def testMachFromPressureRatioIsIsentropicInverse():

    '''

    machFromPressureRatio must invert the isentropic stagnation pressure relation exactly.

    '''

    gamma = 1.2
    for mach in (0.5, 1.0, 2.0, 3.5, 5.0):
        ratio = (1.0 + 0.5 * (gamma - 1.0) * mach**2)**(gamma / (gamma - 1.0))
        assert machFromPressureRatio(ratio, gamma) == pytest.approx(mach, rel = 1e-9)

def testMachFromPressureRatioDegenerate():

    assert machFromPressureRatio(1.0, 1.4) == 0.0
    assert machFromPressureRatio(0.5, 1.4) == 0.0

# -- Tam and Tanna equivalent diameter -- #

def testFullyExpandedDiameterCollapsesAtMatchedMach():

    '''

    The equivalent diameter must equal the exit diameter when the jet is already fully
    expanded. This is the one exact check available on the correlation.

    '''

    for gamma in (1.1475, 1.2, 1.4):
        for mach in (1.5, 3.0, 4.7):
            assert fullyExpandedDiameter(0.85, mach, mach, gamma) == pytest.approx(0.85, rel = 1e-12)

def testFullyExpandedDiameterDirection():

    '''

    Underexpanded (Mj > Me) grows the jet; overexpanded (Mj < Me) compresses it.

    '''

    gamma = 1.1475
    assert fullyExpandedDiameter(1.0, 3.0, 4.0, gamma) > 1.0
    assert fullyExpandedDiameter(1.0, 4.7, 3.125, gamma) < 1.0

def testFullyExpandedDiameterAgainstMassConservation():

    '''

    The correlation is mass conservation between the exit plane and the fully expanded state
    under isentropic flow, so it must reproduce rho_e A_e u_e = rho_j A_j u_j independently.

    '''

    gamma, exitMach, jetMach, exitDiameter = 1.2, 3.0, 4.2, 0.5

    def massFluxGroup(mach):
        # rho * u * A / (rho0 a0) for unit area, from the isentropic relations
        temperatureRatio = 1.0 + 0.5 * (gamma - 1.0) * mach**2
        density = temperatureRatio**(-1.0 / (gamma - 1.0))
        velocity = mach * np.sqrt(1.0 / temperatureRatio)
        return density * velocity

    areaRatio = massFluxGroup(exitMach) / massFluxGroup(jetMach)
    expected = exitDiameter * np.sqrt(areaRatio)
    assert fullyExpandedDiameter(exitDiameter, exitMach, jetMach, gamma) == pytest.approx(expected, rel = 1e-10)

# -- Shock cell spacing -- #

def testShockCellLengthPrandtlFormula():

    '''

    lambda = 1.306 d sqrt(Mj^2 - 1), and Pack's coefficient is the smaller of the two.

    '''

    assert shockCellLength(1.0, 2.0) == pytest.approx(prandtlCellCoefficient * np.sqrt(3.0), rel = 1e-12)
    assert shockCellLength(1.0, 2.0, packCellCoefficient) < shockCellLength(1.0, 2.0)
    assert packCellCoefficient / prandtlCellCoefficient == pytest.approx(0.934, abs = 0.005)

def testShockCellLengthSubsonic():

    assert shockCellLength(1.0, 1.0) == 0.0
    assert shockCellLength(1.0, 0.5) == 0.0

def testShockCellUsesFullyExpandedValues():

    '''

    Feeding the geometric exit diameter and exit Mach instead of the fully expanded values is
    the error the correlation is most often used with. For an overexpanded LOX/LH2 nozzle at sea
    level the two differ by several times, so the distinction is not academic.

    '''

    gamma, exitDiameter, exitMach = 1.1475, 0.85, 4.7
    jetMach = machFromPressureRatio(6.8948e6 / 101325.0, gamma)
    jetDiameter = fullyExpandedDiameter(exitDiameter, exitMach, jetMach, gamma)

    correct = shockCellLength(jetDiameter, jetMach)
    naive = shockCellLength(exitDiameter, exitMach)
    assert naive > 4.0 * correct

# -- Mach disk -- #

def testMachDiskLocationAshkenasSherman():

    '''

    x_M / D* = 0.67 sqrt(NPR), equivalently 1.34 r* sqrt(NPR).

    '''

    throatDiameter, pressureRatio = 0.101, 68.0
    expected = machDiskLocationCoefficient * throatDiameter * np.sqrt(pressureRatio)
    assert machDiskLocation(throatDiameter, pressureRatio) == pytest.approx(expected, rel = 1e-12)

    # Radius form must agree with the diameter form.
    radiusForm = 1.34 * (throatDiameter / 2.0) * np.sqrt(pressureRatio)
    assert machDiskLocation(throatDiameter, pressureRatio) == pytest.approx(radiusForm, rel = 0.005)

def testMachDiskLocationScalesAsSqrtPressureRatio():

    base = machDiskLocation(0.1, 25.0)
    assert machDiskLocation(0.1, 100.0) == pytest.approx(2.0 * base, rel = 1e-12)

def testMachDiskDiameterVanishesNearOnset():

    '''

    The logarithmic fit reaches zero near NPR 3.57, close to the measured onset threshold, and
    must never return a negative diameter.

    '''

    assert machDiskDiameter(1.0, 3.57) == pytest.approx(0.0, abs = 0.01)
    assert machDiskDiameter(1.0, 2.0) == 0.0
    assert machDiskDiameter(1.0, 100.0) > 0.0
    assert 3.0 < machDiskOnsetPressureRatio < 4.0

def testMachReflectionOnsetPassesThroughItsSources():

    '''

    The onset is the sonic threshold, 3.5 times p*/p0, at Mach 1 and Smith and Richards' simulated
    thresholds from Mach 2 to 7.2, and it rises with exit Mach number throughout.

    '''

    gamma = 1.4
    sonic = machDiskOnsetPressureRatio * (2.0 / (gamma + 1.0))**(gamma / (gamma - 1.0))
    assert machReflectionOnset(1.0, gamma) == pytest.approx(sonic, rel = 1e-12)
    for mach, ratio in zip(machReflectionOnsetMach, machReflectionOnsetPressureRatio):
        assert machReflectionOnset(mach, gamma) == pytest.approx(ratio, rel = 1e-12)
    onsets = [machReflectionOnset(mach, gamma) for mach in np.linspace(1.0, 9.0, 81)]
    assert np.all(np.diff(onsets) > 0.0)

def testLewisCarlsonIsSmithRichardsEquationNine():

    '''

    x_M / D_e = 0.69 M_e sqrt(gamma Pe/Pa), written in exit radii, is the 1.38 M_e sqrt(gamma Pe/Pa)
    Smith and Richards give.

    '''

    exitRadius, mach, ratio, gamma = 0.3, 3.0, 10.0, 1.2
    expected = 1.38 * mach * np.sqrt(gamma * ratio) * exitRadius
    assert supersonicMachDiskLocation(2.0 * exitRadius, mach, ratio, gamma) == pytest.approx(expected, rel = 1e-12)

def testRegularReflectionOfAMatchedJetIsTheLipMachLine():

    '''

    At Pe/Pa = 1 a weak disturbance from the lip crosses the jet along the Mach line, which reaches
    the axis R / tan(mu) downstream.

    '''

    exitRadius, mach = 0.3, 3.5
    machLine = exitRadius / np.tan(np.arcsin(1.0 / mach))
    assert regularReflectionLocation(exitRadius, mach, 1.0) == pytest.approx(machLine, rel = 1e-12)
    assert regularReflectionLocation(exitRadius, mach, 2.0) == pytest.approx(2.0 * machLine, rel = 1e-12)

def testSupersonicMachDiskDiameterVanishesAtOnset():

    assert supersonicMachDiskDiameter(1.0, 7.0, 7.4) == 0.0
    assert supersonicMachDiskDiameter(1.0, 7.4, 7.4) == 0.0
    assert supersonicMachDiskDiameter(1.0, 11.4, 7.4) == pytest.approx(1.2, rel = 1e-12)

# -- Oblique shock at an overexpanded lip -- #

def testObliqueShockDeflectionAgainstThetaBetaM():

    '''

    Solve for the deflection that produces a known pressure rise, then verify the shock angle
    that deflection implies reproduces the same pressure rise through Rankine-Hugoniot.

    '''

    gamma, mach, pressureRise = 1.4, 3.0, 3.0
    deflection = obliqueShockDeflection(mach, gamma, pressureRise)
    assert deflection > 0.0

    # Recover the shock angle from theta-beta-M by bisection, then check the pressure rise.
    def deflectionFromAngle(beta):
        numerator = 2.0 / np.tan(beta) * (mach**2 * np.sin(beta)**2 - 1.0)
        denominator = mach**2 * (gamma + np.cos(2.0 * beta)) + 2.0
        return np.arctan(numerator / denominator)

    low, high = np.arcsin(1.0 / mach) + 1e-6, np.pi / 2 - 1e-6
    for _ in range(200):
        middle = 0.5 * (low + high)
        if deflectionFromAngle(middle) < deflection:
            low = middle
        else:
            high = middle
    beta = 0.5 * (low + high)
    normalMach = mach * np.sin(beta)
    recovered = 1.0 + 2.0 * gamma / (gamma + 1.0) * (normalMach**2 - 1.0)
    assert recovered == pytest.approx(pressureRise, rel = 1e-3)

def testObliqueShockDetachment():

    '''

    A pressure rise beyond what an attached oblique shock can deliver returns zero, flagging
    detachment rather than silently producing a wrong angle.

    '''

    assert obliqueShockDeflection(1.5, 1.4, 100.0) == 0.0
    assert obliqueShockDeflection(0.8, 1.4, 2.0) == 0.0
    assert obliqueShockDeflection(3.0, 1.4, 1.0) == 0.0

# -- End to end on a synthetic nozzle -- #

def _stubNozzle(exitPressure: float) -> Nozzle:

    '''

    A Nozzle carrying only the attributes plumeStructure reads, so the structure logic is
    testable without a CEA solve. Uses the real class rather than a stand-in, so the tests
    exercise the method as callers reach it.

    '''

    nozzle = Nozzle()
    nozzle.xNozzleWall = np.linspace(-0.35, 1.0, 200)
    nozzle.rNozzleWall = 0.0505 + 0.375 * np.clip(nozzle.xNozzleWall, 0.0, None)**0.7
    nozzle.nozzleNearWallMachNumber = np.linspace(0.05, 5.0, 200)
    nozzle.nozzleNearWallPressure = np.linspace(6.8948e6, exitPressure, 200)
    nozzle.chamberPressure = 6.8948e6
    nozzle.chamberGamma = 1.1475
    nozzle.exitMachNumber = 4.06
    nozzle.targetExitPressure = exitPressure
    nozzle.ceaOutput = None
    return nozzle

def testStructureUsesTheGasTheNozzleWasSolvedIn():

    '''

    The correlations read the exit Mach number and lip state of the contour's own gas, the gas the
    station march continues in, so they are evaluated in it even when a CEA result carrying a
    different exit ratio of specific heats is on the nozzle.

    '''

    import types
    nozzle = _stubNozzle(13993.0)
    nozzle.ceaOutput = types.SimpleNamespace(ceaResults = {'exitGamma': 1.257})
    structure = nozzle.plumeStructure(1000.0)
    assert structure.gamma == nozzle.chamberGamma
    expectedMach = machFromPressureRatio(structure.nozzlePressureRatio, nozzle.chamberGamma)
    assert structure.fullyExpandedMach == pytest.approx(expectedMach, rel = 1e-12)

def testFullyExpandedJetPassesTheThroatsMassFlow():

    '''

    The fully expanded jet carries the throat's mass flow in the contour's gas, so its diameter is
    the throat's times the radius ratio the fully expanded Mach number has in that gas, whatever
    exit Mach number the thermochemistry reported.

    '''

    from NOVA.gasDynamics import radiusMachRelation
    for reportedExitMach in (3.5, 4.06, 4.6):
        nozzle = _stubNozzle(13993.0)
        nozzle.exitMachNumber = reportedExitMach
        structure = nozzle.plumeStructure(1000.0)
        expected = structure.throatDiameter * radiusMachRelation(structure.fullyExpandedMach, nozzle.chamberGamma)
        assert structure.fullyExpandedDiameter == pytest.approx(expected, rel = 1e-6)

def testStructureRegimeClassification():

    # Sea level: design exit pressure is far below ambient, so overexpanded.
    overexpanded = _stubNozzle(13993.0).plumeStructure(101325.0)
    assert overexpanded.jetType == 'overexpanded'
    assert overexpanded.exitPressureRatio < 1.0

    # Near vacuum: underexpanded.
    underexpanded = _stubNozzle(13993.0).plumeStructure(1000.0)
    assert underexpanded.jetType == 'underexpanded'
    assert underexpanded.initialTurnAngle > 0.0

    # Matched to the one-dimensional exit pressure.
    matched = _stubNozzle(13993.0).plumeStructure(underexpanded.exitPressure)
    assert matched.jetType == 'ideallyExpanded'

def testStructureFlagsSeparation():

    '''

    A heavily overexpanded case must say so rather than quietly reporting a plume that cannot
    exist.

    '''

    structure = _stubNozzle(13993.0).plumeStructure(101325.0)
    assert any('separation' in note.lower() or 'separated' in note.lower() for note in structure.notes)

def testStructureExitStateIsTheAreaRatiosInTheContoursGas():

    '''

    The exit Mach number and pressure are the one-dimensional ones at the wall's area ratio in the
    gas the contour was solved in, whatever exit state the thermochemistry reported.

    '''

    from NOVA.gasDynamics import machFromAreaRatio
    nozzle = _stubNozzle(13993.0)
    structure = nozzle.plumeStructure(1000.0)
    gamma = nozzle.chamberGamma
    areaRatio = (structure.exitDiameter / structure.throatDiameter)**2
    assert structure.exitMach == pytest.approx(machFromAreaRatio(areaRatio, gamma), rel = 1e-12)
    assert structure.exitMach != pytest.approx(nozzle.exitMachNumber, rel = 0.01)
    expected = nozzle.chamberPressure * (1.0 + 0.5 * (gamma - 1.0) * structure.exitMach**2)**(-gamma / (gamma - 1.0))
    assert structure.exitPressure == pytest.approx(expected, rel = 1e-12)

def testStructureReadsTheThroatFromTheScalingFactor():

    '''

    The resampled wall's smallest radius only approaches the throat; the scaling factor is the
    throat radius itself.

    '''

    nozzle = _stubNozzle(13993.0)
    assert nozzle.plumeStructure(1000.0).throatDiameter == pytest.approx(2.0 * np.min(nozzle.rNozzleWall), rel = 1e-12)
    nozzle.nozzleScalingFactor = 0.0500
    assert nozzle.plumeStructure(1000.0).throatDiameter == pytest.approx(0.1000, rel = 1e-12)

def testStructureMachDiskBehindAStronglyUnderexpandedExit():

    structure = _stubNozzle(13993.0).plumeStructure(50.0)
    assert structure.exitPressureRatio > structure.machReflectionOnset
    assert structure.machDiskPresent
    expected = structure.lipX + supersonicMachDiskLocation(structure.exitDiameter, structure.exitMach,
                                                           structure.exitPressureRatio, structure.gamma)
    assert structure.machDiskX == pytest.approx(expected, rel = 1e-12)
    assert structure.axisShockX == structure.machDiskX
    assert structure.machDiskDiameter > 0.0

def testStructureRegularReflectionBehindAModeratelyUnderexpandedExit():

    '''

    A Mach 4 exit at a pressure ratio of 3 reflects its first shock regularly. Its nozzle pressure
    ratio is in the thousands, far above the sonic onset of 3.5, and judging it on that put a Mach
    disk behind the shipped nozzle where an Euler solution of it has a regular reflection.

    '''

    reference = _stubNozzle(13993.0).plumeStructure(1000.0)
    structure = _stubNozzle(13993.0).plumeStructure(reference.exitPressure / 3.0)
    assert structure.nozzlePressureRatio > 100.0 * machDiskOnsetPressureRatio
    assert not structure.machDiskPresent
    assert structure.machDiskX == 0.0 and structure.machDiskDiameter == 0.0
    expected = structure.lipX + regularReflectionLocation(structure.lipRadius, structure.exitMach, 3.0)
    assert structure.axisShockX == pytest.approx(expected, rel = 1e-9)

def testOverexpandedStructureReportsNoAxisShock():

    structure = _stubNozzle(13993.0).plumeStructure(101325.0)
    assert not structure.machDiskPresent
    assert structure.axisShockX == 0.0

def testStructureBoundaryStartsAtLip():

    structure = _stubNozzle(13993.0).plumeStructure(1000.0)
    assert structure.boundaryX[0] == pytest.approx(structure.lipX)
    assert structure.boundaryR[0] == pytest.approx(structure.lipRadius)
    assert np.all(structure.boundaryR >= 0.0)
    assert np.all(np.isfinite(structure.boundaryR))

def testStructureBoundaryOscillatesAboutTheFullyExpandedJet():

    """

    The boundary shape is an assumption: a decaying oscillation about the fully expanded jet's
    radius, starting at the lip, widest at half a cell and back toward the lip radius at the first
    neck. An underexpanded jet swells past its fully expanded radius and narrows inside it, and
    the curve passes through the closed form at both points.

    """

    structure = _stubNozzle(13993.0).plumeStructure(1000.0)
    assert structure.jetType == 'underexpanded'
    assert not structure.boundaryAmplitudeLimited
    jetRadius, lipRadius, cell = (0.5 * structure.fullyExpandedDiameter, structure.lipRadius,
                                  structure.shockCellLength)
    assert jetRadius > lipRadius
    axial = structure.boundaryX - structure.lipX
    for fraction, sign in ((0.5, 1.0), (1.0, -1.0)):
        expected = jetRadius + sign * (jetRadius - lipRadius) * np.exp(-fraction / 4.0)
        assert np.interp(fraction * cell, axial, structure.boundaryR) == pytest.approx(expected, rel = 1e-3)
    firstCell = axial <= cell
    assert np.max(structure.boundaryR[firstCell]) > jetRadius > np.min(structure.boundaryR[axial >= 0.5 * cell])

def testStructureBoundaryStaysOffTheAxis():

    """

    A capped amplitude exists so the boundary never lies flat on the center line. Whatever the
    pressure ratio, the drawn radius stays strictly positive.

    """

    for ambientPressure in (100.0, 1000.0, 13993.0, 50000.0, 101325.0):
        structure = _stubNozzle(13993.0).plumeStructure(ambientPressure)
        assert structure is not None
        assert float(np.min(structure.boundaryR)) > 0.0

def testCappedAmplitudeIsDisclosed():

    """A capped boundary is stated in the notes rather than left for the reader to notice."""

    structure = _stubNozzle(13993.0).plumeStructure(100.0)
    if structure.boundaryAmplitudeLimited:
        assert any('capped' in note.lower() for note in structure.notes)

def testStructureCarriesUncertaintyNote():

    structure = _stubNozzle(13993.0).plumeStructure(1000.0)
    assert any('correlation' in note.lower() for note in structure.notes)
    assert structure.cellLengthPack < structure.shockCellLength

def testStructureRejectsBadInput():

    assert _stubNozzle(13993.0).plumeStructure(0.0) is None

    empty = Nozzle()
    empty.xNozzleWall = np.array([])
    empty.rNozzleWall = np.array([])
    assert empty.plumeStructure(101325.0) is None
