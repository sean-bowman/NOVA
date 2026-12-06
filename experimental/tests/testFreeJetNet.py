# -- NOVA Experimental: Free-Jet Net of NASA TN D-2327 -- #

'''

The free-jet characteristic net of NASA TN D-2327 (`experimental/tnd2327.py`) against its
references.

    NASA TN D-2327 carries a worked case for the leading characteristic, and tabulates the
    boundary Mach number and lip turning angle for three nozzles. Those are closed-form
    consequences of the formulation and the net must reproduce them exactly.

    Prandtl (1904) gives the length of the first shock cell of an almost perfectly expanded jet.
    That is the only independent check available on the solved field itself, and it holds only
    where the correlation does: a parallel exit, mildly off design.

The last tests hold the initial line the net starts from: the contour's own exit plane rather than
the report's source-flow construction.

'''

import numpy as np
import pytest

from NOVA.gasDynamics import machFromPressureRatio, prandtlMeyerAngle
from NOVA.plume import fullyExpandedDiameter, prandtlCellCoefficient, shockCellLength
from tnd2327 import PlumeGas, freeJetInitialLine, freeJetLeadingCharacteristic, solveFreeJetNet

GAMMA = 1.4

def ambientOverTotal(exitMach, staticRatio, gamma = GAMMA):
    '''The report tabulates p_j/p_a; the solver takes p_a/p_0.'''
    stagnationOverStatic = (1.0 + 0.5 * (gamma - 1.0) * exitMach ** 2) ** (gamma / (gamma - 1.0))
    return 1.0 / (staticRatio * stagnationOverStatic)

def solvedBoundary(exitMach, staticRatio, wallAngle = 0.0, numRays = 40, numLeading = 200):
    '''Axial and radial boundary coordinates in units of the lip radius.'''
    net = solveFreeJetNet(PlumeGas(GAMMA), exitMach, wallAngle, 1.0,
                          ambientOverTotal(exitMach, staticRatio),
                          numRays = numRays, numLeading = numLeading, maxLines = 1500)
    boundary = net['boundary']
    return (np.array([point.x for point in boundary]),
            np.array([abs(point.y) for point in boundary]), net)

def prandtlCell(exitMach, staticRatio):
    '''First cell length for a jet of unit lip radius, in lip radii.'''
    stagnationOverStatic = (1.0 + 0.5 * (GAMMA - 1.0) * exitMach ** 2) ** (GAMMA / (GAMMA - 1.0))
    jetMach = machFromPressureRatio(stagnationOverStatic * staticRatio, GAMMA)
    jetDiameter = fullyExpandedDiameter(2.0, exitMach, jetMach, GAMMA)
    return shockCellLength(jetDiameter, jetMach, prandtlCellCoefficient)

#--------------------------------------------------------------------------------------------------------------------------#
# -- Against NASA TN D-2327 -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testLeadingCharacteristicReachesTheReportedAxisState():
    '''
    The report works one case through Appendix A: for M_j 5.0 at a 15 degree wall angle the
    leading characteristic meets the center line at nu 106.92 degrees and M 12.02. An independent
    implementation has to reproduce it.
    '''
    gas = PlumeGas(GAMMA)
    leading = freeJetLeadingCharacteristic(gas, 5.0, np.radians(15.0), 1.0, numPoints = 4000)
    axis = leading[-1]

    assert abs(axis.y) < 1e-12, 'the leading characteristic must terminate on the axis'
    assert axis.mach == pytest.approx(12.02, rel = 2e-3)
    assert np.degrees(gas.nu(axis.mach)) == pytest.approx(106.92, rel = 2e-3)

@pytest.mark.parametrize('exitMach, wallAngleDeg, staticRatio, boundaryMach, lipTurnDeg', [
    (5.00, 15.0, 8143.0, 19.70, 54.06),
    (4.79, 26.5, 2926.0, 16.38, 64.70),
])
def testBoundaryMachAndLipTurnMatchTheReport(exitMach, wallAngleDeg, staticRatio,
                                             boundaryMach, lipTurnDeg):
    '''
    Both follow in closed form from the pressure ratio and the Prandtl-Meyer function, so they
    are exact checks on the inputs rather than on the march. Getting the pressure ratio convention
    wrong moves the boundary Mach number by a factor of two and the plume scale by fifty.
    '''
    gas = PlumeGas(GAMMA)
    computed = gas.machFromPressureRatio(ambientOverTotal(exitMach, staticRatio))
    assert computed == pytest.approx(boundaryMach, rel = 1e-3)

    lipTurn = prandtlMeyerAngle(computed, GAMMA) - prandtlMeyerAngle(exitMach, GAMMA) \
              + np.radians(wallAngleDeg)
    assert np.degrees(lipTurn) == pytest.approx(lipTurnDeg, rel = 2e-3)

def testSonicCaseReproducesItsBoundaryMachButNotItsTabulatedLipTurn():
    '''
    The report's first nozzle, M_j 1.0 at p_j/p_a 45 000, is outside what this formulation can
    represent: its lip turn exceeds 90 degrees, which puts tan(theta) on the wrong branch in
    eqs (C18) and (C19), and a sonic jet has a degenerate leading characteristic because mu is 90
    degrees. It is recorded here rather than solved.

    The boundary Mach number is reproduced. The tabulated lip turn is not, and the two entries are
    not consistent with each other: the Prandtl-Meyer angle of the report's own 11.09 is 105.01
    degrees, against the 105.60 tabulated beside it. Half a per cent, and it belongs to the table
    rather than to this implementation.
    '''
    gas = PlumeGas(GAMMA)
    computed = gas.machFromPressureRatio(ambientOverTotal(1.00, 45000.0))
    assert computed == pytest.approx(11.09, rel = 1e-3)

    lipTurn = np.degrees(prandtlMeyerAngle(computed, GAMMA) - prandtlMeyerAngle(1.0, GAMMA))
    assert lipTurn == pytest.approx(105.01, rel = 1e-3)
    assert lipTurn == pytest.approx(105.60, rel = 1e-2)
    assert lipTurn > 90.0, 'the branch failure this case demonstrates depends on exceeding 90 deg'

#--------------------------------------------------------------------------------------------------------------------------#
# -- Against Prandtl, inside the validated envelope -- #
#--------------------------------------------------------------------------------------------------------------------------#

@pytest.mark.parametrize('exitMach', [2.0, 3.0, 4.0])
@pytest.mark.parametrize('staticRatio', [1.2, 1.5, 2.0])
def testFirstShockCellMatchesPrandtlInsideTheEnvelope(exitMach, staticRatio):
    '''
    The boundary swells a quarter wavelength past the lip, so twice the distance from the lip to
    the first crest is the cell length. Inside the envelope the net runs long against Prandtl by
    between about four and ten per cent, consistently and with one sign, which is what a
    linearised small-perturbation result should do.
    '''
    xs, radii, _ = solvedBoundary(exitMach, staticRatio)
    crest = int(np.argmax(radii))
    assert 0 < crest < radii.size - 3, 'the boundary must turn over for a cell to exist'

    error = 100.0 * (2.0 * xs[crest] - prandtlCell(exitMach, staticRatio)) \
            / prandtlCell(exitMach, staticRatio)
    assert 0.0 < error < 12.0, f'cell length error {error:+.1f} per cent is outside the band'

def testCellLengthDegradesOutsideThePressureEnvelope():
    '''
    The ceiling on the envelope is not arbitrary. Beyond it the internal shock sets the plume
    scale, the net has no model for one, and the cell comes out short rather than long.
    '''
    inside = solvedBoundary(3.0, 2.0)
    outside = solvedBoundary(3.0, 5.0)
    insideError = 100.0 * (2.0 * inside[0][int(np.argmax(inside[1]))] - prandtlCell(3.0, 2.0)) \
                  / prandtlCell(3.0, 2.0)
    outsideError = 100.0 * (2.0 * outside[0][int(np.argmax(outside[1]))] - prandtlCell(3.0, 5.0)) \
                   / prandtlCell(3.0, 5.0)
    assert insideError > 0.0, 'inside the envelope the net runs long'
    assert outsideError < -10.0, 'beyond it the missing shock makes the cell short'

def testMatchedJetHasNoWaveStructure():
    '''A perfectly expanded jet is uniform. There is no cell to find, and none is invented.'''
    _, radii, _ = solvedBoundary(3.0, 1.0)
    assert radii.max() == pytest.approx(1.0, abs = 1e-6)

#--------------------------------------------------------------------------------------------------------------------------#
# -- Determinism -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testMarchIsStableAgainstAnUlpOfAmbientPressure():
    '''
    The approach to the center line is sub-stepped in thirds rather than taken in one jump. Taken
    in one jump the branch is chaotic, and a one-ulp change of ambient pressure changes how far
    the march gets. Anything read off a chaotic march is noise, so this is a precondition for
    reporting any of the numbers above.
    '''
    gas = PlumeGas(GAMMA)
    base = ambientOverTotal(3.0, 1.5)
    results = []
    for bump in range(3):
        ambient = base
        for _ in range(bump):
            ambient = float(np.nextafter(ambient, 1.0))
        net = solveFreeJetNet(gas, 3.0, 0.0, 1.0, ambient, numRays = 40, numLeading = 200,
                              maxLines = 1500)
        results.append((len(net['lines']), len(net['centerLine']), net['boundary'][-1].x))

    # The structure of the march must not move at all. Chaos here showed up as the center-line
    # count dropping from three points to one and the boundary ending at 6.77 instead of 11.27,
    # so a count that holds is the meaningful statement. The end station is allowed to respond to
    # the perturbation the way any well-conditioned calculation does, in the last few digits.
    counts = {(lines, center) for lines, center, _ in results}
    assert len(counts) == 1, f'march structure is not reproducible: {results}'
    ends = [end for _, _, end in results]
    assert max(ends) - min(ends) < 1e-9 * abs(ends[0]), f'boundary end moved: {ends}'

def testCenterLineMarchAdvancesPastTheFirstCell():
    '''
    Without the sub-stepping the march produces a single center-line point and stops. The whole
    downstream field depends on it advancing.
    '''
    _, _, net = solvedBoundary(3.0, 1.5)
    assert len(net['centerLine']) > 100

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

def testInitialLineReproducesTheExitPlane():
    '''
    The line has to come back with the mesh's own states, ordered lip to axis, normalized on the
    lip radius, with y negative below the center line and theta negative turning away from it.
    '''
    line = freeJetInitialLine(PlumeGas(GAMMA), _syntheticSeed(), numPoints = 60)

    assert line is not None and len(line) > 10
    assert line[0].y == pytest.approx(-1.0, abs = 1e-9), 'the line starts at the lip'
    assert line[-1].y == pytest.approx(0.0, abs = 1e-12), 'and ends on the axis'
    assert line[-1].theta == 0.0, 'symmetry fixes the flow angle on the axis'
    assert line[0].mach == pytest.approx(4.0, rel = 1e-6), 'lip carries the wall Mach number'
    assert line[-1].mach == pytest.approx(4.8, rel = 1e-6), 'axis carries the axis Mach number'
    assert np.degrees(line[0].theta) == pytest.approx(-14.0, rel = 1e-6)
    assert all(a.y <= b.y for a, b in zip(line[:-1], line[1:])), 'ordered lip to axis'

def testInitialLineDisagreesWithTheSourceFlowConstruction():
    '''
    The reason the seed matters. Appendix A builds its leading characteristic from a source flow
    of half-angle theta_N, so the axis Mach number follows from nu_axis = nu_N + 2 theta_N. A
    contoured nozzle straightens the flow instead, and the two answers are nowhere near each
    other, which puts every line of the march on the wrong initial data.
    '''
    gas = PlumeGas(GAMMA)
    line = freeJetInitialLine(gas, _syntheticSeed(), numPoints = 60)
    sourceFlow = freeJetLeadingCharacteristic(gas, line[0].mach, -line[0].theta, 1.0,
                                              numPoints = 400)

    assert sourceFlow[-1].mach > line[-1].mach * 1.3, \
        'the source flow should sit far above the contoured exit on the axis'

def testInitialLineRefusesAnIncompleteSeed():
    '''A conical contour has no mesh, and a partial seed must not raise.'''
    assert freeJetInitialLine(PlumeGas(GAMMA), {'xMesh': [1]}) is None
    assert freeJetInitialLine(PlumeGas(GAMMA), {}) is None
