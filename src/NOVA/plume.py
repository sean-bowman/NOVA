
# -- Exhaust Plume Structure and Interior -- #

'''

The exhaust plume: its outer structure from correlation, and what its interior is solved from.

The correlations place the jet boundary, the shock cell spacing and the Mach disk from
published fits. They need only the exit state, they cover every operating point, and they solve
nothing. Every one of them traces to `docs/references_plumeStructure_2026-09-04.md`.

The interior is solved by the station march in `stationMarch.py`. This module carries what that
march stands on: the gas and point description (`PlumeFlow`, `PlumePoint`), the characteristic
interior point in NOVA's own velocity formulation, the exit plane read off the contour's
characteristic mesh (`plumeCharacteristicSeed`, `plumeExitLine`), and the validity envelope.

Two characteristic solvers of the interior are kept in `experimental/` as studies with their own
tests: `tnd2327.py`, the free-jet lattice transcribed from NASA TN D-2327, and `plumeMarch.py`,
the nozzle characteristics solution marched on past the lip. Where that work stands is recorded
in `experimental/plumeDevelopmentState.md`.

Author: Sean Bowman

'''

import copy
import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from .errors import InvalidInputError
from .gasDynamics import prandtlMeyerAngle, machFromAreaRatio, machFromPressureRatio

#--------------------------------------------------------------------------------------------------------------------------#
# -- Correlation constants -- #
#--------------------------------------------------------------------------------------------------------------------------#

# Prandtl (1904), first term of the series solution for the cell length of an almost perfectly
# expanded circular supersonic jet. Pack recomputed it with 40 terms and obtained 1.22; both are
# offered because the literature quotes each, and the spread is a fair measure of the
# uncertainty in any cell-spacing prediction.
prandtlCellCoefficient = 1.306
packCellCoefficient    = 1.22

# Ashkenas and Sherman (1966): x_M / D* = 0.67 sqrt(P0 / Pa), for a SONIC exit. Reported
# coefficients across sources span 0.64 to 0.67.
machDiskLocationCoefficient = 0.67

# Nozzle pressure ratio above which a Mach reflection (Mach disk) replaces the regular
# reflection behind a SONIC exit. Classical measurements cluster near 3.9 (Crist 1966), 3.78
# (Antsupov 1974), 3.67 (Addy 1981); recent DNS puts it near 3.1. The threshold is uncertain at
# roughly the 20 % level, so it is deliberately a soft switch reported alongside the value used.
machDiskOnsetPressureRatio = 3.5

# Lewis and Carlson (1964): x_M / D_e = 0.69 M_e sqrt(gamma Pe / Pa), the Mach disk position
# behind a SUPERSONIC exit, measured on nozzles up to exit Mach 2.9. Written in jet radii it
# is equation 9 of Smith and Richards (2023), whose coefficient of 1.38 is twice this one. A sonic
# exit's nozzle pressure ratio says nothing about a Mach 4 jet: the shipped nozzle's 1380 puts
# Ashkenas and Sherman's disk at 7.9 lip radii, where an Euler solution carries a regular
# reflection at 13.0 (validation/openFoam/plume.md).
supersonicMachDiskCoefficient = 0.69
supersonicMachDiskFittedMach = 2.9    # [-], highest exit Mach number in Lewis and Carlson's data

# Exit-to-ambient pressure ratio Pe/Pa at which a Mach reflection replaces the regular reflection
# behind a supersonic exit, against exit Mach number. Smith and Richards (2023) simulated uniform,
# parallel jets at gamma = 5/3 and found 3.5 at Mach 2 and 7.4 at Mach 4, and that the reflection
# changes type at Mach 4.96, 5.52 and 7.20 for ratios of 12, 16 and 24. The faster the jet, the
# harder it has to be pushed before its first shock stops reflecting regularly.
machReflectionOnsetMach          = (2.0, 4.0, 4.96, 5.52, 7.20)
machReflectionOnsetPressureRatio = (3.5, 7.4, 12.0, 16.0, 24.0)

# Summerfield criterion: an overexpanded nozzle separates internally below roughly this exit to
# ambient static pressure ratio, at which point the plume correlations, which all assume flow
# attached at the lip, no longer describe the real jet.
separationPressureRatio = 0.4

# Validity envelope for the solved plume interior, `Nozzle.plumeField`.
#
# The characteristics net is quantitatively defensible only for a mildly underexpanded jet. There
# the compression waves reflected from the jet boundary have not yet coalesced, the flow really is
# isentropic, and the net reproduces the first shock cell without any shock model at all. Measured
# against Prandtl's cell length over exit Mach 1.5 to 5.0, the net runs long by between 3.9 and
# 10.0 percent everywhere inside these bounds, and the error is systematic rather than scattered.
#
# Outside them it is not defensible and `plumeField` refuses rather than returning a field:
#
#   Pe/Pa below 1.05   a jet this close to design has no wave structure worth resolving
#   Pe/Pa above 2.0    the first cell runs short, reaching -10 percent by 3.0 and -46 by 5.0,
#                      because the internal shock that recompresses the core is not solved
#   overexpanded       the lip turns through an oblique shock rather than an expansion fan, which
#                      this formulation does not carry
#   divergent exit     the solved cell length falls away steeply with exit wall angle, reaching
#                      -25 percent by 5 degrees and -34 by 11. Love et al. (NASA TR R-6) measured
#                      that effect and report it as small over 0 to 20 degrees, so this is a
#                      defect in the march rather than a region merely lacking a reference. The
#                      net also stops surviving a divergent exit: the boundary falls from 1 139
#                      points at a parallel exit to 92 at fourteen degrees, which is too few to
#                      resolve the second cell a wavelength would have to be measured between.
#
#                      One cause has been found and removed without closing the gap. A truncated
#                      ideal contour does not leave a uniform exit plane; the showcase nozzle
#                      leaves at 0 degrees and Mach 4.81 on the axis and 14.1 degrees and Mach
#                      4.04 at the wall, while the source flow of Appendix A puts Mach 8.10 on the
#                      axis for the same nozzle. `freeJetInitialLine`, in experimental/tnd2327.py,
#                      replaces that construction with the exit plane of the contour solve, which
#                      is what the net starts from. It carries the boundary further, from 46 points to 68, and
#                      lowers the peak Mach number from 5.53 to 5.41, but the boundary still does
#                      not turn over before the line runs out of points against a jet that is
#                      opening much faster than the march advances. That is the remaining defect.
#
# The strongly underexpanded plume that `plumeStructure` correlates is deliberately outside this
# envelope. Against NASA TN D-2327 the net reaches 47 percent low on maximum jet radius there.
# These bound `stationMarch.solveStationField`, which is the product face and
# the only consumer. `plumeFieldMinPressureRatio` is not enforced, and is
# kept as a statement about what is worth resolving rather than what is valid: a jet at a ratio of
# 1.02 solves correctly and carries a wave structure too weak to be interesting. Enforcing it as a
# floor would also refuse every overexpanded jet, which the march handles deliberately and with a
# measured approximation, taking the lip turn as an isentropic compression rather than the oblique
# shock it is. That approximation holds to 0.2 percent at a ratio of 0.6 and 0.8 percent at 0.4,
# below which `separationPressureRatio` refuses on the Summerfield criterion instead.
exitPlaneMinimumNodes = 5         # [-], nodes on the exit plane that count as a station
plumeFieldMinPressureRatio = 1.05
plumeFieldMaxPressureRatio = 2.0
plumeFieldMinExitMach = 1.5
plumeFieldMaxExitMach = 5.0
plumeFieldMaxWallAngle = np.radians(0.5)

#--------------------------------------------------------------------------------------------------------------------------#
# -- Elementary gas dynamics -- #
#--------------------------------------------------------------------------------------------------------------------------#

# The isentropic ratios, the Prandtl-Meyer function and the area-Mach relation live in
# gasDynamics.py and are imported above. They are re-exported from here because the plume block,
# the contour solver and the test suite all reach for them through this module.

def fullyExpandedDiameter(exitDiameter: float, exitMach: float, jetMach: float,
                          gamma: float) -> float:

    '''

    Equivalent fully expanded jet diameter (Tam and Tanna).

        d_j / d_e = [ (1 + (g-1)/2 Mj^2) / (1 + (g-1)/2 Me^2) ]^((g+1)/(4(g-1))) * (Me/Mj)^(1/2)

    This follows from mass conservation between the exit plane and the fully expanded state
    under isentropic flow, and reduces to d_j = d_e when Mj = Me. The shock cell correlation is
    written in terms of this diameter, not the geometric exit diameter; conflating the two is
    the largest single error available here.

    '''

    if exitMach <= 0.0 or jetMach <= 0.0:
        return exitDiameter
    numerator = 1.0 + 0.5 * (gamma - 1.0) * jetMach**2
    denominator = 1.0 + 0.5 * (gamma - 1.0) * exitMach**2
    exponent = (gamma + 1.0) / (4.0 * (gamma - 1.0))
    return float(exitDiameter * (numerator / denominator)**exponent
                 * np.sqrt(exitMach / jetMach))

def shockCellLength(jetDiameter: float, jetMach: float,
                    coefficient: float = prandtlCellCoefficient) -> float:

    '''

    Shock cell spacing, Prandtl's formula: lambda = C * d_j * sqrt(Mj^2 - 1).

    Both arguments must be the **fully expanded** jet values. This is a linearized,
    small-perturbation result: it predicts the first cell of a weakly imperfectly expanded jet
    well and does not capture the downstream shortening caused by viscous dissipation, so an
    average spacing taken from it runs long against experiment.

    Returns 0.0 for a subsonic jet, where no cell structure exists.

    '''

    if jetMach <= 1.0:
        return 0.0
    return float(coefficient * jetDiameter * np.sqrt(jetMach**2 - 1.0))

def machDiskLocation(throatDiameter: float, nozzlePressureRatio: float,
                     coefficient: float = machDiskLocationCoefficient) -> float:

    '''

    Axial distance from the nozzle exit plane to the Mach disk (Ashkenas and Sherman, 1966).

        x_M / D* = C * sqrt(P0 / Pa)

    Scaled on the **throat** diameter and the **chamber stagnation** pressure, not the exit
    values. Very weakly dependent on gamma.

    '''

    if nozzlePressureRatio <= 1.0:
        return 0.0
    return float(coefficient * throatDiameter * np.sqrt(nozzlePressureRatio))

def machDiskDiameter(exitDiameter: float, nozzlePressureRatio: float) -> float:

    '''

    Mach disk diameter from the logarithmic fit D_MD/D_e = 1.78 log10(NPR) - 0.98.

    Fitted for coflowing jets rather than still air, so this carries more uncertainty than the
    location correlation. Returns 0.0 below the pressure ratio at which the fit reaches zero,
    which is close to the measured onset threshold.

    '''

    if nozzlePressureRatio <= 1.0:
        return 0.0
    ratio = 1.78 * np.log10(nozzlePressureRatio) - 0.98
    return float(max(0.0, ratio) * exitDiameter)

def machReflectionOnset(exitMach: float, gamma: float) -> float:

    '''

    Exit-to-ambient pressure ratio Pe/Pa above which the first shock meets the axis in a Mach
    reflection, a Mach disk, rather than reflecting regularly.

    Linear in exit Mach number through the sonic onset, `machDiskOnsetPressureRatio` times the
    sonic pressure ratio p*/p0 of this gas, and the thresholds Smith and Richards simulated from
    Mach 2 to 7.2 (`machReflectionOnsetPressureRatio`). Past Mach 7.2 the last segment is extended.

    The simulations are at gamma = 5/3 and the sonic measurements in air. How the threshold moves
    with gamma is not measured. Smith and Richards' general fit, 0.44 (M^2 + 2/(gamma - 1)), raises
    it as gamma falls (to 12.8 at Mach 3.95 and gamma 1.15, against 7.3 here), so carrying the
    gamma = 5/3 values to a rocket exhaust errs toward reporting a Mach disk.

    A converging conical shock cannot strictly reflect regularly from the axis (Courant and
    Friedrichs). Below the onset the simulations and an Euler solution of the shipped plume
    (validation/openFoam/plume.md) both carry a disk too small to resolve, which is what regular
    means here.

    '''

    sonic = machDiskOnsetPressureRatio * (2.0 / (gamma + 1.0))**(gamma / (gamma - 1.0))
    mach = (1.0,) + machReflectionOnsetMach
    ratio = (sonic,) + machReflectionOnsetPressureRatio
    if exitMach <= mach[-1]:
        return float(np.interp(exitMach, mach, ratio))
    slope = (ratio[-1] - ratio[-2]) / (mach[-1] - mach[-2])
    return float(ratio[-1] + slope * (exitMach - mach[-1]))

def supersonicMachDiskLocation(exitDiameter: float, exitMach: float, exitPressureRatio: float,
                               gamma: float, coefficient: float = supersonicMachDiskCoefficient) -> float:

    '''

    Axial distance from the exit plane to the Mach disk behind a supersonic exit (Lewis and
    Carlson, 1964).

        x_M / D_e = C M_e sqrt(gamma Pe / Pa)

    Scaled on the **exit** diameter and the **exit** state. Measured on nozzles up to exit Mach 2.9
    (`supersonicMachDiskFittedMach`).

    '''

    if exitPressureRatio <= 0.0 or exitMach <= 0.0:
        return 0.0
    return float(coefficient * exitDiameter * exitMach * np.sqrt(gamma * exitPressureRatio))

def supersonicMachDiskDiameter(exitDiameter: float, exitPressureRatio: float, onsetRatio: float) -> float:

    '''

    Mach disk diameter behind a supersonic exit, from Smith and Richards' (2023) equation 6:

        D_MD / D_e = 0.6 sqrt(Pe/Pa - onset)

    zero at and below the onset ratio `machReflectionOnset` gives. Fitted to their simulations at
    gamma = 5/3, which they note overstate the disk at low Mach number.

    '''

    if exitPressureRatio <= onsetRatio:
        return 0.0
    return float(0.6 * np.sqrt(exitPressureRatio - onsetRatio) * exitDiameter)

def regularReflectionLocation(exitRadius: float, exitMach: float, exitPressureRatio: float) -> float:

    '''

    Axial distance from the exit plane to where the first shock reflects regularly from the axis,
    Smith and Richards' (2023) equation 8:

        x_R / R_e = sqrt(M_e^2 - 1) Pe / Pa

    At a ratio of one this is the lip's Mach line reaching the axis, which is where a weak
    disturbance from the lip of a matched jet would arrive. Their own fits to the regular
    reflections they simulated at Mach 4 and 8 scale as (Pe/Pa)^0.9 rather than linearly, and the
    simulations are uniform, parallel jets at gamma = 5/3.

    '''

    if exitMach <= 1.0 or exitPressureRatio <= 0.0:
        return 0.0
    return float(np.sqrt(exitMach**2 - 1.0) * exitPressureRatio * exitRadius)

def obliqueShockDeflection(mach: float, gamma: float, pressureRatio: float) -> float:

    '''

    Flow deflection angle [rad] through the oblique shock that raises static pressure by
    `pressureRatio`, for an overexpanded jet turning inward at the lip.

    The shock angle follows from the Rankine-Hugoniot normal-Mach relation
    P2/P1 = 1 + 2g/(g+1) (Mn^2 - 1), and the deflection from the theta-beta-M relation.
    Returns 0.0 when the required pressure rise exceeds what an attached oblique shock can
    deliver at this Mach number, which is the detachment condition.

    '''

    if mach <= 1.0 or pressureRatio <= 1.0:
        return 0.0

    # Normal Mach number the shock must have to produce the pressure rise.
    normalMachSquared = 1.0 + (pressureRatio - 1.0) * (gamma + 1.0) / (2.0 * gamma)
    if normalMachSquared > mach**2:
        # Required rise is beyond an attached oblique shock: the shock detaches.
        return 0.0

    shockAngle = np.arcsin(np.sqrt(normalMachSquared) / mach)
    numerator = 2.0 / np.tan(shockAngle) * (mach**2 * np.sin(shockAngle)**2 - 1.0)
    denominator = mach**2 * (gamma + np.cos(2.0 * shockAngle)) + 2.0
    return float(np.arctan(numerator / denominator))

def obliqueShockState(mach: float, gamma: float, pressureRatio: float) -> tuple:

    '''

    State behind the oblique shock that raises static pressure by `pressureRatio`.

    Returns (deflection [rad], downstream Mach [-], stagnation pressure ratio p02/p01 [-]).
    The stagnation ratio is the useful one for deciding whether a shock may be ignored: it is the
    entropy rise in disguise, it departs from one only at third order in shock strength, and it is
    what bounds an isentropic treatment of a weak shock.

    Returns (0.0, mach, 1.0) when the required pressure rise is beyond an attached oblique shock,
    which is the detachment condition, and for a pressure ratio at or below one.

    '''

    if mach <= 1.0 or pressureRatio <= 1.0:
        return 0.0, mach, 1.0

    normalMachSquared = 1.0 + (pressureRatio - 1.0) * (gamma + 1.0) / (2.0 * gamma)
    if normalMachSquared > mach**2:
        return 0.0, mach, 1.0

    shockAngle = np.arcsin(np.sqrt(normalMachSquared) / mach)
    deflection = obliqueShockDeflection(mach, gamma, pressureRatio)
    if deflection <= 0.0:
        return 0.0, mach, 1.0

    downstreamNormalSquared = (1.0 + 0.5 * (gamma - 1.0) * normalMachSquared)                               / (gamma * normalMachSquared - 0.5 * (gamma - 1.0))
    downstreamMach = np.sqrt(downstreamNormalSquared) / np.sin(shockAngle - deflection)

    stagnationRatio = ((gamma + 1.0) * normalMachSquared
                       / ((gamma - 1.0) * normalMachSquared + 2.0)) ** (gamma / (gamma - 1.0))                       * ((gamma + 1.0)
                         / (2.0 * gamma * normalMachSquared - (gamma - 1.0))) ** (1.0 / (gamma - 1.0))
    return float(deflection), float(downstreamMach), float(stagnationRatio)

#--------------------------------------------------------------------------------------------------------------------------#
# -- Plume structure -- #
#--------------------------------------------------------------------------------------------------------------------------#

@dataclass
class PlumeStructure:

    '''

    Correlation-based plume structure downstream of the nozzle exit plane.

    Every scalar here traces to a source in docs/references_plumeStructure_2026-09-04.md. The
    boundary curve interpolates between correlated quantities and is a shape assumption, stated
    as such in `notes`.

    '''

    jetType: str = 'ideallyExpanded'      # 'underexpanded' | 'overexpanded' | 'ideallyExpanded'
    ambientPressure: float = 0.0          # [Pa]

    # Lip state, used for the initial boundary inclination
    lipX: float = 0.0                     # [m]
    lipRadius: float = 0.0                # [m]
    lipMach: float = 0.0                  # [-]
    lipPressure: float = 0.0              # [Pa]
    lipWallAngle: float = 0.0             # [rad], nozzle wall divergence at the exit

    # Jet-scale state, used for the cell and Mach disk correlations. One-dimensional at the
    # geometric area ratio, in the gas the contour was solved in.
    exitMach: float = 0.0                 # [-], one-dimensional
    exitPressure: float = 0.0             # [Pa], one-dimensional
    exitDiameter: float = 0.0             # [m], geometric
    throatDiameter: float = 0.0           # [m]
    gamma: float = 0.0                    # [-]

    nozzlePressureRatio: float = 0.0      # [-], P0 / Pa
    exitPressureRatio: float = 0.0        # [-], Pe / Pa
    fullyExpandedMach: float = 0.0        # [-], Mj
    fullyExpandedDiameter: float = 0.0    # [m], Dj

    initialTurnAngle: float = 0.0         # [rad], positive outward
    shockCellLength: float = 0.0          # [m]
    boundaryAmplitudeLimited: bool = False  # boundary held off the axis by a radius floor
    cellLengthPack: float = 0.0           # [m], the same with Pack's coefficient
    machReflectionOnset: float = 0.0      # [-], Pe/Pa above which the first shock ends in a Mach disk
    machDiskPresent: bool = False
    machDiskX: float = 0.0                # [m], absolute axial position
    machDiskDiameter: float = 0.0         # [m]
    axisShockX: float = 0.0               # [m], where the first shock meets the axis: the Mach disk
                                          # when one forms, the regular reflection otherwise
    plumeLength: float = 0.0              # [m]

    boundaryX: np.ndarray = field(default_factory = lambda: np.array([]))   # [m]
    boundaryR: np.ndarray = field(default_factory = lambda: np.array([]))   # [m]
    cellX: np.ndarray = field(default_factory = lambda: np.array([]))       # [m]

    notes: list = field(default_factory = list)

@dataclass
class PlumeField:

    '''

    Solved plume interior, from the free-jet characteristic net downstream of the exit plane.

    Unlike `PlumeStructure`, which interpolates between correlated scalars, every node here is a
    solution of the characteristic equations and the boundary is a computed constant-pressure
    streamline rather than an assumed shape. That holds only inside the validity envelope; see
    `plumeFieldMinPressureRatio`. Outside it `solved` is False, the arrays are empty, and `notes`
    says why.

    '''

    solved: bool = False                  # whether the characteristics march was run
    trustworthy: bool = False             # whether it conserved mass well enough to be believed
    withinEnvelope: bool = False          # whether the operating point is inside the validated band
    seededFromMesh: bool = False          # exit plane taken from the contour solve, not assumed

    exitMach: float = 0.0                 # [-], at the lip
    exitPressureRatio: float = 0.0        # [-], Pe / Pa
    lipPressureRatio: float = float('nan')  # [-], static pressure at the lip of the marched exit station over Pa
    boundaryMach: float = 0.0             # [-], constant along the free boundary
    lipTurnAngle: float = 0.0             # [rad], Prandtl-Meyer turning at the lip, positive outward
    lipX: float = 0.0                     # [m]
    lipRadius: float = 0.0                # [m]

    shockCellLength: float = 0.0          # [m], axial period between boundary crests
    cellsResolved: int = 0                # [-], complete cells the march carried
    solvedTo: float = 0.0                 # [m], axial station the march reached
    stop: str = ''                        # why the march ended
    massDriftWorst: float = float('nan')  # [%], flux departure from the exit plane
    machDiskPresent: bool = False
    machDiskX: float = 0.0                # [m]
    machDiskDiameter: float = 0.0         # [m]

    gridShape: tuple = ()                 # (stations, points) when the nodes form a grid
    nodeX: np.ndarray = field(default_factory = lambda: np.array([]))        # [m]
    nodeR: np.ndarray = field(default_factory = lambda: np.array([]))        # [m]
    nodeMach: np.ndarray = field(default_factory = lambda: np.array([]))     # [-]
    nodePressure: np.ndarray = field(default_factory = lambda: np.array([]))  # [Pa]
    nodeFlowAngle: np.ndarray = field(default_factory = lambda: np.array([]))  # [rad]

    boundaryX: np.ndarray = field(default_factory = lambda: np.array([]))    # [m]
    boundaryR: np.ndarray = field(default_factory = lambda: np.array([]))    # [m]
    shockX: np.ndarray = field(default_factory = lambda: np.array([]))       # [m]
    shockR: np.ndarray = field(default_factory = lambda: np.array([]))       # [m]

    notes: list = field(default_factory = list)

def _exitWallAngle(x: np.ndarray, r: np.ndarray) -> float:

    '''

    Nozzle wall divergence angle at the exit [rad], from the slope of the last contour segment.
    Love et al. identify this as a primary variable for the boundary inclination, so it is read
    from the geometry rather than assumed zero.

    '''

    if x.size < 3:
        return 0.0
    span = max(2, x.size // 50)
    deltaX = float(x[-1] - x[-1 - span])
    deltaR = float(r[-1] - r[-1 - span])
    if deltaX <= 0.0:
        return 0.0
    return float(np.arctan2(deltaR, deltaX))

#--------------------------------------------------------------------------------------------------------------------------#
# -- Characteristic unit process and the exit plane -- #
#--------------------------------------------------------------------------------------------------------------------------#

# Inside the nozzle the outer boundary is a wall and the contour prescribes the flow angle. Past
# the lip it is a free streamline at ambient pressure, the flow angle falls out of the solution,
# and nothing else about the problem changes. So the plume is the same march under one different
# boundary condition, which is how the production codes treat it: RAMP2 computes the engine
# interior and the plume expansion in a single characteristics solution. That march, with its
# boundary, axis and shock points, is `solvePlumeMarch` in experimental/plumeMarch.py; the
# product's interior is the station march in stationMarch.py, which works in the flow and point
# below and starts from `plumeExitLine`.
#
# The interior point carries the same compatibility relations as `axisymmetricMethodOfCharacteristics`
# inside `truncatedIdealContour`, in the same velocity formulation and the same sign convention:
# r is positive above the center line and the flow angle is positive turning away from it. It is
# written at module scope because the nozzle version is a closure over the contour solver and
# cannot be called from outside it. `testPlumeMarch` checks the interior point against the nozzle
# solver directly, so the two cannot drift apart silently.
#
# Compatibility relations, first family (left running, C+) and second family (right running, C-):
#
#     dtheta = +cot(mu)/V dV - [sin(theta) sin(mu) / sin(theta + mu)] dr / r      (C+)
#     dtheta = -cot(mu)/V dV + [sin(theta) sin(mu) / sin(theta - mu)] dr / r      (C-)

class PlumeFlow:

    '''

    Stagnation state and the gas properties the plume march works in.

    Velocity rather than a velocity ratio, to match the nozzle solver, so that a point handed
    over at the exit plane needs no conversion.

    '''

    def __init__(self, gamma: float, gasConstant: float, stagnationTemperature: float,
                 stagnationPressure: float):
        self.gamma = gamma
        self.gasConstant = gasConstant
        self.stagnationTemperature = stagnationTemperature
        self.stagnationPressure = stagnationPressure
        # Limiting velocity, reached if the flow expanded to zero static temperature.
        self.maxVelocity = math.sqrt(2.0 * gamma * gasConstant * stagnationTemperature
                                   / (gamma - 1.0))

    def velocity(self, mach: float) -> float:
        '''Local velocity [m/s] at a Mach number.'''
        temperature = self.stagnationTemperature / (1.0 + 0.5 * (self.gamma - 1.0) * mach ** 2)
        return math.sqrt(self.gamma * self.gasConstant * temperature) * mach

    def machFromVelocity(self, velocity: float) -> float:
        '''
        Inverse of `velocity`, as the nozzle solver writes it.

        A diverging predictor-corrector step can hand this a velocity past the limiting one or a
        negative one, neither of which is a state. Both return NaN so the caller rejects the point
        rather than taking the square root of a negative number.
        '''
        ratio = velocity / self.maxVelocity
        if not math.isfinite(ratio) or ratio <= 0.0 or ratio >= 1.0:
            return math.nan
        return math.sqrt((2.0 / (self.gamma - 1.0)) * (ratio ** 2 / (1.0 - ratio ** 2)))

    def machFromStaticPressure(self, pressure: float) -> float:
        '''Mach number of an isentropic expansion from the stagnation state to this pressure.'''
        return machFromPressureRatio(self.stagnationPressure / pressure, self.gamma)

    def staticPressure(self, mach: float) -> float:
        '''Static pressure [Pa] at a Mach number.'''
        return self.stagnationPressure \
               * (1.0 + 0.5 * (self.gamma - 1.0) * mach ** 2) ** (-self.gamma / (self.gamma - 1.0))

    def density(self, mach: float) -> float:
        '''Static density [kg/m^3] at a Mach number.'''
        temperature = self.stagnationTemperature / (1.0 + 0.5 * (self.gamma - 1.0) * mach ** 2)
        return self.staticPressure(mach) / (self.gasConstant * temperature)

class PlumePoint:

    '''One node of the plume march. Mach number is the state; velocity and Mach angle follow.'''

    __slots__ = ('x', 'r', 'mach', 'flowAngle', 'machAngle', 'velocity', 'kind')

    def __init__(self, x: float, r: float, mach: float, flowAngle: float, flow: PlumeFlow,
                 kind: str = 'interior'):
        self.x, self.r, self.mach, self.flowAngle = x, r, mach, flowAngle
        self.machAngle = math.asin(1.0 / mach)
        self.velocity = flow.velocity(mach)
        self.kind = kind

    def __repr__(self):
        return (f'PlumePoint({self.kind} x={self.x:.5f} r={self.r:.5f} '
                f'M={self.mach:.4f} th={math.degrees(self.flowAngle):.3f})')

def _leftRunningTerm(point: PlumePoint) -> float:
    '''Axisymmetric source coefficient on a first-family characteristic.'''
    return (math.sin(point.flowAngle) * math.sin(point.machAngle)
            / math.sin(point.flowAngle + point.machAngle))

def _rightRunningTerm(point: PlumePoint) -> float:
    '''Axisymmetric source coefficient on a second-family characteristic.'''
    denominator = math.sin(point.flowAngle - point.machAngle)
    if abs(denominator) < 1e-14:
        return 0.0
    return math.sin(point.flowAngle) * math.sin(point.machAngle) / denominator

def _reciprocalVelocitySlope(point: PlumePoint) -> float:
    '''cot(mu) / V, the coefficient on dV in both compatibility relations.'''
    return (1.0 / math.tan(point.machAngle)) / point.velocity

def plumeInteriorPoint(flow: PlumeFlow, first: PlumePoint, second: PlumePoint,
                       tolerance: float = 1e-8, maxIterations: int = 20) -> PlumePoint:

    '''

    Interior point from a first-family point below it and a second-family point above it.

    Same relations as the nozzle solver, iterated on averaged properties until the intersection
    stops moving. `first` carries the left-running characteristic and sits nearer the axis;
    `second` carries the right-running one and sits nearer the boundary.

    Returns None when the characteristics do not cross ahead of both parents.

    '''
    leftAngle = first.flowAngle + first.machAngle
    rightAngle = second.flowAngle - second.machAngle
    workingMach, workingAngle, workingR = None, None, None
    xIntersection = None

    for _ in range(maxIterations):
        slopeLeft, slopeRight = math.tan(leftAngle), math.tan(rightAngle)
        if abs(slopeLeft - slopeRight) < 1e-14:
            return None
        previousX = xIntersection
        xIntersection = (second.r - first.r - second.x * slopeRight + first.x * slopeLeft) \
                        / (slopeLeft - slopeRight)
        rIntersection = first.r + (xIntersection - first.x) * slopeLeft
        if rIntersection < 0.0:
            return None

        leftTerm, rightTerm = _leftRunningTerm(first), _rightRunningTerm(second)
        slopeOne, slopeTwo = _reciprocalVelocitySlope(first), _reciprocalVelocitySlope(second)
        if first.r <= 0.0 or second.r <= 0.0:
            return None

        velocity = (1.0 / (slopeOne + slopeTwo)) \
                   * (first.velocity * slopeOne + second.velocity * slopeTwo
                      + (leftTerm / first.r) * (rIntersection - first.r)
                      + (rightTerm / second.r) * (rIntersection - second.r)
                      + second.flowAngle - first.flowAngle)
        mach = flow.machFromVelocity(velocity)
        if not math.isfinite(mach) or mach <= 1.0:
            return None

        fromFirst = first.flowAngle + slopeOne * (velocity - first.velocity) \
                    - (leftTerm / first.r) * (rIntersection - first.r)
        fromSecond = second.flowAngle - slopeTwo * (velocity - second.velocity) \
                     + (rightTerm / second.r) * (rIntersection - second.r)
        flowAngle = 0.5 * (fromFirst + fromSecond)

        workingMach, workingAngle, workingR = mach, flowAngle, rIntersection
        if previousX is not None and abs(xIntersection - previousX) \
                <= tolerance * max(abs(xIntersection), 1e-12):
            break

        # Second order: advance on the mean of the parent and the new estimate.
        machAngle = math.asin(1.0 / mach)
        leftAngle = 0.5 * ((first.flowAngle + first.machAngle) + (flowAngle + machAngle))
        rightAngle = 0.5 * ((second.flowAngle - second.machAngle) + (flowAngle - machAngle))

    # The radius has to come from the pass that produced the abscissa. Recomputing it here from
    # `leftAngle` would use the slope the loop has already advanced for the next pass.
    if workingMach is None or workingR is None:
        return None
    if xIntersection < max(first.x, second.x) - 1e-9 or workingR < 0.0:
        return None
    return PlumePoint(xIntersection, workingR, workingMach, workingAngle, flow, 'interior')

def _crossingsAlongRows(x, r, angle, mach, exitX):

    '''Where each row of a mesh block crosses the exit plane, and the state it carries there.'''

    found = []
    for index in range(x.shape[0]):
        usable = (np.isfinite(x[index]) & np.isfinite(r[index])
                  & np.isfinite(angle[index]) & np.isfinite(mach[index]))
        if usable.sum() < 2:
            continue
        rowX = x[index][usable]
        order = np.argsort(rowX)
        rowX = rowX[order]
        if rowX[0] > exitX or rowX[-1] < exitX:
            continue
        rowR = r[index][usable][order]
        rowAngle = angle[index][usable][order]
        rowMach = mach[index][usable][order]
        advancing = np.concatenate(([True], np.diff(rowX) > 0.0))
        if advancing.sum() < 2:
            continue
        rowX, rowR = rowX[advancing], rowR[advancing]
        rowAngle, rowMach = rowAngle[advancing], rowMach[advancing]
        found.append((float(np.interp(exitX, rowX, rowR)),
                      float(np.interp(exitX, rowX, rowAngle)),
                      float(np.interp(exitX, rowX, rowMach))))

    return found

def _exitPlaneCrossings(seed: dict, scale: float, exitX: float):

    '''

    The state on the exit plane, taken where each mesh characteristic actually crosses it.

    The mesh is stored as structured blocks whose rows march downstream, so a row that spans the
    exit abscissa crosses it once and the state there follows by interpolating along that row. That
    is a point on the plane rather than a point near it.

    Gathering every node within a tolerance of the exit abscissa instead, and then sorting the
    cloud by radius, is what this replaces. None of the nodes it collected lay on the plane: on the
    shipped nozzle all forty spanned 31 mm of axial distance about an exit at 800 mm, and the flow
    is still expanding across that distance. Sorting them by radius alone mapped an axial variation
    onto the radial coordinate, so walking outward alternately sampled upstream and downstream
    nodes. The profile it produced sawtoothed by 0.4 degrees in flow angle near the lip, against a
    Prandtl-Meyer turn of 0.62 degrees for the same nozzle near its design point, and it was not
    monotone in either Mach number or flow angle. A truncated ideal contour leaves neither.

    Returns radius, flow angle and Mach number, ascending in radius, or None.

    '''

    # A node is on the plane or it is not. The tolerance is rounding, not a band: the defect this
    # replaces came from treating 2 percent of the nozzle length as "on the exit plane".
    onThePlane = 1e-9 * max(1.0, abs(exitX))

    found = []
    for xBlock, rBlock, angleBlock, machBlock in zip(seed['xMesh'], seed['rMesh'],
                                                     seed['flowAngleMesh'], seed['machMesh']):
        x = np.asarray(xBlock, dtype = float) * scale
        r = np.asarray(rBlock, dtype = float) * scale
        angle = np.asarray(angleBlock, dtype = float)
        mach = np.asarray(machBlock, dtype = float)
        if r.shape != x.shape or angle.shape != x.shape or mach.shape != x.shape:
            continue

        # A block that already lies in the exit plane needs no interpolation, which is how a
        # solver that hands over its exit station directly presents it. It has to be a station
        # rather than a coincidence: a single node landing on the plane is not a profile, and
        # taking it in place of the block's crossings throws the block away. A thrust-optimized
        # parabola puts exactly one node there and has 44 crossings behind it.
        exact = (np.isfinite(x) & np.isfinite(r) & np.isfinite(angle) & np.isfinite(mach)
                 & (np.abs(x - exitX) <= onThePlane))
        if exact.sum() >= exitPlaneMinimumNodes:
            found.extend(zip(r[exact].ravel(), angle[exact].ravel(), mach[exact].ravel()))
            continue

        if x.ndim != 2:
            continue
        rows = _crossingsAlongRows(x, r, angle, mach, exitX)
        # A mesh stored the other way round has its characteristics down the columns.
        found.extend(rows if rows else _crossingsAlongRows(x.T, r.T, angle.T, mach.T, exitX))

    usable = [row for row in found if math.isfinite(row[0]) and row[2] > 1.0]
    if len(usable) < 5:
        return None

    usable.sort(key = lambda row: row[0])
    radii = np.array([row[0] for row in usable])
    angles = np.array([row[1] for row in usable])
    machs = np.array([row[2] for row in usable])

    advancing = np.concatenate(([True], np.diff(radii) > 0.0))

    return radii[advancing], angles[advancing], machs[advancing]

def _exitPlaneProfile(seed: dict):

    '''

    The contour's own exit-plane profile from the seed, ascending in radius, or None.

    Returns radius [m], flow angle [rad] and Mach number [-], the same arrays
    `_exitPlaneCrossings` returns, when the seed carries a finite, supersonic profile of at least
    `exitPlaneMinimumNodes` stations.

    '''

    values = [seed.get(key) for key in ('exitPlaneRadius', 'exitPlaneFlowAngle', 'exitPlaneMach')]
    if any(array is None for array in values):
        return None
    radii, angles, machs = [np.asarray(array, dtype = float) for array in values]
    usable = np.isfinite(radii) & np.isfinite(angles) & np.isfinite(machs) & (machs > 1.0) & (radii >= 0.0)
    if usable.sum() < exitPlaneMinimumNodes:
        return None

    order = np.argsort(radii[usable])
    radii, angles, machs = radii[usable][order], angles[usable][order], machs[usable][order]
    advancing = np.concatenate(([True], np.diff(radii) > 0.0))

    return radii[advancing], angles[advancing], machs[advancing]

def plumeExitLine(flow: PlumeFlow, seed: dict, numPoints: int = 120) -> list:

    '''

    The nozzle exit plane as a data line for the plume march, ordered lip to axis.

    This is the handover. The contour solve already knows the flow across the exit plane, so the
    plume starts from it rather than from an assumption about it. Coordinates stay dimensional and
    in the nozzle's own frame, so nothing is scaled on the way across.

    The line is the contour's own exit-plane profile when it carries one: the plane its thrust
    and mass flow are integrated over, from the wall to the axis, so the plume carries the mass
    the nozzle reports. Without one it is read from where the mesh's characteristics cross the
    plane, which stops at the outermost crossing, short of the wall, and leaves out the mass
    between that crossing and the wall.

    Returns None when the contour carries no characteristic mesh, which is the conical case.

    '''
    required = ('scalingFactor', 'exitX', 'exitRadius', 'xMesh', 'rMesh',
                'flowAngleMesh', 'machMesh')
    if any(seed.get(key) is None for key in required):
        return None
    scale, exitX, exitRadius = seed['scalingFactor'], seed['exitX'], seed['exitRadius']
    if not scale or not exitRadius:
        return None

    crossings = _exitPlaneProfile(seed) or _exitPlaneCrossings(seed, scale, exitX)
    if crossings is None:
        return None
    radii, angles, machs = crossings

    sampled = np.linspace(0.0, radii.max(), numPoints)
    angleAt = np.interp(sampled, radii, angles)
    machAt = np.interp(sampled, radii, machs)

    # Lip first, axis last, matching the order the march consumes start points in.
    line = [PlumePoint(exitX, radius, mach, abs(angle), flow, 'exit')
            for radius, angle, mach in zip(sampled[::-1], angleAt[::-1], machAt[::-1])
            if mach > 1.0]
    if len(line) < 5:
        return None
    line[-1] = PlumePoint(exitX, 0.0, line[-1].mach, 0.0, flow, 'exit')
    return line

@dataclass
class PlumeContour:

    '''

    The nozzle a plume is seeded from.

    The march past the lip continues the characteristics net the nozzle solve produced, so it
    needs that net, the wall it was solved against, and the gas it was solved in. Nothing else
    about the nozzle is relevant, which is why this is nineteen fields rather than a Nozzle. The
    thermochemistry is not among them: the plume is solved and correlated in the gas the contour
    was solved in, and its exit state follows from the contour's area ratio in that gas.

    One field is not an input in the ordinary sense. `nozzlePlumeStructure` carries a structure
    already solved for this contour, which the field solve reuses when the ambient matches.

    Every field starts empty. A solve reports what it could not do rather than assuming a value.

    '''

    allFlowAngles:                   Any = None
    allMachNumbers:                  Any = None
    allRPoints:                      Any = None
    allXPoints:                      Any = None
    chamberGamma:                    Any = None
    chamberPressure:                 Any = None
    chamberRGasConstant:             Any = None
    chamberStagnationTemperature:    Any = None
    exitPlaneFlowAngle:              Any = None
    exitPlaneMach:                   Any = None
    exitPlaneRadius:                 Any = None
    limitingCharacteristicR:         Any = None
    limitingCharacteristicX:         Any = None
    nozzleNearWallMachNumber:        Any = None
    nozzleNearWallPressure:          Any = None
    nozzlePlumeStructure:            Any = None
    nozzleScalingFactor:             Any = None
    rNozzleWall:                     Any = None
    xNozzleWall:                     Any = None

# Every absolute pressure a PlumeContour carries. A power level scales all of them together or
# none of them: scaling one leaves the contour describing two different engines at once.
contourPressureFields = ('chamberPressure', 'nozzleNearWallPressure')

def throttledContour(contour, throttleFraction: float):

    '''

    The same nozzle at a different power level.

    Throttling a fixed-geometry engine scales the pressure field and leaves the geometry and the
    Mach field alone: the area ratio sets the exit Mach number, and at a frozen ratio of specific
    heats every static pressure in the nozzle keeps its ratio to the chamber. So a power level is
    a multiplier on `contourPressureFields` and nothing else.

    **Scaling only `chamberPressure` is the trap this function exists to close.**
    `solvePlumeStructure` takes its exit pressure and nozzle pressure ratio from the chamber, but
    its lip pressure, which sets the lip turn and the overexpanded lip shock, from
    `nozzleNearWallPressure`. A contour with one scaled and the other not turns the lip of the
    rated engine in the jet of the throttled one.

    The gas is left alone. The plume is solved in the contour's chamber gas, which does not move
    at a frozen gas state; a model that re-runs the thermochemistry per power level has to replace
    the contour's gas rather than scale it.

    The returned contour carries no `nozzlePlumeStructure`. The one on the input was solved at the
    input's pressures and would be silently reused by a field solve at a matching ambient.

    Parameters:
    -----------
    contour : PlumeContour
        The nozzle at its rated power level.
    throttleFraction : float
        Chamber pressure as a fraction of its rated value. Values above 1 are allowed: engines are
        rated below the power they can reach, and CECE ran to 104 percent.

    Returns:
    --------
    PlumeContour
        A new contour. The input is not modified.

    Raises:
    -------
    InvalidInputError
        If the fraction is not a positive, finite number.

    '''

    fraction = float(throttleFraction)
    if not math.isfinite(fraction) or fraction <= 0.0:
        raise InvalidInputError(
            f'A throttle fraction has to be a positive, finite number, not {throttleFraction!r}. '
            f'It is the chamber pressure as a fraction of its rated value, so 0.2 is twenty '
            f'percent power and 1.0 is rated power.',
            parameterName = 'throttleFraction', value = throttleFraction,
            validRange = 'greater than 0')

    # A shallow copy rather than dataclasses.replace, because the field solve is duck typed on
    # the contour and is exercised against stand-ins that are not PlumeContour. Nothing is
    # mutated in place: each scaled pressure is a new object assigned onto the copy.
    throttled = copy.copy(contour)
    for name in contourPressureFields:
        value = getattr(contour, name, None)
        if value is None:
            continue
        setattr(throttled, name, np.asarray(value, dtype = float)*fraction
                                 if np.ndim(value) else float(value)*fraction)
    throttled.nozzlePlumeStructure = None

    return throttled

def solvePlumeStructure(contour, ambientPressure: float, plumeLength: float = None,
                   numBoundaryPoints: int = 400):

    '''

    Correlation-based structure of the exhaust plume at a given ambient pressure.

    Places the jet boundary, the shock cell spacing and the Mach disk from published
    correlations, each traceable to docs/references_plumeStructure_2026-09-04.md. The
    interior of the plume is deliberately not solved: no correlation in the literature
    yields an interior flowfield, and closed-form expressions that appear to are drawing a
    picture rather than solving a flow.

    Extending the method of characteristics past the exit plane is what would give a real
    interior, and everything that solve needs is already on this object; see
    plumeCharacteristicSeed() for the handover.

    Parameters:
    -----------
    ambientPressure : float
        Ambient static pressure [Pa]
    plumeLength : float, optional
        Axial extent to model [m]. Defaults to the larger of ten fully expanded jet
        diameters and two Mach disk distances.
    numBoundaryPoints : int, optional
        Resolution of the boundary curve

    Returns:
    --------
    plume.PlumeStructure : correlated structure, or None when the contour is unavailable.
        Read `.notes` before using the numbers: it carries the separation and Mach-disk
        onset caveats, and the spread between the Prandtl and Pack cell coefficients.

    Examples:
    ---------
    >>> nozzle.generateNozzle(configPath = 'case.json')
    >>> structure = nozzle.plumeStructure(ambientPressure = 101325.0)
    >>> structure.jetType
    'overexpanded'

    '''

    x = np.asarray(getattr(contour, 'xNozzleWall', []), dtype = float)
    r = np.asarray(getattr(contour, 'rNozzleWall', []), dtype = float)
    if x.size == 0 or r.size != x.size or ambientPressure <= 0.0:
        return None

    structure = PlumeStructure()
    structure.ambientPressure = float(ambientPressure)
    structure.notes = []

    # -- Gas properties -- #
    # The gas the nozzle's characteristics were solved in, which is also the gas the station march
    # continues them in. The lip state below and the area ratio are that gas's, so a correlation
    # evaluated at any other ratio of specific heats reads them inconsistently: at CEA's exit
    # value of 1.257 against the shipped nozzle's 1.1475 it opens the lip turn by 2.8 degrees.
    gamma = float(getattr(contour, 'chamberGamma', 0.0) or 0.0)
    if not 1.01 < gamma < 1.99:
        return None
    structure.gamma = gamma

    # -- Lip state: local wall conditions at the last contour point -- #
    structure.lipX = float(x[-1])
    structure.lipRadius = float(r[-1])
    structure.lipWallAngle = _exitWallAngle(x, r)
    nearWallMach = np.asarray(getattr(contour, 'nozzleNearWallMachNumber', []), dtype = float)
    nearWallPressure = np.asarray(getattr(contour, 'nozzleNearWallPressure', []), dtype = float)
    structure.lipMach = float(nearWallMach[-1]) if nearWallMach.size else 0.0
    structure.lipPressure = float(nearWallPressure[-1]) if nearWallPressure.size else 0.0

    # -- Jet-scale state: one-dimensional exit and throat -- #
    # The throat is the contour's scaling length, the throat radius in meters. The smallest radius
    # of the resampled wall only approaches it: on the shipped nozzle's 100 points it sits 0.6
    # percent wide, which reads the area ratio as 39.5 against the 40 the contour was cut at.
    scalingFactor = float(getattr(contour, 'nozzleScalingFactor', 0.0) or 0.0)
    structure.throatDiameter = float(2.0 * scalingFactor) if scalingFactor > 0.0 else float(2.0 * np.min(r))
    structure.exitDiameter = float(2.0 * r[-1])

    # The exit state is the one-dimensional one at that area ratio in the contour's gas. The
    # thermochemistry's equilibrium exit state belongs to a different gas: on the shipped nozzle it
    # reads Mach 4.223 and 13993 Pa against 3.954 and 17699 Pa here.
    chamberPressure = float(getattr(contour, 'chamberPressure', 0.0) or 0.0)
    if chamberPressure <= 0.0 or structure.throatDiameter <= 0.0:
        return None
    structure.exitMach = machFromAreaRatio((structure.exitDiameter / structure.throatDiameter)**2, gamma)
    structure.exitPressure = float(chamberPressure * (1.0 + 0.5 * (gamma - 1.0) * structure.exitMach**2)
                                   ** (-gamma / (gamma - 1.0)))

    structure.nozzlePressureRatio = chamberPressure / ambientPressure
    structure.exitPressureRatio = structure.exitPressure / ambientPressure

    # -- Regime -- #
    if structure.exitPressureRatio > 1.05:
        structure.jetType = 'underexpanded'
    elif structure.exitPressureRatio < 0.95:
        structure.jetType = 'overexpanded'
    else:
        structure.jetType = 'ideallyExpanded'

    if structure.exitPressureRatio < separationPressureRatio:
        structure.notes.append(
            f'Exit-to-ambient pressure ratio {structure.exitPressureRatio:.2f} is below the '
            f'Summerfield separation criterion of {separationPressureRatio:.2f}: the jet is '
            f'very likely separated internally at this altitude. Every correlation here assumes '
            f'flow attached at the lip, so the structure below is not descriptive of the real jet.')

    # -- Fully expanded jet -- #
    # Tam and Tanna's diameter is mass conservation between the exit and the fully expanded jet,
    # so the exit Mach number it reads has to be the one the area ratio gives in the same gas;
    # with it the diameter reduces to the throat's times sqrt(A(Mj) / A*). The thermochemistry's
    # equilibrium exit Mach number belongs to a different area ratio in the contour's gas and
    # would shrink the shipped nozzle's jet from 1.074 m to 0.852 m.
    structure.fullyExpandedMach = machFromPressureRatio(structure.nozzlePressureRatio, gamma)
    structure.fullyExpandedDiameter = fullyExpandedDiameter(
        structure.exitDiameter, structure.exitMach, structure.fullyExpandedMach, gamma)

    # -- Shock cell spacing -- #
    structure.shockCellLength = shockCellLength(
        structure.fullyExpandedDiameter, structure.fullyExpandedMach, prandtlCellCoefficient)
    structure.cellLengthPack = shockCellLength(
        structure.fullyExpandedDiameter, structure.fullyExpandedMach, packCellCoefficient)

    # -- First shock on the axis: Mach disk or regular reflection -- #
    # Behind a supersonic exit the switch is the exit pressure ratio against a threshold that rises
    # with exit Mach number, not the nozzle pressure ratio a sonic exit is judged on. Every one of
    # these is an underexpanded-jet result. An overexpanded jet's near field is a lip shock train;
    # a Mach reflection can still occur there but not at a position these correlations predict.
    structure.machReflectionOnset = machReflectionOnset(structure.exitMach, gamma)
    if structure.jetType == 'overexpanded':
        structure.notes.append(
            'The jet is overexpanded, so neither a Mach disk nor a regular reflection point is '
            'reported: the correlations for both are underexpanded-jet results. A Mach reflection '
            'may still form in the lip shock train, but locating it needs a shock-capturing solution.')
    else:
        structure.machDiskPresent = structure.exitPressureRatio > structure.machReflectionOnset
        source = (f'Smith and Richards\' simulations put the onset behind a Mach '
                  f'{structure.exitMach:.2f} exit at a ratio of {structure.machReflectionOnset:.2f}. '
                  f'They ran at gamma = 5/3 and their general fit raises the onset as gamma falls, '
                  f'so treat the switch as soft.')
        if structure.machDiskPresent:
            structure.machDiskX = structure.lipX + supersonicMachDiskLocation(
                structure.exitDiameter, structure.exitMach, structure.exitPressureRatio, gamma)
            structure.machDiskDiameter = supersonicMachDiskDiameter(
                structure.exitDiameter, structure.exitPressureRatio, structure.machReflectionOnset)
            structure.axisShockX = structure.machDiskX
            structure.notes.append(
                f'Pe/Pa {structure.exitPressureRatio:.2f} is above the Mach disk onset, so the first '
                f'cell ends in a Mach disk, placed by Lewis and Carlson. {source}')
            if structure.exitMach > supersonicMachDiskFittedMach:
                structure.notes.append(
                    f'Lewis and Carlson fitted exit Mach numbers up to {supersonicMachDiskFittedMach:.1f}; '
                    f'at {structure.exitMach:.2f} the Mach disk position is an extrapolation.')
        else:
            structure.axisShockX = structure.lipX + regularReflectionLocation(
                structure.lipRadius, structure.exitMach, structure.exitPressureRatio)
            structure.notes.append(
                f'Pe/Pa {structure.exitPressureRatio:.2f} is below the Mach disk onset, so the first '
                f'shock reflects regularly from the axis, placed by Smith and Richards\' equation 8. '
                f'{source}')

    # -- Initial boundary turning at the lip -- #
    if structure.jetType == 'underexpanded':
        # The lip flow turns outward through a Prandtl-Meyer fan from the local wall Mach number
        # to the fully expanded Mach number, on top of the wall divergence already present.
        turning = (prandtlMeyerAngle(structure.fullyExpandedMach, gamma)
                   - prandtlMeyerAngle(structure.lipMach, gamma))
        structure.initialTurnAngle = structure.lipWallAngle + turning
    elif structure.jetType == 'overexpanded':
        # An oblique shock at the lip raises static pressure to ambient and turns the flow in.
        requiredRise = ambientPressure / structure.lipPressure if structure.lipPressure > 0 else 1.0
        deflection = obliqueShockDeflection(structure.lipMach, gamma, requiredRise)
        if deflection == 0.0 and requiredRise > 1.0:
            structure.notes.append(
                'The pressure rise needed at the lip exceeds what an attached oblique shock can '
                'deliver at this exit Mach number, so the lip shock is detached. The initial '
                'boundary angle below is the wall angle only.')
        structure.initialTurnAngle = structure.lipWallAngle - deflection
    else:
        structure.initialTurnAngle = structure.lipWallAngle

    # -- Axial extent -- #
    if plumeLength is None:
        plumeLength = max(10.0 * max(structure.fullyExpandedDiameter, structure.exitDiameter),
                          2.0 * (structure.axisShockX - structure.lipX))
    structure.plumeLength = float(plumeLength)

    # -- Boundary curve -- #
    # The cell length is a correlation; the shape between its ends is an assumption. Tam's
    # shock-cell model treats the cells as a disturbance of the fully expanded jet, the jet the
    # flow would be with its pressure matched to ambient, so the boundary is drawn oscillating
    # about that jet's radius: it leaves the lip, swells to its widest at half a cell, and returns
    # toward the lip radius at the first neck, every `shockCellLength`. It is not a computed
    # streamline; the station march gives one near the lip.
    #
    # The shape does not reproduce `initialTurnAngle`. The real boundary turns through the lip's
    # Prandtl-Meyer fan and bends back within a fraction of a cell, which no sinusoid of the cell
    # length can follow: anchored to the turn angle, one about the fully expanded radius doubles
    # the swell. On the shipped nozzle at 5 kPa this shape puts the widest radius 1 percent and
    # the first neck 13 percent from an Euler solution (validation/openFoam/plume.md), where a
    # sinusoid about the lip radius anchored to the turn angle needs an amplitude 1.7 times the
    # lip radius and crosses the axis.
    axial = np.linspace(0.0, structure.plumeLength, numBoundaryPoints)
    cellLength = structure.shockCellLength
    jetRadius = 0.5 * structure.fullyExpandedDiameter
    if cellLength > 0.0 and jetRadius > 0.0:

        # Cells decay downstream through turbulent dissipation. The decay length is an
        # assumption, not a correlation; it is set to four cells so the pattern fades over the
        # distance shock-cell noise measurements typically still resolve it.
        decay = np.exp(-axial / (4.0 * cellLength))
        radius = jetRadius + (structure.lipRadius - jetRadius) * np.cos(2.0 * np.pi * axial / cellLength) * decay
        structure.cellX = structure.lipX + np.arange(
            0.0, structure.plumeLength + cellLength, cellLength)

        # A strongly overexpanded jet has a fully expanded radius under half the lip's, and the
        # contraction would carry the boundary through the axis. The floor holds it off; where it
        # binds, `boundaryAmplitudeLimited` records it.
        floor = 0.05 * structure.lipRadius
        structure.boundaryAmplitudeLimited = bool(np.any(radius < floor))
        radius = np.maximum(radius, floor)
    else:
        radius = np.full(axial.shape, structure.lipRadius)
        structure.cellX = np.array([])

    structure.boundaryX = structure.lipX + axial
    structure.boundaryR = radius

    if structure.boundaryAmplitudeLimited:
        structure.notes.append(
            'Boundary radius capped at 5 percent of the lip radius where the contraction toward '
            'the fully expanded jet would carry it through the axis. The jet is strongly '
            'overexpanded; use the drawn boundary for cell spacing, not for width.')

    structure.notes.append(
        'Boundary, cell spacing and the first axis shock are correlations (Prandtl 1904 / Pack, '
        'Tam and Tanna, Lewis and Carlson 1964, Smith and Richards 2023); the interior of the '
        'plume is not solved. Cell '
        f'spacing with Pack\'s coefficient would be {structure.cellLengthPack:.3f} m against '
        f'{structure.shockCellLength:.3f} m with Prandtl\'s, which is a fair measure of the '
        'uncertainty.')

    return structure

def _lastOrZero(values) -> float:

    '''Last element of an array, or zero when there is nothing there.'''

    if values is None or len(values) == 0:
        return 0.0

    return float(values[-1])

def plumeCharacteristicSeed(contour) -> dict:

    '''

    The exit-plane state a method-of-characteristics march into the plume would start from.

    This is the handover between the correlated plume structure above and a real interior
    solution. The contour solver already leaves everything needed on this object; this
    method gathers it so the extension does not have to rediscover which attribute holds
    what.

    What a plume march changes relative to the nozzle march:

      Boundary condition   Inside the nozzle the outer boundary is a wall, so the flow angle
                           is prescribed by the contour. In the plume it is a free
                           constant-pressure boundary: static pressure equals ambient and
                           the boundary streamline angle falls out of the solution. The
                           initial turning at the lip is the Prandtl-Meyer expansion, or the
                           oblique shock when overexpanded, that plumeStructure() already
                           reports as `initialTurnAngle`.

      Shocks               The nozzle interior is shock free by construction, so the solver
                           can stay isentropic. A plume is not: compression characteristics
                           coalesce into the intercepting barrel shock, and above the onset
                           pressure ratio into a Mach disk. A characteristics march alone
                           runs until characteristics cross; what happens after needs shock
                           fitting or a shock-capturing scheme.

      Termination          `plumeStructure().machDiskX` and `.shockCellLength` give a
                           physically motivated place to stop, and a sanity check on where
                           a march should first see characteristics cross.

    Returns:
    --------
    dict with keys:
        'xLimiting', 'rLimiting'     limiting characteristic, the last data line the nozzle
                                     march produced [m]
        'xMesh', 'rMesh'             full characteristic mesh, three blocks [m]
        'machMesh', 'flowAngleMesh'  Mach number [-] and flow angle [rad] on that mesh
        'scalingFactor'              multiplier taking the non-dimensional mesh to meters
        'gamma', 'gasConstant'       chamber ratio of specific heats [-] and R [J/kg-K]
        'stagnationPressure'         chamber stagnation pressure [Pa]
        'stagnationTemperature'      chamber stagnation temperature [K]
        'exitRadius', 'exitX'        nozzle lip position [m]
        'exitPlaneRadius'            the contour's own exit-plane profile, wall to axis [m], with
        'exitPlaneMach',             its Mach number [-] and flow angle [rad]; None when the
        'exitPlaneFlowAngle'         contour carries none

    Returns None when no characteristic mesh exists, which is the case for a conical
    diverging section.

    '''

    if getattr(contour, 'allXPoints', None) is None:
        return None

    profile = [getattr(contour, name, None) for name in ('exitPlaneRadius', 'exitPlaneMach', 'exitPlaneFlowAngle')]
    if any(values is None for values in profile) or not getattr(contour, 'nozzleScalingFactor', None):
        profile = [None, None, None]
    else:
        profile = [np.asarray(values, dtype = float) for values in profile]
        profile[0] = profile[0] * contour.nozzleScalingFactor

    return {
        'xLimiting':             getattr(contour, 'limitingCharacteristicX', None),
        'rLimiting':             getattr(contour, 'limitingCharacteristicR', None),
        'xMesh':                 contour.allXPoints,
        'rMesh':                 contour.allRPoints,
        'machMesh':              getattr(contour, 'allMachNumbers', None),
        'flowAngleMesh':         getattr(contour, 'allFlowAngles', None),
        'scalingFactor':         contour.nozzleScalingFactor,
        'gamma':                 contour.chamberGamma,
        'gasConstant':           contour.chamberRGasConstant,
        'stagnationPressure':    contour.chamberPressure,
        'stagnationTemperature': contour.chamberStagnationTemperature,
        # The lip, which is the last point of the wall. A contour that carries a mesh but no wall
        # reports zero rather than raising, and the march refuses on the seed it gets.
        'exitRadius':            _lastOrZero(getattr(contour, 'rNozzleWall', None)),
        'exitX':                 _lastOrZero(getattr(contour, 'xNozzleWall', None)),
        'exitPlaneRadius':       profile[0],
        'exitPlaneMach':         profile[1],
        'exitPlaneFlowAngle':    profile[2],
    }
