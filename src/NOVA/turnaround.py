# -- NOVA: Return Bends of a Two-Pass Jacket -- #

'''

The return bends where a two-pass jacket's coolant reverses direction.

In a two-pass jacket the coolant runs down one family of channels to the far end of the jacket and
back up the other. The families alternate around the circumference, one down channel beside each up
channel, so each down channel turns into the up channel beside it through a 180 degree return bend
of the channel's bore, round the end of the land between them. The land beyond the pair runs on to
the jacket's aft face, and the metal past the bend closes the jacket there: there is no ring
manifold, no port and no end plate. Each down channel feeds one up channel, so the two families
must be equal in number.

**Geometry.** The bend's centerline is a half circle on the surface the channel centerlines run on,
from the up channel's centerline to the down channel's, of radius half the pitch between them,
rho = p / 2. Its crown reaches rho + R past where it starts, R the bore's radius, and the jacket's
aft face stands an end wall t_e beyond the crown. Both channels therefore end rho + R + t_e short of
the aft face, where the bend takes over. The bore runs from the up channel's radius to the down
channel's round the bend.

**End wall.** The metal between the crown and the aft face carries the coolant pressure over the
bore. It is sized as a flat circular plate clamped at its edge under uniform pressure, whose edge
stress is 3 p R^2 / (4 t^2) [Roark's Formulas for Stress and Strain, flat circular plates], against
the jacket alloy's yield strength at the coolant temperature over a factor of safety:

    t_e = R sqrt(0.75 p / (sigma_y / FOS))

and never thinner than the jacket's minimum wall. A curved crown carries part of its load as
membrane stress, so the flat plate overstates the wall it needs.

**Loss.** A smooth bend of relative radius rho / D turning through delta [Idelchik, Handbook of
Hydraulic Resistance, 3rd ed., Diagram 6-1]:

    zeta = k_Re A1 B1 C1 + lambda delta rho / D,    dp = zeta (rho_c u^2 / 2)

The turn's factor is A1 = 0.7 + 0.35 delta / 90 for delta of 100 degrees and more, 1.4 for the 180
degree return. The radius's factor is B1 = 0.21 (rho / D)^-2.5 for rho / D below 1 and
0.21 (rho / D)^-0.5 above it. C1 = 1 for a circular bore. The local loss rises at lower Reynolds
numbers by k_Re: 1 + 4400 / Re for rho / D below 0.55, 5.45 Re^-0.131 up to 0.7 and
11.5 Re^-0.19 beyond, taken at no less than 4e4 and held at 1 from 3e5, where the local loss stops
depending on Re. The friction term is the channel's own Darcy factor lambda (Swamee and Jain's form
of Colebrook, as the march uses) over the bend's centerline length, delta rho. The coefficients are
the ones the Modelica Standard Library transcribes from the diagram (`dp_curvedOverall_DP` in
Modelica.Fluid.Dissipation). The diagram covers 0.5 <= rho / D <= 3. A return bend between two
channels that do not touch has a pitch wider than the bore, so rho / D is always above 0.5; one
above 3 has lands wider than four bores and is refused rather than read off the diagram. The
velocity u is the coolant's in the bend's mean bore.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Closed form, held to its identities.** The loss is a handbook correlation for a smooth bend in a
pipe, not a measurement of a return bend cut through a printed jacket, whose bore changes slightly
round the turn and whose inner wall is the rounded end of a land. tests/testTurnaround.py holds the
coefficient to the diagram's factors at the shipped engine's radius, the loss to its closed form,
the end wall to the plate stress it is sized on and the swept bend to the half circle, the bore and
the end sections it is built to. **The return-bend loss is unvalidated against a rocket jacket.**
The end wall is a hand sizing for packaging; S8 of the structural geometry roadmap owns its margin.

All units are mass base SI:
    - Length [m]
    - Pressure [Pa]
    - Mass flow [kg/s]
    - Velocity [m/s]

Author: Sean Bowman

'''

from dataclasses import dataclass

import numpy as np

from .errors import InvalidInputError

__all__ = ['ReturnBend', 'returnBendLossCoefficient', 'sizeReturnBend', 'wallCut', 'truncateAt',
           'returnBendSweep']

TURNANGLE = 180.0                 # [deg], a return bend

@dataclass
class ReturnBend:

    '''

    One return bend of a two-pass jacket, sized.

    Attributes:
    -----------
    bendRadius : float
        Radius of the bend's centerline, half the pitch between the paired channels [m].
    downBoreRadius, upBoreRadius : float
        Bore radius of the down and the up channel where the bend meets them [m].
    endWallThickness : float
        Metal between the bend's crown and the jacket's aft face [m].
    reach : float
        How far short of the aft face, along the wall, both channels end and the bend starts [m].
    velocity : float
        Coolant velocity in the bend's mean bore [m/s].
    reynoldsNumber : float
        Of the coolant in the mean bore [-].
    frictionFactor : float
        Darcy friction factor of the bore [-].
    lossCoefficient : float
        Velocity heads the bend loses [-].
    pressureDrop : float
        Coolant pressure lost turning [Pa].

    '''

    bendRadius:       float
    downBoreRadius:   float
    upBoreRadius:     float
    endWallThickness: float
    reach:            float
    velocity:         float
    reynoldsNumber:   float
    frictionFactor:   float
    lossCoefficient:  float
    pressureDrop:     float

    @property
    def boreRadius(self) -> float:

        '''Mean bore radius round the bend [m].'''

        return 0.5 * (self.downBoreRadius + self.upBoreRadius)

    @property
    def relativeRadius(self) -> float:

        '''Centerline radius over the mean bore's diameter [-].'''

        return self.bendRadius / (2.0 * self.boreRadius)

def returnBendLossCoefficient(relativeRadius: float, reynoldsNumber: float, frictionFactor: float,
                              turnAngle: float = TURNANGLE) -> float:

    '''

    Velocity heads a smooth bend loses, from Idelchik's Diagram 6-1.

    Parameters:
    -----------
    relativeRadius : float
        Centerline radius over bore diameter, rho / D [-].
    reynoldsNumber : float
        Of the flow in the bore [-].
    frictionFactor : float
        Darcy friction factor of the bore [-].
    turnAngle : float
        Turn [deg].

    Returns:
    --------
    float
        zeta = k_Re A1 B1 C1 + lambda delta rho / D [-].

    Raises:
    -------
    InvalidInputError
        For a radius outside the diagram's 0.5 to 3, or a non-positive Reynolds number.

    '''

    if not 0.5 <= relativeRadius <= 3.0:
        raise InvalidInputError(
            message = (f'A return bend of centerline radius {relativeRadius:.3g} bore diameters is off '
                       f"Idelchik's diagram, which covers 0.5 to 3. Below 0.5 the paired channels "
                       f'overlap; above 3 the lands between them are wider than four bores.'),
            parameterName = 'relativeRadius', value = relativeRadius, validRange = '[0.5, 3]')
    if not (np.isfinite(reynoldsNumber) and reynoldsNumber > 0.0):
        raise InvalidInputError(message = 'A return bend needs a positive Reynolds number.',
                                parameterName = 'reynoldsNumber', value = reynoldsNumber,
                                validRange = 'above 0')

    if turnAngle <= 70.0:
        angleFactor = 0.9 * np.sin(np.deg2rad(turnAngle))
    elif turnAngle >= 100.0:
        angleFactor = 0.7 + 0.35 * turnAngle / 90.0
    else:
        angleFactor = 1.0
    radiusFactor = 0.21 * relativeRadius**(-2.5 if relativeRadius < 1.0 else -0.5)
    shapeFactor = 1.0                       # a circular bore

    # The local loss depends on Re below 3e5; the diagram's correction is not read below 4e4
    reynolds = max(float(reynoldsNumber), 4.0e4)
    if reynolds >= 3.0e5:
        reynoldsFactor = 1.0
    elif relativeRadius < 0.55:
        reynoldsFactor = 1.0 + 4400.0 / reynolds
    elif relativeRadius <= 0.7:
        reynoldsFactor = 5.45 * reynolds**-0.131
    else:
        reynoldsFactor = 11.5 * reynolds**-0.19

    friction = frictionFactor * np.deg2rad(turnAngle) * relativeRadius
    return float(reynoldsFactor * angleFactor * radiusFactor * shapeFactor + friction)

def sizeReturnBend(channelMassFlow: float, density: float, viscosity: float, downBoreRadius: float,
                   upBoreRadius: float, pitch: float, pressure: float, yieldStrength: float,
                   factorOfSafety: float = 1.5, minWallThickness: float = 0.0,
                   surfaceRoughness: float = 0.0) -> ReturnBend:

    '''

    Size the return bends at the far end of a two-pass jacket and the coolant pressure they cost.

    Parameters:
    -----------
    channelMassFlow : float
        Flow of one down channel, which the up channel beside it takes on [kg/s].
    density, viscosity : float
        Coolant density [kg/m^3] and dynamic viscosity [Pa s] at the far end.
    downBoreRadius, upBoreRadius : float
        Bore radius of the down and the up channel at the far end [m].
    pitch : float
        Center to center distance between a down channel and the up channel beside it, round the
        circumference at their centerlines [m].
    pressure : float
        Coolant pressure in the bend [Pa].
    yieldStrength : float
        Jacket alloy yield strength at the coolant temperature [Pa].
    factorOfSafety : float
        On yield [-].
    minWallThickness : float
        Thinnest wall the process builds [m].
    surfaceRoughness : float
        Absolute roughness of the bore [m]; zero or NaN for a smooth one.

    Returns:
    --------
    ReturnBend

    Raises:
    -------
    InvalidInputError
        For a non-positive flow, property, bore, pitch or strength, or channels that overlap.

    '''

    for name, value in (('channelMassFlow', channelMassFlow), ('density', density),
                        ('viscosity', viscosity), ('downBoreRadius', downBoreRadius),
                        ('upBoreRadius', upBoreRadius), ('pitch', pitch),
                        ('yieldStrength', yieldStrength)):
        if not (np.isfinite(value) and value > 0.0):
            raise InvalidInputError(
                message = 'A return bend needs a positive flow, coolant properties, bores, pitch and '
                          'wall strength to be sized.',
                parameterName = name, value = value, validRange = 'above 0')

    from .regenThermal import swameeJainFriction

    bendRadius = 0.5 * pitch
    boreRadius = 0.5 * (downBoreRadius + upBoreRadius)
    if bendRadius <= max(downBoreRadius, upBoreRadius):
        raise InvalidInputError(
            message = (f'The paired channels sit {1e3*pitch:.2f} mm apart center to center, which '
                       f'leaves no land for a return bend to turn round with bores of '
                       f'{2e3*downBoreRadius:.2f} and {2e3*upBoreRadius:.2f} mm.'),
            parameterName = 'pitch', value = pitch, validRange = f'above {2*max(downBoreRadius, upBoreRadius):.4g} m')

    diameter = 2.0 * boreRadius
    velocity = channelMassFlow / (density * np.pi * boreRadius**2)
    reynoldsNumber = density * velocity * diameter / viscosity
    roughness = 0.0 if surfaceRoughness is None or not np.isfinite(surfaceRoughness) else float(surfaceRoughness)
    frictionFactor = float(swameeJainFriction(reynoldsNumber, roughness / diameter))
    lossCoefficient = returnBendLossCoefficient(bendRadius / diameter, reynoldsNumber, frictionFactor)

    allowable = yieldStrength / factorOfSafety
    endWall = max(boreRadius * np.sqrt(0.75 * pressure / allowable), float(minWallThickness))

    return ReturnBend(
        bendRadius       = bendRadius,
        downBoreRadius   = downBoreRadius,
        upBoreRadius     = upBoreRadius,
        endWallThickness = endWall,
        reach            = bendRadius + boreRadius + endWall,
        velocity         = velocity,
        reynoldsNumber   = reynoldsNumber,
        frictionFactor   = frictionFactor,
        lossCoefficient  = lossCoefficient,
        pressureDrop     = lossCoefficient * 0.5 * density * velocity**2)

#--------------------------------------------------------------------------------------------------------------------------#
# -- Geometry -- #
#--------------------------------------------------------------------------------------------------------------------------#

def wallCut(xWall, rWall, reach: float) -> tuple:

    '''

    Where a meridional line is `reach` short of its last point, by arc length along it.

    Returns:
    --------
    tuple
        (j, f): the cut lies a fraction f of the way from station j to station j + 1.

    Raises:
    -------
    InvalidInputError
        If the line is shorter than the reach.

    '''

    x, r = np.asarray(xWall, dtype = float), np.asarray(rWall, dtype = float)
    arc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(r)))])
    target = arc[-1] - reach
    if target <= 0.0:
        raise InvalidInputError(
            message = (f'The return bends start {1e3*reach:.1f} mm short of the aft face, more than '
                       f'the {1e3*arc[-1]:.1f} mm of jacket the family runs.'),
            parameterName = 'reach', value = reach, validRange = f'below {arc[-1]:.4g} m')
    j = int(np.clip(np.searchsorted(arc, target) - 1, 0, len(arc) - 2))
    return j, float((target - arc[j]) / (arc[j + 1] - arc[j]))

def truncateAt(values, cut: tuple) -> np.ndarray:

    '''

    A station array cut at `cut` (from `wallCut`): the stations before it and the value there.

    A cut within a part in 1e9 of a station ends on that station rather than repeating it.

    '''

    values = np.asarray(values, dtype = float)
    j, f = cut
    if f < 1e-9:
        return values[:j + 1].copy()
    if f > 1.0 - 1e-9:
        return values[:j + 2].copy()
    end = values[j] + f * (values[j + 1] - values[j])
    return np.concatenate([values[:j + 1], end[None] if np.ndim(end) else [end]], axis = 0)

def _meridionalNormal(x: np.ndarray, r: np.ndarray) -> tuple:

    '''Unit normal of a meridional line by central differences, pointing away from the axis.'''

    dx, dr = np.gradient(x), np.gradient(r)
    norm = np.hypot(dx, dr)
    return -dr / norm, dx / norm

def _sectionPhase(points: np.ndarray, center: np.ndarray, normal: np.ndarray,
                  binormal: np.ndarray) -> tuple:

    '''

    Phase and sense of a swept circle's points in a frame: angle_k = sense * theta_k + phase.

    '''

    offset = points - center
    angle = np.unwrap(np.arctan2(offset @ binormal, offset @ normal))
    sense = 1.0 if angle[-1] > angle[0] else -1.0
    return float(angle[0]), sense

def returnBendSweep(xWall, rWall, cut: tuple, hotWallThickness: float, upAngle: float,
                    downAngle: float, upSection: np.ndarray, downSection: np.ndarray,
                    numSweep: int = 25) -> tuple:

    '''

    The return bend's bore, swept round its half circle from the up channel to the down channel.

    The centerline runs on the surface the channel centerlines run on: a point a fraction phi / pi
    of the way round sits rho sin(phi) aft of the cut along the wall, at the bore's radius plus the
    hot wall off it, turned (1 - cos phi) / 2 of the way from the up channel's angle to the down
    channel's. The radius rho is half the arc between the two channels' centers where they end,
    so the centerline is a half circle on that surface, to the wall's change of radius over it. Each section is a circle in the plane square to the centerline. Its first and last
    sections are the channels' own last sections, point for point, so the bend meets each channel
    on one shared face; between them the bore and the circle's phase run evenly round the turn.

    Parameters:
    -----------
    xWall, rWall : array_like
        The meridional hot wall the channels run on [m].
    cut : tuple
        Where the bend starts on it (`wallCut`).
    hotWallThickness : float
        [m].
    upAngle, downAngle : float
        Angular positions of the paired channels about the axis [rad].
    upSection, downSection : numpy.ndarray
        The up and down channels' last sections, (M, 3) points in NOVA's (axial, y, z) frame [m],
        each closed on its first point.
    numSweep : int
        Sections round the bend.

    Returns:
    --------
    tuple
        (x, y, z) arrays of shape (M, numSweep), section on axis 0 as a channel's are [m].

    '''

    x, r = np.asarray(xWall, dtype = float), np.asarray(rWall, dtype = float)
    nx, nr = _meridionalNormal(x, r)
    arc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(r)))])
    j, f = cut
    start = arc[j] + f * (arc[j + 1] - arc[j])

    upSection, downSection = np.asarray(upSection, dtype = float), np.asarray(downSection, dtype = float)
    upCenter, downCenter = upSection[:-1].mean(axis = 0), downSection[:-1].mean(axis = 0)
    upRadius = float(np.mean(np.linalg.norm(upSection[:-1] - upCenter, axis = 1)))
    downRadius = float(np.mean(np.linalg.norm(downSection[:-1] - downCenter, axis = 1)))
    centerRadius = 0.5 * (np.hypot(upCenter[1], upCenter[2]) + np.hypot(downCenter[1], downCenter[2]))
    bendRadius = 0.5 * centerRadius * abs(downAngle - upAngle)

    def centerline(phi):

        '''Centerline points [m] and the surface normal there, at bend angles phi [rad].'''

        phi = np.atleast_1d(np.asarray(phi, dtype = float))
        s = start + bendRadius * np.sin(phi)
        offset = hotWallThickness + upRadius + (downRadius - upRadius) * phi / np.pi
        wallX, wallR = np.interp(s, arc, x), np.interp(s, arc, r)
        normalX, normalR = np.interp(s, arc, nx), np.interp(s, arc, nr)
        length = np.hypot(normalX, normalR)
        normalX, normalR = normalX / length, normalR / length
        axial, radial = wallX + offset * normalX, wallR + offset * normalR
        angle = upAngle + (downAngle - upAngle) * 0.5 * (1.0 - np.cos(phi))
        points = np.column_stack([axial, radial * np.cos(angle), radial * np.sin(angle)])
        normals = np.column_stack([normalX, normalR * np.cos(angle), normalR * np.sin(angle)])
        return points, normals

    phi = np.linspace(0.0, np.pi, numSweep)
    points, normals = centerline(phi)
    step = 1e-6
    ahead, _ = centerline(phi + step)
    behind, _ = centerline(phi - step)
    tangent = ahead - behind
    tangent /= np.linalg.norm(tangent, axis = 1)[:, None]
    binormal = np.cross(tangent, normals)
    binormal /= np.linalg.norm(binormal, axis = 1)[:, None]
    normals = np.cross(binormal, tangent)

    # The phase and sense each end section has in the bend's frame there. The down channel runs aft
    # and the bend forward where they meet, so its section winds the other way round the bend's
    # tangent; read in reverse it winds the bend's way, the same points from the same first one.
    upPhase, upSense = _sectionPhase(upSection, points[0], normals[0], binormal[0])
    downPhase, downSense = _sectionPhase(downSection, points[-1], normals[-1], binormal[-1])
    if downSense != upSense:
        downSection = downSection[::-1]
        downPhase, downSense = _sectionPhase(downSection, points[-1], normals[-1], binormal[-1])
    turn = np.angle(np.exp(1j * (downPhase - upPhase)))

    count = upSection.shape[0]
    theta = np.linspace(0.0, 2.0 * np.pi, count)
    radius = upRadius + (downRadius - upRadius) * phi / np.pi
    sweep = np.empty((count, numSweep, 3))
    for i in range(numSweep):
        angle = upSense * theta + upPhase + turn * phi[i] / np.pi
        sweep[:, i] = (points[i] + radius[i] * (np.cos(angle)[:, None] * normals[i]
                                                + np.sin(angle)[:, None] * binormal[i]))
    sweep[:, 0], sweep[:, -1] = upSection, downSection
    return sweep[..., 0], sweep[..., 1], sweep[..., 2]
