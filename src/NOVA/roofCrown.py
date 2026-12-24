# -- NOVA: Tapered Roof Crown -- #

'''

The wall of a roofed scroll section that thickens toward the roof's apex.

A roof's two flats carry the coolant's pressure in bending, most of it at the apex. A uniform wall sized for the
apex is far thicker than the rest of the ring needs. Here the bore keeps its roof, two flats at the overhang limit
on a circle. The shell is the same shape on a circle one side wall larger, with its flats steeper than the bore's.
The wall is the side wall round the arc and grows along each flat to the apex:

    along a normal of the bore's flat at the apex    (Rs - R cos f / cos g) / cos(f - g)
    along the roof's axis                             Rs / cos f - R / cos g

with R the bore's radius, Rs the shell's, g the overhang limit and f the shell's angle, both the angle of a flat's
outward normal from the build direction. A steeper face prints wherever the limit's does. At f = g the wall is
uniform.

**The check** is on the net section, as a uniform roof's is (`structuralMargins.roofStress`): membrane and bending
across every cut through the wall, the bending at the 1.5 credit a rectangular section has. The cuts stand square to
the bore's flat and to its arc, and one runs up the axis. Half the ring under its pressure is held by the force and
the moment across the axis at the apex, and once those are known every cut's are statics. The crown is about as
thick as the bore's radius, too thick for a ring theory to find them, so they are read off a plane-strain
finite-element solution, tabulated over the side wall, the shell's angle and the limit (`assets/roofCrown.json`).

**The size** is the side wall and the shell's angle that hold the pressure at the allowable stress in the least
metal. The stress depends on the section's shape alone, so one pair serves a whole scroll.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Cross-checked, not validated.** No test of a pressurized roofed section was found. validation/roofBending holds the
model to a plane-strain solution written for the purpose:

- the solver reproduces Lame's thick cylinder within 0.04 percent, elastic, and its plastic collapse within 0.2 percent;
- by statics from the table, a uniform wall's stress on its cuts is within 1 percent of the stress read straight off
  the solution, a twentieth of the flat and more back from the apex, on walls to 0.35 of the bore's radius, and within
  3 percent at 0.5. The corner's own field, which a net section check leaves out, moves it up to 8 percent nearer in;
- between its points the table gives the apex's force within 0.02 percent and its moment within 0.4 percent;
- a section sized here holds 1.38 to 1.47 times the design pressure before it collapses, with the allowable stress
  taken for the yield, at limits of 35 to 55 degrees.

The solution is a straight tube's: the scroll's own curvature is left out, as is the jacket the scroll stands on. The
stress concentration at the bore's apex, a sharp inner corner, is not read, and neither is fatigue there.

All units SI. Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
from functools import lru_cache

# Third-party imports
import numpy as np
from scipy.interpolate import RegularGridInterpolator

# Local imports
from .structuralMargins import bendingCredit, roofWallRatio

__all__ = ['apexForces', 'cutForces', 'crownStress', 'crownStressRatio', 'limitRange', 'metalArea', 'roofShape', 'sizeCrown']

tablePath = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'assets', 'roofCrown.json')

@lru_cache(maxsize = 1)
def _table() -> tuple:

    '''The apex forces between the table's points, cubic in the limit, the log of the side wall and the shell's angle.'''

    with open(tablePath, encoding = 'utf-8') as handle:
        data = json.load(handle)
    axes = (np.array(data['limit_deg']), np.log(data['side']), np.array(data['share']))
    values = np.stack([data['force'], data['moment']], axis = -1)
    return RegularGridInterpolator(axes, values, method = 'cubic'), float(data['steepest_deg']), axes

def limitRange() -> tuple:

    '''The overhang limits the table covers [deg].'''

    limits = _table()[2][0]
    return float(limits[0]), float(limits[-1])

def apexForces(side: float, shellAngle: float, overhangAngle: float) -> tuple:

    '''

    The force across the roof's axis at the apex and its moment about the bore's apex, over the pressure and the bore's
    radius and its square [-].

    Parameters:
    -----------
    side : float
        The side wall over the bore's radius [-].
    shellAngle, overhangAngle : float
        Of the shell's flats and the bore's: a normal's angle from the build direction [deg].

    '''

    read, steepest, axes = _table()
    share = (shellAngle - overhangAngle) / (steepest - overhangAngle)
    at = [overhangAngle, float(np.clip(math.log(side), axes[1][0], axes[1][-1])), float(np.clip(share, 0.0, 1.0))]
    force, moment = read(at)[0]
    return float(force), float(moment)

def cutForces(side: float, shellAngle: float, overhangAngle: float, count: int = 200) -> tuple:

    '''

    The membrane force and bending moment on every cut through the wall, by statics from the apex.

    Returns:
    --------
    tuple
        The cuts' thickness over R, membrane force over p R and moment over p R^2 [-]: first up the axis, then square
        to the flat from the apex down, then round the arc to the bottom.

    '''

    limit, steep = math.radians(overhangAngle), math.radians(shellAngle)
    shell = 1.0 + side
    apex, touch = np.array([0.0, 1.0 / math.cos(limit)]), np.array([math.sin(limit), math.cos(limit)])
    turns = np.linspace(limit, math.pi, count)[1:]
    arc = np.column_stack([np.sin(turns), np.cos(turns)])
    bore = np.vstack([apex + np.linspace(0.0, 1.0, count)[:, None] * (touch - apex), arc])
    outward = np.vstack([np.tile(touch, (count, 1)), arc])

    # Each cut ends on the shell's flat, or on its arc where it leaves the bore past the flat's end
    face = np.array([math.sin(steep), math.cos(steep)])
    toward = outward @ face
    onFlat = (shell - bore @ face) / np.where(toward > 1e-6, toward, np.inf)
    end = bore + onFlat[:, None] * outward
    within = (toward > 1e-6) & (end @ np.array([math.cos(steep), -math.sin(steep)]) <= 1e-12)
    along = (bore * outward).sum(axis = 1)
    # A cut from near the apex of a thin side misses the shell's circle, but it ends on the flat
    onArc = -along + np.sqrt(np.maximum(along**2 - (bore**2).sum(axis = 1) + shell**2, 0.0))
    thickness = np.where(within, onFlat, onArc)

    force, moment = apexForces(side, shellAngle, overhangAngle)
    step = np.diff(bore, axis = 0)
    push = np.column_stack([-step[:, 1], step[:, 0]])
    centre = 0.5 * (bore[1:] + bore[:-1])
    total = np.array([force, 0.0]) + np.vstack([[0.0, 0.0], np.cumsum(push, axis = 0)])
    # Moments about the origin, x Fy - y Fx
    turning = (-(moment + force * apex[1])
               + np.concatenate([[0.0], np.cumsum(centre[:, 0] * push[:, 1] - centre[:, 1] * push[:, 0])]))
    middle = bore + 0.5 * thickness[:, None] * outward
    membrane = -total[:, 0] * outward[:, 1] + total[:, 1] * outward[:, 0]
    bending = turning - (middle[:, 0] * total[:, 1] - middle[:, 1] * total[:, 0])

    up = shell / math.cos(steep) - apex[1]
    return (np.concatenate([[up], thickness]), np.concatenate([[-force], membrane]),
            np.concatenate([[-(moment - 0.5 * force * up)], bending]))

@lru_cache(maxsize = 4096)
def crownStressRatio(side: float, shellAngle: float, overhangAngle: float) -> float:

    '''The greatest membrane and bending stress on a cut over the pressure, the bending at `bendingCredit` of its elastic value [-].'''

    thickness, membrane, moment = cutForces(side, shellAngle, overhangAngle)
    return float((np.abs(membrane) / thickness + 6.0 * np.abs(moment) / thickness**2 / bendingCredit).max())

def crownStress(pressure: float, radius: float, side: float, shellAngle: float, overhangAngle: float) -> float:

    '''The stress a tapered roof carries under pressure, with the mean radial part, its side wall `side` thick [Pa].'''

    return pressure * (crownStressRatio(side / radius, shellAngle, overhangAngle) + 0.5)

def metalArea(side: float, shellAngle: float, overhangAngle: float) -> float:

    '''The section's metal over the bore's radius squared [-].'''

    def teardrop(angle: float) -> float:

        turn = math.radians(angle)
        return math.pi - turn + math.tan(turn)

    return (1.0 + side)**2 * teardrop(shellAngle) - teardrop(overhangAngle)

@lru_cache(maxsize = 64)
def sizeCrown(pressure: float, allowable: float, overhangAngle: float) -> tuple:

    '''

    The side wall over the bore's radius and the shell's angle [deg] that hold a pressure at a stress in the least metal.

    The stress falls as the side wall thickens and, up to a point, as the shell steepens. At each side wall the angle is
    the shallowest that holds, by bisection, and the side wall is the one whose section has the least metal.

    Parameters:
    -----------
    pressure, allowable : float
        [Pa].
    overhangAngle : float
        [deg].

    Raises:
    -------
    ValueError
        Where the limit is outside the table's, or no section in it holds the pressure.

    '''

    low, high = limitRange()
    if not low <= overhangAngle <= high:
        raise ValueError(f'a tapered roof is solved for overhang limits from {low:g} to {high:g} degrees, not {overhangAngle:g}')
    target = allowable / pressure - 0.5
    _, steepest, axes = _table()
    thinnest, thickest = math.exp(axes[1][0]), math.exp(axes[1][-1])
    angles = np.linspace(overhangAngle, steepest, 13)

    def shallowest(side: float) -> float | None:

        '''The shallowest shell angle that holds at a side wall, None where none does.'''

        holds = [crownStressRatio(side, float(angle), overhangAngle) <= target for angle in angles]
        if not any(holds):
            return None
        k = holds.index(True)
        if k == 0:
            return overhangAngle
        below, above = float(angles[k - 1]), float(angles[k])
        for _ in range(20):
            middle = 0.5 * (below + above)
            if crownStressRatio(side, middle, overhangAngle) <= target:
                above = middle
            else:
                below = middle
        return above

    best = None
    span = (thinnest, thickest)
    for count in (25, 9, 9):
        for side in np.geomspace(*span, count):
            angle = shallowest(float(side))
            if angle is not None:
                area = metalArea(float(side), angle, overhangAngle)
                if best is None or area < best[0]:
                    best = (area, float(side), angle)
        if best is None:
            raise ValueError(f'no tapered roof with a side wall up to {thickest:g} radii holds {1e-6*pressure:.1f} MPa '
                             f'at {1e-6*allowable:.1f} MPa of stress')
        reach = (span[1] / span[0])**(1.0 / (count - 1))
        span = (max(thinnest, best[1] / reach), min(thickest, best[1] * reach))
    return best[1], best[2]

def roofShape(wall: str, pressure: float, allowable: float, overhangAngle: float) -> tuple:

    '''

    The wall round a roofed section's arc over the bore's radius and the angle of its shell's flats [deg].

    Parameters:
    -----------
    wall : str
        'uniform', one wall all round by the ring's frame analysis (`structuralMargins.roofWallRatio`), or 'tapered',
        thickening toward the apex (`sizeCrown`).
    pressure, allowable : float
        [Pa].
    overhangAngle : float
        Of the bore's flats [deg].

    '''

    if wall == 'tapered':
        return sizeCrown(float(pressure), float(allowable), float(overhangAngle))
    return roofWallRatio(pressure, allowable, overhangAngle), float(overhangAngle)
