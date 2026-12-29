# -- NOVA: Jacket of a Second Alloy -- #

'''

A copper liner with its structural jacket in a stronger alloy.

The liner is one alloy (`material`): the hot wall, the ribs and `closeoutThickness` of metal over the channels. The jacket is
another (`shellMaterial`), laid on the closeout or joined round it, and the volutes, lines, flanges and bosses that stand on
it are the jacket's alloy too. `shellThickness` stays the whole of what covers the channels, closeout and jacket together, so
a second alloy moves no surface of the part.

**The ring** is the jacket's check (`structuralMargins.jacketMargins`) on three ligaments: the hot wall, the closeout and the
jacket.

**The mismatch.** A copper alloy shrinks more than a nickel alloy as the part chills and grows more as it heats
(`materials.thermalStrain`). The hot wall's strain (`structuralMargins.hotWallMargins`) is counted against metal at the
coolant's inlet temperature. A jacket that shrinks less takes that much off the strain of a firing and leaves the range from
chilled to firing as it was, so the hot wall's margin and its life stand for either alloy.

**The bond** is checked in two ways (`bondMargins`), against what joints of the two alloys have been measured to hold
(`materials.bondStrength`).

  In tension, over a rib. The coolant pushes the shell off the hot wall, and the ribs' pull crosses the bond, p_c w / t_rib.
  After one firing the liner has yielded in compression, so chilled it is in tension and pulls inward off the jacket. The most
  it can pull is its strength round the axis and along the wall:

      stress = p_c w / t_rib + (N_round / r + kappa N_along) (w + t_rib) / t_rib,

  with N the liner's strength times its thickness, r the bond's radius and kappa the wall's curvature where it is hollow toward
  the axis. A length sets the liner's pull, so metal that yields lets it go. It is counted against the joint's breaking and not
  against its yield. Neither the closeout's spreading of a rib's pull nor the jacket's hold on the liner under the gas's
  pressure is counted.

  In shear, at the ends and wherever the liner's pull is handed over. The most the liner can hand over is its own shear
  strength at yield, whatever the mismatch is, since the mismatch is under the strain it yields at or little more.

**What is left out:** the stress left in by laying the jacket on, the liner's shrinkage as it goes on (NASA measured up to 10
percent along the axis with an electron beam on wire), cracks in the first layers where copper mixes in, and a flaw in the
bond. Those are the process's to qualify.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Cross-checked, not validated.** The checks are statics, held by tests to sums worked by hand. Finite elements of one pitch of
the shipped engine's jacket, a GRCop-42 liner under deposited Inconel 718, stand beside them at 25 stations
(validation/pitchSection/bimetal.py). The solver is held to two bonded cylinders in closed form, within 0.2 percent on stress and
0.05 percent on collapse.

  The section collapses at 1.15 to 1.76 times the pressure the least of the ring's, the hot wall's and the ribs' checks gives.
  The greatest pull square to the bond through two firings is 10 to 48 MPa, 0.05 to 0.95 of what the check counts against the
  joint's breaking, and nearest to it at the throat. There it passes the ribs' pull alone, which is what the check counts against
  the joint's yield: 48 MPa against 19, on a joint that yields at 178.
  The greatest shear round the axis is 46 MPa against 103 counted.

The section is straight along the axis, so it says nothing of the pull a curved wall adds or of the bond's ends. What would
validate the checks: a bimetallic chamber's jacket pulled off its liner, or one taken to burst.

All units SI. Author: Sean Bowman

'''

# Standard library imports
import math

# Third-party imports
import numpy as np

# Local imports
from .errors import InvalidInputError
from .geometryTools import parallelOffset
from .materials import availableShellMaterials, bondStrength, resolveWallMaterialName, thermalStrain
from .structuralMargins import Margin, SafetyFactors, channelRibs, pressureFactor, ringLoads, strengths, worst

__all__ = ['bondMargins', 'bondTurns', 'checkBond', 'checkCloseout', 'interfaceCurve', 'linerMismatch', 'readShellMaterial']

#----------------------------------------------------------------------#
# -- Inputs and geometry -- #
#----------------------------------------------------------------------#

def readShellMaterial(entry, liner) -> str | None:

    '''

    The jacket's alloy from what the configuration carried, None where the part is one alloy.

    Raises:
    -------
    InvalidInputError
        If the name is not one of `availableShellMaterials`.

    '''

    if entry is None or entry == '' or isinstance(entry, float):
        return None
    name, allowed = resolveWallMaterialName(entry), availableShellMaterials()
    if name is not None and name == resolveWallMaterialName(liner):
        return None
    if name not in allowed:
        raise InvalidInputError(message = f"A jacket of a second alloy is one of {', '.join(allowed)}.",
                                parameterName = 'shellMaterial', value = entry, validRange = ', '.join(allowed))
    return name

def checkCloseout(shellMaterial, closeout, thinnest: float) -> None:

    '''

    Refuse a closeout that leaves no room for the jacket.

    Parameters:
    -----------
    shellMaterial : str | None
    closeout, thinnest : float
        The liner's metal over the channels and the least of the whole shell [m].

    Raises:
    -------
    InvalidInputError
        If the shell is of two alloys and is anywhere no thicker than the closeout.

    '''

    if shellMaterial and not 0.0 < float(closeout or 0.0) < thinnest:
        raise InvalidInputError(
            message = f'The shell is the closeout and the jacket together, and at its thinnest, {1e3*thinnest:.2f} mm, it leaves none for '
                      f'the jacket of {shellMaterial}.',
            parameterName = 'closeoutThickness', value = closeout, validRange = f'over 0 and under {thinnest:g} m')

def interfaceCurve(source, beyond: float = 0.0) -> tuple:

    '''

    The bond's meridian over the jacketed wall: its axial places and radii [m], one per station.

    With `beyond` [m] it carries on straight past both ends by that much, a point more at each.

    '''

    offset = float(source.hotWallThickness) + np.asarray(source.channelDepthTrimmed, dtype = float) + float(source.closeoutThickness)
    wall = (np.asarray(getattr(source, name), dtype = float) for name in ('xRegenNozzleTrimmed', 'rRegenNozzleTrimmed'))
    axial, radius = parallelOffset(*wall, offset)
    if beyond <= 0.0:
        return axial, radius
    line = np.column_stack([axial, radius])
    ends = [end + beyond * (end - inside) / np.linalg.norm(end - inside) for end, inside in ((line[0], line[1]), (line[-1], line[-2]))]
    return tuple(np.vstack([ends[0], line, ends[1]]).T)

def bondTurns(nozzle) -> list:

    '''

    Where the bond turns in to the gas side, square to the axis, at the ends that carry a flange on a neck.

    A neck runs on along the gas side past the channels, under the bond's own line, and it and its ring are the jacket's alloy. It
    joins the rest of the jacket through the ribs between the channels as they climb. The bond meets the gas one of the neck's walls
    behind where the neck leaves the jacket, so the notch there is all in one alloy, or halfway to the last passage where that is
    nearer than a wall. At every other end the bond runs on straight.

    Returns:
    --------
    list
        A pair for each such end: the way it looks along the export frame's X, 1 for the injector's and -1 for the extension's, and the
        bond's place there [m], along that same X.

    '''

    from .interfaceFlanges import ENDS, _passages

    found = []
    for end, flange in (getattr(nozzle, 'interfaceFlanges', None) or {}).items():
        root = getattr(flange, 'root', None)
        if root is None or not getattr(nozzle, 'shellMaterial', None):
            continue
        outward, leaves = ENDS[end], -ENDS[end] * root
        axial, radius = interfaceCurve(nozzle, beyond = 1.0)
        order = np.argsort(axial)
        passages = 1e-3 * _passages(nozzle)
        under = passages[:, 1] < np.interp(-passages[:, 0], axial[order], radius[order])
        last, place = float(np.max(outward * passages[under, 0])), leaves - flange.joint.ring.hubSmall
        found.append((outward, outward * (0.5 * (last + leaves) if place < last < leaves else place)))
    return found

#----------------------------------------------------------------------#
# -- The mismatch and the bond -- #
#----------------------------------------------------------------------#

def linerMismatch(liner, jacket, temperature: float) -> float:

    '''How much longer the liner would be than the jacket were they apart, both taken from room temperature to another [-].'''

    return thermalStrain(liner, temperature) - thermalStrain(jacket, temperature)

def bondMargins(axial, radius, hollow, opened, rib, depth, coolantPressure: float, hotWallTemperature, temperature: float,
                hotWall: float, closeout: float, liner, jacket, factors: SafetyFactors = SafetyFactors()) -> list | None:

    '''

    The margins of the bond between the liner and the jacket, at its weakest stations.

    Parameters:
    -----------
    axial, radius : array-like
        Place and radius of the bond at each station [m].
    hollow : array-like
        The wall's curvature along the meridian where it is hollow toward the axis, zero elsewhere [1/m].
    opened, rib, depth : array-like
        The width the coolant opens, the rib that holds across it and the channel's depth [m].
    coolantPressure : float
        [Pa].
    hotWallTemperature : array-like
        The coldest the hot wall is as it pulls, at each station [K].
    temperature : float
        Of the bond and the closeout [K].
    hotWall, closeout : float
        [m].
    liner, jacket : str
    factors : SafetyFactors

    Returns:
    --------
    list | None
        Of `Margin`: in tension on yield and ultimate, and in shear; None where no joint of the pair is on record.

    '''

    held = bondStrength(liner, jacket, temperature)
    if held is None:
        return None
    axial, radius, hollow, opened, rib, depth = (np.asarray(values, dtype = float) for values in (axial, radius, hollow, opened, rib, depth))
    warm = [strengths(liner, float(value)) for value in np.broadcast_to(np.asarray(hotWallTemperature, dtype = float), axial.shape)]
    cold, pitch, margins = strengths(liner, temperature), opened + rib, []
    for k, (mode, factor) in enumerate((('yield', factors.onYield), ('ultimate', max(pressureFactor(None, factors), factors.onUltimate)))):
        stress = np.maximum(coolantPressure * opened / rib, 1.0)
        if mode == 'ultimate':
            around = np.array([entry[k] for entry in warm]) * hotWall + cold[k] * closeout
            stress += (around / radius + hollow * (around + cold[k] * depth * rib / pitch)) * pitch / rib
        at = int(np.argmax(stress))
        where = f'bond over a rib at x = {1e3*axial[at]:.0f} mm'
        margins.append(Margin('jacket', where, mode, float(stress[at]), held[k], factor, 'bondMargins'))
    margins.append(Margin('jacket', 'bond in shear', 'ultimate', cold[0] / math.sqrt(3.0), held[2], factors.onYield, 'bondMargins'))
    return margins

def checkBond(nozzle) -> tuple | None:

    '''

    The bond's margins on a solved engine and the run's words on them.

    The hot wall pulls hardest when the coolant runs and nothing burns, so its strength is taken at the coolant's inlet
    temperature or room temperature, whichever is warmer: the store's curves go no colder.

    Returns:
    --------
    tuple | None
        The margins, a line to print and a warning or None; None where the part is one alloy or its jacket is not solved.

    '''

    if not getattr(nozzle, 'shellMaterial', None):
        return None
    loads, ribs = ringLoads(nozzle), channelRibs(nozzle)
    if loads is None or ribs is None:
        return None
    liner, jacket = loads['material'], loads['shellMaterial']
    chilled = float(nozzle.coolantInitialTemperature)
    apart = linerMismatch(liner, jacket, chilled)
    summary = (f'  Bond of {resolveWallMaterialName(liner)} to {jacket}: at {chilled:.0f} K the liner would be '
               f'{100.0*abs(apart):.3f} percent {"shorter" if apart < 0.0 else "longer"} than the jacket')
    axial, radius = interfaceCurve(nozzle)
    wall, place = np.asarray(nozzle.rRegenNozzleTrimmed, dtype = float), np.asarray(nozzle.xRegenNozzleTrimmed, dtype = float)
    slope = np.gradient(wall, place)
    hollow = np.maximum(-np.gradient(slope, place) / (1.0 + slope**2)**1.5, 0.0)
    joined = {name: np.concatenate([family[name] for family in ribs]) for name in ('stations', 'opened', 'rib')}
    at = joined['stations']
    margins = bondMargins(loads['axial'][at], radius[at], hollow[at], joined['opened'], joined['rib'], loads['channelDepth'][at],
                          loads['coolantPressure'], max(chilled, 293.15), loads['shellTemperature'], loads['hotWall'], loads['closeout'],
                          liner, jacket, loads['factors'])
    if margins is None:
        return [], summary, (f'No measured strength of a joint between {resolveWallMaterialName(liner)} and {jacket} is on record, so the bond '
                             f'has no margin.')
    least, warning = worst(margins), None
    if least.value < 0.0:
        warning = (f'The bond between the liner and the jacket has a negative margin, {least.value:+.2f} on {least.mode} '
                   f'({least.check}); thicker ribs (ribMargin or infillThickness) or narrower channels raise it over a rib.')
    return margins, f'{summary}, least margin {least.value:+.2f} ({least.check}, {least.mode})', warning
