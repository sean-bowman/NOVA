
# -- NOVA: Regenerative Cooling Volutes -- #

'''

The manifolds that feed the cooling channels and collect them again.

A regeneratively cooled jacket has to get coolant in and out. Sixty channels cannot each have
their own feedline, so they are gathered into a scroll that wraps the nozzle: the inlet volute
distributes flow from a single fitting into every channel, and the outlet volute collects it back.

Each scroll carries a cross section that grows in proportion to the flow passing it, which is what
holds its velocity constant around the wrap and so keeps the static pressure the channels see
uniform. The flow passing a station is linear in the ports it has already served, so the area is
linear in wrap angle, and the throat that closes the law is the tongue area times the ports one
run serves: Huzel and Huang, Design of Liquid Propellant Rocket Engines, eq. 6-69. A `cutwater`
scroll serves every port on one run; a `ring` is fed from both directions and serves half on each.
The tongue itself is fixed by the channel port it opens onto, so the throat is what the law sets.
Where a fitting is named, a line runs from the throat to it (`feedLines`).

The scroll geometry lives in Volute.py, which draws one from a scroll radius, a cross section
family and an area distribution, and the section algebra in voluteSections.py. What happens here
is everything around it: placing the scroll on the channel port it gathers, sizing its wall
against the pressure and temperature the coolant is at, checking it clears the gas-side wall, and
growing the print supports an unsupported scroll needs. A scroll whose printability is 'roof' has the
crown of its bore and of its shell pointed at the build direction once it is sized
(`printPreparation.roofedSweep`), so it prints with no support inside it.

**The shroud.** A volute fed through a flare sits off the wall, and the channels climb to it
through the fillet and flare with no jacket round them. The shroud carries the jacket along that
climb (`shroudOutline`): a solid of revolution from the jacket's own end face, standing the hot
wall and the shell off the channel's surface as the STEP export fits it, never thinner than the
jacket's full depth and never inside the gas wall, and ending a hot wall past the channel's end,
inside the volute's bore, where the passage cuts it open when the part is joined. A shell thicker
than the climb turns in cannot be stood off it all the way: there the shroud's outside runs up the
plane of the jacket's end face (`unfolded`).

**The inlet manifold of a multi-pass jacket.** A one-and-a-half-pass jacket takes its coolant in
partway down the bell, at the down channels' forward ends, and its inlet volute is the ring scroll
that feeds them there (`manifoldPortLayout`). The scroll stands on the jacket's shell with its
sections growing square to it, its bore lifted off the shell by half its wall so the wall overlaps
the shell and no surface of the scroll touches the jacket's. Each down channel reaches it through
a straight port square to the wall, 0.95 of the channel's bore, from the channel's centerline one
radius aft of its forward end into the bore. Where the scroll is small its wall meets the shell in
a strip no wider than a port, so a collar, a ring of metal a wall wider than the ports each side,
closes them in between the two (`manifoldCollarOutline`). The ports are not the scroll's tongue, so its throat
is set by the velocity asked of it, `inletManifoldVelocity`, 30 m/s unless set, and the area law
gives the tongue, which is never narrower than the port it opens onto. The down channel's forward
end is closed by the metal ahead of it, where the up channels, which have the whole pitch forward
of the manifold, widen toward its line (`manifoldEndWall`); a wall thinner than the clamped-plate
thickness over the port or the volute's minimum wall is refused.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**The wall is sized in closed form against typical strengths.** The hoop wall holds the membrane
stress of a torus at its inner crotch (`Volute.toroidalCrotchFactor`) on the section's hydraulic
diameter at the alloy's yield over `voluteFOS`, read from the materials store at the warmer of the
coolant and room temperature and held at its end values outside the range measured. A roofed
circular section's wall is thickened to the stress the roofed ring carries in membrane and bending, all
round (`structuralMargins.roofWallRatio`) or toward the roof's apex (`roofCrown.sizeCrown`). A plane-strain
finite-element solution in validation/roofBending cross-checks the first and supplies the second. The margins the walls end up with are `structuralMargins.voluteMargins`'.

**The area law is a published design rule, not a validated model.** The constant velocity law is
standard practice for a scroll that sheds or gathers evenly around its wrap, and following it is a
statement about practice rather than a prediction checked against data. What the law is for, an
even split between the channels, is not measured anywhere: no flow distribution test, no CFD of
the built surface with its branches resolved. The scroll velocity, its velocity head and that head
against the jacket pressure drop are reported at build time, because the ratio of the two is what
the distribution literature says governs the split, and on a jacket whose channels carry little
pressure drop that ratio can sit the wrong side of one.

**The rest is geometry.** The flare into the interface, the shroud round it, the manifold's ports
and the print supports close and clear what they are meant to clear, which is the whole claim;
tests/testInletManifold.py holds the shroud and the manifold to it. The manifold's velocity head
against the circuit's pressure drop is printed at build time, as a scroll's is; its even split
between the down channels is as unmeasured as any scroll's. Placement and wall clearance are checked: the
tongue section is centred on the channel port, and a scroll reaching inside the gas-side wall is
refused rather than drawn.

----------------------------------------------------------------------
                        Geometry conventions
----------------------------------------------------------------------

Volute geometry follows the cooling channel convention:

    - X is the direction of the outgoing fluid at the volute interface
    - Y is orthogonal to X in the plane of the volute scroll
    - Z completes the set and is the nozzle axis

All units are mass base SI:
    - Length      [m]
    - Pressure    [Pa]
    - Temperature [K]
    - Stress      [Pa]
    - Angle       [deg] where a configuration names one

Author: Sean Bowman

'''

import warnings
from dataclasses import dataclass
from typing import Any

import numpy as np

from .blends import roundedApex, settingsFor
from .feedLines import buildFeedLine, linesClear
from .geometryTools import DCM
from .printPreparation import SkirtMissesJacket, axialUp, roofedSweep, skirtedSweep
from .roofCrown import roofShape
from .errors import VoluteGenerationError, createErrorContext
from .Volute import Volute
from .channelSections import equivalentDiameter
from .fluidProperties import fluidProps
from .structuralMargins import (SafetyFactors, lineMargins, lineMomentCapacity, pressureAllowable, shellMaterialOf, skirtMargins,
                                strengths, voluteMargins, worst)
from .voluteSections import (constantVelocityThroatArea, portsPerScroll,
                             scrollPlacement, sectionArea)
from .materials import wallMaterialCurves
from .validation import applyRules, arrayRule, presentRule

# How much wider the tongue section is drawn than the port it meets, so the port opens into the
# scroll rather than meeting its wall tangentially.
tongueOverPort = 1.1

# A pressurized part is proof tested and leak checked at room temperature, where a copper alloy is
# weaker than it is at coolant temperature, so that is the case the wall has to carry.
ambientProofTemperature = 293.15

def voluteYieldStrength(material, temperature: float) -> float:

    '''

    Yield strength of the jacket alloy at a temperature, which the volute wall is sized on.

    The volutes are printed with the jacket, so their wall is the jacket's alloy, and the strength
    comes from the same materials store the jacket's own properties do. For GRCop-42 that is the
    printed alloy's 0.2 percent yield, the lower of a manufacturer's table and NASA's wrought curve;
    an alloy the store holds only a
    room-temperature value for is held flat, which the store's own `measured` map records.

    Parameters:
    -----------
    material : str
        Jacket alloy, a canonical name or an alias the materials store recognizes.
    temperature : float
        Sizing temperature [K].

    Returns:
    --------
    float
        Yield strength [Pa].

    '''

    curves = wallMaterialCurves(material if isinstance(material, str) else 'GRCop-42')
    return float(np.interp(temperature, curves['temperatureK'], curves['yieldStrength']))

# The radial port from each down channel into a multi-pass jacket's inlet manifold is drawn a
# little narrower than the channel's bore. Two cylinders of one radius whose axes cross square meet
# along two ellipses that touch, the degenerate case of a boolean; at 0.95 the port's sides stand
# clear of the channel's.
portOverBore = 0.95

def manifoldPortLayout(xWall, rWall, downRadius, upRadius, hotWallThickness: float,
                       shellThickness: float, lift: float = 0.0) -> dict:

    '''

    Where a multi-pass jacket's inlet manifold ports leave the down channels and where its scroll
    stands on the shell.

    The down family starts at the inlet station. Each down channel's port is a straight tube
    square to the wall, its axis one channel radius aft of the channel's forward end so the port's
    forward side stands just aft of the end. It runs from the channel's centerline out through the
    shell and across a lift to the scroll's bore, whose lowest point is the anchor, and on into the
    bore by its own radius. The scroll grows its sections from the anchor along the same normal, so
    the bore stands the lift off the shell all round. The lift keeps the bore off the shell's
    surface: a bore tangent to it would touch the jacket along a line, a degenerate contact for the
    boolean that joins them, where with the lift less than the scroll's wall the wall overlaps the
    shell instead.

    Parameters:
    -----------
    xWall, rWall : array_like
        The down family's stretch of hot wall, inlet station first [m].
    downRadius, upRadius : array_like
        Down and up channel radius on those stations [m].
    hotWallThickness, shellThickness : float
        [m], the shell's over the port.
    lift : float
        How far the bore's lowest point stands off the shell's outer surface [m].

    Returns:
    --------
    dict
        'portRadius' [m]; 'start', 'anchor', 'end' as (axial, radial) points [m]; 'direction' the
        unit normal as (axial, radial); 'tilt' the normal's lean from radial toward +axial [rad];
        'forwardEnd' the down channel's forward end as an axial position [m].

    '''

    x, r = np.asarray(xWall, dtype = float), np.asarray(rWall, dtype = float)
    downRadius = np.asarray(downRadius, dtype = float)
    upRadius = np.asarray(upRadius, dtype = float)
    arc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(r)))])
    dx, dr = np.gradient(x), np.gradient(r)
    length = np.hypot(dx, dr)
    normalX, normalR = -dr / length, dx / length

    s = float(downRadius[0])
    wall = np.array([np.interp(s, arc, x), np.interp(s, arc, r)])
    normal = np.array([np.interp(s, arc, normalX), np.interp(s, arc, normalR)])
    normal /= np.linalg.norm(normal)
    down, up = float(np.interp(s, arc, downRadius)), float(np.interp(s, arc, upRadius))
    portRadius = portOverBore * float(downRadius[0])

    start = wall + (hotWallThickness + down) * normal
    anchor = wall + (hotWallThickness + 2.0 * up + shellThickness + lift) * normal
    return {'portRadius': portRadius, 'start': start, 'anchor': anchor,
            'end': anchor + portRadius * normal, 'direction': normal,
            'tilt': float(np.arctan2(normal[0], normal[1])),
            'forwardEnd': float(x[0])}

def manifoldCollarOutline(layout: dict, tongueRadius: float, wallThickness: float) -> list:

    '''

    The meridional outline of the collar that closes a manifold's ports in between the shell and
    the scroll.

    The scroll's wall overlaps the shell along the circle its bore stands over and curves away from
    the shell either side of it. Where the scroll is small that overlap is no wider than a port, so
    a port's fore and aft edges would cross open space between the two. The collar is a ring of
    metal filling that space: a band square to the wall, centered on the ports' axis, a wall
    thickness wider than a port on each side. It starts on the channels' centerline, inside the
    jacket, and stops a tenth of a wall past where the smallest section's bore meets a port's edge.
    There its corners lie inside the scroll's wall at every section, since a bore of radius rho
    rises rho - sqrt(rho^2 - R^2) at a port's edge R, which is above the outside of its wall at
    R plus the wall for any rho over R.

    Parameters:
    -----------
    layout : dict
        From `manifoldPortLayout`.
    tongueRadius : float
        Bore radius of the scroll's smallest section [m].
    wallThickness : float
        Metal the collar holds beside each port [m].

    Returns:
    --------
    list
        The closed outline as (axial, radial) pieces in loop order, four straight edges.

    '''

    normal = np.asarray(layout['direction'], dtype = float)
    along = np.array([normal[1], -normal[0]])
    portRadius = float(layout['portRadius'])
    half = portRadius + wallThickness
    rise = tongueRadius - np.sqrt(max(tongueRadius**2 - portRadius**2, 0.0)) + 0.1 * wallThickness
    start, top = np.asarray(layout['start'], dtype = float), np.asarray(layout['anchor'], dtype = float) + rise * normal
    corners = [start - half * along, start + half * along, top + half * along, top - half * along]
    return [(np.array([first[0], last[0]]), np.array([first[1], last[1]]))
            for first, last in zip(corners, corners[1:] + corners[:1])]

def portTube(start, end, radius: float, angle: float, numAround: int, numAlong: int = 5) -> tuple:

    '''

    A straight round tube between two meridional points, turned to an angle about the axis.

    Parameters:
    -----------
    start, end : array_like
        The tube's axis ends as (axial, radial) points [m].
    radius : float
        [m].
    angle : float
        Angular position about the nozzle axis [rad].
    numAround, numAlong : int
        Points round each section, the first repeated last, and sections along the tube.

    Returns:
    --------
    tuple
        (x, y, z) arrays of shape (numAround, numAlong), section on axis 0 as a channel's [m].

    '''

    start, end = np.asarray(start, dtype = float), np.asarray(end, dtype = float)

    def toSpace(point):

        return np.array([point[0], point[1] * np.cos(angle), point[1] * np.sin(angle)])

    first, last = toSpace(start), toSpace(end)
    axis = (last - first) / np.linalg.norm(last - first)
    across = np.array([0.0, -np.sin(angle), np.cos(angle)])
    other = np.cross(axis, across)
    psi = np.linspace(0.0, 2.0 * np.pi, numAround)
    ring = radius * (np.cos(psi)[:, None] * across + np.sin(psi)[:, None] * other)
    centers = first + np.linspace(0.0, 1.0, numAlong)[:, None] * (last - first)
    grid = ring[:, None, :] + centers[None, :, :]
    return grid[..., 0], grid[..., 1], grid[..., 2]

def manifoldEndWall(xUpLine, rUpLine, upRadius, hotWallThickness: float, slot: float,
                    forwardEnd: float, downRadius: float, xJacketWall, rJacketWall) -> float:

    '''

    The metal that closes a down channel's forward end, along the wall [m].

    Forward of the inlet manifold the up channels have the whole pitch, and where one grows wider
    than its own slot it reaches across the down channel's line. The end wall is how far forward of
    the down channel's end the nearer up channel first reaches into the band the down channel's
    bore would sweep if it carried on forward: on the surface the centerlines run on, the up
    channel's half width against the distance between the two centerlines round the
    circumference, less the down channel's radius. An up channel that never reaches the band leaves
    the jacket's whole length ahead of the end, which is what is returned.

    Parameters:
    -----------
    xUpLine, rUpLine : array_like
        The up channels' wall line, injector face first [m].
    upRadius : array_like
        Up channel radius on it [m].
    hotWallThickness : float
        [m].
    slot : float
        Angle between an up channel and the down channel beside it [rad].
    forwardEnd : float
        Axial position of the down channel's forward end [m].
    downRadius : float
        Down channel radius there [m].
    xJacketWall, rJacketWall : array_like
        The jacketed hot wall, along which the distance is measured [m].

    '''

    x, r = np.asarray(xUpLine, dtype = float), np.asarray(rUpLine, dtype = float)
    radius = np.asarray(upRadius, dtype = float)
    dx, dr = np.gradient(x), np.gradient(r)
    centerline = r + (hotWallThickness + radius) * dx / np.hypot(dx, dr)
    xWall, rWall = np.asarray(xJacketWall, dtype = float), np.asarray(rJacketWall, dtype = float)
    arc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(xWall), np.diff(rWall)))])
    # Over the jacket only: an interface's flare turns back on itself in x
    dense = np.linspace(float(xWall[0]), forwardEnd, 4001)
    onJacket = (x >= xWall[0] - 1e-12) & (x <= xWall[-1] + 1e-12)
    halfWidth = np.interp(dense, x[onJacket], radius[onJacket])
    reach = np.interp(dense, x[onJacket], centerline[onJacket]) * slot - downRadius
    crossing = np.flatnonzero(halfWidth >= reach)
    start = dense[crossing[-1]] if crossing.size else float(xWall[0])
    return float(np.interp(forwardEnd, xWall, arc) - np.interp(start, xWall, arc))

def unfolded(line: np.ndarray, facing: np.ndarray) -> np.ndarray:

    '''

    A line stood off a climb, without the loops an offset makes and never behind the face it starts on.

    A line stood off a turn by more than the turn's radius folds back over itself. What is left of it is the line
    with each loop cut off where it crosses. Where a loop starts on the face itself the rest of the line passes behind
    the face, and it runs up the face instead as far as it does.

    Parameters:
    -----------
    line : numpy.ndarray
        (n, 2) points, the first on the face.
    facing : numpy.ndarray
        Unit normal of the face, toward the climb.

    Returns:
    --------
    numpy.ndarray
        The line itself where it neither crosses itself nor passes behind the face, and otherwise what is left of it, laid
        evenly along its length with as many points.

    '''

    def crossing(points: np.ndarray) -> tuple | None:

        '''The first two segments that cross, and where.'''

        start, step = points[:-1], np.diff(points, axis = 0)
        apart = start[None, :] - start[:, None]
        turn = step[:, None, 0] * step[None, :, 1] - step[:, None, 1] * step[None, :, 0]
        with np.errstate(divide = 'ignore', invalid = 'ignore'):
            onFirst = (apart[..., 0] * step[None, :, 1] - apart[..., 1] * step[None, :, 0]) / turn
            onSecond = (apart[..., 0] * step[:, None, 1] - apart[..., 1] * step[:, None, 0]) / turn
        # Neighbors share a point and do not cross
        found = np.argwhere(np.triu((onFirst >= 0.0) & (onFirst <= 1.0) & (onSecond >= 0.0) & (onSecond <= 1.0), 2))
        if not len(found):
            return None
        first, second = found[0]
        return first, second, start[first] + onFirst[first, second] * step[first]

    left = line
    while (met := crossing(left)) is not None:
        first, second, place = met
        left = np.vstack([left[:first + 1], place, left[second + 1:]])
    ahead = (left - left[0]) @ facing
    behind = np.nonzero(ahead < -1e-9)[0]
    if len(behind):
        last = behind[-1]
        if last == len(left) - 1:
            left = np.vstack([left[0], left[-1] - ahead[-1] * facing])
        else:
            share = ahead[last] / (ahead[last] - ahead[last + 1])
            left = np.vstack([left[0], left[last] + share * (left[last + 1] - left[last]), left[last + 1:]])
    if left is line:
        return line
    along = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(left, axis = 0), axis = 1))])
    even = np.linspace(0.0, along[-1], len(line))
    return np.column_stack([np.interp(even, along, left[:, 0]), np.interp(even, along, left[:, 1])])

def shroudOutline(channel: tuple, xLine, rLine, interfaceCount: int, jacketEnd: str, wallPoint,
                  shellPoint, hotWallThickness: float, shellThickness: float,
                  xGasWall = None, rGasWall = None, sectionDegree: int = 3, numAlong: int = 161,
                  numAround: int = 96, firstStation: int = 0, climbWallThickness: float | None = None):

    '''

    The meridional outline of the shroud that carries the jacket along a flare's climb into its
    volute.

    Where the channels leave the wall for a volute, the jacket stops and the channels climb through
    the fillet and flare to the scroll with nothing round them. The shroud closes them in: it is the
    jacket carried along the climb, revolved, standing the hot wall off the channel on the side the
    gas wall was and the shell off it on the other, and never thinner than the jacket's full depth.
    A few stations carry the channel round the fillet, and its surface between them is the spline
    the STEP export fits through them, not a tube about any one curve, so the shroud is laid round
    that surface: the channel's fit is evaluated densely over the climb, each section is taken in
    the meridional plane, and the walls stand off its innermost and outermost reach along the
    normal of its centerline, taken across a channel radius either side, which on a circular arc is
    the exact normal. Near the jacket, where the channel runs along
    the wall, the jacket's depth carried along the wall line holds the shroud to the jacket's shell.
    The inner line never passes inside the gas-side wall the climb starts from. A shell thicker than the radius the climb
    turns in would fold the outer line over the jacket's own shell, so there the line runs up the jacket's end face (`unfolded`).

    The shroud starts on the jacket's own end face, so the two share it exactly, and ends a hot wall
    past the channel's farthest reach along the climb's last direction, so it closes the whole climb. The channel ends inside its volute's bore,
    and the shroud there is cut away with the passage when the bodies are joined, which opens the
    channel into the scroll; where the shroud reaches past the bore it joins the volute's metal or
    stands as a lip beside it.

    Parameters:
    -----------
    channel : tuple
        The channel's (x, y, z) grids, section on axis 0 and stations along axis 1 [m]. The sweep
        may cover part of the wall line, as a parent channel stops where it splits and a multi-pass
        jacket's up channel where its return bend starts; it covers the climb and the jacket's first
        station past it.
    xLine, rLine : array_like
        The interfaced wall line the channel's stations sit on, injector face first [m].
    interfaceCount : int
        Stations of the interface at this end of the line.
    jacketEnd : str
        'forward' for the interface at the injector face, 'aft' for the one at the aft end.
    wallPoint, shellPoint : array_like
        The jacket's end face at this end: its hot wall and shell points as (axial, radial) [m].
    hotWallThickness, shellThickness : float
        [m], the shell's at this end of the jacket.
    xGasWall, rGasWall : array_like | None
        The gas-side wall the inner line keeps outside of [m].
    sectionDegree : int
        Spline degree round the channel's section, as its STEP fit takes it.
    numAlong, numAround : int
        Points the channel's fit is evaluated at along the climb and round each section.
    firstStation : int
        The wall line's station the sweep's first section sits on.
    climbWallThickness : float | None
        What the wall on the gas side thickens to from the hot wall's over the first half of the climb, as far as the gas-side wall
        leaves it room [m]. None keeps the hot wall's.

    Returns:
    --------
    list | None
        The closed outline as (axial, radial) pieces in loop order: the inner line from the jacket
        out, the cap at its end, the outer line back, and the jacket's end face. None where the end
        has no interface.

    '''

    from scipy.interpolate import BSpline, make_interp_spline

    from .stepWriter import fitSweptSurface

    count = int(interfaceCount or 0)
    if count <= 0:
        return None
    stations = len(xLine)
    wallPoint, shellPoint = np.asarray(wallPoint, dtype = float), np.asarray(shellPoint, dtype = float)
    depthVector = shellPoint - wallPoint
    depth = float(np.linalg.norm(depthVector))
    grid = np.stack([np.asarray(values, dtype = float) for values in channel], axis = -1)
    fit = fitSweptSurface(grid, sectionDegree = sectionDegree, sweepDegree = 3)
    along = fit['alongParameters']
    xLine = np.asarray(xLine, dtype = float)[firstStation:firstStation + len(along)]
    rLine = np.asarray(rLine, dtype = float)[firstStation:firstStation + len(along)]

    # The jacket's end lies between the last interface station and the first jacketed one, and the
    # flare's end at the line's end, each counted on the sweep's own stations
    if jacketEnd == 'forward':
        last, first, flare = count - 1 - firstStation, count - firstStation, -firstStation
    else:
        last = stations - count - firstStation
        first, flare = last - 1, stations - 1 - firstStation
    if len(xLine) != grid.shape[1] or min(last, first, flare) < 0 or max(last, first, flare) >= len(along):
        raise ValueError(f'The channel sweep covers stations {firstStation} to '
                         f'{firstStation + grid.shape[1] - 1} of the wall line\'s {stations}, which '
                         f'leaves out the climb the shroud follows.')
    span = np.hypot(xLine[first] - xLine[last], rLine[first] - rLine[last])
    fraction = np.hypot(wallPoint[0] - xLine[last], wallPoint[1] - rLine[last]) / span
    jacketParameter = along[last] + np.clip(fraction, 0.0, 1.0) * (along[first] - along[last])
    flareParameter = along[flare]
    u = np.linspace(jacketParameter, flareParameter, numAlong)

    # The channel's fit over the climb, in the meridional plane
    rows = BSpline(fit['alongKnotVector'], np.moveaxis(fit['net'], 1, 0), fit['alongDegree'])(u)
    around = np.linspace(0.0, 1.0, numAround)
    points = BSpline(fit['aroundKnotVector'], np.moveaxis(rows, 1, 0), fit['aroundDegree'])(around)
    axial, radial = points[..., 0], np.hypot(points[..., 1], points[..., 2])     # (around, along)

    # Its centerline, and the normal to it toward the shell side, from the chord across a channel
    # radius either side, clipped at the climb's two ends
    center = np.column_stack([axial[:-1].mean(axis = 0), radial[:-1].mean(axis = 0)])
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(center, axis = 0), axis = 1))])
    window = float(np.mean(np.linalg.norm(points[:-1] - points[:-1].mean(axis = 0), axis = 2)))
    ahead, behind = np.minimum(arc + window, arc[-1]), np.maximum(arc - window, 0.0)
    step = np.column_stack([np.interp(ahead, arc, center[:, 0]) - np.interp(behind, arc, center[:, 0]),
                            np.interp(ahead, arc, center[:, 1]) - np.interp(behind, arc, center[:, 1])])
    tangent = step / np.linalg.norm(step, axis = 1)[:, None]

    # The end section is a flat circle square to the end station's direction, so its plane gives
    # the direction the shroud carries on past the channel's end
    endSection = grid[:, flare] if flare >= 0 else grid[:, -1]
    endCenter = endSection[:-1].mean(axis = 0)
    endNormal = np.linalg.svd(endSection[:-1] - endCenter)[2][-1]
    outward = np.array([endCenter[1], endCenter[2]]) / np.hypot(endCenter[1], endCenter[2])
    endTangent = np.array([endNormal[0], endNormal[1:] @ outward])
    endTangent /= np.linalg.norm(endTangent)
    if endTangent @ (center[-1] - center[0]) < 0.0:
        endTangent = -endTangent
    normal = np.column_stack([-tangent[:, 1], tangent[:, 0]])
    if normal[0] @ depthVector < 0.0:
        normal = -normal
    reach = (axial - center[:, 0]) * normal[:, 0] + (radial - center[:, 1]) * normal[:, 1]

    # The jacket's depth carried along the wall line, as the wall line falls on the same parameters
    wallSpline = make_interp_spline(along, np.column_stack([xLine, rLine]), k = 3)
    wall, tangent = wallSpline(u), wallSpline(u, nu = 1)
    wallNormal = np.column_stack([-tangent[:, 1], tangent[:, 0]])
    wallNormal /= np.linalg.norm(wallNormal, axis = 1)[:, None]
    if wallNormal[0] @ depthVector < 0.0:
        wallNormal = -wallNormal
    wallInner = np.sum((wall - center) * normal, axis = 1)
    wallOuter = np.sum((wall + depth * wallNormal - center) * normal, axis = 1)

    climbWall = hotWallThickness if climbWallThickness is None else climbWallThickness
    climbWall = hotWallThickness + (climbWall - hotWallThickness) * np.minimum(2.0 * arc / arc[-1], 1.0)
    innerOffset = np.minimum(reach.min(axis = 0) - climbWall, wallInner)
    outerOffset = np.maximum(reach.max(axis = 0) + shellThickness, wallOuter)
    inner = center + innerOffset[:, None] * normal
    outer = center + outerOffset[:, None] * normal

    # The inner line keeps outside the gas-side wall it climbs from
    if xGasWall is not None and rGasWall is not None:
        order = np.argsort(np.asarray(xGasWall, dtype = float))
        gasX, gasR = np.asarray(xGasWall, dtype = float)[order], np.asarray(rGasWall, dtype = float)[order]
        onWall = (inner[:, 0] >= gasX[0]) & (inner[:, 0] <= gasX[-1])
        inner[onWall, 1] = np.maximum(inner[onWall, 1], np.interp(inner[onWall, 0], gasX, gasR))
    # Each line starts on the jacket's end face, which stands as the shell does and not quite square to the channel. The first few
    # points off the normals can fall behind it, and with them the outline would run back over itself
    facing = np.array([-depthVector[1], depthVector[0]]) / depth
    facing *= np.sign(facing @ (wall[1] - wall[0]))

    def startedAt(line: np.ndarray, start: np.ndarray) -> np.ndarray:

        ahead, across = (line - start) @ facing, np.abs((line - start) @ depthVector) / depth
        clear = np.nonzero(ahead[1:] > 2.0 * across[1:])[0]
        first = 1 + (clear[0] if len(clear) else 0)
        # The two lines are read point for point, so what falls behind is laid on the way to the first clear one
        line[:first] = start + np.linspace(0.0, 1.0, first + 1)[:-1, None] * (line[first] - start)
        return line

    inner, outer = startedAt(inner, wallPoint), startedAt(outer, shellPoint)

    # The cap stands square to the climb's last direction, a hot wall past the channel's farthest
    # reach along it, which a channel wrapping round the axis as it climbs need not reach at its end
    # section alone
    endReach = float(np.max((axial - center[-1, 0]) * endTangent[0] + (radial - center[-1, 1]) * endTangent[1]))
    capReach = endReach + hotWallThickness
    inner = np.vstack([inner, inner[-1] + (capReach - (inner[-1] - center[-1]) @ endTangent) * endTangent])
    outer = np.vstack([outer, outer[-1] + (capReach - (outer[-1] - center[-1]) @ endTangent) * endTangent])
    # A shell thicker than the climb turns in folds the line it stands on
    outer = unfolded(outer, facing)

    return [(inner[:, 0], inner[:, 1]),
            (np.array([inner[-1, 0], outer[-1, 0]]), np.array([inner[-1, 1], outer[-1, 1]])),
            (outer[::-1, 0], outer[::-1, 1]),
            (np.array([shellPoint[0], wallPoint[0]]), np.array([shellPoint[1], wallPoint[1]]))]

def outlineSurface(pieces, numAround: int = 120) -> tuple:

    '''

    A closed meridional outline revolved about the axis, as a grid for the STL and the 3D views.

    Returns:
    --------
    tuple
        (x, y, z) arrays of shape (points round the outline, numAround), x along the axis [m].

    '''

    points = [np.column_stack(piece)[:-1] for piece in pieces]
    loop = np.vstack(points + [np.column_stack(pieces[0])[:1]])
    around = np.linspace(0.0, 2.0 * np.pi, numAround)
    x = loop[:, 0][:, None] * np.ones_like(around)
    return x, loop[:, 1][:, None] * np.cos(around), loop[:, 1][:, None] * np.sin(around)

# What a volute needs from the channel build it attaches to. The volute is grown onto the ends of
# the channels, so what it reads is geometry the sizing solve produced rather than configuration.

regenVoluteRules = (
    arrayRule('channelRadius', 'Channel radius distribution', units = 'm', positive = True),
    presentRule('xChannelCenterline2D', 'Channel centerline axial coordinate'),
    presentRule('rChannelCenterline2D', 'Channel centerline radius'),
)

def validateRegenVoluteInputs(state) -> None:

    '''

    Check that the channels a volute attaches to have been built.

    The rules are the table above, checked by `validation.applyRules`.

    Parameters:
    -----------
    state : RegenVoluteState
        The configuration to check.

    Raises:
    -------
    InvalidInputError
        On the first rule the configuration fails.

    '''

    applyRules(state, regenVoluteRules)

@dataclass
class RegenVoluteState:

    '''

    Everything the volute build reads, and everything it produces.

    The fields are grouped by how the build uses them: the channel ends and the volute definition
    it works from, and the scroll, shell and support surfaces it produces.

    Every field starts as None. One still None after a build is a volute that was not asked for,
    which is worth keeping rather than hiding behind an empty array.

    '''

    # -- What the volute build reads -- #
    channelCornerRadius:                   Any = None
    channelRadius:                         Any = None
    channelType:                           Any = None
    channelWidth:                          Any = None
    coolant:                               Any = None
    coolantExitPressure:                   Any = None
    coolantExitTemperature:                Any = None
    coolantInitialPressure:                Any = None
    coolantInitialTemperature:             Any = None
    coolantMassFlow:                       Any = None
    dataFolder:                            Any = None
    export:                                Any = None
    inletVoluteAlignment:                  Any = None
    inletVoluteCrossSection:               Any = None
    inletVolutePrintability:               Any = None
    inletVoluteSupportThickness:           Any = None
    jacketFlowDirection:                   Any = None
    material:                              Any = None
    # The volutes and lines are the structural jacket's alloy where it is not the liner's
    shellMaterial:                         Any = None
    inletVoluteTilt:                       Any = None
    makeInletVolute:                       Any = None
    makeOutletVolute:                      Any = None
    maxVoluteBore:                         Any = None
    minVoluteWallThickness:                Any = None
    nChannel:                              Any = None
    channelSplitBlend:                     Any = None
    numCSPointsVolute:                     Any = None
    numCSVolute:                           Any = None
    rChannelCenterline2D:                  Any = None
    rNozzleWall:                           Any = None
    outletVoluteAlignment:                 Any = None
    outletVoluteCrossSection:              Any = None
    outletVolutePrintability:              Any = None
    outletVoluteSupportThickness:          Any = None
    outletVoluteTilt:                      Any = None
    voluteFOS:                             Any = None
    voluteRelativeRoll:                    Any = None
    voluteRoofWall:                        Any = 'uniform'
    voluteScrollType:                      Any = None
    xChannelCenterline2D:                  Any = None
    xNozzleWall:                           Any = None
    # A multi-pass jacket takes its coolant in through a ring scroll on the shell over the down
    # channels' forward ends, which reads the circuit, the walls and the scroll's velocity
    coolantCircuitSolution:                Any = None
    hotWallThickness:                      Any = None
    shellThickness:                        Any = None
    shellThicknessTrimmed:                 Any = None
    xRegenNozzleInterfaced:                Any = None
    rRegenNozzleInterfaced:                Any = None
    xRegenNozzleTrimmed:                   Any = None
    rRegenNozzleTrimmed:                   Any = None
    xNozzleShell:                          Any = None
    rNozzleShell:                          Any = None
    inletManifoldVelocity:                 Any = None
    # Where each flare's climb runs on the interfaced line, for the shroud round it
    numInletInterfaceCS:                   Any = None
    numOutletInterfaceCS:                  Any = None
    xChannel:                              Any = None
    yChannel:                              Any = None
    zChannel:                              Any = None
    xChannelSplitA:                        Any = None
    yChannelSplitA:                        Any = None
    zChannelSplitA:                        Any = None
    inletVoluteSkirt:                      Any = None
    outletVoluteSkirt:                     Any = None
    # The build orientation and overhang limit a volute's roof and skirt are drawn to
    printTilt:                             Any = None
    printClocking:                         Any = None
    printOverhangAngle:                    Any = None
    printUnsupportedHole:                  Any = None
    # What the joints' fillets are sized to, a roofed bore's apex among them (blends)
    blends:                                Any = 'off'
    blendStressFactor:                     Any = None
    blendRadius:                           Any = None

    # The line from each throat to its fitting (feedLines), and what its wall and loss are read from
    inletLineFitting:                      Any = None
    inletLineSize:                         Any = None
    inletLineBore:                         Any = None
    inletLineLean:                         Any = None
    inletLineTurn:                         Any = None
    inletLineClocking:                     Any = None
    inletLineLength:                       Any = None
    inletLineForce:                        Any = None
    inletLineMoment:                       Any = None
    outletLineFitting:                     Any = None
    outletLineSize:                        Any = None
    outletLineBore:                        Any = None
    outletLineLean:                        Any = None
    outletLineTurn:                        Any = None
    outletLineClocking:                    Any = None
    outletLineLength:                      Any = None
    outletLineForce:                       Any = None
    outletLineMoment:                      Any = None
    lineBendRadius:                        Any = None
    climbWallThickness:                    Any = None
    yieldFOS:                              Any = None
    ultimateFOS:                           Any = None
    pressureFOS:                           Any = None
    printMachiningStock:                   Any = None
    channelSurfaceRoughness:               Any = None

    # -- Read and written as the volutes are grown -- #
    inletVoluteThroatArea:                 Any = None
    inletVoluteWallClearance:              Any = None
    inletVoluteVelocity:                   Any = None
    inletVoluteVelocityHead:               Any = None
    outletVoluteThroatArea:                Any = None
    outletVoluteWallClearance:             Any = None
    outletVoluteVelocity:                  Any = None
    outletVoluteVelocityHead:              Any = None
    inletVolute:                           Any = None
    outletVolute:                          Any = None
    xInletVolute:                          Any = None
    xInletVoluteShell:                     Any = None
    xInletVoluteSupportLower:              Any = None
    xInletVoluteSupportUpper:              Any = None
    xInletVoluteSupportWall:               Any = None
    xOutletVolute:                         Any = None
    xOutletVoluteShell:                    Any = None
    xOutletVoluteSupportLower:             Any = None
    xOutletVoluteSupportUpper:             Any = None
    xOutletVoluteSupportWall:              Any = None
    yInletVolute:                          Any = None
    yInletVoluteShell:                     Any = None
    yInletVoluteSupportLower:              Any = None
    yInletVoluteSupportUpper:              Any = None
    yInletVoluteSupportWall:               Any = None
    yOutletVolute:                         Any = None
    yOutletVoluteShell:                    Any = None
    yOutletVoluteSupportLower:             Any = None
    yOutletVoluteSupportUpper:             Any = None
    yOutletVoluteSupportWall:              Any = None
    zInletVolute:                          Any = None
    zInletVoluteShell:                     Any = None
    zInletVoluteSupportLower:              Any = None
    zInletVoluteSupportUpper:              Any = None
    zInletVoluteSupportWall:               Any = None
    zOutletVolute:                         Any = None
    zOutletVoluteShell:                    Any = None
    zOutletVoluteSupportLower:             Any = None
    zOutletVoluteSupportUpper:             Any = None
    zOutletVoluteSupportWall:              Any = None
    # A multi-pass jacket's inlet manifold: one down channel's port into the scroll, and the
    # metal that closes the down channel's forward end
    xInletPort:                            Any = None
    yInletPort:                            Any = None
    zInletPort:                            Any = None
    inletManifoldEndWall:                  Any = None
    # The ring of metal that closes the ports in between the shell and the scroll, as the closed
    # meridional outline it revolves (`manifoldCollarOutline`)
    inletCollarOutline:                    Any = None
    # The shroud that carries the jacket along each flare's climb into its volute, as the closed
    # meridional outline it revolves (`shroudOutline`)
    inletShroudOutline:                    Any = None
    outletShroudOutline:                   Any = None
    # The line from each throat to its fitting, a `feedLines.FeedLine`
    inletLine:                             Any = None
    outletLine:                            Any = None
    structuralMargins:                     Any = None

    # -- Produced by the build -- #

# The fields a build hands back to a Nozzle. Kept beside the class so that adding a field
# and forgetting to surface it is a one-line fix rather than a silent drop.
regenVoluteOutputs = (
    'inletVoluteThroatArea', 'inletVoluteVelocity', 'inletVoluteVelocityHead',
    'inletVoluteWallClearance', 'outletVoluteThroatArea', 'outletVoluteVelocity',
    'outletVoluteVelocityHead', 'outletVoluteWallClearance',
    'inletVolute', 'outletVolute', 'xInletVolute', 'xInletVoluteShell',
    'xInletVoluteSupportLower', 'xInletVoluteSupportUpper', 'xInletVoluteSupportWall',
    'xOutletVolute', 'xOutletVoluteShell', 'xOutletVoluteSupportLower',
    'xOutletVoluteSupportUpper', 'xOutletVoluteSupportWall', 'yInletVolute', 'yInletVoluteShell',
    'yInletVoluteSupportLower', 'yInletVoluteSupportUpper', 'yInletVoluteSupportWall',
    'yOutletVolute', 'yOutletVoluteShell', 'yOutletVoluteSupportLower',
    'yOutletVoluteSupportUpper', 'yOutletVoluteSupportWall', 'zInletVolute', 'zInletVoluteShell',
    'zInletVoluteSupportLower', 'zInletVoluteSupportUpper', 'zInletVoluteSupportWall',
    'zOutletVolute', 'zOutletVoluteShell', 'zOutletVoluteSupportLower',
    'zOutletVoluteSupportUpper', 'zOutletVoluteSupportWall',
    'xInletPort', 'yInletPort', 'zInletPort', 'inletManifoldEndWall', 'inletCollarOutline',
    'inletShroudOutline', 'outletShroudOutline', 'inletLine', 'outletLine', 'structuralMargins')

def shellAt(state, axial: float) -> float:

    '''

    The shell over the jacketed wall at an axial place [m]: the build's thickness at each station
    (`shellThicknessTrimmed`), linear between them, or `shellThickness` where the build set none.

    '''

    profile, stations = state.shellThicknessTrimmed, state.xRegenNozzleTrimmed
    if profile is None or stations is None or len(profile) != len(stations):
        return float(state.shellThickness)
    return float(np.interp(axial, np.asarray(stations, dtype = float), np.asarray(profile, dtype = float)))

def solveRegenVolutes(state):

    '''

    Generate inlet and outlet volute geometries for regenerative cooling channels.

    This method creates the manifold geometry that interfaces the cooling channels
    with external feedlines. It requires generateRegenChannels() to be called first.

    Raises:
        InvalidInputError: If prerequisites are not met or inputs are invalid
        RegenGeometryError: If required channel geometry data is missing
        NumericalInstabilityError: If channel geometry contains non-finite values
        VoluteGenerationError: If volute generation fails

    '''

    # Validate inputs before volute generation
    validateRegenVoluteInputs(state)

    def portCount(station: int) -> int:

        '''

        Channel ports at one end: the parent count, or twice it past a channel split.

        A volute cannot gather channels partway through a split, where each pair is one passage
        becoming two, so an end there is refused.

        '''

        blend = state.channelSplitBlend
        progress = 0.0 if blend is None else float(np.asarray(blend)[station])
        if 0.0 < progress < 1.0:
            raise VoluteGenerationError(
                message = (f'The jacket ends partway through its channel split, {100*progress:.0f} '
                           f'percent of the way from one channel to two, where no volute can gather '
                           f'it. Move the split or the end of the jacket.'),
                context = createErrorContext(station = station, splitProgress = progress),
                voluteType = 'inlet/outlet', failureMode = 'endInsideSplit')
        return int(state.nChannel) * (2 if progress > 0.0 else 1)

    def portDiameter(station: int) -> float:

        '''The diameter of the round port matching the channel at one end [m].'''

        corner = state.channelCornerRadius
        corner = 0.0 if corner is None or not np.isfinite(corner) else corner

        return float(equivalentDiameter(state.channelType, state.channelRadius[station],
                                        width = state.channelWidth[station], cornerRadius = corner))

    # ------------- #
    # -- METHODS -- #
    # ------------- #

    def wallClearance(side: str, volute, alignment: str) -> float:

        '''

        Smallest radial gap between the built scroll and the gas-side wall [m].

        The scroll is placed on the channel port, and the alignment then decides which way its
        growing sections reach. An alignment that reaches inward puts the largest sections into
        the nozzle, which is a clash rather than a packaging preference, so it is refused here
        rather than drawn.

        Parameters:
        -----------
        side : str
            `inlet` or `outlet`, for the message a refusal carries.
        volute : Volute
            The built scroll, whose own axis is the nozzle axis.
        alignment : str
            The anchor the sections were aligned by.

        Returns:
        --------
        float
            Minimum clearance [m], negative where the scroll is inside the wall.

        Raises:
        -------
        VoluteGenerationError
            When any part of the scroll or its shell sits inside the wall.

        '''

        if state.xNozzleWall is None or state.rNozzleWall is None:
            return None

        order = np.argsort(np.asarray(state.xNozzleWall, dtype = float))
        wallX = np.asarray(state.xNozzleWall, dtype = float)[order]
        wallR = np.asarray(state.rNozzleWall, dtype = float)[order]

        clearance = np.inf
        for axial, first, second in ((volute.zVolute, volute.xVolute, volute.yVolute),
                                     (volute.zShell, volute.xShell, volute.yShell)):
            if np.size(axial) == 0:
                continue
            x = np.asarray(axial, dtype = float).ravel()
            r = np.sqrt(np.asarray(first, dtype = float).ravel()**2
                        + np.asarray(second, dtype = float).ravel()**2)
            wall = np.interp(x, wallX, wallR, left = np.nan, right = np.nan)
            gap = np.nanmin(r - wall)
            clearance = min(clearance, float(gap)) if np.isfinite(gap) else clearance

        if np.isfinite(clearance) and clearance < 0.0:
            raise VoluteGenerationError(
                message = (f'The {side} scroll reaches {abs(clearance)*1e3:.2f} mm inside the '
                           f'gas-side wall. The scroll is placed on the channel port it meets, so '
                           f'the alignment decides which way its sections grow from there: '
                           f'{alignment!r} grows them toward the nozzle. An alignment that grows '
                           f'them outward clears it.'),
                context = createErrorContext(
                    clearance = clearance,
                    alignment = alignment,
                    scrollRadius = volute.voluteScrollRadius,
                    throatArea = float(np.max(volute.crossSectionalArea))),
                voluteType = side,
                failureMode = 'scrollInsideWall')

        return clearance if np.isfinite(clearance) else None

    def scrollThroat(side: str, station: int, tongueDiameter: float, temperature: float, pressure: float) -> tuple:

        '''

        Throat area the constant velocity law asks for, and what the scroll runs at.

        The tongue is fixed by the port it meets, so the throat is what the law sets: the flow a
        run carries is linear in the ports it has passed, which holds the velocity constant only
        when the throat is the tongue times the ports that run serves. A ring serves half of them
        each way, a cutwater all of them.

        Parameters:
        -----------
        side : str
            `inlet` or `outlet`, for the message a refusal carries.
        station : int
            Channel station the volute attaches to.
        tongueDiameter : float
            Hydraulic diameter of the tongue section [m].
        temperature, pressure : float
            Coolant state in the scroll, for the density the velocity is read at.

        Returns:
        --------
        tuple
            Throat area [m^2], velocity [m/s] and velocity head [Pa]. Velocity and head are None
            when no coolant is named.

        Raises:
        -------
        VoluteGenerationError
            When the law asks for a throat wider than `maxVoluteBore`.

        '''

        family = str(state.inletVoluteCrossSection if side == 'inlet'
                     else state.outletVoluteCrossSection).lower()
        scrollType = str(state.voluteScrollType).lower()

        tongueArea = sectionArea(family, hydraulicDiameter = tongueDiameter)
        ports = portCount(station)
        throatArea = constantVelocityThroatArea(tongueArea, ports, scrollType)
        bore = 2.0*np.sqrt(throatArea/np.pi)

        if state.maxVoluteBore is not None and np.isfinite(state.maxVoluteBore) \
                and bore > state.maxVoluteBore:
            raise VoluteGenerationError(
                message = (f'The constant velocity law asks for a {side} scroll throat of '
                           f'{bore*1e3:.1f} mm bore, past the {state.maxVoluteBore*1e3:.1f} mm '
                           f'limit. The throat is the tongue times the ports one run serves, and '
                           f'the tongue is set by the channel port it meets: '
                           f'{portDiameter(station)*1e3:.2f} mm at station {station}. A port that '
                           f'size cannot be fed at constant velocity by a scroll that fits. '
                           f'Reduce the channel size at that end, or raise maxVoluteBore and '
                           f'accept the scroll it asks for.'),
                context = createErrorContext(
                    throatBore = bore,
                    maxVoluteBore = state.maxVoluteBore,
                    channelPortDiameter = portDiameter(station),
                    portsPerRun = portsPerScroll(ports, scrollType),
                    scrollType = scrollType),
                voluteType = side,
                failureMode = 'throatBeyondLimit')

        velocity, head = None, None
        if state.coolant is not None and state.coolantMassFlow is not None:
            density = float(fluidProps(state.coolant, 'TP', 'D', temperature, pressure))
            runFlow = state.coolantMassFlow*portsPerScroll(ports, scrollType) / ports
            velocity = runFlow/(density*throatArea)
            head = 0.5*density*velocity**2
            drop = float(state.coolantInitialPressure - state.coolantExitPressure)
            print(f'  {side} scroll: throat {throatArea*1e6:.0f} mm2 ({bore*1e3:.1f} mm bore), '
                  f'{velocity:.1f} m/s, velocity head {head/1e3:.0f} kPa, '
                  f'{head/drop:.2f} times the jacket pressure drop')

        return throatArea, velocity, head

    # The end each volute sits at follows the coolant: a counterflow jacket takes it in at the aft
    # end of the channels, the last station, and gives it up at the injector face, the first; a
    # coflow jacket the reverse. The scroll's hand belongs to the end, so a volute at either end is
    # built the way the one usually there is.
    direction = state.jacketFlowDirection if isinstance(state.jacketFlowDirection, str) else 'counterflow'
    inletStation, outletStation = (-1, 0) if direction == 'counterflow' else (0, -1)
    scrollHand = {-1: 'ccw', 0: 'cw'}

    def gatherInlet(inletVolute) -> None:

        '''Roll the built inlet scroll by the relative roll and hand its arrays to the state.'''

        # relative roll
        for i in range(state.numCSVolute):
            inletVolute.xVolute[i,:], inletVolute.yVolute[i,:], inletVolute.zVolute[i,:] = DCM(eulerAngles = [0,0,np.deg2rad(state.voluteRelativeRoll)],
                                                                                            valueMatrix = [inletVolute.xVolute[i,:],
                                                                                                           inletVolute.yVolute[i,:],
                                                                                                           inletVolute.zVolute[i,:]])
            inletVolute.xShell[i,:],  inletVolute.yShell[i,:],  inletVolute.zShell[i,:]  = DCM(eulerAngles = [0,0,np.deg2rad(state.voluteRelativeRoll)],
                                                                                            valueMatrix = [inletVolute.xShell[i,:],
                                                                                                           inletVolute.yShell[i,:],
                                                                                                           inletVolute.zShell[i,:]])
            if inletVolute.circlePrintability == 'thick':
                inletVolute.xInternalSupportWall[i,:], inletVolute.yInternalSupportWall[i,:], inletVolute.zInternalSupportWall[i,:] = DCM(eulerAngles = [0,0,np.deg2rad(state.voluteRelativeRoll)],
                                                                                                valueMatrix = [inletVolute.xInternalSupportWall[i,:],
                                                                                                               inletVolute.yInternalSupportWall[i,:],
                                                                                                               inletVolute.zInternalSupportWall[i,:]])
                inletVolute.xInternalSupportFilletUpper[i,:], inletVolute.yInternalSupportFilletUpper[i,:], inletVolute.zInternalSupportFilletUpper[i,:] = DCM(eulerAngles = [0,0,np.deg2rad(state.voluteRelativeRoll)],
                                                                                                valueMatrix = [inletVolute.xInternalSupportFilletUpper[i,:],
                                                                                                               inletVolute.yInternalSupportFilletUpper[i,:],
                                                                                                               inletVolute.zInternalSupportFilletUpper[i,:]])
                inletVolute.xInternalSupportFilletLower[i,:], inletVolute.yInternalSupportFilletLower[i,:], inletVolute.zInternalSupportFilletLower[i,:] = DCM(eulerAngles = [0,0,np.deg2rad(state.voluteRelativeRoll)],
                                                                                                valueMatrix = [inletVolute.xInternalSupportFilletLower[i,:],
                                                                                                               inletVolute.yInternalSupportFilletLower[i,:],
                                                                                                               inletVolute.zInternalSupportFilletLower[i,:]])
            if inletVolute.circlePrintability == 'thin':
                inletVolute.xInternalSupportWall[i,:], inletVolute.yInternalSupportWall[i,:], inletVolute.zInternalSupportWall[i,:] = DCM(eulerAngles = [0,0,np.deg2rad(state.voluteRelativeRoll)],
                                                                                                valueMatrix = [inletVolute.xInternalSupportWall[i,:],
                                                                                                               inletVolute.yInternalSupportWall[i,:],
                                                                                                               inletVolute.zInternalSupportWall[i,:]])
                inletVolute.xInternalSupportFilletUpper[i,:], inletVolute.yInternalSupportFilletUpper[i,:], inletVolute.zInternalSupportFilletUpper[i,:] = DCM(eulerAngles = [0,0,np.deg2rad(state.voluteRelativeRoll)],
                                                                                                valueMatrix = [inletVolute.xInternalSupportFilletUpper[i,:],
                                                                                                               inletVolute.yInternalSupportFilletUpper[i,:],
                                                                                                               inletVolute.zInternalSupportFilletUpper[i,:]])

        ## gather results
        # save object
        state.inletVolute              = inletVolute
        # copy geometry arrays
        state.xInletVolute             = inletVolute.zVolute
        state.yInletVolute             = inletVolute.xVolute
        state.zInletVolute             = inletVolute.yVolute
        state.xInletVoluteShell        = inletVolute.zShell
        state.yInletVoluteShell        = inletVolute.xShell
        state.zInletVoluteShell        = inletVolute.yShell
        state.xInletVoluteSupportWall  = inletVolute.zInternalSupportWall
        state.yInletVoluteSupportWall  = inletVolute.xInternalSupportWall
        state.zInletVoluteSupportWall  = inletVolute.yInternalSupportWall
        state.xInletVoluteSupportUpper = inletVolute.zInternalSupportFilletUpper
        state.yInletVoluteSupportUpper = inletVolute.xInternalSupportFilletUpper
        state.zInletVoluteSupportUpper = inletVolute.yInternalSupportFilletUpper
        state.xInletVoluteSupportLower = inletVolute.zInternalSupportFilletLower
        state.yInletVoluteSupportLower = inletVolute.xInternalSupportFilletLower
        state.zInletVoluteSupportLower = inletVolute.yInternalSupportFilletLower

    def generateRegenInletVolute():

        print('Generating Inlet Volute:')

        # wall thickness sizing. The wall is proof tested at room temperature, where the alloy
        # is weaker than it is at hydrogen temperature, so it is sized on the warmer of the two.
        sizingTemperature = max(float(state.coolantInitialTemperature), ambientProofTemperature)
        hoopStressTarget = voluteYieldStrength(shellMaterialOf(state), sizingTemperature)/state.voluteFOS

        ## Create volute object
        # instantiate
        inletVolute = Volute()
        # cross section properties
        inletVolute.crossSectionType               = state.inletVoluteCrossSection
        inletVolute.circlePrintability             = state.inletVolutePrintability
        if state.inletVoluteSupportThickness is not None:
            inletVolute.supportThickness           = state.inletVoluteSupportThickness
        inletVolute.anchorBy                       = state.inletVoluteAlignment
        inletVolute.printabilityAngle              = state.inletVoluteTilt # [deg]
        inletVolute.crossSectionResolution         = state.numCSPointsVolute
        inletVolute.numCrossSections               = state.numCSVolute
        # scroll properties
        inletVolute.scrollDirection                = scrollHand[inletStation]
        # area distribution properties
        inletVolute.scrollType                     = state.voluteScrollType
        inletVolute.interfaceHydraulicDiameter     = portDiameter(inletStation)*tongueOverPort
        state.inletVoluteThroatArea, state.inletVoluteVelocity, state.inletVoluteVelocityHead = \
            scrollThroat('inlet', inletStation, inletVolute.interfaceHydraulicDiameter,
                         state.coolantInitialTemperature, state.coolantInitialPressure)
        inletVolute.expandedArea                   = state.inletVoluteThroatArea
        # The scroll is placed on the channel port it gathers, at the end of the flare rather than
        # at a station part way along it.
        inletVolute.voluteScrollRadius, inletVolute.axialOffset = scrollPlacement(
            state.inletVoluteCrossSection, inletVolute.interfaceHydraulicDiameter,
            state.inletVoluteAlignment, state.xChannelCenterline2D[inletStation],
            state.rChannelCenterline2D[inletStation], portDiameter(inletStation))
        # wall properties
        inletVolute.wallHoopStress                 = hoopStressTarget
        inletVolute.minWallThickness               = state.minVoluteWallThickness or 0.0
        inletVolute.pressureDifferential           = state.coolantInitialPressure
        inletVolute.roofOverhang                   = roofLimit('inlet', state.inletVoluteCrossSection)
        inletVolute.roofWall                       = state.voluteRoofWall
        inletVolute.alignWallBy                    = 'inner'
        # options
        inletVolute.export                         = 'off'

        # make geometry with error handling
        try:
            inletVolute.generateVolute()
        except Exception as e:
            raise VoluteGenerationError(
                message=f"Failed to generate inlet volute geometry: {str(e)}",
                context=createErrorContext(
                    scrollRadius=inletVolute.voluteScrollRadius,
                    axialOffset=inletVolute.axialOffset,
                    channelRadius=state.channelRadius[inletStation],
                    coolantPressure=state.coolantInitialPressure,
                    coolantTemperature=state.coolantInitialTemperature
                ),
                voluteType='inlet',
                failureMode=type(e).__name__
            ) from e

        state.inletVoluteWallClearance = wallClearance('inlet', inletVolute,
                                                       state.inletVoluteAlignment)

        gatherInlet(inletVolute)

    def generateRegenInletManifold():

        '''

        The inlet manifold of a multi-pass jacket: a ring scroll on the shell over the down
        channels' forward ends, fed at its throat and opening onto every down channel through a
        port square to the wall (`manifoldPortLayout`).

        The ports are not the scroll's tongue, so the throat is set by the scroll's velocity,
        `inletManifoldVelocity`, and the area law gives the tongue from it; a tongue narrower than
        the port it opens onto is widened to it, which slows the scroll. The scroll takes the inlet
        volute's section, alignment, supports, line and wall settings. Its sections grow square
        to the shell from the point where the ports break into it, so they are circles. The down
        channel's forward end is closed by the metal ahead of it (`manifoldEndWall`), which is
        held to the clamped-plate thickness over the port and the volute's wall floor.

        '''

        print('Generating Inlet Manifold:')

        circuit = state.coolantCircuitSolution
        downState, upState = circuit.down.state, circuit.up.state
        first = int(circuit.down.stations[0])
        if str(state.inletVoluteCrossSection).lower() != 'circle':
            raise VoluteGenerationError(
                message = (f'The inlet manifold of a multi-pass jacket stands on the sloped shell with '
                           f'its sections growing square to it, which is drawn for a circular section '
                           f'only, not {state.inletVoluteCrossSection!r}.'),
                context = createErrorContext(crossSection = state.inletVoluteCrossSection),
                voluteType = 'inlet', failureMode = 'manifoldSection')

        portDiameter = 2.0*portOverBore*float(np.asarray(downState.channelRadius)[0])

        sizingTemperature = max(float(state.coolantInitialTemperature), ambientProofTemperature)
        allowable = voluteYieldStrength(shellMaterialOf(state), sizingTemperature)/state.voluteFOS

        # The throat from the scroll's velocity, and the tongue the area law asks of it
        ports = circuit.down.channelCount
        scrollType = str(state.voluteScrollType).lower()
        perRun = portsPerScroll(ports, scrollType)
        density = float(np.atleast_1d(fluidProps(state.coolant, 'TP', 'D', state.coolantInitialTemperature,
                                                 state.coolantInitialPressure))[0])
        velocity = 30.0 if state.inletManifoldVelocity is None or not np.isfinite(state.inletManifoldVelocity) \
            else float(state.inletManifoldVelocity)
        runFlow = state.coolantMassFlow*perRun/ports
        throatArea = runFlow/(density*velocity)
        tongueDiameter = 2.0*np.sqrt(throatArea/perRun/np.pi)
        if tongueDiameter < portDiameter*tongueOverPort:
            tongueDiameter = portDiameter*tongueOverPort
            throatArea = constantVelocityThroatArea(sectionArea('circle', hydraulicDiameter = tongueDiameter),
                                                    ports, scrollType)
            print(f'  inlet manifold: a {velocity:.1f} m/s scroll leaves a tongue narrower than its '
                  f'{portDiameter*1e3:.2f} mm ports, so the tongue is widened to them')
            velocity = runFlow/(density*throatArea)
        bore = 2.0*np.sqrt(throatArea/np.pi)
        if state.maxVoluteBore is not None and np.isfinite(state.maxVoluteBore) and bore > state.maxVoluteBore:
            raise VoluteGenerationError(
                message = (f'The inlet manifold at {velocity:.1f} m/s asks for a throat of '
                           f'{bore*1e3:.1f} mm bore, past the {state.maxVoluteBore*1e3:.1f} mm limit. A '
                           f'faster scroll is a smaller one: raise inletManifoldVelocity or '
                           f'maxVoluteBore.'),
                context = createErrorContext(throatBore = bore, maxVoluteBore = state.maxVoluteBore,
                                             velocity = velocity),
                voluteType = 'inlet', failureMode = 'throatBeyondLimit')
        state.inletVoluteThroatArea = throatArea
        state.inletVoluteVelocity = velocity
        state.inletVoluteVelocityHead = 0.5*density*velocity**2
        drop = float(state.coolantInitialPressure - state.coolantExitPressure)
        print(f'  inlet manifold: throat {throatArea*1e6:.0f} mm2 ({bore*1e3:.1f} mm bore), '
              f'{velocity:.1f} m/s, velocity head {state.inletVoluteVelocityHead/1e3:.1f} kPa, '
              f'{state.inletVoluteVelocityHead/drop:.3f} times the circuit pressure drop')

        # The bore stands off the shell by half the wall its smallest section takes, so the scroll's
        # wall, never thinner there, overlaps the shell by at least the other half. A roofed wall grows
        # with its section, and the bore stands high enough that the throat's wall reaches no deeper
        # than the shell's outer half; the collar closes the ports across the lift either way.
        pressure = float(state.coolantInitialPressure)
        roofAngle = roofLimit('inlet', 'circle')
        roofRatio = 0.0 if roofAngle is None else roofShape(state.voluteRoofWall, pressure, allowable, roofAngle)[0]
        tongueWall = max(pressure*tongueDiameter/(2.0*allowable), float(state.minVoluteWallThickness or 0.0),
                         0.5*roofRatio*tongueDiameter)
        throatWall = 0.5*roofRatio*bore
        portShell = shellAt(state, float(np.asarray(downState.xRegenNozzleTrimmed)[0]))
        layout = manifoldPortLayout(
            downState.xRegenNozzleTrimmed, downState.rRegenNozzleTrimmed, downState.channelRadius,
            np.asarray(upState.channelRadius)[first:], state.hotWallThickness, portShell,
            lift = max(0.5*tongueWall, throatWall - 0.5*portShell))

        # The metal ahead of each down channel's forward end
        slot = 2*np.pi/(circuit.up.channelCount + circuit.down.channelCount)
        state.inletManifoldEndWall = manifoldEndWall(
            state.xRegenNozzleInterfaced, state.rRegenNozzleInterfaced, state.channelRadius,
            state.hotWallThickness, slot, layout['forwardEnd'], float(np.asarray(downState.channelRadius)[0]),
            state.xRegenNozzleTrimmed, state.rRegenNozzleTrimmed)
        required = max(layout['portRadius']*np.sqrt(0.75*float(state.coolantInitialPressure)/allowable),
                       float(state.minVoluteWallThickness or 0.0))
        if state.inletManifoldEndWall < required:
            raise VoluteGenerationError(
                message = (f'Forward of the inlet manifold the up channels widen into the down '
                           f'channels\' line {state.inletManifoldEndWall*1e3:.2f} mm ahead of their '
                           f'forward ends, which leaves less than the {required*1e3:.2f} mm of metal '
                           f'the ends need. Move the manifold aft, or give the jacket more channels.'),
                context = createErrorContext(endWall = state.inletManifoldEndWall, required = required),
                voluteType = 'inlet', failureMode = 'endWallThin')

        inletVolute = Volute()
        inletVolute.crossSectionType               = 'circle'
        inletVolute.circlePrintability             = state.inletVolutePrintability
        if state.inletVoluteSupportThickness is not None:
            inletVolute.supportThickness           = state.inletVoluteSupportThickness
        inletVolute.anchorBy                       = 'i'
        inletVolute.anchorTilt                     = layout['tilt']
        inletVolute.printabilityAngle              = state.inletVoluteTilt # [deg]
        inletVolute.crossSectionResolution         = state.numCSPointsVolute
        inletVolute.numCrossSections               = state.numCSVolute
        inletVolute.scrollDirection                = scrollHand[inletStation]
        inletVolute.scrollType                     = state.voluteScrollType
        inletVolute.interfaceHydraulicDiameter     = tongueDiameter
        inletVolute.expandedArea                   = throatArea
        # The bore's lowest point stands on the shell where the ports break in
        inletVolute.voluteScrollRadius             = float(layout['anchor'][1])
        inletVolute.axialOffset                    = float(layout['anchor'][0])
        inletVolute.wallHoopStress                 = allowable
        inletVolute.minWallThickness               = state.minVoluteWallThickness or 0.0
        inletVolute.pressureDifferential           = state.coolantInitialPressure
        inletVolute.roofOverhang                   = roofLimit('inlet', 'circle')
        inletVolute.roofWall                       = state.voluteRoofWall
        inletVolute.alignWallBy                    = 'inner'
        inletVolute.export                         = 'off'
        try:
            inletVolute.generateVolute()
        except Exception as e:
            raise VoluteGenerationError(
                message = f'Failed to generate inlet manifold geometry: {str(e)}',
                context = createErrorContext(scrollRadius = inletVolute.voluteScrollRadius,
                                             axialOffset = inletVolute.axialOffset,
                                             portRadius = layout['portRadius']),
                voluteType = 'inlet', failureMode = type(e).__name__) from e

        state.inletVoluteWallClearance = wallClearance('inlet', inletVolute, 'i')

        # One down channel's port, at the first down channel's angle; the rest are its pattern
        state.xInletPort, state.yInletPort, state.zInletPort = portTube(
            layout['start'], layout['end'], layout['portRadius'], slot,
            int(state.numCSPointsVolute))
        state.inletCollarOutline = manifoldCollarOutline(
            layout, 0.5*float(np.min(inletVolute.hydraulicDiameter)), tongueWall)

        gatherInlet(inletVolute)

    def generateRegenOutletVolute():

        print('Generating Outlet Volute:')

        # wall thickness sizing, on the warmer of the coolant and the ambient proof case
        sizingTemperature = max(float(state.coolantExitTemperature), ambientProofTemperature)
        hoopStressTarget = voluteYieldStrength(shellMaterialOf(state), sizingTemperature)/state.voluteFOS

        ## Create volute object
        # instantiate
        outletVolute = Volute()
        # cross section properties
        outletVolute.crossSectionType           = state.outletVoluteCrossSection
        outletVolute.circlePrintability         = state.outletVolutePrintability
        if state.outletVoluteSupportThickness is not None:
            outletVolute.supportThickness       = state.outletVoluteSupportThickness
        outletVolute.anchorBy                   = state.outletVoluteAlignment
        outletVolute.printabilityAngle          = state.outletVoluteTilt
        outletVolute.crossSectionResolution     = state.numCSPointsVolute
        outletVolute.numCrossSections           = state.numCSVolute
        # scroll properties
        outletVolute.scrollDirection            = scrollHand[outletStation]
        # area distribution properties
        outletVolute.scrollType                 = state.voluteScrollType
        outletVolute.interfaceHydraulicDiameter = portDiameter(outletStation)*tongueOverPort
        state.outletVoluteThroatArea, state.outletVoluteVelocity, state.outletVoluteVelocityHead = \
            scrollThroat('outlet', outletStation, outletVolute.interfaceHydraulicDiameter,
                         state.coolantExitTemperature, state.coolantExitPressure)
        outletVolute.expandedArea               = state.outletVoluteThroatArea
        # The outlet flare leaves the injector face as the mirror image of the inlet flare, so its
        # scroll is placed the same way on the port at the other end of the centerline.
        outletVolute.voluteScrollRadius, outletVolute.axialOffset = scrollPlacement(
            state.outletVoluteCrossSection, outletVolute.interfaceHydraulicDiameter,
            state.outletVoluteAlignment, state.xChannelCenterline2D[outletStation],
            state.rChannelCenterline2D[outletStation], portDiameter(outletStation))
        # wall properties
        outletVolute.wallHoopStress             = hoopStressTarget
        outletVolute.minWallThickness           = state.minVoluteWallThickness or 0.0
        outletVolute.pressureDifferential       = state.coolantExitPressure
        outletVolute.roofOverhang               = roofLimit('outlet', state.outletVoluteCrossSection)
        outletVolute.roofWall                   = state.voluteRoofWall
        outletVolute.alignWallBy                = 'inner'
        # options
        outletVolute.export                     = 'off'

        # make geometry with error handling
        try:
            outletVolute.generateVolute()
        except Exception as e:
            raise VoluteGenerationError(
                message=f"Failed to generate outlet volute geometry: {str(e)}",
                context=createErrorContext(
                    scrollRadius=outletVolute.voluteScrollRadius,
                    axialOffset=outletVolute.axialOffset,
                    channelRadius=state.channelRadius[outletStation],
                    coolantPressure=state.coolantExitPressure,
                    coolantTemperature=state.coolantExitTemperature
                ),
                voluteType='outlet',
                failureMode=type(e).__name__
            ) from e

        state.outletVoluteWallClearance = wallClearance('outlet', outletVolute,
                                                        state.outletVoluteAlignment)

        ## gather results
        # save object
        state.outletVolute              = outletVolute
        # copy geometry arrays
        state.xOutletVolute             = outletVolute.zVolute
        state.yOutletVolute             = outletVolute.xVolute
        state.zOutletVolute             = outletVolute.yVolute
        state.xOutletVoluteShell        = outletVolute.zShell
        state.yOutletVoluteShell        = outletVolute.xShell
        state.zOutletVoluteShell        = outletVolute.yShell
        state.xOutletVoluteSupportWall  = outletVolute.zInternalSupportWall
        state.yOutletVoluteSupportWall  = outletVolute.xInternalSupportWall
        state.zOutletVoluteSupportWall  = outletVolute.yInternalSupportWall
        state.xOutletVoluteSupportUpper = outletVolute.zInternalSupportFilletUpper
        state.yOutletVoluteSupportUpper = outletVolute.xInternalSupportFilletUpper
        state.zOutletVoluteSupportUpper = outletVolute.yInternalSupportFilletUpper
        state.xOutletVoluteSupportLower = outletVolute.zInternalSupportFilletLower
        state.yOutletVoluteSupportLower = outletVolute.xInternalSupportFilletLower
        state.zOutletVoluteSupportLower = outletVolute.yInternalSupportFilletLower
        state.outletVolute              = outletVolute

    # ------------------ #
    # -- DO THE THING -- #
    # ------------------ #

    def roofLimit(side: str, crossSection: str) -> float | None:

        '''

        The overhang limit a volute's roof is drawn at [deg], where it has one and its section is a circle:
        the wall is then sized to the stress the roofed ring carries (`roofCrown.roofShape`).

        '''

        if getattr(state, f'{side}VolutePrintability') != 'roof' or str(crossSection).lower() != 'circle':
            return None
        return float(state.printOverhangAngle or 45.0)

    def crossSectionOf(side: str) -> str:

        '''A scroll's section; a multi-pass jacket's inlet manifold is always a circle.'''

        manifold = side == 'inlet' and state.coolantCircuitSolution is not None
        return 'circle' if manifold else getattr(state, f'{side}VoluteCrossSection')

    def safetyFactors() -> SafetyFactors:

        return SafetyFactors(float(state.yieldFOS), float(state.ultimateFOS), state.pressureFOS)

    def warnNegative(margins: list) -> None:

        '''A warning for each margin under zero.'''

        for margin in margins:
            if margin.value < 0.0:
                if margin.quantity == 'strain':
                    load = f'The strain is {100*margin.stress:.2f} % against an elongation of {100*margin.strength:.1f} %'
                else:
                    load = f'The stress is {margin.stress/1e6:.0f} MPa against {margin.strength/1e6:.0f} MPa'
                warnings.warn(f'{margin.label}: the margin of safety is {margin.value:.2f}. {load} at a factor of {margin.factor:g}.',
                              stacklevel = 3)

    def voluteChecks(side: str) -> None:

        '''

        A scroll's margins under its coolant's pressure (`structuralMargins.voluteMargins`): its wall at the
        crotch, and its roof where it has one. A roof on a section that is not a circle is not checked.

        '''

        volute, crossSection = getattr(state, f'{side}Volute'), crossSectionOf(side)
        temperature, pressure = ((state.coolantInitialTemperature, state.coolantInitialPressure) if side == 'inlet'
                                 else (state.coolantExitTemperature, state.coolantExitPressure))
        yieldStrength, ultimate = strengths(shellMaterialOf(state), max(float(temperature), ambientProofTemperature))
        roofAngle = roofLimit(side, crossSection)
        if getattr(state, f'{side}VolutePrintability') == 'roof' and roofAngle is None:
            warnings.warn(f'The {side} volute\'s roof is not checked: the check is drawn for a circular section, '
                          f'not {crossSection!r}.', stacklevel = 2)
        body = 'inlet manifold' if side == 'inlet' and state.coolantCircuitSolution is not None else f'{side} volute'
        margins = voluteMargins(body, volute, float(pressure), yieldStrength, ultimate, safetyFactors(), roofAngle)
        state.structuralMargins = [*(state.structuralMargins or []), *margins]
        least = worst(margins)
        print(f'  {body}: wall {1e3*float(np.max(volute.wallThickness)):.2f} mm at its thickest, least margin {least.value:+.2f} '
              f'({least.check}, {least.mode})')
        warnNegative(margins)

    def shroudFor(side: str, station: int) -> None:

        '''The shroud round a flare's climb into a volute, at the end the volute sits at.'''

        if state.xRegenNozzleInterfaced is None or state.xNozzleShell is None or state.rNozzleShell is None:
            return
        end = 0 if station == 0 else -1
        count = state.numInletInterfaceCS if side == 'inlet' else state.numOutletInterfaceCS
        # The sweep that climbs at this end: the channel's from the injector face, or past a split
        # the first daughter's, which runs on the wall line's last stations
        channel, firstStation = (state.xChannel, state.yChannel, state.zChannel), 0
        if station != 0 and state.xChannelSplitA is not None:
            channel = (state.xChannelSplitA, state.yChannelSplitA, state.zChannelSplitA)
            firstStation = len(state.xRegenNozzleInterfaced) - np.shape(state.xChannelSplitA)[1]
        outline = shroudOutline(
            channel, state.xRegenNozzleInterfaced, state.rRegenNozzleInterfaced, count,
            'forward' if station == 0 else 'aft',
            (state.xRegenNozzleTrimmed[end], state.rRegenNozzleTrimmed[end]),
            (state.xNozzleShell[end], state.rNozzleShell[end]), state.hotWallThickness,
            shellAt(state, float(state.xRegenNozzleTrimmed[end])), state.xNozzleWall, state.rNozzleWall,
            sectionDegree = 3 if state.channelType == 'circle' else 1, firstStation = firstStation,
            climbWallThickness = state.climbWallThickness)
        setattr(state, f'{side}ShroudOutline', outline)

    def roofed(side: str) -> None:

        '''

        A volute whose printability is 'roof', its bore and its shell pointed toward the build
        direction (`printPreparation.roofedSweep`). The roof is drawn after the scroll is sized:
        the area law and the velocity are the section's own, and the roof adds void above the crown
        that neither counts. Its flat faces carry the pressure in bending, so a circular section's
        wall was sized to the roofed ring's stress (`roofCrown.roofShape`). Where the wall tapers, the
        shell's flats stand steeper than the bore's, and it thickens toward the apex. With the joints
        blended, the bore's apex is rounded (`blends.roundedApex`).

        '''

        if getattr(state, f'{side.lower()}VolutePrintability') == 'roof':
            volute = getattr(state, f'{side.lower()}Volute')
            steeper, rounding, limit = volute.roofShellAngle, None, roofLimit(side.lower(), crossSectionOf(side.lower()))
            if state.blends == 'on' and limit is not None:
                bore = 500.0*np.asarray(volute.hydraulicDiameter, dtype = float)
                wall = np.broadcast_to(1e3*np.asarray(volute.wallThickness, dtype = float), bore.shape)
                radius, factor, setBy = roundedApex(bore, wall, limit, steeper, settingsFor(state))
                volute.roofRounding = {'radius': radius, 'factor': factor, 'limit': setBy}
                rounding = 1e-3*radius
            reshape(side, 'Volute', lambda grids, up, limit: roofedSweep(*grids, up, limit, rounding))
            reshape(side, 'VoluteShell', lambda grids, up, limit: roofedSweep(*grids, up, steeper or limit))

    def lineFrom(side: str) -> None:

        '''

        The line between a volute's throat and its fitting (`feedLines.buildFeedLine`).

        The throat is the ring's first section, its largest. Its center and the way its sections grow
        come from the scroll's own anchor, and how far its outside reaches from the shell as drawn, a
        roof included. The coolant is at the scroll's state. The wall and the joint are sized to the
        least stress the volute's factor and the factors of safety allow, and the margins they end up
        with, under the pressure and whatever the feed system puts on the fitting, join the run's
        (`structuralMargins.lineMargins`).

        '''

        if getattr(state, f'{side}LineFitting') in (None, 'off'):
            return
        volute = getattr(state, f'{side}Volute')
        temperature, pressure = ((state.coolantInitialTemperature, state.coolantInitialPressure) if side == 'inlet'
                                 else (state.coolantExitTemperature, state.coolantExitPressure))
        density, viscosity, soundSpeed = (float(np.atleast_1d(fluidProps(state.coolant, 'TP', name, temperature, pressure))[0])
                                          for name in ('D', 'VIS', 'W'))

        radius = 0.5*float(volute.hydraulicDiameter[0])
        outward, along = volute._anchorOffset(radius)
        section = np.array([volute.xVolute[0, :-1].mean(), volute.yVolute[0, :-1].mean()])
        away = section/np.linalg.norm(section)
        center = np.array([volute.axialOffset + along, *((volute.voluteScrollRadius + outward)*away)])
        grown = np.array([along, *(outward*away)])
        # Sections centered on the scroll radius, or reaching in from it, stand on no inner line
        grown = grown/np.linalg.norm(grown) if outward > 0.0 else np.array([0.0, *away])
        shell = np.stack([getattr(state, f'{axis}{side.capitalize()}VoluteShell')[0] for axis in 'xyz'], axis = -1)

        lean = getattr(state, f'{side}LineLean')
        if lean is None:
            # Leaned to the overhang limit toward the build direction, a line prints with nothing inside it
            tilt = float(state.printTilt or 0.0)
            lean = 0.0 if tilt not in (0.0, 180.0) else \
                (1.0 if tilt == 0.0 else -1.0)*float(state.printOverhangAngle or 45.0)
        factors = safetyFactors()
        yieldStrength, ultimate = strengths(shellMaterialOf(state), max(float(temperature), ambientProofTemperature))
        line = buildFeedLine(
            side, fitting = getattr(state, f'{side}LineFitting'), size = getattr(state, f'{side}LineSize'),
            bore = getattr(state, f'{side}LineBore'), lean = float(lean), turn = float(getattr(state, f'{side}LineTurn')),
            clocking = float(getattr(state, f'{side}LineClocking')), length = float(getattr(state, f'{side}LineLength')),
            bendRatio = float(state.lineBendRadius), throatCenter = center, throatNormal = grown, throatRadius = radius,
            throatArea = float(getattr(state, f'{side}VoluteThroatArea')),
            scrollSection = shell, scrollWall = float(np.max(volute.wallThickness[0])),
            scrollVelocity = float(getattr(state, f'{side}VoluteVelocity')), runs = 2, massFlow = float(state.coolantMassFlow),
            density = density, viscosity = viscosity, soundSpeed = soundSpeed, pressure = float(pressure),
            allowable = lambda bore: pressureAllowable(bore, yieldStrength, ultimate, factors, float(state.voluteFOS)),
            minWall = float(state.minVoluteWallThickness or 0.0), roughness = float(state.channelSurfaceRoughness or 0.0),
            stock = float(state.printMachiningStock or 0.0), profile = (state.xNozzleShell, state.rNozzleShell),
            gasWall = (state.xNozzleWall, state.rNozzleWall))
        setattr(state, f'{side}Line', line)
        loss = line.loss
        print(f'  {side} line: {line.bore*1e3:.1f} mm bore, {line.wallThickness*1e3:.2f} mm wall, {line.length*1e3:.0f} mm to '
              f'its {line.ending}, {loss["velocity"]:.1f} m/s, {loss["drop"]/1e3:.0f} kPa lost, {line.pressure/1e6:.3f} MPa at the fitting')

        margins = lineMargins(line, yieldStrength, ultimate, factors, force = float(getattr(state, f'{side}LineForce')),
                              moment = float(getattr(state, f'{side}LineMoment')))
        state.structuralMargins = [*(state.structuralMargins or []), *margins]
        line.momentCapacity, line.weakestSection = lineMomentCapacity(line, yieldStrength, ultimate, factors)
        least = worst(margins)
        print(f'  {side} line: joint {line.jointWall*1e3:.2f} mm thick, least margin {least.value:+.2f} ({least.check}, {least.mode}), '
              f'takes {line.momentCapacity:.0f} N m at its fitting')
        if ultimate is None:
            warnings.warn(f'No ultimate strength of {shellMaterialOf(state)} is on record, so the {side} line has margins on yield only.',
                          stacklevel = 2)
        warnNegative(margins)

    def skirted(side: str) -> None:

        '''

        A volute whose skirt is on, its shell carried down to the jacket at the overhang limit
        (`printPreparation.skirtedSweep`). The foot runs down the middle of the jacket, between its
        hot wall and its shell, and past an end that flares into a volute down the middle of the
        shroud. A scroll that hangs over the plate rather than the jacket has nothing for a skirt to
        stand on, so it is left as it was and the run says so.

        '''

        if getattr(state, f'{side.lower()}VoluteSkirt') != 'on':
            return
        inside, outside = (np.column_stack(line).astype(float) for line in (
            (state.xRegenNozzleTrimmed, state.rRegenNozzleTrimmed), (state.xNozzleShell, state.rNozzleShell)))
        for outline in (state.inletShroudOutline, state.outletShroudOutline):
            if outline is None:
                continue
            # Its inner line runs from the jacket out to the cap and its outer line back, point for point
            climb = np.column_stack(outline[0]), np.column_stack(outline[2])[::-1]
            start, middle = 0.5 * (climb[0][0] + climb[1][0]), 0.5 * (inside + outside)
            if np.linalg.norm(start - middle[0]) < np.linalg.norm(start - middle[-1]):
                inside, outside = (np.vstack([run[:0:-1], line]) for run, line in zip(climb, (inside, outside)))
            else:
                inside, outside = (np.vstack([line, run[1:]]) for run, line in zip(climb, (inside, outside)))
        middle, depth = 0.5 * (inside + outside), 0.5 * np.linalg.norm(outside - inside, axis = 1)
        try:
            reshape(side, 'VoluteShell', lambda grids, up, limit: skirtedSweep(*grids, up, limit, middle.T, depth))
        except VoluteGenerationError as error:
            if not isinstance(error.__cause__, SkirtMissesJacket):
                raise
            warnings.warn(f'The {side.lower()} volute has no skirt: {error.__cause__}. Any support it needs can stand on '
                          'the plate.', stacklevel = 2)
            return
        # The skirt ties the scroll to the jacket, which carries the coolant at every temperature it reaches
        scroll = state.coolantInitialTemperature if side == 'Inlet' else state.coolantExitTemperature
        margins = skirtMargins(f'{side.lower()} skirt', shellMaterialOf(state), float(scroll),
                               (float(state.coolantInitialTemperature), float(state.coolantExitTemperature)))
        state.structuralMargins = [*(state.structuralMargins or []), *margins]
        warnNegative(margins)

    def reshape(side: str, body: str, shaped) -> None:

        '''One of a volute's grids given a shape drawn for the build direction and the overhang limit.'''

        try:
            up = axialUp(float(state.printTilt or 0.0))
            grids = shaped([getattr(state, f'{axis}{side}{body}') for axis in 'xyz'], up,
                           float(state.printOverhangAngle or 45.0))
        except ValueError as error:
            raise VoluteGenerationError(
                message = f'The {side.lower()} volute cannot be shaped to print: {error}.',
                context = createErrorContext(printTilt = state.printTilt, voluteType = side.lower())) from error
        for axis, grid in zip('xyz', grids):
            setattr(state, f'{axis}{side}{body}', grid)

    if state.makeInletVolute == 'on':

        if state.coolantCircuitSolution is not None:
            generateRegenInletManifold()
        else:
            generateRegenInletVolute()
            shroudFor('inlet', inletStation)
        roofed('Inlet')

    if state.makeOutletVolute == 'on':

        generateRegenOutletVolute()
        shroudFor('outlet', outletStation)
        roofed('Outlet')

    # A line joins the scroll as it stands before any skirt runs down from it
    state.structuralMargins = None
    for flag, side in ((state.makeInletVolute, 'inlet'), (state.makeOutletVolute, 'outlet')):
        if flag == 'on':
            voluteChecks(side)
    for flag, side in ((state.makeInletVolute, 'inlet'), (state.makeOutletVolute, 'outlet')):
        if flag == 'on':
            lineFrom(side)
    if state.inletLine is not None and state.outletLine is not None:
        linesClear(state.inletLine, state.outletLine)

    # A skirt stands on the jacket and both its shrouds, so it is drawn once they all are
    for flag, side in ((state.makeInletVolute, 'Inlet'), (state.makeOutletVolute, 'Outlet')):
        if flag == 'on':
            skirted(side)

    return state
