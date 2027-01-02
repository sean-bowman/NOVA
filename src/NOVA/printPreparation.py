# -- NOVA: Print Preparation -- #

'''

How the fused part prints in a chosen build orientation, and the shapes that let it.

A powder bed builds a part in layers on a plate. Each layer is laid on the one below, so a surface
that faces down at a shallow angle to the plate has little or nothing under it and needs a support
grown up to it, which is removed after the build. A support can only be removed from a surface it
can be reached at. The fused part's outside, its gas-side bore and its end faces can be reached; the
walls of its coolant passages cannot. An overhang on a passage wall has to print as drawn or the part
does not print.

This module reads the fused part's mesh (`fusedPart.MeshPart`) and says, for one build orientation:
- which surfaces face down past the overhang limit, gathered into regions;
- how wide each region is, against the widest a horizontal hole of the largest unsupported diameter
  leaves unsupported at its crown;
- which regions need an external support and which, on a passage wall, will not print;
- where each support stands and how tall it is;
- whether every coolant network has a way for unfused powder to leave, and whether the metal seals
  any pocket of it in;
- the narrowest passage, against the smallest hole the process holds open.

It also holds the shapes the part is given to print: the pointed roof that lets a volute's bore
print with nothing inside it, the skirt that carries a volute standing out over the part, and the
ring that squares a jacket end face and carries its machining stock (S7 of
docs/structuralGeometryRoadmap.md).

**Build orientation.** `printTilt` is the angle between the nozzle axis and the build direction (the
plate's normal, pointing away from it). At 0 the exit plane sits on the plate and the forward end is
up; at 180 the forward end is on the plate; at 90 the part lies on its side. `printClocking` says
which side of the part turns toward the plate as it tilts. In the export frame (`exports.exportFrame`,
the axis on X with the forward end toward +X), clocking 0 is the +Z side, where the contour files are
drawn, and a positive clocking turns right-handed about +X: the side at clocking c points along
(0, -sin c, cos c). The plate is the plane through the part's lowest point.

**Overhangs.** A facet faces down past the limit where its outward normal n and the build direction
b give -n.b > cos(limit): the facet is closer than the limit to lying flat and faces the plate. A
facet that lies on the plate is not an overhang. A facet within `angleTolerance` of the limit counts
as at it, which passes, so a 45 degree roof prints at a 45 degree limit. Flagged facets that share an
edge, and lie on the same kind of surface, are one region. A facet's kind comes from the body the
mesh kernel says it came from: the passages' surfaces are inside, every metal body's surface outside.

**Width.** A region's width is twice the greatest distance from a point of it to its edge, measured
in space. On the crown of a horizontal round hole of diameter D, the flagged arc runs `limit` either
side of the top, and its width is 2 D sin(limit / 2). A region no wider than that for the largest
unsupported hole prints without support; that is the limit every region is held to. The measure
reads a strip by its breadth and a patch by its span, wherever a region curves.

**Drains.** A coolant network drains where it reaches the outside through an open channel mouth, or
where it holds a volute bore, whose powder leaves through the feed or drain line joined at the
scroll throat (S2). A network with neither is a sealed cavity full of powder. So is a pocket: a
cavity whose walls all come from the metal bodies, left where they meet round a gap.

**Roofs.** A volute whose printability is 'roof' has the crown of its bore and of its shell
replaced by two lines tangent to the section at the overhang limit either side of the build
direction, meeting at an apex (`roofSection`): the convex hull of the section and the apex. A
circle of radius R becomes the squircle's teardrop, gaining R^2 (1 - pi / 4) of area with its apex
R sqrt(2) from the centre. The shell's roof lines are tangent to the shell at the same angles, so
they stand the wall's thickness off the bore's. Each section is roofed in its own meridional plane,
which holds the build direction only for a build along the axis, so a roof asks for a tilt of 0 or
180. The roof is drawn after the scroll is sized and is not counted by its area law or its hoop
wall.

**Skirts.** A volute on the side of the jacket hangs over whatever is below it, which for a scroll
near the forward end is the length of the bell. With its skirt on, each section of its shell is
carried down to the jacket along its tangent at the overhang limit, on the side away from the axis,
and the space between that line, the section and the jacket is metal (`skirtedSweep`). The line is
the shallowest that prints, so the skirt is the least metal that holds the section up. On the side
toward the axis it fills the crevice between the section and the jacket: as far round as the two
surfaces stand within `creviceAngle` of each other, and on until the section is `creviceWidth` clear
of the jacket. It stays on the part: what it replaces is a support cut away after the build. A scroll
whose line misses the jacket hangs over the plate, where its supports can stand, so it gets no skirt
and the run says so. Like a roof, a skirt is drawn in each section's meridional plane and asks for a
tilt of 0 or 180.

**End faces.** Each straight end face of the jacket that no shroud starts on and no channel opens
through takes a ring of revolution (`endFaceRing`): out to a plane normal to the axis beyond the
face's outer corner by the machining stock. A bell's jacket ends on the normal from its last wall
station, a few degrees off radial, so without the ring the face that stands on the plate touches it
along its inner edge only.

**Supports.** Under each outside region that needs one, a column drops from each facet down the
build direction to the first surface of the part below or to the plate (`supportColumns`), cast
against the part's mesh. The columns' envelope is the space a support fills; a lattice fills a
fraction of it.

**Smallest passage.** Each passage's section is measured at every station along it: twice the least
distance from the section's centroid to its outline, which is the diameter of a round section and
the short side of a rectangular one. A passage below the smallest printable hole may close as it
prints.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**The check is unvalidated: no part it passed or flagged has been compared with a build.** Its
geometry is held to closed forms in tests/testPrintPreparation.py. The down-facing area of a sphere
past the limit matches its spherical cap, and the crown of a horizontal round hole matches its arc
in area and its width 2 D sin(limit / 2), each to 0.5 percent on the meshes drawn there. A flat
face at the limit passes and one a degree shallower is flagged. The build direction follows the
stated convention for each tilt and clocking, and a round and a rectangular section measure their
diameter and short side. On parts fused by the mesh kernel, a ring bore 12 mm across whose section
has a square corner prints with the corner up and fails turned over, its crown within 2 percent
of the closed-form width. A roofed circle is the squircle to 1e-4 of its area, its apex R sqrt(2)
from the centre and both faces at the limit. A skirt under a circular section adds the area between
the circle, its tangent and the jacket, with the crevice beside the circle, to 0.2 percent on 1440
points round the section. On a straight jacket it is the same to 1e-9 m wherever the jacket's stations
fall, and it moves by no more than its scroll does as the scroll is carried past them. A scroll on a
ring that needs support without a skirt needs none with it. A stock ring adds its closed-form
volume of revolution to 1e-12. A support column's drop matches the vertical chord across a bore to
0.1 mm and the height above the plate exactly.

**The limits are inputs, not results.** The defaults are the basic L-PBF design rules in Gradl,
"Advanced and Additive Manufacturing Technologies for Liquid Rocket Engine Components", AIAA liquid
rocket engine training, NASA MSFC, 2020 (NTRS 20205004976), slide 18: features under 45 degrees to
the build plate normally require support; the largest unsupported hole is about 0.250 in
(6.35 mm); the smallest hole about 0.030 in (0.76 mm). They are general rules for the process, not
data for one alloy or machine. A coupon printed in the part's alloy on the machine that builds it
sets the values a part is held to, and is what would validate the check: overhangs and horizontal
holes either side of the limits, printed and read against what the check says of them.

What is not checked: residual stress and distortion, which depend on the scan strategy and the
support layout; the surface finish an overhang leaves; whether powder actually clears a long or
narrow passage, which a check of connectivity cannot say.

Lengths are millimeters in the export frame unless a name says otherwise.

Author: Sean Bowman

'''

# Standard library imports
import math
from dataclasses import dataclass

# Third-party imports
import numpy as np
from scipy.optimize import brentq

__all__ = ['PrintSettings', 'SkirtMissesJacket', 'announce', 'axialUp', 'buildDirection', 'checkPrint', 'endFace',
           'endFaceRing', 'findings', 'holeCrownWidth', 'overhangRegions', 'passageSizes', 'readOverhangs',
           'regionWidth', 'roofSection', 'roofedSweep', 'skirtedSweep', 'supportColumns', 'uprightRotation']

angleTolerance = 0.1            # [deg] how near the overhang limit a facet counts as at it
plateTolerance = 1.0e-3         # [mm] how near the plate a facet's corners lie to rest on it
edgeSpacing = 0.05              # [mm] spacing of the points a region's edge is measured at
creviceAngle = 30.0             # [deg] between a section's surface and the jacket's, past which the space between is no crevice
creviceWidth = 4.0e-3           # [m] how far a section stands off the jacket where its skirt ends, room for a fillet under it
creviceShare = 0.8              # [-] of the way from where the crevice opens to the point `creviceAngle` up, the most a skirt goes
buriedShare = 0.2               # [-] spacing weight of a skirt's points inside the jacket, against those on the section
regionsListed = 20              # regions the report lists, the largest first, of those that need action
viewFacets = 150_000            # facets of the overhangs kept on the nozzle for its 3D view, at most

#----------------------------------------------------------------------#
# -- Settings -- #
#----------------------------------------------------------------------#

@dataclass
class PrintSettings:

    '''

    The build orientation and the process's limits a part is checked against.

    Attributes:
    -----------
    tilt : float
        Angle between the nozzle axis and the build direction [deg]; 0 puts the exit plane on the
        plate.
    clocking : float
        Which side turns toward the plate as the part tilts [deg], about the forward axis from +Z.
    overhangAngle : float
        The shallowest angle to the plate a down-facing surface prints at without support [deg].
    unsupportedHole : float
        Diameter of the largest horizontal round hole that prints without support [mm].
    smallestHole : float
        Diameter of the smallest hole the process holds open [mm].
    machiningStock : float
        Metal added to each flat end face of the jacket, to be machined off [mm].

    '''

    tilt:            float = 0.0
    clocking:        float = 0.0
    overhangAngle:   float = 45.0
    unsupportedHole: float = 6.35
    smallestHole:    float = 0.762
    machiningStock:  float = 0.0

    def __post_init__(self):

        if not 0.0 <= self.tilt <= 180.0:
            raise ValueError(f'The print tilt runs from 0 to 180 degrees, not {self.tilt:g}.')
        if not 0.0 < self.overhangAngle < 90.0:
            raise ValueError(f'The overhang limit lies between 0 and 90 degrees, not {self.overhangAngle:g}.')
        if self.unsupportedHole <= 0.0 or self.smallestHole <= 0.0:
            raise ValueError('The largest unsupported hole and the smallest hole are positive diameters.')
        if self.machiningStock < 0.0:
            raise ValueError(f'The machining stock is a thickness, not {self.machiningStock:g}.')

def buildDirection(tilt: float, clocking: float = 0.0) -> np.ndarray:

    '''

    The build direction in the export frame, a unit vector pointing away from the plate.

    Parameters:
    -----------
    tilt : float
        Angle between the nozzle axis and the build direction [deg].
    clocking : float
        The side that turns toward the plate [deg], about +X from +Z.

    Examples:
    ---------
    >>> buildDirection(0.0)
    array([1., 0., 0.])

    '''

    t, c = math.radians(tilt), math.radians(clocking)
    side = np.array([0.0, -math.sin(c), math.cos(c)])
    return math.cos(t) * np.array([1.0, 0.0, 0.0]) - math.sin(t) * side

def holeCrownWidth(diameter: float, overhangAngle: float) -> float:

    '''

    The width, by `regionWidth`'s measure, of the overhang at the crown of a horizontal round hole.

    The crown's facets face down within `overhangAngle` of straight down, an arc of that half-angle
    about the top of the hole. Its centre lies 2 R sin(angle / 2) from either end in a straight line.

    Parameters:
    -----------
    diameter : float
        Of the hole [mm].
    overhangAngle : float
        The limit [deg].

    '''

    return 2.0 * diameter * math.sin(0.5 * math.radians(overhangAngle))

def uprightRotation(up: np.ndarray) -> np.ndarray:

    '''

    A rotation taking the export frame onto one standing on the plate: rows are two directions across
    the plate and the build direction, so `points @ R.T` puts the build height last.

    '''

    up = np.asarray(up, dtype = float) / np.linalg.norm(up)
    across = np.cross(up, [0.0, 0.0, 1.0] if abs(up[2]) < 0.9 else [0.0, 1.0, 0.0])
    across /= np.linalg.norm(across)
    return np.vstack([across, np.cross(up, across), up])

#----------------------------------------------------------------------#
# -- Pointed roofs -- #
#----------------------------------------------------------------------#

def roofSection(axial: np.ndarray, radial: np.ndarray, up: float, overhangAngle: float, rounding: float = 0.0) -> tuple:

    '''

    A closed convex section in a meridional plane with its crown replaced by a pointed roof.

    The crown is the part of the outline that faces the build direction closer than the overhang
    limit allows. The roof is the two lines tangent to the section whose outward normals stand the
    limit either side of the build direction, meeting at an apex: the convex hull of the section
    and the apex. A circle of radius R gains a roof of R^2 (1 - pi / 4) at a 45 degree limit and
    becomes the squircle's teardrop, its apex R sqrt(2) from the centre. The points keep their
    number: those on the crown move onto the two lines, the middle one to the apex. A rounded apex is
    the arc tangent to both lines, and the crown's points spread along it.

    Parameters:
    -----------
    axial, radial : numpy.ndarray
        The outline, its first point repeated last [any length unit].
    up : float
        +1 where the build direction is NOVA's own axial direction, -1 where it is the reverse.
    overhangAngle : float
        The limit [deg].
    rounding : float
        The apex's radius [the outline's unit], 0 for a sharp one.

    Returns:
    --------
    tuple
        The roofed outline (axial, radial), and the index of its apex, or None where the section
        needs no roof.

    '''

    axial, radial = np.array(axial, dtype = float), np.array(radial, dtype = float)
    closed = np.hypot(axial[0] - axial[-1], radial[0] - radial[-1]) <= 1e-12 * (1.0 + np.abs(axial).max())
    x, r = (axial[:-1], radial[:-1]) if closed else (axial, radial)
    count = len(x)
    limit = math.radians(overhangAngle)

    # The support lines: outward normals the limit either side of up, in (axial, radial)
    normals = np.array([[up * math.cos(limit), side * math.sin(limit)] for side in (1.0, -1.0)])
    reach = normals @ np.vstack([x, r])
    touch = np.argmax(reach, axis = 1)
    apex = np.linalg.solve(normals, reach[np.arange(2), touch])
    top = int(np.argmax(up * x))
    if up * (apex[0] - x[top]) <= 1e-9 * (1.0 + np.abs(x).max()):
        return axial, radial, None

    # The crown runs from one touch point to the other through the top
    def between(start: int, stop: int) -> list:

        return [(start + k) % count for k in range(1, (stop - start) % count)]

    first, second = between(touch[0], touch[1]), between(touch[1], touch[0])
    crown, (start, stop) = (first, touch) if top in first else (second, touch[::-1])
    if not crown:
        return axial, radial, None
    middle = len(crown) // 2
    begin, end = np.array([x[start], r[start]]), np.array([x[stop], r[stop]])
    if rounding > 0.0 and len(crown) >= 3:
        # Tangent to both lines, so no longer than the shorter of them allows
        rounding = min(rounding, 0.98 * min(math.dist(begin, apex), math.dist(end, apex)) / math.tan(limit))
        turn = np.linspace(limit, -limit, len(crown)) * (1.0 if begin[1] > end[1] else -1.0)
        x[crown] = apex[0] + up * rounding * (np.cos(turn) - 1.0 / math.cos(limit))
        r[crown] = apex[1] + rounding * np.sin(turn)
        if closed:
            x, r = np.append(x, x[0]), np.append(r, r[0])
        return x, r, crown[middle]
    for j, index in enumerate(crown):
        if j < middle:
            point = begin + (j + 1) / (middle + 1) * (apex - begin)
        elif j == middle:
            point = apex
        else:
            point = apex + (j - middle) / (len(crown) - middle) * (end - apex)
        x[index], r[index] = point
    if closed:
        x, r = np.append(x, x[0]), np.append(r, r[0])
    return x, r, crown[middle]

def roofedSweep(x: np.ndarray, y: np.ndarray, z: np.ndarray, up: float, overhangAngle: float, rounding = None) -> tuple:

    '''

    A swept body whose sections each lie in a meridional plane, every one of them roofed
    (`roofSection`): a volute's bore or its shell, for a build along the nozzle axis.

    Parameters:
    -----------
    x, y, z : numpy.ndarray
        (sections, points) in NOVA's own frame, one section a row [m].
    up : float
        +1 where the build direction is NOVA's own axial direction, -1 where it is the reverse.
    overhangAngle : float
        The limit [deg].
    rounding : array_like | None
        The apex's radius in each section [m], None for a sharp one.

    '''

    x, y, z = (np.array(values, dtype = float) for values in (x, y, z))
    rounding = np.zeros(x.shape[0]) if rounding is None else np.broadcast_to(np.asarray(rounding, dtype = float), x.shape[:1])
    for row in range(x.shape[0]):
        radius = np.hypot(y[row], z[row])
        # The section's meridional plane, at the clocking of its centre
        clocking = math.atan2(float(z[row].mean()), float(y[row].mean()))
        axial, radius, _ = roofSection(x[row], radius, up, overhangAngle, float(rounding[row]))
        x[row], y[row], z[row] = axial, radius * math.cos(clocking), radius * math.sin(clocking)
    return x, y, z

def axialUp(tilt: float) -> float:

    '''

    NOVA's own axial direction along the build direction, -1 at a tilt of 0 (the forward end up) and
    +1 at 180. A roof and a skirt are drawn in each section's meridional plane, which holds the build
    direction only when it runs along the axis.

    Raises:
    -------
    ValueError
        At any other tilt.

    '''

    if abs(tilt) < 1e-9:
        return -1.0
    if abs(tilt - 180.0) < 1e-9:
        return 1.0
    raise ValueError(f'a roof and a skirt are drawn for a build along the nozzle axis, printTilt 0 or 180, not {tilt:g}')

#----------------------------------------------------------------------#
# -- Volute skirts -- #
#----------------------------------------------------------------------#

class SkirtMissesJacket(ValueError):

    '''A scroll with no jacket under it at the overhang limit, so a skirt has nothing to stand on.'''

def _meets(start: np.ndarray, stop: np.ndarray, line: np.ndarray) -> tuple:

    '''

    Where a segment crosses a polyline: the fractions along the segment, ascending, and the place on
    the polyline of each, a segment's index plus the fraction along it.

    '''

    first, along, step = line[:-1], np.diff(line, axis = 0), stop - start
    across = step[0] * along[:, 1] - step[1] * along[:, 0]
    offset = first - start
    with np.errstate(divide = 'ignore', invalid = 'ignore'):
        fraction = (offset[:, 0] * along[:, 1] - offset[:, 1] * along[:, 0]) / across
        place = (offset[:, 0] * step[1] - offset[:, 1] * step[0]) / across
    inside = (np.abs(across) > 0.0) & (fraction >= 0.0) & (fraction <= 1.0) & (place >= 0.0) & (place <= 1.0)
    index = np.flatnonzero(inside)
    order = np.argsort(fraction[index])
    return fraction[index][order], (index + place[index])[order]

def _nearest(point: np.ndarray, line: np.ndarray) -> tuple:

    '''The point of a polyline nearest a given one, on a segment or at an end of one, and that segment's index.'''

    along = np.diff(line, axis = 0)
    share = np.sum((point - line[:-1]) * along, axis = 1) / np.maximum(np.sum(along**2, axis = 1), 1e-30)
    feet = line[:-1] + np.clip(share, 0.0, 1.0)[:, None] * along
    index = int(np.argmin(np.linalg.norm(feet - point, axis = 1)))
    return feet[index], index

def _between(line: np.ndarray, start: float, stop: float, last: np.ndarray) -> tuple:

    '''

    The way along a polyline from one place on it to another: the corners between the two and the
    point at the second, `last`, each with the segment that ends there.

    '''

    corners = np.arange(math.floor(start) + 1, math.ceil(stop))
    return np.vstack([line[corners], last]), np.append(corners, max(math.ceil(stop), 1)) - 1

def _clearOf(run: np.ndarray, arc: np.ndarray, side: float) -> tuple:

    '''

    The way along a polyline to the end it shares with an arc of a section, round that arc wherever
    the polyline is inside the section.

    Parameters:
    -----------
    run, arc : numpy.ndarray
        (points, 2), ending at the same point. The run starts outside the section.
    side : float
        +1 where the section lies to the left of the arc, -1 where it lies to the right.

    Returns:
    --------
    tuple : (points, legs), legs the segment of the run each step of the way is on, -1 on the arc.

    '''

    # Place on the run, whether it leaves the section there, place on the arc, and the point
    crossings = []
    for leg, (start, stop) in enumerate(zip(run, run[1:])):
        step = stop - start
        for fraction, place in zip(*_meets(start, stop, arc)):
            edge = arc[min(int(place), len(arc) - 2):][:2]
            along = edge[1] - edge[0]
            leaving = side * (along[0] * step[1] - along[1] * step[0]) <= 0.0
            crossings.append((leg + fraction, leaving, place, start + fraction * step))
    crossings.sort(key = lambda crossing: crossing[:3])

    way, legs, left, entered = [run[:1]], [], 0.0, None     # the places the run was left at and the arc entered at
    for at, leaving, place, point in [*crossings, (len(run) - 1.0, None, len(arc) - 1.0, run[-1])]:
        if entered is None and not leaving:
            points, segment = _between(run, left, at, point)
            entered = place
        elif entered is not None and (leaving is None or leaving and place > entered):
            points, segment = _between(arc, entered, place, point)
            segment, left, entered = np.full(len(segment), -1), at, None
        else:
            continue
        way.append(points)
        legs.append(segment)
    return np.vstack(way), np.concatenate(legs)

def _fallsAway(sections: np.ndarray, line: np.ndarray, up: float) -> float:

    '''

    How steeply the line down the middle of the jacket falls toward the axis beside a scroll [rad].

    It is read from the place on the line nearest a section's innermost point, on along the line to the height of the
    section's top, or to the line's end where that is lower. What the line does before that place lies under the scroll:
    a shroud that climbs to it is no fall. The least of any section counts, and 0 where the line runs along the axis or
    climbs away from it.

    '''

    falls = []
    for section in sections:
        beside, leg = _nearest(section[np.argmin(section[:, 1])], line)
        onward = np.vstack([beside, line[leg + 1:]])
        heights = up * (onward[:, 0] - beside[0])
        top = max(min(float(np.max(up * (section[:, 0] - beside[0]))), float(heights.max())), 1e-12)
        past = max(int(np.argmax(heights >= top)), 1)
        share = np.clip((top - heights[past - 1]) / max(heights[past] - heights[past - 1], 1e-12), 0.0, 1.0)
        falls.append(math.atan2(beside[1] - onward[past - 1, 1] - share * (onward[past, 1] - onward[past - 1, 1]), top))
    return max(min(falls), 0.0)

def _clearings(outlines: np.ndarray, low: int, line: np.ndarray, depth: np.ndarray) -> np.ndarray:

    '''

    Where each section first stands `creviceWidth` off the jacket, going up it from one of its points to its last.

    A small section may stand so far off only near its last point, or nowhere. It is left at `creviceShare` of the way, so
    that its skirt shrinks with the scroll and the points past the end keep room between them.

    Parameters:
    -----------
    outlines : numpy.ndarray
        (sections, points, 2), the part of each section a skirt could cover.
    low : int
        The point to start from. A section that is clear there already ends its skirt there.
    line, depth : numpy.ndarray
        The line down the middle of the jacket, and half the jacket's depth at each of its points.

    Returns:
    --------
    numpy.ndarray
        The place in each section, a point's index plus the fraction of the way to the next.

    '''

    def clear(point: np.ndarray) -> float:

        foot, leg = _nearest(point, line)
        share = np.linalg.norm(foot - line[leg]) / max(np.linalg.norm(line[leg + 1] - line[leg]), 1e-12)
        return float(np.linalg.norm(point - foot) - depth[leg] - share * (depth[leg + 1] - depth[leg]))

    places, most = [], low + creviceShare * (outlines.shape[1] - 1 - low)
    for outline in outlines:
        place = next((k for k in range(low, len(outline)) if clear(outline[k]) >= creviceWidth), None)
        if place is None:
            place = most
        elif place > low:
            start, step = outline[place - 1], outline[place] - outline[place - 1]
            place += brentq(lambda share: clear(start + share * step) - creviceWidth, 0.0, 1.0, xtol = 1e-12) - 1.0
        places.append(min(place, most))
    return np.array(places, dtype = float)

def _along(outline: np.ndarray, places) -> np.ndarray:

    '''The points of a polyline at the given places, each a point's index plus the fraction of the way to the next.'''

    return np.stack([np.interp(places, np.arange(len(outline)), outline[:, k]) for k in (0, 1)], axis = -1)

def skirtedSweep(x: np.ndarray, y: np.ndarray, z: np.ndarray, up: float, overhangAngle: float, middle: tuple,
                 depth: np.ndarray | None = None) -> tuple:

    '''

    A volute's shell whose sections, each in a meridional plane, stand on a skirt down to the jacket.

    Under each section the skirt runs from the point whose tangent stands at the overhang limit, on
    the side away from the axis, along that tangent down and in to the jacket. It fills everything
    between that line, the section and the jacket, so nothing under the section faces the plate past
    the limit. The line is the shallowest that prints, which makes the skirt the least metal that
    holds the section up.

    The skirt is part of the shell's own sections rather than a body beside it: it leaves the shell
    along a tangent, where two bodies would graze. Its foot goes on into the jacket to the line down
    the middle of it and follows that line back up, round the section wherever the section is the
    deeper of the two. It leaves the line at the point nearest its end, which is on the section
    `creviceAngle` above its innermost point. That fills the crevice where the section curves away
    from the jacket, which a port collar on the far side could close into a pocket of powder.
    The point it leaves the line at lies between the line's stations, and every part of the way
    moves with the section, so the foot does not step where a scroll shrinks past a station or
    dips into the line.

    The angle that matters is the one between the two surfaces. Where the jacket falls toward the axis
    under the section the crevice opens sooner, and on a roofed section the point `creviceAngle` up can
    be the apex, with the whole space under the roof's inner face below it. There the skirt ends where
    the section stands `creviceWidth` off the jacket. One that ended with the crevice would leave a
    ledge of a millimeter or two, and a fillet beside it would run from the ledge onto the roof and back.

    The middle is as deep as the foot can lie: a few points carry the path round the jacket's bends,
    and the chords between them have half the jacket's depth to stray in before one leaves it and
    seals a void. The passages are cut after the skirt is joined, so nothing of it is left in them.
    The points keep their number: those on the underside move onto the skirt, and each one keeps its
    place in every section, so the swept surface runs smoothly round the axis.

    Parameters:
    -----------
    x, y, z : numpy.ndarray
        (sections, points) in NOVA's own frame, one section a row, its first point repeated last [m].
    up : float
        +1 where the build direction is NOVA's own axial direction, -1 where it is the reverse.
    overhangAngle : float
        The limit [deg].
    middle : tuple
        The line down the middle of the jacket the foot runs on, (axial, radial) from one end to the
        other [m].
    depth : numpy.ndarray | None
        Half the jacket's depth at each point of that line [m]. Without it the skirt ends at
        `creviceAngle` whichever way the jacket runs.

    Raises:
    -------
    SkirtMissesJacket
        Where the skirt's line from a section misses the jacket.

    '''

    x, y, z = (np.array(values, dtype = float) for values in (x, y, z))
    clocking = np.arctan2(z.mean(axis = 1), y.mean(axis = 1))
    sections = np.stack([x[:, :-1], np.hypot(y, z)[:, :-1]], axis = -1)        # (sections, points, 2)
    count = sections.shape[1]
    line = np.column_stack(middle)
    # The way the part builds, without repeated points
    kept = np.flatnonzero(np.concatenate([[True], np.linalg.norm(np.diff(line, axis = 0), axis = 1) > 1e-9]))
    kept = kept if up * (line[-1, 0] - line[0, 0]) > 0.0 else kept[::-1]
    line = line[kept]
    limit = math.radians(overhangAngle)
    normal = np.array([-up * math.cos(limit), math.sin(limit)])
    downhill = np.array([-up * math.sin(limit), -math.cos(limit)])

    def common(reach: np.ndarray) -> int:

        '''The point that reaches farthest in the sections taken together, so it is the same in each.'''

        return int(np.argmax((reach - reach.max(axis = 1, keepdims = True)).sum(axis = 0)))

    def facing(above: float) -> int:

        '''The point where the sections' surface looks this far above the axis's side.'''

        return common(sections @ np.array([up * math.sin(above), -math.cos(above)]))

    above = math.radians(creviceAngle)
    touch, inner = common(sections @ normal), facing(above)
    lowest = common(-up * sections[..., 0])
    way = 1 if (lowest - touch) % count < (inner - touch) % count else -1
    covered = [(touch + way * k) % count for k in range((way * (inner - touch)) % count + 1)]
    outlines = sections[:, covered]

    # Where each section's skirt ends, and the one point of every section that stands there
    last = end = len(covered) - 1
    ends = np.full(len(sections), float(last))
    opens = inner if depth is None else facing(above - _fallsAway(sections, line, up))
    if opens != inner and opens in covered:
        ends = _clearings(outlines, covered.index(opens), line, np.asarray(depth, dtype = float)[kept])
        end = min(max(int(round(ends.mean())), 1), last - 1)
    under = covered[1:end]
    if len(under) < 3:
        raise ValueError('a section has too few points under it to carry a skirt')
    # Which side of its underside a section lies on, from the way its points turn round it
    ahead = np.roll(sections, -1, axis = 1)
    side = way * float(np.sign(np.sum(sections[..., 0] * ahead[..., 1] - sections[..., 1] * ahead[..., 0])))

    span = float(np.ptp(line[:, 0]) + np.ptp(line[:, 1]) + np.ptp(sections[..., 0]) + np.ptp(sections[..., 1]))
    for section, outline, ending in zip(sections, outlines, ends):
        start, stop = outline[0], _along(outline, ending)
        reach, place = _meets(start, start + span * downhill, line)
        if not len(reach):
            nearest = line[int(np.argmin(np.linalg.norm(line - start, axis = 1)))]
            if start[1] <= nearest[1]:
                continue                                    # already inside the jacket: nothing hangs over it
            raise SkirtMissesJacket(f'the line at {overhangAngle:g} degrees from under its section at a radius of '
                                    f'{1e3 * start[1]:.0f} mm misses the jacket')
        foot, arc = start + reach[0] * span * downhill, np.vstack([outline[:math.ceil(ending)], stop])

        # Up the middle line from the foot to the point nearest the skirt's end, then straight across to it
        onward = np.vstack([foot, line[min(int(place[0]) + 1, len(line) - 1):]])
        leaves, buried = _nearest(stop, onward)
        way, legs = _clearOf(np.vstack([onward[:buried + 1], leaves, stop]), arc, side)

        # The section's own points carry its wall, so the run inside the jacket takes a share of them only
        steps = np.linalg.norm(np.diff(way, axis = 0), axis = 1)
        steps[(legs >= 0) & (legs <= buried)] *= buriedShare
        length = np.concatenate([[0.0], np.cumsum(steps)])
        at = np.linspace(0.0, length[-1], len(under) + 1)[:-1]
        section[under] = np.column_stack([np.interp(at, length, way[:, k]) for k in (0, 1)])
        # The points past the end keep to the section, spread from there to the last one a skirt could have reached
        section[covered[end:last]] = _along(outline, np.linspace(ending, last, last - end + 1)[:-1])

    axial, radius = (np.concatenate([sections[..., k], sections[:, :1, k]], axis = 1) for k in (0, 1))
    return axial, radius * np.cos(clocking)[:, None], radius * np.sin(clocking)[:, None]

#----------------------------------------------------------------------#
# -- End faces and supports -- #
#----------------------------------------------------------------------#

def endFace(outline: list, outward: float) -> tuple | None:

    '''

    The straight end face of a closed meridional outline at one axial end: the two-point piece that
    holds the outline's axial extreme and runs nearer radial than axial. None where that end is not
    a face, as at a shroud's climb.

    Parameters:
    -----------
    outline : list
        (axial, radial) pieces in loop order [mm], in the export frame.
    outward : float
        +1 for the end toward +X (the forward end), -1 for the end toward -X (the aft end).

    '''

    extreme = max(float(np.max(outward * np.asarray(axial))) for axial, _ in outline)
    faces = [(axial, radial) for axial, radial in outline if len(axial) == 2
             and abs(axial[1] - axial[0]) <= abs(radial[1] - radial[0])
             and abs(outward * max(axial, key = lambda value: outward * value) - extreme) < 1e-6]
    return faces[0] if len(faces) == 1 else None

def endFaceRing(face: tuple, outward: float, stock: float) -> list | None:

    '''

    A ring of revolution on an end face that squares it to the axis and carries it out by the
    machining stock: the face, then out to a plane normal to the axis `stock` beyond its outer
    corner, and back. It shares the face exactly, so it joins the outline it stands on without a
    boolean (`fusedPart.spliceOutlines`). None where the face is square already and there is no
    stock.

    Parameters:
    -----------
    face : tuple
        The face, (axial, radial) of its two ends [mm].
    outward : float
        +1 where the face looks toward +X, -1 toward -X.
    stock : float
        Thickness to machine off [mm].

    '''

    (a0, a1), (r0, r1) = (np.asarray(values, dtype = float) for values in face)
    plane = outward * max(outward * a0, outward * a1) + outward * stock
    corners = [(a0, r0), (a1, r1), (plane, r1), (plane, r0)]
    pieces = [(np.array([p[0], q[0]]), np.array([p[1], q[1]])) for p, q in zip(corners, corners[1:] + corners[:1])
              if math.hypot(q[0] - p[0], q[1] - p[1]) > 1e-9]
    return pieces if len(pieces) >= 3 else None

def supportColumns(solid, vertices: np.ndarray, triangles: np.ndarray, facets: np.ndarray, up: np.ndarray,
                   plate: float) -> tuple:

    '''

    A column under each facet that needs a support, down the build direction to the first surface
    of the part below it or to the plate. A column is the facet swept down by the drop from its
    centroid, a prism whose volume is the facet's footprint on the plate times that drop: the
    envelope a support fills, which a lattice fills only in part.

    Parameters:
    -----------
    solid : manifold3d.Manifold
        The part, which the drop is cast against.
    vertices, triangles : numpy.ndarray
        Its mesh [mm].
    facets : numpy.ndarray
        The facets to support.
    up : numpy.ndarray
        The build direction.
    plate : float
        The plate's height along `up` [mm].

    Returns:
    --------
    tuple
        The columns as (n, 3, 3) facet corners, eight facets to a column, facing out; and a dict of
        their envelope volume [mm^3], their footprint on the plate and on the part [mm^2], and the
        tallest [mm].

    '''

    corners = vertices[triangles[facets]]
    normals, areas, centroids = _facets(vertices, triangles[facets])
    heights = centroids @ up - plate
    drops, onPart = heights.copy(), np.zeros(len(facets), dtype = bool)
    clearance = 1e-3                                       # [mm] the ray starts this far under its facet
    for k, centre in enumerate(centroids):
        start, length = centre - clearance * up, heights[k] + 1.0
        for hit in solid.ray_cast(tuple(start), tuple(centre - length * up)):
            drop = clearance + hit.distance * (length - clearance)
            if drop < heights[k] - clearance:
                drops[k], onPart[k] = drop, True
            break
    footprint = areas * np.abs(normals @ up)

    # Each column: its facet turned to face up, its foot, and a quad on each edge
    feet = corners - drops[:, None, None] * up
    top, foot = corners[:, ::-1], feet
    sides = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        sides += [np.stack([corners[:, i], feet[:, i], feet[:, j]], axis = 1),
                  np.stack([corners[:, i], feet[:, j], corners[:, j]], axis = 1)]
    columns = np.stack([top, foot] + sides, axis = 1)
    # Facing out: a column enclosing negative volume is turned over
    signed = np.einsum('cfi,cfi->c', columns[:, :, 0], np.cross(columns[:, :, 1], columns[:, :, 2])) / 6.0
    columns[signed < 0] = columns[signed < 0][:, :, ::-1]
    summary = {'columns': int(len(facets)), 'volume_mm3': float(np.sum(footprint * drops)),
               'onPlate_mm2': float(np.sum(footprint[~onPart])), 'onPart_mm2': float(np.sum(footprint[onPart])),
               'tallest_mm': float(drops.max()) if len(drops) else 0.0}
    return columns.reshape(-1, 3, 3), summary

#----------------------------------------------------------------------#
# -- Overhangs -- #
#----------------------------------------------------------------------#

def _facets(vertices: np.ndarray, triangles: np.ndarray) -> tuple:

    '''Unit normals, areas and centroids of a mesh's facets.'''

    corners = vertices[triangles]
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    doubled = np.linalg.norm(normals, axis = 1)
    return normals / np.maximum(doubled, 1e-30)[:, None], 0.5 * doubled, corners.mean(axis = 1)

def _edgeFacets(triangles: np.ndarray) -> tuple:

    '''Each facet edge as a sorted vertex pair, and the facet it belongs to.'''

    edges = np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]])
    owner = np.tile(np.arange(len(triangles)), 3)
    return np.sort(edges, axis = 1), owner

def overhangRegions(vertices: np.ndarray, triangles: np.ndarray, inside: np.ndarray, up: np.ndarray,
                    overhangAngle: float) -> list:

    '''

    The down-facing regions of a closed mesh past the overhang limit.

    Parameters:
    -----------
    vertices, triangles : numpy.ndarray
        The mesh, facets facing out of the solid.
    inside : numpy.ndarray
        Per facet, True where it lies on a passage wall.
    up : numpy.ndarray
        The build direction, a unit vector.
    overhangAngle : float
        The limit [deg].

    Returns:
    --------
    list
        One array of facet indices per region, the largest area first.

    '''

    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    normals, areas, _ = _facets(vertices, triangles)
    heights = vertices @ up
    onPlate = np.all(heights[triangles] - heights.min() < plateTolerance, axis = 1)
    flagged = (-(normals @ up) > math.cos(math.radians(overhangAngle - angleTolerance))) & ~onPlate
    if not flagged.any():
        return []

    # Flagged facets joined where they share an edge and lie on the same kind of surface
    index = np.flatnonzero(flagged)
    local = np.full(len(triangles), -1)
    local[index] = np.arange(len(index))
    edges, owner = _edgeFacets(triangles[index])
    order = np.lexsort((edges[:, 1], edges[:, 0]))
    edges, owner = edges[order], owner[order]
    same = np.all(edges[1:] == edges[:-1], axis = 1)
    first, second = owner[:-1][same], owner[1:][same]
    kind = inside[index]
    keep = kind[first] == kind[second]
    graph = coo_matrix((np.ones(int(keep.sum()), dtype = np.int8), (first[keep], second[keep])),
                       shape = (len(index), len(index)))
    count, label = connected_components(graph, directed = False)
    regions = [index[label == k] for k in range(count)]
    return sorted(regions, key = lambda facets: -float(areas[facets].sum()))

def regionWidth(vertices: np.ndarray, triangles: np.ndarray, facets: np.ndarray) -> float:

    '''

    Twice the greatest distance from a point of a region to its edge [mm].

    The points tried are the region's facet centroids and the midpoints of its inner edges; its edge
    is the facet edges it holds once, sampled every `edgeSpacing`.

    '''

    from scipy.spatial import cKDTree

    edges, _ = _edgeFacets(triangles[facets])
    unique, uses = np.unique(edges, axis = 0, return_counts = True)
    boundary, inner = unique[uses == 1], unique[uses > 1]
    if len(boundary) == 0:
        return math.inf
    starts, ends = vertices[boundary[:, 0]], vertices[boundary[:, 1]]
    lengths = np.linalg.norm(ends - starts, axis = 1)
    counts = np.maximum(1, np.ceil(lengths / edgeSpacing).astype(int))
    step = np.repeat(1.0 / counts, counts)
    fraction = np.concatenate([np.arange(n) for n in counts]) * step
    samples = np.repeat(starts, counts, axis = 0) + fraction[:, None] * np.repeat(ends - starts, counts, axis = 0)
    samples = np.vstack([samples, ends])

    tried = vertices[triangles[facets]].mean(axis = 1)
    if len(inner):
        tried = np.vstack([tried, 0.5 * (vertices[inner[:, 0]] + vertices[inner[:, 1]])])
    distance, _ = cKDTree(samples).query(tried)
    return 2.0 * float(distance.max())

#----------------------------------------------------------------------#
# -- Passages -- #
#----------------------------------------------------------------------#

def _sectionSize(section: np.ndarray) -> float:

    '''Twice the least distance from a closed section's centroid to its outline [mm].'''

    points = section[:-1] if np.allclose(section[0], section[-1]) else section
    centre = points.mean(axis = 0)
    starts, ends = points, np.roll(points, -1, axis = 0)
    along = ends - starts
    reach = np.clip(np.einsum('ij,ij->i', centre - starts, along) / np.maximum(np.einsum('ij,ij->i', along, along),
                                                                                1e-30), 0.0, 1.0)
    nearest = starts + reach[:, None] * along
    return 2.0 * float(np.linalg.norm(nearest - centre, axis = 1).min())

def passageSizes(bodies) -> list:

    '''

    Each passage's narrowest section: (name, size [mm], station index), the narrowest first. An end that stands inside
    another passage (`fusedPart.Swept.buriedEnds`) is not one.

    Parameters:
    -----------
    bodies : fusedPart.PartBodies
        The part's bodies; their grids hold each section round axis 0.

    '''

    sizes = []
    for body in list(bodies.pitch) + list(bodies.bores):
        each = [_sectionSize(body.grid[:, j]) for j in range(body.grid.shape[1])]
        for end in body.buriedEnds:
            each[-end] = math.inf
        station = int(np.argmin(each))
        sizes.append((body.name, each[station], station))
    return sorted(sizes, key = lambda entry: entry[1])

def _drains(mesh) -> list:

    '''

    How each coolant network drains: its volume, the channel mouths it opens through and the volute
    bores it holds.

    '''

    kernel = mesh._kernel
    tiny = 1e-9 * max(float(mesh.part.volume()), 1.0)
    networks = mesh.coolant.decompose()
    mouths = [piece for piece in (mesh.passages - mesh.metal).decompose() if piece.volume() > tiny]

    def boxes(solids: list) -> np.ndarray:

        return np.array([np.asarray(solid.bounding_box(), dtype = float) for solid in solids]).reshape(-1, 6)

    def touches(a, b) -> bool:

        return float(kernel.Manifold.batch_boolean([a, b], kernel.OpType.Intersect).volume()) > tiny

    networkBoxes, mouthBoxes = boxes(networks), boxes(mouths)
    drains = []
    for k, network in enumerate(networks):
        box = networkBoxes[k]
        overlap = np.flatnonzero(np.all(mouthBoxes[:, :3] <= box[None, 3:], axis = 1)
                                 & np.all(mouthBoxes[:, 3:] >= box[None, :3], axis = 1)) if len(mouths) else []
        opens = sum(touches(network, mouths[m]) for m in overlap)
        volutes = [name for name, bore in mesh.boreSolids if touches(network, bore)]
        drains.append({'volume_mm3': float(network.volume()), 'mouths': int(opens), 'volutes': volutes,
                       'drains': bool(opens or volutes)})
    return sorted(drains, key = lambda entry: -entry['volume_mm3'])

def _pockets(vertices: np.ndarray, triangles: np.ndarray, inside: np.ndarray) -> list:

    '''

    The cavities no passage has a wall in: closed surfaces of the part that face inward and hold no
    facet of a passage, each with its volume [mm^3] and its place, the largest first.

    '''

    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    links = np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]]])
    count, label = connected_components(coo_matrix((np.ones(len(links), dtype = np.int8), (links[:, 0], links[:, 1])),
                                                   shape = (len(vertices), len(vertices))), directed = False)
    surface = label[triangles[:, 0]]
    corners = vertices[triangles]
    signed = np.einsum('ij,ij->i', corners[:, 0], np.cross(corners[:, 1], corners[:, 2])) / 6.0
    volumes = np.bincount(surface, weights = signed, minlength = count)
    passages = np.bincount(surface, weights = inside, minlength = count)
    pockets = [{'volume_mm3': float(-volumes[k]), **_place(corners[surface == k].reshape(-1, 3).mean(axis = 0))}
               for k in np.flatnonzero((volumes < 0.0) & (passages == 0))]
    return sorted(pockets, key = lambda pocket: -pocket['volume_mm3'])

#----------------------------------------------------------------------#
# -- The check -- #
#----------------------------------------------------------------------#

def _place(point: np.ndarray) -> dict:

    '''Where a point lies, in NOVA's own axial direction [mm], at a radius [mm] and a clocking [deg].'''

    clocking = float(np.round(np.degrees(np.arctan2(-point[1], point[2])), 6) % 360.0)
    return {'axial_mm': -float(point[0]), 'radius_mm': float(np.hypot(point[1], point[2])), 'clocking_deg': clocking}

def _pitchBodies(bodies) -> callable:

    '''

    Which body of a pitch a point of the part lies on. The pitch is joined into one mesh before it is
    turned round the axis, so the kernel knows its facets only as the pitch's: the body is the one
    nearest the point, over every turned copy.

    '''

    from scipy.spatial import cKDTree

    trees = [(body.name, cKDTree(body.grid.reshape(-1, 3))) for body in bodies.pitch]
    turns = np.radians(360.0 * np.arange(bodies.copies) / bodies.copies)

    def nearest(point: np.ndarray) -> str:

        # The point turned back by each copy's angle about X
        y = point[1] * np.cos(turns) + point[2] * np.sin(turns)
        z = -point[1] * np.sin(turns) + point[2] * np.cos(turns)
        turned = np.column_stack([np.full_like(y, point[0]), y, z])
        distances = [tree.query(turned)[0].min() for _, tree in trees]
        return trees[int(np.argmin(distances))][0]

    return nearest

def _groups(regions: list) -> list:

    '''The regions gathered by kind and body: how many, their area, the widest and where they lie.'''

    groups = {}
    for region in regions:
        key = (region['kind'], region['body'])
        group = groups.setdefault(key, {'kind': key[0], 'body': key[1], 'regions': 0, 'area_mm2': 0.0,
                                        'widest_mm': 0.0, 'axial_mm': [np.inf, -np.inf]})
        group['regions'] += 1
        group['area_mm2'] += region['area_mm2']
        group['widest_mm'] = max(group['widest_mm'], region['width_mm'])
        group['axial_mm'] = [min(group['axial_mm'][0], region['axial_mm']), max(group['axial_mm'][1], region['axial_mm'])]
    return sorted(groups.values(), key = lambda group: (group['kind'] != 'passage', -group['area_mm2']))

def checkPrint(mesh, settings: PrintSettings) -> tuple:

    '''

    How a fused part prints in one build orientation.

    Parameters:
    -----------
    mesh : fusedPart.MeshPart
        The fused mesh part, which knows which body each facet came from.
    settings : PrintSettings
        The orientation and the limits.

    Returns:
    --------
    tuple
        The report, a dict; the facets of every region wider than the limit as an (n, 3, 3) array
        of corners [mm], for a mesh of what needs action; per facet, True on a passage wall; and
        the support columns under the outside regions (`supportColumns`) as (n, 3, 3) corners.

    '''

    from .fusedPart import pitchName

    vertices, triangles, origins = mesh.facetOrigins()
    names = {key: name for key, (name, _) in mesh.origins.items()}
    passageIds = np.array([key for key, (_, passage) in mesh.origins.items() if passage])
    inside = np.isin(origins, passageIds)
    up = buildDirection(settings.tilt, settings.clocking)
    limit = holeCrownWidth(settings.unsupportedHole, settings.overhangAngle)
    pitchBody = _pitchBodies(mesh.bodies)

    _, areas, centroids = _facets(vertices, triangles)
    heights = vertices @ up
    plate = float(heights.min())

    regions, flaggedArea, actionFacets = [], {'outside': 0.0, 'passage': 0.0}, []
    for facets in overhangRegions(vertices, triangles, inside, up, settings.overhangAngle):
        passage = bool(inside[facets[0]])
        kind = 'passage' if passage else 'outside'
        area = float(areas[facets].sum())
        flaggedArea[kind] += area
        width = regionWidth(vertices, triangles, facets)
        if width <= limit:
            continue
        actionFacets.append(facets)
        # Placed at the facet nearest its centre of area, and named for the body most of its area
        # came from
        centre = (areas[facets, None] * centroids[facets]).sum(axis = 0) / area
        point = centroids[facets][int(np.argmin(np.linalg.norm(centroids[facets] - centre, axis = 1)))]
        ids, which = np.unique(origins[facets], return_inverse = True)
        body = names.get(int(ids[int(np.argmax(np.bincount(which, weights = areas[facets])))]), 'part')
        if body == pitchName:
            body = pitchBody(point)
        regions.append({'kind': kind, 'body': body, 'area_mm2': area, 'width_mm': width,
                        'lowest_mm': float(heights[triangles[facets]].min() - plate), **_place(point)})

    drains = _drains(mesh)
    sizes = passageSizes(mesh.bodies)
    narrowest = sizes[0] if sizes else None
    failing = [region for region in regions if region['kind'] == 'passage']
    sealed = [entry for entry in drains if not entry['drains']]
    pockets = _pockets(vertices, triangles, inside)
    report = {
        'tilt_deg':                settings.tilt,
        'clocking_deg':            settings.clocking,
        'buildDirection':          [float(value) for value in up],
        'overhangAngle_deg':       settings.overhangAngle,
        'unsupportedHole_mm':      settings.unsupportedHole,
        'smallestHole_mm':         settings.smallestHole,
        'widthLimit_mm':           limit,
        'buildHeight_mm':          float(heights.max() - plate),
        'plateHeight_mm':          plate,
        'overhangArea_mm2':        flaggedArea,
        'externalSupportArea_mm2': float(sum(r['area_mm2'] for r in regions if r['kind'] == 'outside')),
        'passageOverhangArea_mm2': float(sum(r['area_mm2'] for r in failing)),
        'regionsNeedingAction':    len(regions),
        'groups':                  _groups(regions),
        'regions':                 sorted(regions, key = lambda r: (r['kind'] != 'passage', -r['area_mm2']))[:regionsListed],
        'networks':                drains,
        'pockets':                 pockets,
        'smallestPassage':         None if narrowest is None else {
            'body': narrowest[0], 'size_mm': narrowest[1], 'station': narrowest[2],
            'opens': bool(narrowest[1] >= settings.smallestHole)},
        'prints':                  not failing and not sealed and not pockets
                                   and (narrowest is None or narrowest[1] >= settings.smallestHole),
    }
    action = np.concatenate(actionFacets) if actionFacets else np.zeros(0, dtype = np.int64)
    supported = action[~inside[action]]
    columns, report['supports'] = supportColumns(mesh.part, vertices, triangles, supported, up, plate)
    return report, vertices[triangles[action]], inside[action], columns

def readOverhangs(path: str, most: int = viewFacets) -> dict | None:

    '''

    The overhang mesh a fused part's check wrote, for a view of it.

    Parameters:
    -----------
    path : str
        `<part>Overhangs.stl`, its facets on a passage wall marked by an attribute of 1.
    most : int
        Facets kept at most, evenly through the file, so a view of a large mesh stays light.

    Returns:
    --------
    dict | None
        'corners' (n, 3, 3) [mm] in the export frame, float32; 'passage' per facet; 'facets', how
        many the file holds. None when there is no file.

    '''

    import os

    from .fusedPart import _stlRecord

    if not os.path.isfile(path):
        return None
    with open(path, 'rb') as handle:
        handle.seek(80)
        count = int(np.frombuffer(handle.read(4), dtype = np.uint32)[0])
        records = np.fromfile(handle, dtype = _stlRecord, count = count)
    keep = np.unique(np.linspace(0, count - 1, min(count, most)).astype(np.int64)) if count else np.zeros(0, np.int64)
    return {'corners': records['corners'][keep].astype(np.float32), 'passage': records['attribute'][keep] == 1,
            'facets': count}

def findings(report: dict) -> list:

    '''

    What a print report asks of the designer, one sentence each: the passage overhangs that will not
    print, a body at a time; the networks with no drain and the pockets sealed in the metal; a
    passage below the smallest hole.

    '''

    said = []
    for group in report['groups']:
        if group['kind'] != 'passage':
            continue
        first, last = group['axial_mm']
        where = f'x = {first:.0f} mm' if abs(last - first) < 1.0 else f'x = {first:.0f} to {last:.0f} mm'
        count = f"{group['regions']} places" if group['regions'] > 1 else 'one place'
        said.append(f"The {group['body']} faces the plate past {report['overhangAngle_deg']:g} degrees in {count} at "
                    f"{where}, {group['area_mm2']:.0f} mm^2 in all and up to {group['widest_mm']:.1f} mm wide, "
                    f"where {report['widthLimit_mm']:.1f} mm prints unsupported. A support inside a passage cannot "
                    f"be removed, so it will not print as drawn at a tilt of {report['tilt_deg']:g} degrees.")
    for entry in report['networks']:
        if not entry['drains']:
            said.append(f"A coolant network of {entry['volume_mm3']:.0f} mm^3 reaches neither a channel mouth nor a "
                        'volute, so the powder in it has no way out.')
    if report['pockets']:
        largest = report['pockets'][0]
        count = f"{len(report['pockets'])} pockets" if len(report['pockets']) > 1 else 'a pocket'
        said.append(f"The metal seals in {count} of powder, the largest {largest['volume_mm3']:.2g} mm^3 at "
                    f"x = {largest['axial_mm']:.0f} mm and a radius of {largest['radius_mm']:.0f} mm, where the bodies "
                    'meet round a gap.')
    narrowest = report['smallestPassage']
    if narrowest is not None and not narrowest['opens']:
        said.append(f"The {narrowest['body']} narrows to {narrowest['size_mm']:.2f} mm, under the "
                    f"{report['smallestHole_mm']:.2f} mm smallest hole the process holds open.")
    return said

def announce(report: dict | None, stem: str) -> dict | None:

    '''

    Say how a run's fused part prints: a line for the run's output, and a warning for each finding
    (`findings`), since a part that will not print as drawn is still written.

    Parameters:
    -----------
    report : dict | None
        The fused part report's `print` entry; None where the part had no print check.
    stem : str
        The part's path and name, beside which the check wrote `Overhangs.stl` and `Supports.stl`.

    Returns:
    --------
    dict | None
        The overhangs for the run's 3D view (`readOverhangs`), with the support columns under
        'supports' (n, 3, 3) [mm] where there are any; None where there was no check.

    '''

    import warnings

    if report is None:
        return None
    what = 'The liner printed' if report.get('body') == 'liner' else 'Printed'
    print(f"  {what} at a tilt of {report['tilt_deg']:g} degrees: {report['externalSupportArea_mm2']:.0f} mm^2 "
          'to support from outside' + ('' if report['prints'] else ', and it will not print as drawn'))
    supports = report.get('supports') or {}
    if supports.get('columns'):
        print(f"  Supports: {1e-3 * supports['volume_mm3']:.0f} cm^3 of envelope under {supports['onPlate_mm2']:.0f} mm^2 "
              f"from the plate and {supports['onPart_mm2']:.0f} mm^2 from the part, {supports['tallest_mm']:.0f} mm at "
              'the tallest')
    for finding in findings(report):
        warnings.warn(finding, stacklevel = 3)
    facets = readOverhangs(stem + 'Overhangs.stl') or {'corners': np.zeros((0, 3, 3), np.float32),
                                                       'passage': np.zeros(0, dtype = bool), 'facets': 0}
    columns = readOverhangs(stem + 'Supports.stl')
    facets['supports'] = columns['corners'] if columns is not None else np.zeros((0, 3, 3), np.float32)
    return facets
