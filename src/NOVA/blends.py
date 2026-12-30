# -- NOVA: Blends Between Bodies -- #

'''

The fillets where one body of the fused part stands on another.

A union leaves a sharp corner wherever two bodies meet: a volute or a flange on the jacket, a line on its volute, a
fitting on its line, a ring on an extension. The corner concentrates the walls' stress. Each fillet here is a body of
its own that both kernels fuse with the metal before the passages are cut, so neither has to find an edge and round it.

**The shape** is what a ball leaves as it rolls along the corner. Volute sections lie in planes through the nozzle's
axis, so the ball beside a volute is stood in the plane of each section, touching the section and the jacket's outline.
Beside a line it is stood in half planes through the line's axis, touching the line and the bodies in space. Where the
line is wider than the scroll it leaves, the corner runs down the scroll's side and no such plane cuts it square. There the
ball is followed along the corner from place to place, and each section stands square to its way.

A fillet's section is the ball's arc, closed through one point buried in the metal past the corner. The arc runs into each
surface at 5 degrees rather than tangent to it, which gives the kernels a crossing they can find. Its two edges end one to
three hundredths of a millimeter under the surface, and its two buried sides run no shallower. In a narrow corner between
curved surfaces no straight side does from there, and the edges go in deeper. An edge that came out between two stations
would leave a slit, and a side a sealed pocket behind the face. So beside a volute, and wherever the ball is followed, the
stations are as many as it takes to keep both in metal.

**Where the corner jumps** the fillet stops, with a flat end a step short of the place, and another starts past it. A flat of
a volute that sinks through one of the jacket's lies for a moment in the same plane, and the corner goes from one end of it
to the other all at once. There is no corner in between to round. A surface drawn across it would have to turn from one
corner to the next within half a degree, which no spline does without buckling, and the exact kernel cannot close the
curves a buckled face cuts. A scroll's fillet stops as well where it would be a film under 0.03 mm thick. One that follows a
line's corner stops where the ball meets a third face, as where a scroll's side comes down on the jacket.

**The size** leaves no more than a set share of stress concentration, `blendStressFactor`. The factor is the greatest
stress on the fillet over the nominal stress of a wall that stands on a thick body, pulled or bent, whichever is more.
It depends on the fillet's radius over the wall's thickness and on how far the corner is open, and is read from a table
of finite-element solutions (`assets/blendFactors.json`). The wall is the thicker of the two that meet, and one ratio
holds round the whole corner. No fillet is drawn under 1 mm. One that faces the plate past the overhang limit stops at
half the largest hole that prints without support, where its ceiling is as wide as the hole's.

**A roofed bore's apex** is an inner corner that its wall's sizing leaves out (`roofCrown`). It is rounded to the same
factor, over the stress the crown was sized to, and stops at the same radius.

**The life** the engine's `firingCycles` is held against is the shortest of any fillet with its walls at their allowable
stress on every firing. The strain is the factor's times the walls' elastic one, by Neuber's rule past twice the yield,
with NASA-STD-5012C's 1.15 on strain and 4 on cycles.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Cross-checked, not validated.** The factors are plane-strain solutions written for the purpose (validation/blends):

- on a flat bar with shoulder fillets they come within 1.7 percent of Pilkey's fit to Peterson's charts where the bar is
  twice as wide past the shoulder, and up to 5 percent under it, pulled, where it is three times as wide;
- on a plain ring under pressure they repeat Lame's thick cylinder within 0.02 percent;
- the 5 degree crossing costs under 1 percent of the factor at a fillet of 0.2 of the wall, pulled, and 6 at one as large
  as the wall.

The geometry is held to closed forms by tests/testBlends.py: a disk on a shaft, a tube on a plate, a round ring on a shaft
and a tube wider than such a ring. No strain measured on a filleted joint of a printed engine was found. The table's wall is
straight and its load is even along the corner, so where the pressure bends what the wall stands on a fillet can carry more
than the factor times the wall's nominal stress. A finite-element solution of the shipped engine's outlet
(`validation/partCut`) has the line's crotch at 0.6 of that and the volute's forward fillet, on a 3 mm neck past the scroll,
at 1.5. Thermal strain and the surface a printer leaves are not counted. Between a stop and the next start the corner is as
sharp as the union leaves it, over 3 to 11 mm on the example engines, and neither the factor nor the life is counted there.

----------------------------------------------------------------------

Lengths are millimeters in the export frame, whose X runs from the exit forward.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
from dataclasses import dataclass, field
from functools import lru_cache

# Third-party imports
import numpy as np

# Local imports
from .printPreparation import buildDirection

__all__ = ['Blend', 'BlendSettings', 'apexFactor', 'buildBlends', 'checkBlends', 'designCycles', 'radiusOver', 'roundedApex',
           'stressFactor']

tablePath = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'assets', 'blendFactors.json')

entryAngle = math.radians(5.0)      # [rad] at which a fillet runs into each surface
arcPoints = 13                      # [-] across a fillet's face
runOn = 0.12                        # [-] of the radius, how far the face goes on past each crossing, straight
loopStations = 97                   # [-] round a line, the last on the first
loopStep = 2.0                      # [mm] between two of them at most, where the ball is followed along the corner
mostTurned = math.radians(8.0)      # [rad] a contact turns from one place of a ball that is followed to the next, short of a third face
shortest = 0.01                     # [-] of its reach, the least step it is followed by
mostSteps = 3000                    # [-] of those before it is taken not to come back
stopShort = 0.25                    # [-] of its radius, how far from a third face its fillet ends
slowest = 0.3                       # [-] of the ball's step, the least a point of a fillet's back or edges goes on by at a bend
evenedOver = 8                      # [-] stations to either side of a bend those points are spread over at most
dropped = 4.0                       # [-] of the usual step round a tube, a step no fillet follows. Those drawn take up to 2.7
settledTo = 1e-3                    # [mm] how near a contact is found
standsClear = 0.98                  # [-] of its reach, how far off the ground a rolled ball stands at least, in a hollow curve drawn as short edges
longestStep = 2.0                   # [mm] a scroll's corner runs, in the section's plane, before the ball is stood at a place between
sealedTo = 0.01                     # [mm] how far a fillet's buried sides may stand off the metal they run through
followedTo = 0.01                   # [mm] how far a scroll drawn straight between its sections may lie off the built one; an outline, half that
atOnce = 30000                      # [-] points times corners a distance is worked out for at a time
finelyDrawn = 48                    # [-] places along a scroll, between two of the sections it was given by, its surface is taken at
sunkTo = 0.02                       # [mm] of metal over a scroll fillet's edges and sides between its stations, twice a refined mesh's chord
deeper = (0.05, 0.1, 0.2, 0.4)      # [mm] a fillet's edges are sunk to in turn where its sides run too shallow from there
closestStations = 0.5               # [mm] round the axis, between two stations of a scroll's fillet
thinnest = 0.03                     # [mm] a scroll's fillet stands over its corner; a thinner one is left out
leastStations = 4                   # [-] of a fillet that stops, as many as a cubic along it takes
sinkings = 12                       # [-] times a fillet's edges and sides are looked at and sunk or given more stations
sidePlaces = 9                      # [-] along each buried side its depth is taken at
leastRadius = 1.0                   # [mm] of a sized fillet; a printed corner is about this round without one
seamShare = 0.21                    # [-] of the way round, from a body's own seam to the seam of the fillet beside it
nutRoom = 1.8                       # [-] of a bolt hole's radius, from its center to the outside of a nut's washer

@lru_cache(maxsize = 1)
def _tables() -> dict:

    '''The stress factors validation/blends solves for, by joint, with their axes.'''

    with open(tablePath, encoding = 'utf-8') as handle:
        held = json.load(handle)
    return {name: {key: np.asarray(values, dtype = float) for key, values in table.items()} for name, table in held.items()}

#----------------------------------------------------------------------#
# -- What a fillet leaves -- #
#----------------------------------------------------------------------#

def stressFactor(radiusOverWall: float, openAngle: float) -> float:

    '''

    The greatest stress on a joint's fillet over the wall's nominal stress, pulled or bent, whichever is more.

    Parameters:
    -----------
    radiusOverWall : float
        The fillet's radius over the thickness of the wall that carries the stress [-], held to the table's 0.05 to 1.
    openAngle : float
        Of the air at the corner [deg], held to the table's 30 to 150.

    '''

    table = _tables()['joint']
    radii = np.log(table['radiusOverWall'])
    column = [np.interp(math.log(max(radiusOverWall, 1e-9)), radii, row) for row in table['factor']]
    return float(np.interp(openAngle, table['openAngles_deg'], column))

def radiusOver(factor: float, openAngle: float) -> float:

    '''The least fillet radius over the wall's thickness that leaves no more than a stress factor (`stressFactor`).'''

    radii = _tables()['joint']['radiusOverWall']
    return _least(lambda ratio: stressFactor(ratio, openAngle), factor, float(radii[0]), float(radii[-1]))

def _least(factorAt, factor: float, low: float, high: float) -> float:

    '''The least radius between two that leaves no more than a factor, one of the two where none between does.'''

    if factorAt(low) <= factor:
        return low
    if factorAt(high) > factor:
        return high
    for _ in range(40):
        middle = 0.5 * (low + high)
        low, high = (middle, high) if factorAt(middle) > factor else (low, middle)
    return high

def apexFactor(rounding: float, side: float, overhangAngle: float, shellAngle: float | None = None) -> float:

    '''

    The greatest stress at a roofed bore's rounded apex over the one its wall was sized to.

    Parameters:
    -----------
    rounding : float
        The apex's radius over the bore's [-], held to the table's 0.04 to 0.4.
    side : float
        The side wall over the bore's radius [-].
    overhangAngle : float
        Of the bore's flats [deg].
    shellAngle : float | None
        Of the shell's, where the wall thickens toward the apex (`roofCrown`) [deg].

    '''

    # The crown is sized by its pressure over the allowable stress, so its table is too
    if shellAngle is None or shellAngle <= overhangAngle + 1e-6:
        table, across, at = _tables()['apexUniform'], 'sideWallOverRadius', side
    else:
        from .roofCrown import crownStressRatio

        table, across = _tables()['apexTapered'], 'pressureOverAllowable'
        at = 1.0 / (crownStressRatio(side, shellAngle, overhangAngle) + 0.5)
    byLimit = []
    for plane in table['factor']:
        column = [np.interp(math.log(max(rounding, 1e-9)), np.log(table['rounding']), row) for row in plane]
        byLimit.append(np.interp(math.log(max(at, 1e-9)), np.log(table[across]), column))
    return float(np.interp(overhangAngle, table['overhangAngle_deg'], byLimit))

def roundedApex(radius: np.ndarray, wall: np.ndarray, overhangAngle: float, shellAngle: float | None, settings) -> tuple:

    '''

    How far the apex of a scroll's roofed bore is rounded.

    Parameters:
    -----------
    radius, wall : numpy.ndarray
        The bore's radius and the side wall at each section [mm].
    overhangAngle, shellAngle : float
        As `apexFactor` takes them.
    settings : BlendSettings
        What it is sized to.

    Returns:
    --------
    tuple
        The apex's radius at each section [mm], the greatest factor left and what set the radius.

    '''

    sides, reach = np.unique(np.round(wall / radius, 4)), _tables()['apexUniform']['rounding']
    if settings.radius is not None:
        rounded, limit = np.minimum(settings.radius, reach[-1] * radius), 'given'
    else:
        share = max(_least(lambda rounding: apexFactor(rounding, side, overhangAngle, shellAngle), settings.factor,
                           float(reach[0]), float(reach[-1])) for side in (sides[0], sides[-1]))
        rounded, limit = np.minimum(share * radius, settings.hanging), 'stress'
        # A crown is a ceiling: its flat part is no wider than a hole that prints unsupported
        if share * radius.max() > settings.hanging:
            limit = 'printing'
    factor = max(apexFactor(r / bore, side, overhangAngle, shellAngle)
                 for r, bore, side in zip(rounded, radius, wall / radius))
    return rounded, factor, limit

def designCycles(material: str, factor: float, temperature: float, factors) -> float | None:

    '''

    How often a joint can be loaded until its walls stand at their allowable stress, within the standard's factors on
    fatigue; None for an alloy with no fatigue curve on record.

    The strain on the fillet is the factor's times the walls' elastic one. Past twice the yield, where the metal
    yields on every cycle, it follows Neuber's rule with a stress that stays at the yield.

    Parameters:
    -----------
    material : str
        The jacket's alloy.
    factor : float
        Of stress at the fillet [-].
    temperature : float
        Of the metal there [K].
    factors : structuralMargins.SafetyFactors

    '''

    from .materials import fatigueLife, wallMaterialCurves
    from .structuralMargins import strengths
    from .wallLife import fatigueFactor, lifeFactor

    yieldStrength, _ = strengths(material, temperature)
    modulus, stress = float(wallMaterialCurves(material)['elasticModulus']), factor * yieldStrength / factors.onYield
    strain = stress / modulus * max(1.0, stress / (2.0 * yieldStrength))
    cycles = fatigueLife(material, fatigueFactor * strain, temperature, temperature)
    return None if cycles is None else cycles / lifeFactor

#----------------------------------------------------------------------#
# -- Distances -- #
#----------------------------------------------------------------------#

def _closed(points: np.ndarray) -> np.ndarray:

    '''A polygon counterclockwise, its first point repeated last and no other.'''

    points = np.asarray(points, dtype = float)
    points = np.vstack([points[:1], points[1:][np.linalg.norm(np.diff(points, axis = 0), axis = 1) > 1e-9]])
    if np.linalg.norm(points[-1] - points[0]) > 1e-9:
        points = np.vstack([points, points[:1]])
    points[-1] = points[0]
    turned = points[:-1, 0] @ points[1:, 1] - points[1:, 0] @ points[:-1, 1]
    return points if turned > 0.0 else points[::-1]

def _thinned(line: np.ndarray, tolerance: float = 0.002) -> np.ndarray:

    '''A line's points without those that stand within a tolerance [mm] of the chord between the ones kept.'''

    kept, waiting = {0, len(line) - 1}, [(0, len(line) - 1)]
    while waiting:
        first, last = waiting.pop()
        if last - first < 2:
            continue
        apart, _ = _toEdges(line[first + 1:last], line[[first, last]])
        k = first + 1 + int(np.argmax(apart))
        if apart.max() > tolerance:
            kept.add(k)
            waiting += [(first, k), (k, last)]
    return line[sorted(kept)]

def _toEdges(points: np.ndarray, corners: np.ndarray) -> tuple:

    '''

    The distance from points to a line of edges, and the nearest point on it.

    Parameters:
    -----------
    points : numpy.ndarray
        (n, 2).
    corners : numpy.ndarray
        The line's corners, (m, 2), or (n, m, 2) for a line of its own for each point.

    '''

    distance, nearest = np.empty(len(points)), np.empty((len(points), 2))
    for some in _blocks(len(points), corners.shape[-2]):
        line = corners if corners.ndim == 2 else corners[some]
        startX, startY = line[..., :-1, 0], line[..., :-1, 1]
        edgeX, edgeY = line[..., 1:, 0] - startX, line[..., 1:, 1] - startY
        awayX, awayY = points[some, 0, None] - startX, points[some, 1, None] - startY
        share = np.clip((awayX * edgeX + awayY * edgeY) / np.maximum(edgeX * edgeX + edgeY * edgeY, 1e-30), 0.0, 1.0)
        offX, offY = awayX - share * edgeX, awayY - share * edgeY
        square, rows = offX * offX + offY * offY, np.arange(len(share))
        best = np.argmin(square, axis = 1)
        distance[some] = np.sqrt(square[rows, best])
        nearest[some] = points[some] - np.column_stack([offX[rows, best], offY[rows, best]])
    return distance, nearest

def _blocks(count: int, corners: int) -> list:

    '''Slices of so many points that each with every corner stays in the processor's cache.'''

    size = max(1, atOnce // max(corners, 1))
    return [slice(first, first + size) for first in range(0, count, size)]

def _toPolygon(points: np.ndarray, corners: np.ndarray) -> tuple:

    '''`_toEdges` for a closed polygon, the distance negative inside it.'''

    distance, nearest = _toEdges(points, corners)
    for some in _blocks(len(points), corners.shape[-2]):
        line, level = corners if corners.ndim == 2 else corners[some], points[some, 1, None]
        above = line[..., 1] > level
        rows, edges = np.nonzero(above[:, :-1] != above[:, 1:])
        start, stop = (line[edges], line[edges + 1]) if corners.ndim == 2 else (line[rows, edges], line[rows, edges + 1])
        at = start[:, 0] + (level[rows, 0] - start[:, 1]) / (stop[:, 1] - start[:, 1]) * (stop[:, 0] - start[:, 0])
        inside = np.bincount(rows[points[some, 0][rows] < at], minlength = len(level)) % 2 == 1
        distance[some] = np.where(inside, -distance[some], distance[some])
    return distance, nearest

@dataclass
class Meridional:

    '''

    A body whose sections lie in planes through the nozzle's axis: a solid of revolution, or a ring swept round it.

    Attributes:
    -----------
    angles : numpy.ndarray | None
        Of its sections about the axis [rad], growing through one turn; None for a solid of revolution.
    sections : numpy.ndarray
        (axial, radial) corners of each closed section [mm], (sections, corners, 2), the last section the first
        a turn on, or (corners, 2).

    '''

    angles:   np.ndarray | None
    sections: np.ndarray

    def at(self, angle: np.ndarray) -> np.ndarray:

        '''The section at each angle [rad].'''

        if self.angles is None:
            return self.sections
        angle = self.angles[0] + np.mod(np.asarray(angle) - self.angles[0], 2.0 * np.pi)
        after = np.clip(np.searchsorted(self.angles, angle, side = 'right'), 1, len(self.angles) - 1)
        share = (angle - self.angles[after - 1]) / (self.angles[after] - self.angles[after - 1])
        return self.sections[after - 1] + share[:, None, None] * (self.sections[after] - self.sections[after - 1])

    def distance(self, points: np.ndarray) -> tuple:

        '''

        How far points in space [mm] stand off it, negative inside, and the unit vectors from it to them.

        In its own plane the distance is a polygon's. The ring's sections grow as it turns, so its surface leans out
        of that plane a little, and the distance is the plane's over the size of its slope in space.

        '''

        axial, radius = points[:, 0], np.maximum(np.hypot(points[:, 1], points[:, 2]), 1e-9)
        angle = np.arctan2(points[:, 2], points[:, 1])
        flat = np.column_stack([axial, radius])
        value, nearest = _toPolygon(flat, self.at(angle))
        way = flat - nearest
        size = np.linalg.norm(way, axis = 1)
        way = np.where(size[:, None] > 1e-9, way / np.maximum(size, 1e-30)[:, None], 0.0) * np.sign(value)[:, None]
        around = np.zeros(len(points))
        if self.angles is not None:
            step = 0.5 / radius
            ahead, behind = (_toPolygon(flat, self.at(angle + side * step))[0] for side in (1.0, -1.0))
            around = ahead - behind                         # over 2 step radius, a millimeter
        slope = np.sqrt(1.0 + around**2)
        out = np.column_stack([np.zeros(len(points)), points[:, 1] / radius, points[:, 2] / radius])
        side = np.column_stack([np.zeros(len(points)), -out[:, 2], out[:, 1]])
        ways = way[:, :1] * np.array([1.0, 0.0, 0.0]) + way[:, 1:] * out + around[:, None] * side
        return value / slope, ways / slope[:, None]

def _nearest(points: np.ndarray, bodies: list) -> tuple:

    '''`Meridional.distance` to the nearest of several bodies.'''

    found = [body.distance(points) for body in bodies]
    values = np.stack([value for value, _ in found])
    best, rows = np.argmin(values, axis = 0), np.arange(len(points))
    return values[best, rows], np.stack([ways for _, ways in found])[best, rows]

#----------------------------------------------------------------------#
# -- The rolling ball -- #
#----------------------------------------------------------------------#

def _onPolygons(polygons: list):

    '''A function of points in a plane: their distance to several closed polygons' union and the way off it.'''

    def off(points: np.ndarray) -> tuple:

        found = [_toPolygon(points, polygon) for polygon in polygons]
        values = np.stack([value for value, _ in found])
        best, rows = np.argmin(values, axis = 0), np.arange(len(points))
        value, nearest = values[best, rows], np.stack([place for _, place in found])[best, rows]
        way = points - nearest
        return value, way / np.maximum(np.linalg.norm(way, axis = 1), 1e-30)[:, None] * np.sign(value)[:, None]

    return off

def _rolledOff(polygon: np.ndarray, low: np.ndarray, high: np.ndarray, reach: float) -> np.ndarray:

    '''The centers of a ball that rolls round a closed polygon, inside a window, in order.'''

    edge = np.diff(polygon, axis = 0)
    length = np.linalg.norm(edge, axis = 1)
    normal = np.column_stack([edge[:, 1], -edge[:, 0]]) / length[:, None]
    centers = []
    near = np.all((np.minimum(polygon[:-1], polygon[1:]) <= high) & (np.maximum(polygon[:-1], polygon[1:]) >= low), axis = 1)
    for k in np.nonzero(near)[0]:
        first, last = 0.0, 1.0
        for axis in (0, 1):
            if abs(edge[k, axis]) < 1e-12:
                if not low[axis] <= polygon[k, axis] <= high[axis]:
                    last = -1.0
                continue
            ends = sorted(((low[axis] - polygon[k, axis]) / edge[k, axis], (high[axis] - polygon[k, axis]) / edge[k, axis]))
            first, last = max(first, ends[0]), min(last, ends[1])
        if last <= first:
            continue
        count = max(2, int(math.ceil((last - first) * length[k] / (0.4 * reach))) + 1)
        centers.append(polygon[k] + np.linspace(first, last, count)[:, None] * edge[k] + reach * normal[k])
        after = (k + 1) % len(edge)
        turn = math.atan2(normal[k, 0] * normal[after, 1] - normal[k, 1] * normal[after, 0], normal[k] @ normal[after])
        if last == 1.0 and turn > 1e-6:
            # Round the corner that ends the edge
            angle = math.atan2(normal[k, 1], normal[k, 0]) + np.linspace(0.0, turn, max(3, int(turn / 0.3) + 2))[1:-1]
            centers.append(polygon[k + 1] + reach * np.column_stack([np.cos(angle), np.sin(angle)]))
    return np.vstack(centers) if centers else np.zeros((0, 2))

def _settled(center: np.ndarray, first, second, reach: float) -> np.ndarray | None:

    '''

    A ball's center moved until it stands `reach` off two bodies, by Newton's method on their distances; None where it
    does not settle.

    '''

    center = np.array(center, dtype = float)
    for _ in range(12):
        found = [off(center[None]) for off in (first, second)]
        values = np.array([float(value[0]) for value, _ in found]) - reach
        if np.abs(values).max() < 1e-9 * max(reach, 1.0):
            return center
        step = np.linalg.lstsq(np.array([way[0] for _, way in found]), -values, rcond = 1e-3)[0]
        center = center + step * min(1.0, 0.4 * reach / max(float(np.linalg.norm(step)), 1e-30))
    return center if np.abs(values).max() < settledTo else None

def _between(free: np.ndarray, touching: np.ndarray, ground, wall, reach: float) -> np.ndarray:

    '''

    A ball's center where it first stands `reach` off the wall, on its way over the ground between two places.

    It halves the way, for a ball that comes to rest in a corner of the wall's own, where the nearest face changes from
    one step to the next and Newton's method does not settle.

    '''

    def resting(share: float) -> np.ndarray:

        center = free + share * (touching - free)
        value, way = ground(center[None])
        return center + (reach - float(value[0])) * way[0]

    low, high = 0.0, 1.0
    for _ in range(40):
        middle = 0.5 * (low + high)
        low, high = (middle, high) if float(wall(resting(middle)[None])[0][0]) > reach else (low, middle)
    return resting(low)

def _contacts(ground: list, wall, low: np.ndarray, high: np.ndarray, reach: float) -> list:

    '''

    Where a ball that rolls round some bodies touches another, in a plane.

    Parameters:
    -----------
    ground : list
        Closed polygons whose union the ball rolls on.
    wall : callable
        The distance and the way off the body it runs into, at points of the plane.
    low, high : numpy.ndarray
        Corners of the window looked in.
    reach : float
        From the ball's center to each of them.

    Returns:
    --------
    list
        The ball's center at each contact.

    '''

    onGround, kept = _onPolygons(ground), []
    for polygon in ground:
        centers = _rolledOff(polygon, low, high, reach)
        if len(centers) < 2:
            continue
        gap = wall(centers)[0] - reach
        for k in np.nonzero((gap[1:] > 0.0) != (gap[:-1] > 0.0))[0]:
            if onGround(centers[k:k + 2])[0].max() < standsClear * reach:
                continue                            # the ball would stand in another part of the ground there
            near, touching = (centers[k], centers[k + 1]) if gap[k] > 0.0 else (centers[k + 1], centers[k])
            center = _settled(near, onGround, wall, reach)
            if center is None or np.linalg.norm(center - near) > reach:
                center = _between(near, touching, onGround, wall, reach)
            if all(np.linalg.norm(center - other) > 0.05 * reach for other in kept):
                kept.append(center)
    return kept

def _carried(hint, first, second, reach: float) -> np.ndarray | None:

    '''A contact found for a ball of another size, moved to where this one stands; None where it moves far.'''

    center = _settled(hint, first, second, reach)
    if center is None or np.linalg.norm(center - hint) > 0.8 * reach:
        return None
    return center

def _ahead(places: list, hints: list | None) -> np.ndarray | None:

    '''Where the ball should stand at the next station: where another size did, or on from the last two found.'''

    if hints is not None:
        return hints[len(places)]
    if len(places) < 2:
        return places[-1] if places else None
    return 2.0 * places[-1] - places[-2]

def _followed(start: np.ndarray, first, second, size: float) -> tuple:

    '''

    A ball's way along the corner between two bodies in space, from one place it rests at until it comes back there.

    It goes a step along the line both contacts leave free and settles, and the step is as long as keeps either contact from turning
    more than `mostTurned`. Where a contact turns more than that however short the step, the ball has met a third face.

    Parameters:
    -----------
    start : numpy.ndarray
        Its center at a place it rests at, or near one [mm].
    first, second : callable
        For each body, a function of points that gives their distance to it and the way off it.
    size : float
        The ball's radius [mm].

    Returns:
    --------
    tuple
        Its centers [mm], how far each contact turned from the one before to each, whichever turned more [rad], and which of them are
        the first past a third face. The last center is the first.

    Raises:
    -------
    BlendError
        Where it comes to a place it cannot go on from, or does not come back.

    '''

    reach = size * math.cos(entryAngle)

    def at(center: np.ndarray | None, seen: np.ndarray | None = None) -> tuple | None:

        '''A center with the ways off the two bodies there, or as they are seen from a place beside it.'''

        if center is None:
            return None
        seen = center if seen is None else seen
        return center, first(seen[None])[1][0], second(seen[None])[1][0]

    def turnOf(one: tuple, other: tuple) -> float:

        return max(math.acos(float(np.clip(a @ b, -1.0, 1.0))) for a, b in zip(one[1:], other[1:]))

    here = at(_settled(start, first, second, reach))
    if here is None:
        raise BlendError(f'no ball of {size:.1f} mm rests there')
    centers, turned, past, step = [here[0]], [0.0], [False], 0.25 * reach
    for _ in range(mostSteps):
        way = np.cross(here[1], here[2])
        way /= max(float(np.linalg.norm(way)), 1e-30)
        while True:
            found = at(_settled(here[0] + step * way, first, second, reach))
            gone = np.inf if found is None else float(np.linalg.norm(found[0] - here[0]))
            turn = math.pi if found is None else turnOf(here, found)
            if 0.5 * step < gone < 1.5 * step and turn < mostTurned or step <= shortest * reach:
                break
            step = max(0.5 * step, shortest * reach)
        if gone <= 0.5 * step:
            # Held where it stands by the face ahead, which it goes on along
            found = at(found[0], here[0] + step * way)
            turn = turnOf(here, found)
        if gone >= 1.5 * step or gone <= 0.5 * step and turn < mostTurned:
            raise BlendError(f'a ball of {size:.1f} mm comes to a place it cannot roll on from')
        centers.append(found[0])
        turned.append(turn)
        past.append(turn >= mostTurned)
        # Back at the first, the ring closes on it
        if len(centers) > 8 and np.linalg.norm(found[0] - centers[0]) < 1.5 * step:
            centers[-1] = centers[0]
            return np.array(centers), np.array(turned), np.array(past)
        here, step = found, min(1.5 * step, longestStep) if turn < 0.5 * mostTurned else step
    raise BlendError(f'a ball of {size:.1f} mm does not come back to where it started')

def _spaced(centers: np.ndarray, turned: np.ndarray, closed: bool) -> np.ndarray:

    '''

    How many stations of a fillet a stretch of the ball's way takes, counted along it: one to every `loopStep`, and more where a
    contact turns. Their spacing changes by no more than a third of the way between them, so the surface through them does not ring.

    '''

    along = np.append(0.0, np.cumsum(np.linalg.norm(np.diff(centers, axis = 0), axis = 1)))
    rate = turned[1:] / np.maximum(np.diff(along), 1e-12)
    spacing = np.minimum(loopStep, mostTurned / np.maximum(rate, 1e-12))
    middle = 0.5 * (along[1:] + along[:-1])
    apart = np.abs(middle[:, None] - middle)
    if closed:
        apart = np.minimum(apart, along[-1] - apart)
    spacing = (spacing[None] + apart / 3.0).min(axis = 1)
    return np.append(0.0, np.cumsum(np.diff(along) / spacing))

def _arc(center: np.ndarray, first: np.ndarray, second: np.ndarray, radius: float) -> tuple:

    '''

    A ball's arc between the two bodies it touches, from where it crosses one's face to where it crosses the other's.

    Returns:
    --------
    tuple
        Its points, the two unit vectors of its plane with the bearing of its ends in them [rad], and the angle the
        corner is open [rad].

    '''

    turn = math.acos(float(np.clip(first @ second, -1.0, 1.0)))
    across = second - (first @ second) * first
    plane = np.stack([first, across / max(float(np.linalg.norm(across)), 1e-30)])
    entry = min(entryAngle, turn / 3.0)
    angle = np.linspace(entry, turn - entry, arcPoints)
    return center + radius * np.column_stack([np.cos(angle), np.sin(angle)]) @ plane, (plane, angle[0], angle[-1]), math.pi - turn

def _section(center: np.ndarray, first: np.ndarray, second: np.ndarray, radius: float, bodies: tuple,
             sunk: float = 0.0) -> np.ndarray:

    '''

    The section of the fillet a ball leaves between two bodies it touches.

    Its face is the ball's arc, run on straight past each crossing. From there it goes down to one point past the
    corner the two bodies make, which both sides reach through metal, so nothing behind the ball is left open. The ends of
    the face go in deeper where that takes it.

    Parameters:
    -----------
    center : numpy.ndarray
        The ball's, in a plane or in space.
    first, second : numpy.ndarray
        Unit vectors from the center to the two bodies.
    radius : float
        The ball's.
    bodies : tuple
        For each body, a function of points that gives their distance to it, negative inside, and the way off it.
    sunk : float
        The least depth of the face's two ends in the metal [mm], where its run on past the crossing gives less.

    Returns:
    --------
    numpy.ndarray
        The section's points, the buried one first and last.

    '''

    arc, (plane, low, high), opened = _arc(center, first, second, radius)
    turn = math.pi - opened

    def depth(points: np.ndarray) -> np.ndarray:

        '''How far points lie under the two bodies' common surface.'''

        flat = points.reshape(-1, points.shape[-1])
        return -np.minimum(bodies[0](flat)[0], bodies[1](flat)[0]).reshape(points.shape[:-1])

    # Straight on from each end the way the arc leaves, or steeper where the body falls away, as past an edge
    steeper = np.radians(np.array([0.0, 5.0, 10.0, 20.0, 30.0, 45.0, 60.0, 75.0, 90.0]))

    def runOns(least: float) -> list:

        '''The face's two ends, each at least so deep in the metal where it can be.'''

        ends = []
        for start, bearing, side in ((arc[0], low, -1.0), (arc[-1], high, 1.0)):
            # The tangent, turned down toward the metal
            lean = np.stack([side * np.array([-math.sin(bearing), math.cos(bearing)]), np.array([math.cos(bearing), math.sin(bearing)])])
            ways = np.column_stack([np.cos(steeper), np.sin(steeper)]) @ lean @ plane
            places = start + max(radius * runOn, 1.5 * least) * ways
            under = depth(places)
            ends.append(places[int(np.argmax(under > max(0.4 * radius * runOn * math.sin(low), min(least, 0.99 * under.max()))))
                               if np.any(under > 0.0) else 0])
        return ends

    # The corner itself, from where the two faces would meet if they ran on straight
    middle = (first + second) / max(float(np.linalg.norm(first + second)), 1e-30)
    corner = center + middle * radius * math.cos(entryAngle) / max(math.cos(0.5 * turn), 0.2)
    for _ in range(25):
        found = [off(corner[None]) for off in bodies]
        values = np.array([float(value[0]) for value, _ in found])
        if np.abs(values).max() < settledTo:
            break
        step = np.linalg.lstsq(np.array([plane @ way[0] for _, way in found]), -values, rcond = 1e-2)[0]
        corner = corner + (step * min(1.0, radius / max(float(np.linalg.norm(step)), 1e-30))) @ plane
    share = np.linspace(0.0, 1.0, 14)[1:, None, None]

    # Points past the corner, straight on first and near it
    straight = math.atan2(*(plane @ middle)[::-1])
    turned = np.radians(np.array([0.0, 15.0, -15.0, 30.0, -30.0, 45.0, -45.0, 60.0, -60.0, 80.0, -80.0, 100.0, -100.0]))
    bearing = straight + np.concatenate([[0.0, 0.0], np.tile(turned, 7)])
    away = radius * np.concatenate([[0.5, 0.25], np.repeat([0.5, 0.25, 0.8, 0.12, 1.2, 0.06, 1.8], len(turned))])
    past = corner + np.column_stack([away * np.cos(bearing), away * np.sin(bearing)]) @ plane
    # And all over the corner, the nearest first, for one whose faces do not run straight to it
    way, far = (values.ravel() for values in np.meshgrid(np.linspace(0.02, 0.98, 40) * turn, radius * np.geomspace(1.05, 7.0, 40)))
    anywhere = center + np.column_stack([far * np.cos(way), far * np.sin(way)]) @ plane

    # The first point both ends reach as deep in metal as they are themselves, from ends sunk deeper and deeper. Where there is
    # none the deepest there is will do, to within what the kernels fill
    deepest, best = -sealedTo, None
    for places in (past[:1], past, anywhere):
        for least in (sunk, *(more for more in deeper if more > sunk and len(places) > 1)):
            ends = runOns(least)
            under = depth(np.stack([end + share * (places[None] - end) for end in ends])).min(axis = (0, 1))
            enough = min(max(sunkTo, 0.75 * sunk), 0.9 * float(depth(np.stack(ends)).min()))
            reached = np.nonzero(under > enough)[0]
            at = int(reached[0]) if len(reached) else int(np.argmax(under))
            if len(reached) or under[at] > deepest:
                deepest, best = float(under[at]), np.vstack([places[at], ends[0], arc, ends[1], places[at]])
            if len(reached):
                return best
    if best is None:
        raise BlendError(f'the corner behind a ball of {radius:.1f} mm does not close')
    return best

#----------------------------------------------------------------------#
# -- Blends -- #
#----------------------------------------------------------------------#

@dataclass
class Blend:

    '''

    One fillet between two bodies.

    Attributes:
    -----------
    name : str
        The two bodies it joins.
    radius : numpy.ndarray
        Of its face at each station along it [mm].
    openAngle : numpy.ndarray
        The angle the corner is open there [deg].
    wall : numpy.ndarray
        The thicker of the two walls that meet there [mm].
    factor : float
        The most it leaves of the stress concentration (`stressFactor`) [-].
    limit : str
        What set its radius: 'stress', 'printing', 'room' beside it, 'least' for the smallest drawn, or 'given'.
    grid : numpy.ndarray | None
        (points, stations, 3) sections [mm] in the export frame, the last station the first; None for one that is
        a solid of revolution.
    pieces, frame : list, tuple | None
        A solid of revolution's outline and axis, as `fusedPart.Revolved` takes them. One with neither these nor a
        grid is the rounded apex of a roofed bore, which the bore is drawn with.
    length : float
        Along the corner [mm].
    cycles : float | None
        Times the joint takes its walls' allowable stress before it cracks, within the standard's factors; None for an
        alloy with no fatigue curve on record, and for a standard flange's hub, which stands far under it.
    standard : bool
        True for a corner of a standard fitting, whose walls are the standard's.
    stops : tuple
        The stations it stops at, where the corner jumps. It starts again at the next one.

    '''

    name:      str
    radius:    np.ndarray
    openAngle: np.ndarray
    wall:      np.ndarray
    factor:    float
    limit:     str
    grid:      np.ndarray | None = None
    pieces:    list | None = None
    frame:     tuple | None = None
    length:    float = 0.0
    cycles:    float | None = None
    standard:  bool = False
    stops:     tuple = ()

    @property
    def bodies(self) -> list:

        '''It as bodies of the fused part, one to each run between two stops; none where the bore carries it.'''

        from .fusedPart import Revolved, Swept

        # A fillet and the scroll, fitting or flange it lies on start at the same section, which would put their seams in
        # one plane, where edge meets edge at the crossing angle and the exact kernel can lose the piece between them
        if self.grid is None:
            return [] if self.pieces is None else [Revolved(self.name, self.pieces, self.frame, 2.0 * np.pi * seamShare)]
        corners = (1, len(self.grid) - 2)
        if self.stops:
            return [Swept(self.name if len(self.stops) == 1 else f'{self.name} {k}', self.grid[:, run], corners = corners)
                    for k, run in enumerate(_runs(self.grid.shape[1] - 1, self.stops), 1)]
        turned = np.roll(self.grid[:, :-1], -int(seamShare * (self.grid.shape[1] - 1)), axis = 1)
        return [Swept(self.name, np.concatenate([turned, turned[:, :1]], axis = 1), ring = True, corners = corners)]

    def face(self, count: int = 73) -> np.ndarray | None:

        '''Its visible face as a (points, stations, 3) grid [mm], between the two crossings, with a station of nan at each stop.'''

        if self.grid is not None:
            return np.insert(self.grid[2:2 + arcPoints], [stop + 1 for stop in self.stops], np.nan, axis = 1)
        if self.pieces is None:
            return None
        axial, radial = (values[1:-1] for values in self.pieces[1])
        angle = np.linspace(0.0, 2.0 * np.pi, count)
        return _turned(axial, radial, angle, self.frame)

    @property
    def volume(self) -> float:

        '''The metal it adds between two flat faces [mm^3].'''

        half = 0.5 * np.radians(180.0 - self.openAngle)
        return float(np.mean(self.radius**2 * (np.tan(np.minimum(half, 1.4)) - half)) * self.length)

    def summary(self) -> dict:

        '''The fillet in plain numbers, for a report.'''

        return {'name': self.name, 'radius_mm': [float(self.radius.min()), float(self.radius.max())],
                'open_deg': [float(self.openAngle.min()), float(self.openAngle.max())],
                'wall_mm': [float(self.wall.min()), float(self.wall.max())], 'stressFactor': float(self.factor),
                'limit': self.limit, 'length_mm': float(self.length), 'volume_mm3': self.volume,
                'cycles': None if self.cycles is None else float(self.cycles)}

@dataclass(frozen = True)
class BlendSettings:

    '''

    What the fillets are sized to.

    Attributes:
    -----------
    factor : float
        The most a fillet may leave of its corner's stress concentration [-].
    radius : float | None
        Every fillet's radius [mm] in place of one sized to the factor.
    up : numpy.ndarray
        The build direction in the export frame.
    overhangAngle : float
        The shallowest angle to the plate a down-facing surface prints at without support [deg].
    hanging : float
        The largest radius of a fillet that faces down past that limit [mm], half the largest hole that prints
        unsupported.

    '''

    factor:        float = 2.0
    radius:        float | None = None
    up:            np.ndarray = field(default_factory = lambda: buildDirection(0.0))
    overhangAngle: float = 45.0
    hanging:       float = 3.175

    def hangs(self, grid: np.ndarray, centers: np.ndarray) -> bool:

        '''Whether a fillet's face, about its ball's centers, faces the plate past the overhang limit.'''

        outward = centers[None] - grid
        outward = outward / np.linalg.norm(outward, axis = -1, keepdims = True)
        return bool((outward @ self.up).min() < -math.cos(math.radians(self.overhangAngle)) - 0.01)

class BlendError(ValueError):

    '''A corner no fillet could be rolled into.'''

def _turned(axial: np.ndarray, radial: np.ndarray, angle: np.ndarray, frame: tuple | None) -> np.ndarray:

    '''A meridional curve turned about an axis: (points, angles, 3), as `fusedPart.Revolved` turns its outline.'''

    axial, radial = np.asarray(axial, dtype = float)[:, None], np.asarray(radial, dtype = float)[:, None]
    points = np.stack(np.broadcast_arrays(axial, radial * np.cos(angle), radial * np.sin(angle)), axis = -1)
    if frame is None:
        return points
    from .fusedPart import turnedOnto

    return np.asarray(frame[0]) + points @ turnedOnto(frame[1]).T

def cornerBlend(name: str, first: np.ndarray, second: np.ndarray, near: np.ndarray, wall: float, settings: BlendSettings,
                frame: tuple | None = None, clear: tuple = (), most: float | None = None) -> Blend | None:

    '''

    The fillet between two solids of revolution on one axis.

    Parameters:
    -----------
    name : str
        The corner's.
    first, second : numpy.ndarray
        Their closed (axial, radial) outlines [mm].
    near : numpy.ndarray
        A point of the plane by the corner.
    wall : float
        The wall that carries the stress there [mm].
    settings : BlendSettings
        What it is sized to.
    frame : tuple | None
        Of their axis, as `fusedPart.Revolved` takes it.
    clear : tuple
        `Meridional` bodies the ball has to stand clear of.
    most : float | None
        The largest radius there is room for [mm].

    Returns:
    --------
    Blend | None
        None where another body stands over the corner all the way round.

    Raises:
    -------
    BlendError
        Where the two make no corner there, or another body stands over part of it.

    '''

    offFirst, offSecond = _onPolygons([_closed(first)]), _onPolygons([_closed(second)])
    turns = np.linspace(0.0, 2.0 * np.pi, 25)[:-1]

    def draw(radius: np.ndarray, hints: list | None = None, every: int = 1) -> tuple:

        reach = float(radius[0]) * math.cos(entryAngle)
        center = None if hints is None else _carried(hints[0], offFirst, offSecond, reach)
        if center is None:
            found = _contacts([_closed(first)], offSecond, near - 8.0 * reach, near + 8.0 * reach, reach)
            if not found:
                raise BlendError(f'no ball of {radius[0]:.1f} mm rests in the corner of the {name}')
            center = min(found, key = lambda place: float(np.linalg.norm(place - near)))
        arc, _, opened = _arc(center, *(-off(center[None])[1][0] for off in (offFirst, offSecond)), float(radius[0]))
        around = _turned(center[:1], center[1:], turns, frame)[0]
        return _turned(*arc.T, turns, frame), around, np.array([opened]), [center]

    (_, around, _, (center,)), radius, openAngle, factor, limit = _sized(settings, np.array([float(wall)]), draw, most)
    if clear:
        covered = _nearest(around, clear)[0] < float(radius[0])
        if covered.all():
            return None
        if covered.any():
            raise BlendError(f'another body stands over part of the corner of the {name}')
    section = _section(center, *(-off(center[None])[1][0] for off in (offFirst, offSecond)), float(radius[0]), (offFirst, offSecond))
    pieces = [(run[:, 0], run[:, 1]) for run in (section[:2], section[1:-1], section[-2:])]
    return Blend(f'{name} blend', radius, openAngle, np.array([float(wall)]), factor, limit, pieces = pieces, frame = frame,
                 length = 2.0 * math.pi * float(center[1]))

def _sized(settings: BlendSettings, wall: np.ndarray, draw, most: float | None = None, start: np.ndarray | None = None) -> tuple:

    '''

    A fillet at the radius its stress factor asks for, no larger than prints.

    Parameters:
    -----------
    settings : BlendSettings
        What it is sized to.
    wall : numpy.ndarray
        The thicker wall at each station [mm].
    draw : callable
        The fillet at a radius for each station, from the places a ball of another size stood at and at every so many
        of the stations. It gives the face's points (points, stations, 3), the ball's centers there, the angle the
        corner is open [rad] and the places the ball stands at in each section's own plane.
    most : float | None
        The largest there is room for [mm].
    start : numpy.ndarray | None
        Radii near the right ones [mm], where they are known.

    Returns:
    --------
    tuple
        What `draw` gave last, the radii, the open angles [deg], the factor and what set the radius.

    '''

    if settings.radius is not None:
        radius, limit = np.full(len(wall), float(settings.radius)), 'given'
        drawn = draw(radius)
    else:
        # One ratio holds all the way round, so some of the stations find it
        some = max(1, len(wall) // 24)

        def asked(angles: np.ndarray) -> float:

            return max(radiusOver(settings.factor, angle) for angle in np.unique(np.degrees(angles).round(1)))

        limit, radius, hints = 'stress', np.maximum(leastRadius, 0.35 * wall) if start is None else start, None
        for _ in range(3 if start is None else 0):
            drawn = draw(radius[::some], hints, some)
            before, radius, hints = radius, np.maximum(leastRadius, wall * asked(drawn[2])), drawn[3]
            if np.abs(radius / before - 1.0).max() < 0.1:
                break
        drawn = draw(radius)
        for _ in range(4):
            # A larger ball can stand in a corner open wider or less
            fuller = np.maximum(leastRadius, wall * asked(drawn[2]))
            if (fuller / radius).max() < 1.005:
                break
            radius = fuller
            drawn = draw(radius, drawn[3])
        limit = 'least' if np.all(radius <= leastRadius) else limit
        for largest, name in ((most, 'room'), (settings.hanging, 'printing')):
            if largest is not None and radius.max() > largest and (name == 'room' or settings.hangs(drawn[0], drawn[1])):
                radius, limit = np.minimum(radius, largest), name
                drawn = draw(radius, drawn[3])
    openAngle = np.degrees(drawn[2])
    factor = max(stressFactor(r / t, angle) for r, t, angle in zip(radius, wall, openAngle))
    return drawn, radius, openAngle, factor, limit

def _around(axial: np.ndarray, radial: np.ndarray, angle: np.ndarray) -> np.ndarray:

    '''Points of meridional sections in space: (points, stations) or a scalar station's, and the stations' angles.'''

    return np.stack([axial, radial * np.cos(angle), radial * np.sin(angle)], axis = -1)

def _buriedDepths(body, onGround, scroll: Meridional, among: int = 6) -> np.ndarray:

    '''

    `_sunkBetween` for a scroll's fillet.

    Parameters:
    -----------
    body : fusedPart.Swept
        The fillet, or one run of it.
    onGround : callable
        A function of points in a meridional plane: their distance to what the scroll stands on and the way off it.
    scroll : Meridional
        The scroll, its sections close enough to follow it.
    among : int
        As there.

    '''

    def off(points: np.ndarray) -> np.ndarray:

        flat = np.column_stack([points[:, 0], np.hypot(points[:, 1], points[:, 2])])
        return np.minimum(onGround(flat)[0], _toPolygon(flat, scroll.at(np.arctan2(points[:, 2], points[:, 1])))[0])

    return _sunkBetween(body, off, among)

def _sunkBetween(body, off, among: int = 6) -> np.ndarray:

    '''

    How deep a fillet's two edges and its two buried sides lie in the metal between its stations, as the kernels draw it.

    Parameters:
    -----------
    body : fusedPart.Swept
        The fillet, or one run of it.
    off : callable
        A function of points in space: how far they stand off the metal of the two bodies it joins, negative in it [mm].
    among : int
        Places looked at from each station to the next.

    Returns:
    --------
    numpy.ndarray
        The least depth of either edge or side from each station to the next [mm], negative in the open.

    '''

    from scipy.interpolate import BSpline

    from .fusedPart import sweptFit

    fit = sweptFit(body)
    given = np.asarray(fit['alongParameters'])
    places = (given[:-1, None] + np.diff(given)[:, None] * np.arange(among) / among).ravel()
    net = np.asarray(fit['net'])
    # A straight side is one cubic span, so each corner is the third pole in from its end
    deep, *edges = np.moveaxis(BSpline(fit['alongKnotVector'], np.moveaxis(net[[0, 3, -4]], 1, 0), fit['alongDegree'])(places), 1, 0)
    least = np.full(len(places), np.inf)
    for edge in edges:
        for share in np.linspace(0.0, 1.0, sidePlaces):
            least = np.minimum(least, -off(deep + share * (edge - deep)))
    return least.reshape(len(given) - 1, among).min(axis = 1)

def _evened(grid: np.ndarray, ring: bool) -> np.ndarray:

    '''

    A fillet's sections with its back and its edges going forward all the way along it.

    Where the ball turns about a ridge its sections stand like a fan's, and what lies past the contact stays where it is or goes back.
    The surface would fold over itself there, which the exact kernel cannot join. Those points are spread evenly over the fewest stations
    that leave them going on.

    Parameters:
    -----------
    grid : numpy.ndarray
        (points, stations, 3) sections [mm], the buried point first and last.
    ring : bool
        True where the last station is the first.

    '''

    centers = grid[2:-2].mean(axis = 0)
    if ring:
        # Taken apart where the stations stand widest
        apart = int(np.argmax(np.linalg.norm(np.diff(centers, axis = 0), axis = 1))) + 1
        turned = _evened(np.roll(grid[:, :-1], -apart, axis = 1), False)
        turned = np.roll(turned, apart, axis = 1)
        return np.concatenate([turned, turned[:, :1]], axis = 1)
    way = np.gradient(centers, axis = 0)
    way /= np.linalg.norm(way, axis = 1)[:, None]
    way, step = 0.5 * (way[1:] + way[:-1]), np.linalg.norm(np.diff(centers, axis = 0), axis = 1)
    last, evened = len(centers) - 1, grid.copy()
    along = np.append(0.0, np.cumsum(step))
    for row in (0, 1, -2):
        slow = np.nonzero(np.einsum('ks,ks->k', np.diff(grid[row], axis = 0), way) < slowest * step)[0]
        for bend in np.split(slow, np.nonzero(np.diff(slow) > 3)[0] + 1) if len(slow) else ():
            best = (-np.inf,)
            for spread in sorted(np.ndindex(evenedOver + 1, evenedOver + 1), key = sum):
                low, high = max(bend[0] - spread[0], 0), min(bend[-1] + 1 + spread[1], last)
                least = float((way[low:high] @ (grid[row, high] - grid[row, low])).min() / (along[high] - along[low]))
                best = max(best, (least, low, high), key = lambda each: each[0])
                if least >= slowest:
                    break
            _, low, high = best
            share = ((along[low:high + 1] - along[low]) / (along[high] - along[low]))[:, None]
            evened[row, low:high + 1] = (1.0 - share) * grid[row, low] + share * grid[row, high]
    evened[-1] = evened[0]
    return evened

def _runs(count: int, jumps: tuple) -> list:

    '''The stations of a closed loop between one jump and the next, each jump named by the station before it.'''

    jumps = [int(jump) for jump in jumps]
    if not jumps:
        return [np.arange(count)]
    return [np.arange(before + 1, after + 1) % count for before, after in zip(jumps, (*jumps[1:], jumps[0] + count))]

def ringBlends(name: str, scroll: Meridional, ground: list, wall: np.ndarray, settings: BlendSettings,
               stations: np.ndarray | None = None, refused: list | None = None) -> list:

    '''

    The fillets along both sides of a scroll that stands on solids of revolution.

    Parameters:
    -----------
    name : str
        The scroll's.
    scroll : Meridional
        Its sections.
    ground : list
        The closed (axial, radial) outlines of what it stands on [mm].
    wall : numpy.ndarray
        The thicker wall at each of its sections [mm].
    settings : BlendSettings
        What they are sized to.
    stations : numpy.ndarray | None
        The angles round the axis the ball is stood at first, one turn of them [rad]; None for the scroll's own.
    refused : list | None
        Takes a sentence for a side whose fillet would be under `thinnest` all the way round.

    Returns:
    --------
    list
        A `Blend` for its aft side and one for its forward side, less any refused.

    Raises:
    -------
    BlendError
        Where a section does not meet the ground on both sides, or where a side is refused and there is no list to say so.

    '''

    from .fusedPart import Swept

    onGround, blends = _onPolygons(ground), []
    first = scroll.angles if stations is None else stations
    sections, walls = [_closed(section) for section in scroll.at(first[:-1])], np.interp(first[:-1], scroll.angles, wall)

    def stood(polygon: np.ndarray, size: float, hint: np.ndarray | None, choose) -> tuple:

        '''Where a ball rests between the ground and one section of the scroll, from a hint or chosen of every place it can.'''

        reach, onScroll = size * math.cos(entryAngle), _onPolygons([polygon])
        center = None if hint is None else _carried(hint, onGround, onScroll, reach)
        if center is None:
            room = 4.0 * reach
            found = _contacts(ground, onScroll, polygon.min(axis = 0) - room, polygon.max(axis = 0) + room, reach)
            if len(found) < 2:
                raise BlendError(f'the {name} does not meet the jacket on both sides')
            center = choose(found)
        return center, _arc(center, *(-off(center[None])[1][0] for off in (onGround, onScroll)), size)

    def section(polygon: np.ndarray, center: np.ndarray, size: float, sunk: float) -> np.ndarray:

        bodies = (onGround, _onPolygons([polygon]))
        return _section(center, *(-off(center[None])[1][0] for off in bodies), size, bodies, sunk)

    def thickness(polygon: np.ndarray, section: np.ndarray) -> float:

        '''How far a fillet's face stands off both bodies at most [mm].'''

        return float(np.minimum(onGround(section[2:-2])[0], _onPolygons([polygon])(section[2:-2])[0]).max())

    for label, end in (('aft', -1.0), ('forward', 1.0)):

        def draw(radius: np.ndarray, hints: list | None = None, every: int = 1) -> tuple:

            arcs, centers, openAngle, angles = [], [], [], first[:-1:every]
            for polygon, size, angle in zip(sections[::every], radius, angles):
                # The outermost at the first section, then the one next to the last found
                choose = (lambda found: min(found, key = lambda place: float(np.linalg.norm(place - centers[-1])))) if centers else \
                    (lambda found: max(found, key = lambda place: end * place[0]))
                try:
                    center, (arc, _, opened) = stood(polygon, size, _ahead(centers, hints), choose)
                except BlendError as error:
                    raise BlendError(f'{error} at {math.degrees(angle):.0f} degrees round the axis') from error
                arcs.append(arc)
                centers.append(center)
                openAngle.append(opened)
            arcs, centers = np.array(arcs), np.array(centers)
            return _around(arcs[..., 0].T, arcs[..., 1].T, angles), _around(*centers.T, angles), np.array(openAngle), centers

        (_, _, _, places), radius, openAngle, factor, limit = _sized(settings, walls, draw)

        # The fillet is drawn at more places wherever, between two, its edge or a buried side comes near the surface or its corner
        # runs along a body faster than the scroll turns, and on both sides of those. An edge in the open leaves a slit behind it a
        # few hundredths of a millimeter wide, that each kernel closes or not by its own rounding, and a side a pocket. Where the
        # places are as close as they get the edges there are sunk deeper, and at a corner that still jumps the fillet stops. Its end is
        # the last place but one: an end in the plane where the two flats are one lies along the curve they cross in
        angles, polygons, sunk, stuck = first, list(sections), np.full(len(places), 1.5 * sunkTo), np.zeros(len(places), dtype = bool)
        drawn = [section(*each) for each in zip(polygons, places, radius, sunk)]
        thin = np.array([thickness(*each) < thinnest for each in zip(polygons, drawn)])
        for tried in range(sinkings):
            moved = np.linalg.norm(np.roll(places, -1, axis = 0) - places, axis = 1)
            close, bare = stuck | (np.diff(angles) * places[:, 1] <= 2.0 * closestStations), thin & np.roll(thin, -1)
            wide = ((moved > longestStep) | (thin != np.roll(thin, -1))) & ~bare
            jumps, whole, under = np.nonzero(wide & close | bare)[0], np.array(drawn), np.full(len(places), np.inf)
            grid, corners = _around(whole[..., 0].T, whole[..., 1].T, angles[:-1]), (1, whole.shape[1] - 2)
            runs = [run[1:-1] if len(jumps) else np.append(run, 0) for run in _runs(len(places), jumps)]
            runs = [run for run in runs if len(run) >= leastStations]
            for run in runs:
                under[run[:-1]] = _buriedDepths(Swept('', grid[:, run], ring = not len(jumps), corners = corners), onGround, scroll)
            shallow = under < sunkTo
            between = (shallow | wide | np.roll(wide, 1) | np.roll(wide, -1)) & ~close & ~bare
            if tried == sinkings - 1 or not (shallow.any() or between.any()):
                break
            for k in np.nonzero(shallow & close)[0]:
                for beside in (k, (k + 1) % len(places)):
                    sunk[beside] = max(sunk[beside], 1.5 * sunk[beside] + 2.0 * max(-under[k], 0.0))
                    drawn[beside] = section(polygons[beside], places[beside], radius[beside], sunk[beside])
            # From the last, so the places before it keep their numbers
            for k in np.nonzero(between)[0][::-1]:
                after, angle = (k + 1) % len(places), 0.5 * (angles[k] + angles[k + 1])
                halfway, size, least = 0.5 * (places[k] + places[after]), 0.5 * (radius[k] + radius[after]), 0.5 * (sunk[k] + sunk[after])
                polygon = _closed(scroll.at(np.array([angle]))[0])
                try:
                    center, (_, _, opened) = stood(polygon, size, halfway, lambda found: min(
                        found, key = lambda place: float(np.linalg.norm(place - halfway))))
                    drawn.insert(k + 1, section(polygon, center, size, least))
                    thin = np.insert(thin, k + 1, thickness(polygon, drawn[k + 1]) < thinnest)
                except BlendError:
                    stuck[k] = True
                    continue
                polygons.insert(k + 1, polygon)
                angles, places = np.insert(angles, k + 1, angle), np.insert(places, k + 1, center, axis = 0)
                radius, sunk = np.insert(radius, k + 1, size), np.insert(sunk, k + 1, least)
                openAngle, stuck = np.insert(openAngle, k + 1, np.degrees(opened)), np.insert(stuck, k + 1, False)
        if not runs:
            sentence = f'the {name} has no corner on its {label} side deep enough to round'
            if refused is None:
                raise BlendError(sentence)
            refused.append(sentence)
            continue
        centers, stops = _around(*places.T, angles[:-1]), ()
        length = sum(_length(centers[run]) for run in runs)
        if len(jumps):
            kept = np.sort(np.concatenate(runs))
            stops = tuple(np.nonzero(np.isin(kept, [run[-1] for run in runs]))[0].tolist())
            grid, angles, radius, openAngle = grid[:, kept], np.append(angles[kept], angles[-1]), radius[kept], openAngle[kept]
        blends.append(Blend(f'{name} {label} blend', radius, openAngle, np.interp(angles[:-1], scroll.angles, wall), factor, limit,
                            np.concatenate([grid, grid[:, :1]], axis = 1), length = length, stops = stops))
    return blends

def _length(points: np.ndarray) -> float:

    return float(np.linalg.norm(np.diff(points, axis = 0), axis = 1).sum())

def loopBlend(name: str, origin: np.ndarray, axes: tuple, profile: np.ndarray, bodies: list, wall: float,
              settings: BlendSettings) -> Blend:

    '''

    The fillet round a tube where it leaves other bodies.

    A ball slides down the tube from outside, in each plane through the tube's axis, until it touches one of them.

    Parameters:
    -----------
    name : str
        The tube's.
    origin, axes : numpy.ndarray, tuple
        A point on its axis [mm] and three unit vectors, the first along it and out.
    profile : numpy.ndarray
        (distance along the axis, radius) of its surface [mm], from inside the bodies outward.
    bodies : list
        `Meridional` bodies it leaves.
    wall : float
        The thicker wall at the joint [mm].
    settings : BlendSettings
        What it is sized to.

    Raises:
    -------
    BlendError
        Where the ball meets nothing, or leaves the tube's drawn part.

    '''

    along, across, up = axes
    tube = _closed(np.vstack([[profile[0, 0], 0.0], [profile[-1, 0], 0.0], profile[::-1]]))
    onTube = _onPolygons([tube])
    angles = np.linspace(0.0, 2.0 * np.pi, loopStations)[:-1]

    def offTube(points: np.ndarray) -> tuple:

        place = (points - origin) @ along
        out = points - origin - place[:, None] * along
        radius = np.linalg.norm(out, axis = 1)
        value, way = onTube(np.column_stack([place, radius]))
        return value, way[:, :1] * along + way[:, 1:] * out / np.maximum(radius, 1e-9)[:, None]

    def outward(angle: float) -> np.ndarray:

        return math.cos(angle) * across + math.sin(angle) * up

    def draw(radius: np.ndarray, hints: list | None = None, every: int = 1) -> tuple:

        arcs, centers, openAngle, places = [], [], [], []
        for angle, size in zip(angles[::every], radius):
            reach, out = size * math.cos(entryAngle), outward(angle)

            def onBodies(points: np.ndarray) -> tuple:

                value, ways = _nearest(origin + points[:, :1] * along + points[:, 1:] * out, bodies)
                return value, np.column_stack([ways @ along, ways @ out])

            hint = _ahead(places, hints)
            place = None if hint is None else _carried(hint, onTube, onBodies, reach)
            if place is not None:
                # Nothing may stand in the ball's way farther out
                farther = np.linspace(place[0] + 0.3 * reach, profile[-1, 0], 12)
                way = np.column_stack([farther, np.interp(farther, *profile.T) + reach])
                place = place if np.all(onBodies(way)[0] > reach) else None
            if place is None:
                low = np.array([profile[0, 0], 0.5 * profile[:, 1].min()])
                high = np.array([profile[-1, 0], profile[:, 1].max() + 2.0 * reach])
                found = [spot for spot in _contacts([tube], onBodies, low, high, reach) if spot[0] < profile[-1, 0] - 0.1 * reach]
                if not found:
                    raise BlendError(f'no ball of {size:.1f} mm rests between the {name} and what it leaves '
                                     f'{math.degrees(angle):.0f} degrees round it')
                place = max(found, key = lambda spot: spot[0])
            places.append(place)
            center = origin + place[0] * along + place[1] * out
            way = -onTube(place[None])[1][0]
            arc, _, opened = _arc(center, way[0] * along + way[1] * out, -_nearest(center[None], bodies)[1][0], size)
            arcs.append(arc)
            centers.append(center)
            openAngle.append(opened)
        return np.array(arcs).transpose(1, 0, 2), np.array(centers), np.array(openAngle), places

    walls = np.full(len(angles), float(wall))
    (_, centers, _, _), radius, openAngle, factor, limit = _sized(settings, walls, draw)
    # Where the tube is wider than what it stands on, the corner runs down its side. No half plane through its axis cuts it square there,
    # and the ball drops past it from one to the next
    moved = np.linalg.norm(centers - np.roll(centers, 1, axis = 0), axis = 1)
    if moved.max() > dropped * np.median(moved):
        return _alongCorner(name, centers[int(np.argmin(moved))], offTube, lambda points: _nearest(points, bodies), wall, radius, settings)
    both, sections = (offTube, lambda points: _nearest(points, bodies)), []
    for angle, center, size in zip(angles, centers, radius):
        try:
            sections.append(_section(center, *(-off(center[None])[1][0] for off in both), size, both))
        except BlendError as error:
            raise BlendError(f'{error} {math.degrees(angle):.0f} degrees round the {name}') from None
    grid = np.array(sections).transpose(1, 0, 2)
    return Blend(f'{name} blend', radius, openAngle, walls, factor, limit, np.concatenate([grid, grid[:, :1]], axis = 1),
                 length = _length(np.vstack([centers, centers[:1]])))

def _alongCorner(name: str, start: np.ndarray, first, second, wall: float, radius: np.ndarray, settings: BlendSettings) -> Blend:

    '''

    The fillet along a corner that closes on itself in space, its sections square to the ball's own way (`_followed`).

    Where the ball meets a third face the corner turns from one pair of faces to another all at once. The fillet stops a step short of
    that place and another starts a step past it.

    Parameters:
    -----------
    name : str
        The joint's.
    start : numpy.ndarray
        A place the ball rests at, or near one [mm].
    first, second : callable
        For each body, a function of points that gives their distance to it and the way off it.
    wall : float
        The thicker wall at the joint [mm].
    radius : numpy.ndarray
        About what the ball comes to [mm], the same at every place.
    settings : BlendSettings
        What it is sized to.

    '''

    from .fusedPart import Swept

    both, followed = (first, second), {}

    def runs(size: float) -> tuple:

        '''The ball's way between one stop and the next, its centers and their count along each run, and whether it is one ring.'''

        if size in followed:
            return followed[size]
        try:
            centers, turned, past = _followed(start, *both, size)
        except BlendError as error:
            raise BlendError(f'{error}, round the {name}') from None
        marks, found = np.nonzero(past)[0], []
        if not len(marks):
            found.append((centers, _spaced(centers, turned, True)))
        for run in _runs(len(centers) - 1, marks - 1) if len(marks) else ():
            along = np.append(0.0, np.cumsum(np.linalg.norm(np.diff(centers[run], axis = 0), axis = 1)))
            kept = (along >= stopShort * size) & (along <= along[-1] - stopShort * size)
            if np.count_nonzero(kept) >= leastStations and np.ptp(along[kept]) > size:
                found.append((centers[run][kept], _spaced(centers[run][kept], turned[run][kept], False)))
        if not found:
            raise BlendError(f'the corner round the {name} turns too often for a ball of {size:.1f} mm')
        followed[size] = found, not len(marks)
        return followed[size]

    def rested(near: np.ndarray, size: float) -> np.ndarray:

        center = _settled(near, *both, size * math.cos(entryAngle))
        if center is None:
            raise BlendError(f'no ball of {size:.1f} mm rests all round the {name}')
        return center

    def ways(center: np.ndarray) -> list:

        return [-off(center[None])[1][0] for off in both]

    def draw(radius: np.ndarray, hints: list | None = None) -> tuple:

        '''So many places over the runs, each run with its share of them, a ring's first not come back to.'''

        size = float(radius[0])
        found, ring = runs(size)
        wanted = np.array([counted[-1] for _, counted in found])
        each = np.maximum(np.floor(wanted / wanted.sum() * len(radius)).astype(int), leastStations)
        each[int(np.argmax(each))] += len(radius) - int(each.sum())
        placed = []
        for (centers, counted), stations in zip(found, each):
            at = np.linspace(0.0, counted[-1], stations + ring)[:stations]
            placed.append(np.array([rested(near, size) for near in np.column_stack([np.interp(at, counted, axis) for axis in centers.T])]))
        centers = np.concatenate(placed)
        arcs, _, opened = zip(*(_arc(center, *ways(center), size) for center in centers))
        return np.array(arcs).transpose(1, 0, 2), centers, np.array(opened), placed

    size = float(np.max(radius))
    count = int(sum(max(math.ceil(counted[-1]) + 1, leastStations) for _, counted in runs(size)[0]))
    (_, _, _, placed), radius, _, factor, limit = _sized(settings, np.full(count, float(wall)), draw, start = np.full(count, size))
    size = float(radius[0])
    ring, grids, opened = runs(size)[1], [], []

    def off(points: np.ndarray) -> np.ndarray:

        return np.minimum(*(body(points)[0] for body in both))

    # More places wherever an edge or a buried side comes near the surface between two, and where they are as close as they get the
    # edges there go in deeper, as along a scroll (`ringBlends`). The deepest drawn is kept
    for number, centers in enumerate(placed):
        centers, sunk, stuck = list(centers), [1.5 * sunkTo] * len(centers), [False] * len(centers)
        drawn, best = [_section(center, *ways(center), size, both, sunk[0]) for center in centers], (-np.inf,)
        for _ in range(sinkings):
            grid = np.array(drawn).transpose(1, 0, 2)
            grid = _evened(np.concatenate([grid, grid[:, :1]], axis = 1) if ring else grid, ring)
            under = _sunkBetween(Swept('', grid, ring = ring, corners = (1, len(grid) - 2)), off)
            shallow = np.nonzero(under < sunkTo)[0]
            best = max(best, (float(under.min()), grid[:, :len(centers)].transpose(1, 0, 2), list(centers)), key = lambda each: each[0])
            if not len(shallow):
                break
            # From the last, so the places before it keep their numbers
            for k in shallow[::-1]:
                after = (k + 1) % len(centers)
                near = None if stuck[k] or np.linalg.norm(centers[after] - centers[k]) <= 2.0 * closestStations else \
                    _settled(0.5 * (centers[k] + centers[after]), *both, size * math.cos(entryAngle))
                if near is None:
                    stuck[k] = True
                    for beside in (k, after):
                        sunk[beside] = min(1.5 * sunk[beside], deeper[-1])
                        drawn[beside] = _section(centers[beside], *ways(centers[beside]), size, both, sunk[beside])
                    continue
                least = 0.5 * (sunk[k] + sunk[after])
                drawn.insert(k + 1, _section(near, *ways(near), size, both, least))
                centers.insert(k + 1, near)
                sunk.insert(k + 1, least)
                stuck.insert(k + 1, False)
        depth, drawn, centers = best
        if depth < -sealedTo:
            raise BlendError(f'the back of a ball of {size:.1f} mm rolled round the {name} stands {-depth:.2f} mm out of the metal')
        placed[number] = np.array(centers)
        grids.append(drawn)
        opened += [math.degrees(_arc(center, *ways(center), size)[2]) for center in centers]
    grid, ends = np.concatenate(grids).transpose(1, 0, 2), np.cumsum([len(centers) for centers in placed])
    length = sum(_length(centers) for centers in placed) + (float(np.linalg.norm(placed[0][0] - placed[0][-1])) if ring else 0.0)
    return Blend(f'{name} blend', np.full(ends[-1], size), np.array(opened), np.full(ends[-1], float(wall)), factor, limit,
                 np.concatenate([grid, grid[:, :1]], axis = 1), length = length,
                 stops = () if ring else tuple(int(end) - 1 for end in ends))

#----------------------------------------------------------------------#
# -- An engine's -- #
#----------------------------------------------------------------------#

def settingsFor(nozzle) -> BlendSettings:

    '''What an engine's blends are sized to, lengths in millimeters.'''

    radius = getattr(nozzle, 'blendRadius', None)
    return BlendSettings(factor = float(nozzle.blendStressFactor), radius = None if radius is None else 1e3 * float(radius),
                         up = buildDirection(float(nozzle.printTilt or 0.0), float(nozzle.printClocking or 0.0)),
                         overhangAngle = float(nozzle.printOverhangAngle or 45.0),
                         hanging = 0.5e3 * float(nozzle.printUnsupportedHole))

def _outlineOf(pieces: list) -> np.ndarray:

    '''A solid of revolution's closed outline, from its (axial, radial) pieces, as the kernels draw it.'''

    from .fusedPart import drawnOutline

    return _closed(drawnOutline(pieces, 0.5 * followedTo))

def _sections(body, times: int = 2, step: float = 1.5, off: float | None = None) -> tuple:

    '''

    The meridional sections of a scroll as the kernels draw it, `times` as many as it was given by, and more where it
    closes on itself so fast that a point of it moves farther than `step` [mm] from one to the next. With `off` [mm]
    there are as many as it takes for the scroll drawn straight between them to lie no farther than that off the real one.

    A section it was given by lies in one plane through the axis. Between two of them each point of the surface turns at
    a rate of its own, by the more the faster the scroll changes, so every point is found at the plane's own angle.

    Returns:
    --------
    tuple
        The angles they stand at round the axis, ascending [rad], their (axial, radial) points (sections, points, 2) and
        how far along the scroll each is, 0 to 1.

    '''

    from scipy.interpolate import BSpline

    from .fusedPart import sweptFit

    fit = sweptFit(body)
    given, degree = np.asarray(fit['alongParameters']), fit['aroundDegree']
    # A cubic section's poles stand off it, so its points are taken on it
    knots = np.unique(np.asarray(fit['aroundKnotVector'])[degree:-degree or None])
    places = knots if degree == 1 else np.interp(np.arange(2 * len(knots) - 1) / 2.0, np.arange(len(knots)), knots)
    poles = BSpline(fit['aroundKnotVector'], np.asarray(fit['net']), degree)(places)
    share = np.interp(np.arange((len(given) - 1) * finelyDrawn + 1) / finelyDrawn, np.arange(len(given)), given)
    points = BSpline(fit['alongKnotVector'], np.moveaxis(poles, 1, 0), fit['alongDegree'])(share)
    turned = np.unwrap(np.arctan2(points[..., 2], points[..., 1]), axis = 0)
    turned -= 2.0 * np.pi * np.round((turned[0] - turned[0, 0]) / (2.0 * np.pi))
    meridional = np.stack([points[..., 0], np.hypot(points[..., 1], points[..., 2])], axis = -1)
    share = (share - share[0]) / (share[-1] - share[0])
    if turned[-1, 0] < turned[0, 0]:
        turned, meridional, share = turned[::-1], meridional[::-1], share[::-1]

    def drawn(angles: np.ndarray) -> np.ndarray:

        return np.stack([np.column_stack([np.interp(angles, turned[:, k], meridional[:, k, side]) for k in range(len(places))])
                         for side in (0, 1)], axis = -1)

    whole = turned[::finelyDrawn, 0]
    angles = np.interp(np.arange((len(whole) - 1) * times + 1) / times, np.arange(len(whole)), whole)
    moved = np.linalg.norm(np.diff(drawn(angles), axis = 0), axis = -1).max(axis = 1)
    parts = np.maximum(1, np.ceil(moved / step)).astype(int)
    angles = np.concatenate([*(np.linspace(low, high, count + 1)[:-1] for low, high, count in zip(angles[:-1], angles[1:], parts)),
                             angles[-1:]])
    sections = drawn(angles)
    for _ in range(0 if off is None else 8):
        middle = 0.5 * (angles[1:] + angles[:-1])
        straight = 0.5 * (sections[1:] + sections[:-1])
        missed = np.array([np.abs(_toPolygon(real, _closed(polygon))[0]).max() for real, polygon in zip(drawn(middle), straight)])
        if missed.max() < off:
            break
        angles = np.sort(np.concatenate([angles, middle[missed >= off]]))
        sections = drawn(angles)
    return angles, sections, np.interp(angles, turned.mean(axis = 1), share)

def _meridional(blend: Blend) -> Meridional:

    '''A fillet along a scroll as something another ball can touch.'''

    angles = np.unwrap(np.arctan2(blend.grid[..., 2].mean(axis = 0), blend.grid[..., 1].mean(axis = 0)))
    grid = np.stack([blend.grid[..., 0], np.hypot(blend.grid[..., 1], blend.grid[..., 2])], axis = -1)
    sections = grid.transpose(1, 0, 2)
    # Between a stop and the next start it is a speck at the buried point, which nothing outside the metal can touch
    for stop in blend.stops[::-1]:
        ends, gap = sections[[stop, stop + 1]], angles[stop + 1] - angles[stop]
        sections = np.insert(sections, stop + 1, ends[:, :1] + 1e-3 * (ends - ends[:, :1]), axis = 0)
        angles = np.insert(angles, stop + 1, angles[[stop, stop + 1]] + 1e-3 * gap * np.array([1.0, -1.0]))
    return Meridional(angles, sections)

def _tubeProfile(body, origin: np.ndarray, along: np.ndarray, low: float, high: float) -> np.ndarray:

    '''(distance along an axis, radius) of a line's outside between two distances where it runs straight [mm].'''

    from scipy.interpolate import BSpline

    from .fusedPart import sweptFit

    fit = sweptFit(body)
    row = BSpline(fit['alongKnotVector'], fit['net'][0], fit['alongDegree'])(np.linspace(0.0, 1.0, 800))
    place = (row - origin) @ along
    radius = np.linalg.norm(row - origin - place[:, None] * along, axis = 1)
    kept = (place > low) & (place < high)
    return _thinned(np.column_stack([place, radius])[kept])

def _lineBlends(side: str, line, bodies: list, tube, wall: float, settings: BlendSettings, refused: list) -> list:

    '''

    The fillets of one line: round it where it leaves the scroll, where its fitting's neck stands on it, and where a
    flange's ring stands on its hub. A clamped hub's own shoulder is its clamp's seat and is left sharp. The scroll is
    the first of the bodies the line leaves.

    '''

    from .exports import exportFrame

    def direction(vector) -> np.ndarray:

        return np.array(exportFrame(*vector, scale = 1.0))

    path, found = line.path, []

    def tried(blend, standard: bool = False) -> None:

        try:
            made = blend()
        except BlendError as error:
            refused.append(str(error))
            return
        if made is not None:
            made.standard = standard
            found.append(made)

    if line.body is not None:
        origin, along = np.array(exportFrame(*line.bodyOrigin)), direction(line.direction)
        outline, frame = 1e3 * np.asarray(line.body['outline']), (origin, along)
        start = float(outline[:, 0].min())
        profile = _tubeProfile(tube, origin, along, start - 4e3 * line.wallThickness, start + 1e3 * line.wallThickness)
        # As far back as the line runs straight at one thickness
        same = np.abs(profile[:, 1] - profile[-1, 1]) < 0.02
        profile = profile[len(same) - int(np.argmin(same[::-1])) if not same.all() else 0:]
        radius = float(profile[-1, 1])
        shell = np.array([[profile[0, 0], 0.0], [profile[-1, 0], 0.0], [profile[-1, 0], radius], [profile[0, 0], radius]])
        tried(lambda: cornerBlend(f'{side} fitting neck', shell, outline, np.array([start, radius]), 1e3 * line.wallThickness,
                                  settings, frame))
        holes = line.body['holes']
        if holes is not None:
            # The hub and the ring apart, each drawn on through the other
            back = max(range(len(outline)), key = lambda k: outline[k, 1] - 1e-6 * outline[k, 0])
            ring, foot = outline[back], outline[back - 1]
            hub = np.array([*outline[:back], [ring[0] + 5.0, foot[1]], [ring[0] + 5.0, outline[:, 1].min()], [start, outline[:, 1].min()]])
            disk = np.array([[ring[0], outline[:, 1].min()], [ring[0] + 30.0, outline[:, 1].min()], [ring[0] + 30.0, ring[1]], ring])
            room = 1e3 * (holes['circle'] - nutRoom * holes['radius']) - foot[1]
            if room > leastRadius:
                tried(lambda: cornerBlend(f'{side} flange', hub, disk, foot, float(foot[1] - outline[:, 1].min()), settings, frame,
                                          most = room), standard = True)
            else:
                refused.append(f'the nuts on the {side} flange leave its corner no room')

    foot, heading = (value[0] for value in path.at(np.array([0.0]))[:2])
    origin, along, across = np.array(exportFrame(*foot)), direction(heading), direction(path.side)
    profile, up = _tubeProfile(tube, origin, along, -1e9, 1e3 * path.rise), np.cross(along, across)
    # Only what the ball can reach where the line leaves the scroll, the first of the bodies
    angle = np.linspace(0.0, 2.0 * np.pi, 25)[:-1, None]
    out = np.cos(angle) * across + np.sin(angle) * up
    row = np.linspace(profile[0, 0], profile[-1, 0], 60)
    row = np.column_stack([row, np.interp(row, *profile.T)])
    points = (origin + row[:, None, :1] * along + row[:, None, 1:] * out).reshape(-1, 3)
    apart = np.abs(bodies[0].distance(points)[0])
    joint = points[apart < max(3.0, 2.0 * apart.min())]
    reach = 8.0 * (settings.hanging if settings.radius is None else settings.radius)
    near = [bodies[0], *(body for body in bodies[1:] if body.distance(joint)[0].min() < reach)]
    tried(lambda: loopBlend(f'{side} line', origin, (along, across, up), profile, near, wall, settings))
    return found

def _portBlend(port, bodies: list, settings: BlendSettings) -> Blend:

    '''The fillet round an instrument's boss where it leaves the wall it stands on, among the bodies near it.'''

    along, across, up = port.axes
    low, high = float(port.foot.min()), port.face
    angle = np.linspace(0.0, 2.0 * np.pi, 13)[:-1, None]
    ring = port.origin + port.radius * (np.cos(angle) * across + np.sin(angle) * up)
    joint = np.vstack([ring + place * along for place in np.linspace(low, high, 9)])
    reach = 4.0 * (settings.hanging if settings.radius is None else settings.radius)
    near = [body for body in bodies if body.distance(joint)[0].min() < reach]
    # The wall the boss stands on carries the load, and the boss is far stiffer
    return loopBlend(f'{port.name} port', port.origin, port.axes, np.array([[low, port.radius], [high, port.radius]]), near,
                     port.wall, settings)

def buildBlends(nozzle) -> tuple:

    '''

    Every fillet of an engine's fused part.

    They are rolled in the order the bodies stand on one another: the corners of the jacket's own flanges, then the
    scrolls on the jacket and those fillets, then the lines on the scrolls, then the instruments' bosses on any of them.

    Parameters:
    -----------
    nozzle : Nozzle
        A generated nozzle with a cooling jacket.

    Returns:
    --------
    tuple
        The fillets, and a sentence for each corner left without one.

    '''

    from .fusedPart import Revolved, jacketSection, partBodies
    from .nozzleVolutes import shellAt
    from .structuralMargins import SafetyFactors, shellMaterialOf

    settings, bodies, refused, blends = settingsFor(nozzle), partBodies(nozzle, finished = False), [], []
    named = {body.name: body for body in bodies.metal}
    ground = [_outlineOf(body.pieces) for body in bodies.metal if isinstance(body, Revolved) and body.frame is None]
    factors = SafetyFactors(float(nozzle.yieldFOS), float(nozzle.ultimateFOS), nozzle.pressureFOS)
    cold, warm = float(nozzle.coolantInitialTemperature), float(nozzle.coolantExitTemperature)
    temperature = {}

    scrolls = {}
    for side in ('inlet', 'outlet'):
        if f'{side} volute shell' in named:
            angles, sections, share = _sections(named[f'{side} volute shell'], off = followedTo)
            scrolls[side] = (Meridional(angles, sections), share, _sections(named[f'{side} volute shell'])[0])

    # -- The jacket's flanges, whose backs come down on the shell -- #
    shell = None
    for end, flange in (getattr(nozzle, 'interfaceFlanges', None) or {}).items():
        if shell is None:
            shell = _outlineOf(jacketSection(nozzle)[1])
        path = [np.column_stack([-1e3 * np.asarray(axial), 1e3 * np.asarray(radial)]) for axial, radial in flange.path]
        try:
            found = cornerBlend(f'{end} flange', shell, np.vstack(path), path[-1][-1], 1e3 * flange.joint.ring.hubSmall, settings,
                                clear = tuple(scroll for scroll, *_ in scrolls.values()))
        except BlendError as error:
            refused.append(str(error))
            continue
        if found is not None:
            blends.append(found)
            temperature[found.name] = float(flange.temperature)
            ground.append(_outlineOf(found.pieces))

    # -- The scrolls, then what leaves them -- #
    ridges = []
    for side, (scroll, share, stations) in scrolls.items():
        volute, metal = getattr(nozzle, f'{side}Volute'), warm if side == 'outlet' else cold
        wall = 1e3 * np.atleast_1d(np.asarray(volute.wallThickness, dtype = float))
        # Sections stand closer where the scroll changes fast, so each counts for the angle it covers
        middle = -1e-3 * float(np.trapezoid(scroll.sections[..., 0].mean(axis = 1), scroll.angles)) / (2.0 * math.pi)
        wall = np.maximum(np.interp(share, np.linspace(0.0, 1.0, len(wall)), wall), 1e3 * shellAt(nozzle, middle))
        try:
            rings = ringBlends(f'{side} volute', scroll, ground, wall, settings, stations, refused)
        except BlendError as error:
            refused.append(str(error))
            rings = []
        line, loops = getattr(nozzle, f'{side}Line', None), []
        if line is not None:
            around = [scroll, *(Meridional(None, outline) for outline in ground), *(_meridional(ring) for ring in rings)]
            loops = _lineBlends(side, line, around, named[f'{side} line'], 1e3 * max(line.jointWall, line.scrollWall), settings, refused)
        rounded = getattr(volute, 'roofRounding', None)
        roof = []
        if rounded is not None:
            limit = float(nozzle.printOverhangAngle or 45.0)
            bore = 500.0 * np.atleast_1d(np.asarray(volute.hydraulicDiameter, dtype = float))
            walls = 1e3 * np.broadcast_to(np.asarray(volute.wallThickness, dtype = float), bore.shape)
            apex = [section[np.argmax(section @ np.array([settings.up[0], 0.0])), 1] for section in scroll.sections]
            roof = [Blend(f'{side} volute roof apex', rounded['radius'], np.full(len(bore), 180.0 - 2.0 * limit), walls,
                          rounded['factor'], rounded['limit'], length = float(np.trapezoid(apex, scroll.angles)))]
        for made in (*rings, *loops, *roof):
            blends.append(made)
            temperature[made.name] = metal
        ridges += [_meridional(ring) for ring in rings]

    # -- The instruments' bosses, on a scroll, the shell or a line -- #
    ports = getattr(nozzle, 'placedPorts', None) or []
    if ports:
        from .instrumentPorts import Pipe, Turned

        standing = [*(scroll for scroll, *_ in scrolls.values()), *(Meridional(None, outline) for outline in ground), *ridges]
        for body in bodies.metal:
            if isinstance(body, Revolved) and body.frame is not None:
                standing.append(Turned(*body.frame, _outlineOf(body.pieces)))
            elif not isinstance(body, Revolved) and not body.ring:
                standing.append(Pipe.of(body.grid))
        for port in ports:
            try:
                blends.append(_portBlend(port, standing, settings))
                temperature[blends[-1].name] = port.state['temperature']
            except BlendError as error:
                refused.append(str(error))
    for made in blends:
        if not made.standard:
            made.cycles = designCycles(shellMaterialOf(nozzle), made.factor, max(temperature[made.name], 293.15), factors)
    return blends, refused

def checkBlends(nozzle) -> tuple:

    '''

    An engine's fillets, the margin on their life where the engine names its firings (`firingCycles`), and the run's
    words on both.

    The life is a bound: it has every wall at its allowable stress each time the engine fires.

    Returns:
    --------
    tuple
        The fillets, the margins, a line to print and a warning or None.

    '''

    from .fusedPart import FusedPartError
    from .structuralMargins import Margin
    from .wallLife import lifeFactor

    try:
        blends, refused = buildBlends(nozzle)
    except FusedPartError as error:
        return [], [], '  Blends: none', f'No joint is blended: {error}'
    if not blends:
        return [], [], '  Blends: none', 'No joint is blended: ' + ('; '.join(refused) or 'the jacket carries no other body') + '.'
    radii = np.concatenate([blend.radius for blend in blends])
    worst = max((blend for blend in blends if not blend.standard), key = lambda blend: blend.factor)
    summary = (f'  Blends: {len(blends)} fillets of {radii.min():.1f} to {radii.max():.1f} mm, a stress factor of {worst.factor:.2f} '
               f'at most, at the {worst.name.removesuffix(" blend")}')
    warning, margins = None, []
    if refused:
        warning = 'Some joints are left without a fillet: ' + '; '.join(refused) + '.'
    asked, shortest = getattr(nozzle, 'firingCycles', None), min((blend for blend in blends if blend.cycles is not None),
                                                                 key = lambda blend: blend.cycles, default = None)
    if asked is not None and shortest is not None:
        margins = [Margin(shortest.name, 'life with its walls at their allowable stress', 'fatigue', float(asked),
                          max(lifeFactor * shortest.cycles, 1e-9), lifeFactor, 'blends', 'cycles')]
        if margins[0].value < 0.0:
            short = (f'The {shortest.name} is good for {shortest.cycles:.0f} firings within the standard\'s factors if its walls stand '
                     f'at their allowable stress, under the {float(asked):.0f} asked for; a lower blendStressFactor lengthens it.')
            warning = short if warning is None else f'{warning} {short}'
    return blends, margins, summary, warning
