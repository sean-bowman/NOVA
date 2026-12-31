# -- NOVA: Interface Flanges -- #

'''

The flanges a cooled chamber bolts to its injector and to a nozzle extension by.

`boltedJoint` sizes a flange: the ring, the bolts, the seal's gland. This module says where on the
jacket it goes, draws it and puts what it carries on it.

**Two shapes.** Which one an end takes follows from what is there:
- a *collar*, where the jacket ends in a flat face. The ring stands round the shell at that face, with the
  gland and the bolts outside the shell, so nothing machined into the face comes near a passage. The
  shell and the ribs under it are the wall the ring stands on (`boltedJoint.RibbedWall`), the ribs taken
  at the least of the circumference they fill over the length the wall carries the ring's moment away in.
- a *neck*, where the channels climb out of the jacket into a volute, which stands in the way of a ring.
  The gas side's own line runs on as a plain wall, inside the volute, to a face past everything the
  volute has there. The neck holds the gas's pressure in hoop and the joint's load along the axis at the
  alloy's yield over `voluteFOS`, and is no thinner than the shell.
An end the channels open through has nothing to put a flange on, since a manifold has to gather them
first, and takes none.

**Where the face stands.** A collar's is the jacket's end face. A neck's is the nearest place where the
volute and its shroud stay `faceClearance` behind the face, and where every bolt hole, the ring and the
hub it is sized with stay `passageClearance` from every passage, so that no bore cuts into what the
strength is taken from. A given standoff moves it farther out.

**The back of the ring** is a cone at 45 degrees, or at the process's overhang limit where that is steeper,
from the ring's edge down to the wall. The ring at the top of the build faces the plate with its back,
and this way it prints with nothing under it. Where a volute's shell reaches over the cone, the two would
shut a hollow in between them that holds its powder and ends in a notch, so the cone's foot moves up the
jacket's outline to the first place that leaves no such hollow at any clocking (`_withoutHollow`). A ring
too deep for the room behind it has no such place, and the run says so.

**What is drawn** is the flange as printed: `printMachiningStock` stands on its face and each bolt hole is
at its tap drill, blind, its end a 45 degree cone that prints with the face on the plate. The gland, its
raised land and the threads are cut after the build, and the run
reports their dimensions.

**What it carries.** The gas's pressure over the seal's circle, as if the joint closed a vessel: the
stagnation pressure at the injector and the wall's static pressure at the extension. An engine's thrust
takes part of this load off the joint once the flow is up, and an extension's thrust closes its joint, so
both are taken at their worst. What the feed system or a side load adds is given as a force and a moment.

**Its temperature** is the coolant's at that end, or room temperature where that is higher. A neck at the
injector is filled by the injector's body. A neck toward the extension carries the gas with no coolant
behind it, and is taken as a fin off the last cooled station,

    T_tip = T_aw - (T_aw - T_c) / cosh(m L),    m = sqrt(h_g / (k t)),

with h_g and T_aw that station's own. Past the wall's temperature limit the flange is left out and the run
says so.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

The method is `boltedJoint`'s and carries its validation: a published worked example, and finite elements on
the shapes this module draws (validation/interfaceFlange). The placing is held to closed forms in
tests/testInterfaceFlange.py: the ring's volume, the clearances, that the part's outline still closes and that
no hollow is shut in behind the ring.
**The fin's temperature is not validated**: it takes one gas-side coefficient over the neck and no heat into
the ring, and is there to refuse a neck that would melt, not to predict one that would not.

Lengths are meters in NOVA's own frame, the axis on x with the exit toward +x, unless a name says
otherwise.

Author: Sean Bowman

'''

# Standard library imports
import math
import warnings
from dataclasses import dataclass, field

# Third-party imports
import numpy as np

# Local imports
from .boltedJoint import Joint, RibbedWall, land, sizeJoint
from .errors import InvalidInputError
from .materials import wallMaterialCurves
from .structuralMargins import SafetyFactors, pressureAllowable, shellMaterialOf, strengths, wallFor, worst

__all__ = ['ENDS', 'InterfaceFlange', 'buildInterfaceFlange', 'checkInterfaceFlanges', 'finTemperature', 'joinFlange']

# The ends a flange can stand at, each with the way it looks along the export frame's X
ENDS = {'injector': 1.0, 'extension': -1.0}

roomTemperature = 293.15    # [K]
faceClearance = 2.0e-3      # [m] between a neck's sealing face and whatever else the jacket has at that end
passageClearance = 3.0e-3   # [m] of metal between a bolt hole and a passage
holeCover = 2.0e-3          # [m] of metal between a bolt hole's bottom and the ring's back
raisedFace = 0.5e-3         # [m] the land inside the bolts stands off the rest of the face, so the faces meet at the seal
overrun = 2.0e-3            # [m] a hole's cut runs on past the printed face
tipDepth = 0.8              # [-] height of the cone a hole ends in, over the hole's radius
narrowGap = 2.0             # [mm] a gap powder is not counted on to leave by
rasterCell, fineCell = 0.4, 0.1 # [mm] cells a section is searched for hollows on, and then for slivers
largestSliver = 0.2         # [mm^2] what two faces that cross at a shallow angle leave of the raster itself
mateClearance = 5.0e-3      # [m] between the mating flange's edge and a line that passes it

@dataclass
class InterfaceFlange:

    '''

    A flange on one end of the jacket.

    Attributes:
    -----------
    end : str
        'injector' or 'extension'.
    shape : str
        'collar' or 'neck'.
    joint : boltedJoint.Joint
        The ring, seal and bolts.
    face : float
        Axial position of the finished sealing face [m].
    stock : float
        Metal on it as printed [m].
    temperature : float
        Of its metal [K].
    path : list
        The half section as printed, (axial, radial) pieces [m] from the jacket's gas-side corner out over
        the face and the back to where it meets the jacket's outside.
    outline : list
        The closed section of the flange alone, for a file of its own [m].
    holeDepth : float
        Of a bolt hole's full bore below the finished face [m]; the cone it ends in runs on past it.
    margins : list
        Of structuralMargins.Margin.
    root : float | None
        Axial position a neck leaves the jacket at [m]; None for a collar.

    '''

    end:         str
    shape:       str
    joint:       Joint
    face:        float
    stock:       float
    temperature: float
    path:        list
    outline:     list
    holeDepth:   float
    margins:     list = field(default_factory = list)
    root:        float | None = None

    @property
    def outward(self) -> float:

        '''The way the face looks along NOVA's axis: -1 toward the injector, +1 toward the exit.'''

        return -ENDS[self.end]

    @property
    def printedFace(self) -> float:

        '''Axial position of the face as printed [m].'''

        return self.face + self.outward * self.stock

    @property
    def holeRadius(self) -> float:

        '''Of a bolt hole as printed, its tap drill [m].'''

        return 0.5 * self.joint.bolts.tapDrill

    @property
    def holeArea(self) -> float:

        '''Of every bolt hole in the face [m^2].'''

        return self.joint.bolts.count * math.pi * self.holeRadius**2

    @property
    def volume(self) -> float:

        '''Of the flange's metal, its outline revolved less its holes [m^3].'''

        loop = np.vstack([np.column_stack(piece)[:-1] for piece in self.outline])
        after = np.roll(loop, -1, axis = 0)
        # Pappus over the outline's edges, exact for straight ones
        cross = loop[:, 0] * after[:, 1] - after[:, 0] * loop[:, 1]
        moment = abs(float(np.sum(cross * (loop[:, 1] + after[:, 1])))) / 6.0
        # Each hole's bore, and its cone from the bore's radius r down to (1 - tipDepth) r
        end = 1.0 - tipDepth
        cone = tipDepth * self.holeRadius * (1.0 + end + end**2) / 3.0
        return 2.0 * math.pi * moment - self.holeArea * (self.holeDepth + self.stock + cone)

    @property
    def axialRange(self) -> tuple:

        '''The stretch of the axis it stands on as printed, (low, high) [m].'''

        axial = np.concatenate([a for a, _ in self.path[1:]])
        return float(np.min(axial)), float(np.max(axial))

    def boltHoles(self, count: int = 25) -> list:

        '''

        The bolt holes as (x, y, z) grids, the section on axis 0, each run on past the printed face [m].
        They straddle the plane of zero clocking, as a pipe flange's do its centerlines.

        '''

        along = np.linspace(self.face - self.outward * self.holeDepth, self.printedFace + self.outward * overrun, 5)
        return self._holes(along, np.full(5, self.holeRadius), count)

    def holeTips(self, count: int = 25) -> list:

        '''

        The 45 degree cones the holes end in, as grids like `boltHoles`. Each starts a little inside its hole
        and a little narrower, so that the two cuts cross and share no edge.

        '''

        radius = self.holeRadius * np.linspace(0.99, 1.0 - tipDepth, 5)
        return self._holes(self.face - self.outward * (self.holeDepth + 0.97 * self.holeRadius - radius), radius, count)

    def _holes(self, along: np.ndarray, radius: np.ndarray, count: int) -> list:

        '''One grid a bolt, round about its line, with a radius at each place along it.'''

        angle = np.linspace(0.0, 2.0 * np.pi, count)
        grids = []
        for k in range(self.joint.bolts.count):
            place = 2.0 * np.pi * (k + 0.5) / self.joint.bolts.count
            away = np.array([-math.sin(place), math.cos(place)])
            round_ = np.array([-math.cos(place), -math.sin(place)])
            ring = np.cos(angle)[:, None] * away + np.sin(angle)[:, None] * round_
            ring[-1] = ring[0]
            section = 0.5 * self.joint.ring.boltCircle * away[:, None, None] + ring.T[:, :, None] * radius
            grids.append((np.ones_like(angle)[:, None] * along, section[0], section[1]))
        return grids

    def summary(self) -> dict:

        '''The flange in plain numbers, for a report.'''

        ring, seal, bolts, joint = self.joint.ring, self.joint.seal, self.joint.bolts, self.joint
        least = worst(self.margins)
        return {
            'end': self.end, 'shape': self.shape, 'face_mm': 1e3 * self.face, 'bore_mm': 1e3 * ring.bore,
            'outside_mm': 1e3 * ring.outside, 'thickness_mm': 1e3 * ring.thickness, 'wall_mm': 1e3 * ring.hubSmall,
            'bolts': joint.label, 'boltCircle_mm': 1e3 * ring.boltCircle, 'tapDrill_mm': 1e3 * bolts.tapDrill,
            'holeDepth_mm': 1e3 * self.holeDepth, 'engagement_mm': 1e3 * joint.engagement, 'preload_N': bolts.preload,
            'seal': seal.label, 'glandOutside_mm': 1e3 * seal.outside, 'glandWidth_mm': 1e3 * seal.width,
            'glandDepth_mm': 1e3 * seal.depth, 'raisedFace_mm': 1e3 * raisedFace,
            'raisedFaceOutside_mm': 1e3 * (seal.outside + 2.0 * land), 'load_N': joint.loads['hydrostatic'],
            'pressure_Pa': joint.pressure, 'temperature_K': self.temperature, 'rigidityIndex': joint.rotation,
            'mass_volume_m3': self.volume, 'leastMargin': None if least is None else least.value,
        }

#----------------------------------------------------------------------#
# -- Drawing -- #
#----------------------------------------------------------------------#

def _walk(joined: list, outward: float) -> list:

    '''

    The jacket's outline from its gas-side corner at one end, over that end and along its outside to the
    other. The outline's first piece is its gas side, running from its forward end to its aft end, and the
    end toward +X in the export frame is the forward one.

    '''

    return joined[1:] if outward < 0.0 else [(axial[::-1], radial[::-1]) for axial, radial in joined[:0:-1]]

def _crossing(pieces: list, line: np.ndarray) -> tuple | None:

    '''Where a run of pieces first crosses a polyline: (index of the piece, the point). None where it never does.'''

    start, step = line[:-1], np.diff(line, axis = 0)
    for index, piece in enumerate(pieces):
        points = np.column_stack(piece).astype(float)
        for k in range(len(points) - 1):
            along = points[k + 1] - points[k]
            across = along[0] * step[:, 1] - along[1] * step[:, 0]
            away = start - points[k]
            with np.errstate(divide = 'ignore', invalid = 'ignore'):
                s = (away[:, 0] * step[:, 1] - away[:, 1] * step[:, 0]) / across
                t = (away[:, 0] * along[1] - away[:, 1] * along[0]) / across
            hits = np.isfinite(s) & (s > 1e-9) & (s <= 1.0) & (t >= -1e-9) & (t <= 1.0 + 1e-9)
            if hits.any():
                return index, points[k] + float(np.min(s[hits])) * along
    return None

def _landed(joined: list, path: list, outward: float) -> tuple:

    '''

    A flange's path brought down on the jacket's outline as the kernels draw it.

    Returns:
    --------
    tuple
        The path with its end on the curve, the stretch of the outline it stands in place of, from the gas-side corner, and the
        stretch that is left. The three meet at the path's end.

    Raises:
    -------
    ValueError
        If the path does not end on the outline, or crosses it on the way there.

    '''

    from .fusedPart import cutPiece, drawnPieces, finestChord

    walk = _walk(joined, outward)
    drawn = drawnPieces(walk, finestChord)
    before, end = np.column_stack(path[-1])[-2:]
    length = float(np.linalg.norm(end - before))
    # The end lies on the curve, and the drawn chords lie within `finestChord` of it. How far along the
    # flange's own line they are crossed depends on the slant, so the end is held to the nearest point
    index = min(range(len(drawn)), key = lambda k: _distance(np.column_stack(drawn[k]), end))
    near = _nearest(np.column_stack(drawn[index]), end)
    # Short of the end by as much as the slant can take, the line may not have crossed the outline
    short = 5e-3 * max(10.0, length)
    early = _crossing(drawn, np.vstack([before, end + (before - end) * (short / length)])) if length > short else None
    if np.linalg.norm(near - end) > 2.0 * finestChord or early is not None:
        raise ValueError('the flange does not end on the jacket\'s outline')
    under, rest, point = cutPiece(walk[index], near)
    path = [*path[:-1], (np.r_[path[-1][0][:-1], point[0]], np.r_[path[-1][1][:-1], point[1]])]
    return path, walk[:index] + ([] if under is None else [under]), ([] if rest is None else [rest]) + walk[index + 1:]

def joinFlange(joined: list, path: list, outward: float) -> list:

    '''

    The jacket's outline with a flange on one end: the flange's path in place of the stretch of the
    outline it covers. The two share the jacket's gas side and what lies behind the ring exactly, so
    they join without a boolean.

    Parameters:
    -----------
    joined : list
        The jacket's closed outline, its gas side first (`fusedPart.jacketSection`).
    path : list
        The flange's pieces from the gas-side corner to where they meet the outline, in the same frame
        and unit.
    outward : float
        +1 for the end toward +X in the export frame, -1 for the other.

    '''

    path, _, rest = _landed(joined, path, outward)
    whole = [*path, *rest]
    if outward > 0.0:
        whole = [(axial[::-1], radial[::-1]) for axial, radial in whole[::-1]]
    return [joined[0], *whole]

def _segment(points: np.ndarray, point: np.ndarray) -> int:

    '''Which segment of a polyline a point on it lies in.'''

    step = np.diff(points, axis = 0)
    share = np.clip(np.einsum('ij,ij->i', point - points[:-1], step) / np.maximum(np.einsum('ij,ij->i', step, step), 1e-30), 0.0, 1.0)
    return int(np.argmin(np.linalg.norm(points[:-1] + share[:, None] * step - point, axis = 1)))

@dataclass
class _GasLine:

    '''The gas side's meridional line in the export frame [mm], run on straight past both its ends.'''

    axial:  np.ndarray
    radial: np.ndarray

    @classmethod
    def of(cls, nozzle) -> '_GasLine':

        '''A nozzle's own: the jacket's gas side as the kernels draw it (`fusedPart.drawnPieces`), and the contour past its ends.'''

        from .fusedPart import drawnPieces, finestChord, jacketSection

        contour = 1e3 * np.column_stack([-np.asarray(nozzle.xNozzleWall, dtype = float), np.asarray(nozzle.rNozzleWall, dtype = float)])
        jacket = np.column_stack(drawnPieces(jacketSection(nozzle)[0][:1], finestChord)[0])
        beyond = (contour[:, 0] < jacket[:, 0].min() - 1e-3) | (contour[:, 0] > jacket[:, 0].max() + 1e-3)
        axial, radial = np.vstack([contour[beyond], jacket]).T
        order = np.argsort(axial)
        axial, radial = axial[order], radial[order]
        keep = np.r_[True, np.diff(axial) > 1e-9]
        return cls(axial[keep], radial[keep])

    def __call__(self, axial) -> np.ndarray:

        '''Its radius at an axial position.'''

        a, r, at = self.axial, self.radial, np.asarray(axial, dtype = float)
        inside = np.interp(at, a, r)
        low, high = (r[1] - r[0]) / (a[1] - a[0]), (r[-1] - r[-2]) / (a[-1] - a[-2])
        return np.where(at < a[0], r[0] + low * (at - a[0]), np.where(at > a[-1], r[-1] + high * (at - a[-1]), inside))

    def between(self, start: float, stop: float, thickness: float = 0.0) -> tuple:

        '''

        The line from one axial position to another, or its offset `thickness` out along its normal, as an
        (axial, radial) piece: two points where it is straight there.

        '''

        inside = self.axial[(self.axial > min(start, stop) + 1e-6) & (self.axial < max(start, stop) - 1e-6)]
        at = np.r_[start, inside[::1 if stop > start else -1], stop]
        step = 1e-3
        slope = (self(at + step) - self(at - step)) / (2.0 * step)
        radial = self(at) + thickness * np.sqrt(1.0 + slope**2)
        chord = radial[0] + (at - start) * (radial[-1] - radial[0]) / (stop - start)
        if np.max(np.abs(radial - chord)) < 1e-6:
            at, radial = at[[0, -1]], radial[[0, -1]]
        return at, radial

def _drawn(walk: list, outward: float, gas: _GasLine, bore: float | None, ring, face: float, stock: float, slope: float,
           wall: float) -> list | None:

    '''

    A flange's path in the export frame [mm]: from the gas-side corner along the gas side to the printed
    face, out to the ring's edge, back over its thickness, down its back and on to the jacket's outside.

    Parameters:
    -----------
    walk : list
        The jacket's outline from that corner (`_walk`), as the kernels draw it.
    bore : float | None
        The radius the face starts at where it is not the gas side's own [mm].
    ring : boltedJoint.FlangeRing
        The flange [m].
    face, stock : float
        The finished face's axial position and the metal on it [mm].
    slope : float
        Of the back's cone, axial over radial.
    wall : float
        Of a neck [mm]; 0 for a collar, whose back runs down to the shell.

    Returns:
    --------
    list | None
        None where the back never meets the jacket.

    '''

    corner = np.array([walk[0][0][0], walk[0][1][0]], dtype = float)
    printed, edge = face + outward * stock, 0.5e3 * ring.outside
    back = face - outward * 1e3 * ring.thickness
    if abs(printed - corner[0]) > 1e-9:
        if bore is None:
            side = gas.between(corner[0], printed)
        else:
            side = (np.array([corner[0], printed]), np.array([corner[1], bore]))
        side = (side[0], np.r_[corner[1], side[1][1:]])
        pieces, inner = [side], float(side[1][-1])
    else:
        pieces, inner = [], float(corner[1])
    pieces.append((np.array([printed, printed]), np.array([inner, edge])))
    pieces.append((np.array([printed, back]), np.array([edge, edge])))

    def cone(radius: float) -> float:

        return back - outward * slope * (edge - radius)

    # Down the cone to the neck's outside, or for a collar through the shell as far as the gas side
    far = np.array([cone(0.0), 0.0])
    if wall > 0.0:
        low, high = 0.0, edge
        for _ in range(60):
            middle = 0.5 * (low + high)
            outside = float(gas.between(cone(middle), cone(middle) - outward * 1.0, wall)[1][0])
            low, high = (middle, high) if middle < outside else (low, middle)
        foot = np.array([cone(high), high])
        onward = corner[0] - outward * 1e-6
        if outward * (foot[0] - onward) > 0.0:
            neck = np.column_stack(gas.between(foot[0], onward, wall))
            neck[0] = foot
        else:
            neck = foot[None, :]
        line = np.vstack([[back, edge], neck])
    else:
        neck, line = None, np.vstack([[back, edge], far])
    found = _crossing(walk, line)
    if found is None:
        return None
    end = found[1]
    if neck is None or outward * (end[0] - foot[0]) >= 0.0:
        pieces.append((np.array([back, end[0]]), np.array([edge, end[1]])))
    else:
        pieces.append((np.array([back, foot[0]]), np.array([edge, foot[1]])))
        before = neck[outward * (neck[:, 0] - end[0]) > 1e-9]
        pieces.append((np.r_[before[:, 0], end[0]], np.r_[before[:, 1], end[1]]))
    return pieces

def _filled(polygon: np.ndarray, low: np.ndarray, shape: tuple, cell: float) -> np.ndarray:

    '''Which cells of a raster have their centers inside a closed polygon [mm], by the crossings to their left.'''

    ends = np.vstack([polygon, polygon[:1]])
    crossings = np.zeros((shape[0] + 1, shape[1]), dtype = int)
    rows = low[1] + cell * (np.arange(shape[1]) + 0.5)
    for a, b in zip(ends[:-1], ends[1:]):
        if a[1] == b[1]:
            continue
        crossed = np.nonzero((rows >= min(a[1], b[1])) & (rows < max(a[1], b[1])))[0]
        at = a[0] + (rows[crossed] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
        cells = np.clip(np.ceil((at - low[0]) / cell - 0.5).astype(int), 0, shape[0])
        np.add.at(crossings, (cells, crossed), 1)
    return np.cumsum(crossings, axis = 0)[:-1] % 2 == 1

class _Raster:

    '''

    A stretch of the jacket's section on a raster, to look for hollows on [mm].

    Parameters:
    -----------
    loop : list
        The jacket's closed outline with the flange on it, (axial, radial) pieces in the export frame.
    gas : _GasLine
        Inside it there is gas, not a hollow.
    reach : tuple
        The stretch of the axis, (low, high). What runs on past it counts as open.
    top : float
        The radius past which everything counts as open.
    cell : float
        Of the raster.

    '''

    def __init__(self, loop: list, gas: _GasLine, reach: tuple, top: float, cell: float = rasterCell):

        from .fusedPart import drawnOutline

        jacket = drawnOutline(loop)
        axial = np.arange(reach[0], reach[1], cell) + 0.5 * cell
        floor = np.asarray(gas(axial), dtype = float)
        self.cell, self.low = cell, np.array([reach[0], floor.min()])
        self.shape = (len(axial), int(math.ceil((top - self.low[1]) / cell)))
        self.solid = (_filled(jacket, self.low, self.shape, cell)
                      | (self.low[1] + cell * (np.arange(self.shape[1]) + 0.5) < floor[:, None]))

    def hollow(self, cut: list, gap: float = narrowGap, enough: float = math.inf) -> float:

        '''

        The largest hollow the metal shuts in at one clocking [mm^2]: empty space that does not reach the
        outside, or does only through a gap narrower than `gap`.

        Parameters:
        -----------
        cut : list
            The volutes' shells there, closed (n, 2) polygons.
        gap : float
            No gap looks for space shut in altogether.
        enough : float
            A size past which the largest is not looked for [mm^2].

        '''

        from scipy.ndimage import distance_transform_edt, label

        empty = ~self.solid
        for polygon in cut:
            empty &= ~_filled(polygon, self.low, self.shape, self.cell)
        largest = 0.0
        # Whatever is empty, and what of it a ball as wide as the gap has room in
        for wide in (False, True)[:1 + (gap > 0.0)]:
            space = distance_transform_edt(empty) * self.cell > 0.5 * gap if wide else empty
            parts, count = label(space, np.ones((3, 3)))
            sizes = np.bincount(parts.ravel(), minlength = count + 1).astype(float)
            sizes[[0, *np.unique(np.concatenate([parts[:, -1], parts[0], parts[-1]]))]] = 0.0
            largest = max(largest, float(sizes.max()) * self.cell**2)
            if largest > enough:
                break
        return largest

def _shellCuts(nozzle, count: int = 48) -> list:

    '''Each volute's shell cut at `count` clockings, as closed (n, 2) polygons in the export frame [mm].'''

    from .exports import exportFrame, voluteArrays

    cuts = [[] for _ in range(count)]
    for side in ('Inlet', 'Outlet'):
        if getattr(nozzle, f'{side.lower()}Volute', None) is None:
            continue
        x, y, z = exportFrame(*voluteArrays(nozzle, f'{side}VoluteShell'))
        for cut, k in zip(cuts, np.linspace(0, len(x) - 1, count).astype(int)):
            cut.append(np.column_stack([x[k], np.hypot(y[k], z[k])]))
    return cuts

def _withoutHollow(joined: list, path: list, outward: float, gas: _GasLine, cuts: list, slope: float) -> tuple:

    '''

    A flange's path with the foot of its back moved up the jacket's outline as far as it takes to leave no
    hollow between the back and a volute, and whether it leaves none. The path as given where it does, and
    where the outline has no better place for the foot.

    '''

    from .fusedPart import drawnPieces, finestChord

    order = list(range(len(cuts)))

    def shuts(tried: list) -> bool:

        loop = joinFlange(joined, tried, outward)
        back = np.vstack([np.column_stack(piece) for piece in tried[1:]])
        near = np.ptp(back[:, 0]) + narrowGap
        far = [polygon for cut in cuts for polygon in cut if np.min(np.abs(polygon[:, 0] - back[-1, 0])) < near]
        ends = np.concatenate([back[:, 0], *(polygon[:, 0] for polygon in far)])
        top = max([edge[1], *(polygon[:, 1].max() for polygon in far)]) + 2.0 * narrowGap
        behind = (back[:, 0].min() - narrowGap, back[:, 0].max() + narrowGap)
        # Room for a ball is in any corner where two faces cross, so a hollow has to be larger than that. What is
        # too thin for the first raster to show is looked for on the finer one, close behind the ring
        whole = (ends.min() - narrowGap, ends.max() + narrowGap)
        for reach, height, cell, gap, largest in ((whole, top, rasterCell, narrowGap, 0.5 * narrowGap**2),
                                                  (behind, edge[1] + narrowGap, fineCell, 0.0, largestSliver)):
            raster = _Raster(loop, gas, reach, height, cell)
            for place, k in enumerate(order):
                if raster.hollow(cuts[k], gap, largest) > largest:
                    # The next place for the foot is most likely shut at the same clocking
                    order.insert(0, order.pop(place))
                    return True
        return False

    # The ring's edge is the one piece that runs along the axis at the greatest radius
    widest = max(radial.max() for _, radial in path)
    front = next(k for k, (axial, radial) in enumerate(path) if len(axial) == 2 and radial[0] == radial[1] == widest)
    edge = np.array([path[front][0][1], path[front][1][1]])
    if not any(cuts) or not shuts(path):
        return path, True
    walk = drawnPieces(_walk(joined, outward), finestChord)
    end = np.array([path[-1][0][-1], path[-1][1][-1]])
    index = min(range(len(walk)), key = lambda k: _distance(np.column_stack(walk[k]), end))
    points = np.column_stack(walk[index]).astype(float)
    onward = np.vstack([end, points[_segment(points, end) + 1:], *(np.column_stack(piece)[1:] for piece in walk[index + 1:])])
    along = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(onward, axis = 0), axis = 1))]
    farthest = min(along[-1], 3.0 * (edge[1] - end[1]) + np.ptp(path[front + 1][0]))
    # A millimeter at a time at first, and then a twentieth of the way it has come
    places = [1.0]
    while places[-1] < farthest:
        places.append(places[-1] + max(1.0, 0.05 * places[-1]))
    for distance in places[:-1]:
        foot = np.array([np.interp(distance, along, onward[:, k]) for k in (0, 1)])
        if foot[1] > edge[1] or outward * (edge[0] - foot[0]) < slope * (edge[1] - foot[1]) - 1e-6:
            continue
        tried = [*path[:front + 1], (np.array([edge[0], foot[0]]), np.array([edge[1], foot[1]]))]
        try:
            if not shuts(tried):
                return tried, True
        except ValueError:
            # The line to that place crosses the outline before it gets there
            continue
    return path, False

def _nearest(points: np.ndarray, point: np.ndarray) -> np.ndarray:

    '''The place on a polyline nearest a point.'''

    k = _segment(points, point)
    step = points[k + 1] - points[k]
    return points[k] + float(np.clip((point - points[k]) @ step / max(step @ step, 1e-30), 0.0, 1.0)) * step

def _distance(points: np.ndarray, point: np.ndarray) -> float:

    '''From a point to a polyline.'''

    return float(np.linalg.norm(_nearest(points, point) - point))

#----------------------------------------------------------------------#
# -- Loads -- #
#----------------------------------------------------------------------#

def finTemperature(gasTemperature: float, coefficient: float, baseTemperature: float, conductivity: float, wall: float,
                   length: float) -> float:

    '''

    The temperature at the end of a wall that stands uncooled in the gas past its last cooled station [K]: a
    fin heated on one side, its tip insulated.

    Parameters:
    -----------
    gasTemperature : float
        The adiabatic wall temperature [K].
    coefficient : float
        Of the gas's heat transfer [W/m^2-K].
    baseTemperature : float
        Where it is cooled [K].
    conductivity : float
        Of the alloy [W/m-K].
    wall, length : float
        [m]

    '''

    across = math.sqrt(coefficient / (conductivity * wall))
    return gasTemperature - (gasTemperature - baseTemperature) / math.cosh(min(across * length, 700.0))

def _passages(nozzle) -> np.ndarray:

    '''Points on every passage of the jacket, its volutes and their lines, (axial, radial) in the export frame [mm].'''

    from .exports import exportFrame, voluteArrays

    grids = [[getattr(nozzle, f'{c}{body}', None) for c in 'xyz'] for body in ('Channel', 'ChannelDown', 'ChannelSplitA', 'ChannelSplitB',
                                                                              'ReturnBend', 'InletPort')]
    for side in ('Inlet', 'Outlet'):
        if getattr(nozzle, f'{side.lower()}Volute', None) is not None:
            grids.append(voluteArrays(nozzle, f'{side}Volute'))
        line = getattr(nozzle, f'{side.lower()}Line', None)
        if line is not None:
            grids.append(line.passage)
    found = []
    for grid in grids:
        if any(values is None or np.size(values) == 0 for values in grid):
            continue
        x, y, z = exportFrame(*grid)
        found.append(np.column_stack([np.ravel(x), np.hypot(np.ravel(y), np.ravel(z))]))
    return np.vstack(found)

def _ribs(nozzle, outward: float, shell: float, radius: float) -> RibbedWall | None:

    '''

    The shell and the ribs at one end of the jacket.

    The ribs are what the passages leave of the circumference, taken where they leave the least of it
    within the length the wall takes to carry an edge moment away. None where they leave nothing.

    Parameters:
    -----------
    shell, radius : float
        The shell's thickness and its outside radius [mm].

    '''

    from .exports import exportFrame

    circuit = getattr(nozzle, 'coolantCircuitSolution', None)
    copies = int(circuit.up.channelCount if circuit is not None else nozzle.nChannel)
    sections = []
    for body in ('Channel', 'ChannelDown', 'ChannelSplitA', 'ChannelSplitB', 'ReturnBend'):
        grid = [getattr(nozzle, f'{c}{body}', None) for c in 'xyz']
        if any(values is None or np.size(values) == 0 for values in grid):
            continue
        x, y, z = exportFrame(*grid)
        around, r = np.unwrap(np.arctan2(y, z), axis = 0), np.hypot(y, z)
        sections.append(np.column_stack([outward * x.mean(axis = 0), copies * np.ptp(around, axis = 0) / (2.0 * math.pi),
                                         np.ptp(r, axis = 0)]))
    end = max(float(found[:, 0].max()) for found in sections)
    depth = float(np.median([found[np.argmax(found[:, 0]), 2] for found in sections if found[:, 0].max() > end - 2.0 * radius]))
    length = math.sqrt(2.0 * radius * max(depth, shell))
    at = np.linspace(end - length, end, 25)
    taken = np.zeros_like(at)
    for found in sections:
        order = np.argsort(found[:, 0])
        taken += np.interp(at, found[order, 0], found[order, 1], left = 0.0, right = 0.0)
    share = 1.0 - float(taken.max())
    return RibbedWall(1e-3 * shell, 1e-3 * depth, share) if share > 1e-3 else None

def _reach(nozzle, joined: list, outward: float) -> float:

    '''How far the jacket, its volutes' shells and its shrouds reach at one end [mm], along the export frame's X times `outward`.'''

    from .exports import exportFrame, voluteArrays
    from .fusedPart import drawnOutline

    reach = [float(np.max(outward * drawnOutline(joined)[:, 0]))]
    for side in ('Inlet', 'Outlet'):
        if getattr(nozzle, f'{side.lower()}Volute', None) is not None:
            reach.append(float(np.max(outward * exportFrame(*voluteArrays(nozzle, f'{side}VoluteShell'))[0])))
    return max(reach)

def _surroundings(nozzle, end: str) -> dict:

    '''

    What loads and heats a flange at one end.

    Returns:
    --------
    dict
        'pressure', a function of the axial position in the export frame [mm] that gives the gas's there
        [Pa]; 'coolant', its temperature at that end [K]; and 'gas', the last cooled station's (adiabatic
        wall temperature, gas-side coefficient) at the extension, None at the injector.

    '''

    results = nozzle.channelThermalResults
    if end == 'injector':
        chamber = float(nozzle.chamberPressure)
        outlet = nozzle.coolantCircuit != 'twoPass'
        return {'pressure': lambda axial: chamber, 'gas': None,
                'coolant': float(nozzle.coolantExitTemperature if outlet else max(nozzle.coolantInitialTemperature,
                                                                                  nozzle.coolantExitTemperature))}
    axial = np.asarray(nozzle.xNozzleWall, dtype = float)
    order = np.argsort(axial)
    pressure = np.asarray(nozzle.nozzleNearWallPressure, dtype = float)[order]
    station = int(np.argmax(np.asarray(results['xHotWall3D'], dtype = float)))
    return {'pressure': lambda at: float(np.interp(-1e-3 * at, axial[order], pressure)),
            'coolant': float(np.ravel(results['temperature'])[station]),
            'gas': (float(np.ravel(results['drivingTemperature'])[station]),
                    float(np.ravel(results['exhaustConvectiveHeatTransferCoef'])[station]))}

#----------------------------------------------------------------------#
# -- Building -- #
#----------------------------------------------------------------------#

class _LeftOut(Exception):

    '''A flange this nozzle has no place for, and why.'''

def buildInterfaceFlange(nozzle, end: str) -> InterfaceFlange | None:

    '''

    The flange at one end of a cooled nozzle's jacket.

    Parameters:
    -----------
    nozzle : Nozzle
        A generated nozzle with a jacket, its volutes and their lines built.
    end : str
        'injector' or 'extension'.

    Returns:
    --------
    InterfaceFlange | None
        None, with a warning that says why, where the end has no place for one.

    Raises:
    -------
    InvalidInputError
        Where the seal, bolts or grade named are not held or cannot hold the joint.

    '''

    try:
        flange = _build(nozzle, end)
    except _LeftOut as reason:
        warnings.warn(f'The {end} flange is left out: {reason}', stacklevel = 3)
        return None
    if flange.joint.rotation > 1.0:
        warnings.warn(f'The {end} flange turns {0.3*flange.joint.rotation:.2f} degrees under its bolts, over the 0.3 the seal is taken '
                      'to stand. A greater flangeThickness, or none given, holds it.', stacklevel = 3)
    return flange

def _build(nozzle, end: str) -> InterfaceFlange:

    from .fusedPart import _opensAt, drawnPieces, finestChord, jacketSection
    from .exports import exportFrame
    from .printPreparation import endFace

    outward = ENDS[end]
    joined = jacketSection(nozzle)[1]
    walk = drawnPieces(_walk(joined, outward), finestChord)
    gas = _GasLine.of(nozzle)
    around = _surroundings(nozzle, end)
    stock = 1e3 * float(nozzle.printMachiningStock or 0.0)
    slope = max(math.tan(math.radians(float(nozzle.printOverhangAngle or 45.0))), 1.0)
    factors = SafetyFactors(float(nozzle.yieldFOS or 1.10), float(nozzle.ultimateFOS or 1.40), nozzle.pressureFOS)
    curves = wallMaterialCurves(shellMaterialOf(nozzle))
    force, moment = (float(getattr(nozzle, f'{end}Flange{name}') or 0.0) for name in ('Force', 'Moment'))
    standoff = nozzle.injectorFlangeStandoff if end == 'injector' else None

    # -- What the end has -- #
    channels = [np.stack(exportFrame(*(getattr(nozzle, f'{c}{body}') for c in 'xyz')), axis = -1)
                for body in ('Channel', 'ChannelDown', 'ChannelSplitA', 'ChannelSplitB') if getattr(nozzle, f'x{body}', None) is not None]
    plate = endFace(joined, outward)
    if plate is not None and any(_opensAt(grid, -last, (plate,)) for grid in channels for last in (0, 1)):
        raise _LeftOut('the channels open through the jacket\'s face there, and a volute has to gather them first.')
    reach = _reach(nozzle, joined, outward)
    flush = plate is not None and reach - max(outward * np.asarray(plate[0])) < 1e-6 and not standoff
    passages = _passages(nozzle)

    def sized(temperature: float, bore: float, wall: float, clear: float, pressure: float, ribs: RibbedWall | None = None) -> Joint:

        yieldStrength, ultimate = strengths(shellMaterialOf(nozzle), temperature)
        allowable = pressureAllowable(bore, yieldStrength, ultimate, factors, float(nozzle.voluteFOS))
        return sizeJoint(
            bore, wall, clear, pressure, allowable, yieldStrength, curves['elasticModulus'], sealKind = nozzle.flangeSeal,
            sealSection = nozzle.flangeSealSection, grade = nozzle.flangeBoltGrade, size = nozzle.flangeBoltSize,
            count = nozzle.flangeBoltCount, thickness = nozzle.flangeThickness, axialForce = force, bendingMoment = moment,
            slope = slope, cover = holeCover, ribs = ribs)

    def depth(joint: Joint) -> float:

        '''A hole's full bore below the finished face [mm]: its thread and two pitches for the tap.'''

        return 1e3 * (joint.engagement + 2.0 * joint.bolts.pitch)

    def tip(joint: Joint) -> float:

        '''And with the cone it ends in.'''

        return depth(joint) + tipDepth * 0.5e3 * joint.bolts.tapDrill

    def nearestFace(joint: Joint, whole: bool = True) -> float:

        '''

        The least the face may stand along `outward` [mm] with the holes clear of every passage and, where
        `whole`, the ring and its hub too.

        '''

        ring, clearance = joint.ring, 1e3 * passageClearance
        along, out = outward * passages[:, 0], passages[:, 1]
        near = np.abs(out - 0.5e3 * ring.boltCircle) < 0.5e3 * joint.bolts.tapDrill + clearance
        limits = [float(np.max(along[near])) + tip(joint)] if near.any() else []
        within = (out < 0.5e3 * ring.outside + clearance) & (out > 0.5e3 * ring.bore)
        if whole and within.any():
            thick = np.clip(out[within] - 0.5e3 * ring.bore, 1e3 * ring.hubSmall, 1e3 * ring.hubBack)
            limits.append(float(np.max(along[within] + 1e3 * ring.thickness + slope * (1e3 * ring.hubBack - thick))))
        return max(limits, default = -math.inf) + clearance

    base = max(roomTemperature, around['coolant'])
    if flush:
        # The shell at the end face is the wall the hub runs into
        face = outward * max(outward * np.asarray(plate[0], dtype = float))
        shell = 1e3 * float(np.atleast_1d(nozzle.shellThicknessTrimmed)[0 if outward > 0.0 else -1])
        outside = float(max(plate[1]))
        temperature, wall = base, 0.0
        joint = sized(temperature, 2e-3 * (outside - shell), 1e-3 * shell, 2e-3 * outside, around['pressure'](face),
                      _ribs(nozzle, outward, shell, outside))
        if outward * face < nearestFace(joint, whole = False):
            raise _LeftOut('its bolt holes would come within '
                           f'{1e3*passageClearance:.0f} mm of a passage. Smaller bolts are shorter: set flangeBoltSize.')
    else:
        face = outward * (reach + 1e3 * faceClearance)
        front = float(np.max(outward * gas.axial))
        if standoff is not None:
            face = outward * max(outward * face, front + 1e3 * float(standoff))
        temperature, corner = base, float(walk[0][0][0])
        for _ in range(40):
            bore, pressure = 2e-3 * float(gas(face)), around['pressure'](face)
            yieldStrength, ultimate = strengths(shellMaterialOf(nozzle), temperature)
            allowable = pressureAllowable(bore, yieldStrength, ultimate, factors, float(nozzle.voluteFOS))
            if allowable <= pressure:
                raise _LeftOut(f'its neck would stand at {temperature:.0f} K, where {shellMaterialOf(nozzle)} no longer holds '
                               'the gas\'s pressure.')
            along = (force + 4.0 * abs(moment) / bore + 0.25 * math.pi * bore**2 * pressure) / (math.pi * bore * allowable)
            wall = max(wallFor(pressure, bore, allowable), along, float(nozzle.shellThickness))
            joint = sized(temperature, bore, wall, bore, pressure)
            needed = outward * max(outward * face, nearestFace(joint))
            if around['gas'] is not None:
                length = 1e-3 * abs(needed - corner)
                conductivity = float(np.interp(0.5 * (temperature + base), curves['temperatureK'], curves['thermalConductivity']))
                found = finTemperature(*around['gas'], base, conductivity, wall, length)
                limit = float(np.max(nozzle.maxWallTemperature or 0.0)) or math.inf
                if found > limit:
                    raise _LeftOut(f'its neck would stand {1e3*length:.0f} mm in the gas past the last cooled station with no coolant behind '
                                   f'it and reach about {found:.0f} K, over the wall\'s {limit:.0f} K. A volute that hangs back over '
                                   'the jacket leaves the end plain, and a plain end takes a collar.')
            else:
                found = base
            settled = abs(needed - face) < 1e-6 and abs(found - temperature) < 0.1
            face, temperature = needed, found
            if settled:
                break
        wall *= 1e3

    path = _drawn(walk, outward, gas, float(min(plate[1])) if flush else None, joint.ring, face, stock, slope, wall)
    if path is None:
        raise _LeftOut('the back of its ring runs past the jacket. A smaller bolt, or a thinner ring, brings it closer.')
    path, clear = _withoutHollow(joined, path, outward, gas, _shellCuts(nozzle), slope)
    if not clear:
        warnings.warn(f'The {end} flange\'s ring is {1e3*joint.ring.thickness:.0f} mm deep and shuts in a hollow with the volute behind it, '
                      'which would keep its powder. A smaller bolt, or a volute that stands farther off, clears it.', stacklevel = 4)

    # Where the neck leaves the jacket, whatever the ring's back covers of it
    leaves = None if flush else _crossing(walk, np.column_stack(gas.between(face, float(walk[0][0][0]) - outward * 1e-6, wall)))

    path, covered, _ = _landed(joined, path, outward)
    closing = [(axial[::-1], radial[::-1]) for axial, radial in covered[::-1]]
    inMeters = [(-1e-3 * np.asarray(axial, dtype = float), 1e-3 * np.asarray(radial, dtype = float)) for axial, radial in path]
    flange = InterfaceFlange(
        end = end, shape = 'collar' if flush else 'neck', joint = joint, face = -1e-3 * face, stock = 1e-3 * stock,
        temperature = temperature, path = inMeters, holeDepth = 1e-3 * depth(joint),
        outline = [*inMeters, *((-1e-3 * axial, 1e-3 * radial) for axial, radial in closing)],
        root = None if leaves is None else -1e-3 * float(leaves[1][0]))
    flange.margins = joint.margins(f'{end} flange', *strengths(shellMaterialOf(nozzle), temperature), factors)

    # A line that leans past the face has to miss the flange that bolts to it
    for side in ('inlet', 'outlet'):
        line = getattr(nozzle, f'{side}Line', None)
        if line is None:
            continue
        x, y, z = exportFrame(*line.shell)
        past = outward * x > outward * face
        if past.any() and float(np.min(np.hypot(y, z)[past])) < 1e3 * (0.5 * joint.ring.outside + mateClearance):
            warnings.warn(f'The {side} line passes the {end} flange\'s face {float(np.min(np.hypot(y, z)[past])):.0f} mm from the axis, inside '
                          f'the {0.5e3*joint.ring.outside + 1e3*mateClearance:.0f} mm a mating flange as wide as this one needs. Lean the '
                          'line out, or turn it.', stacklevel = 4)
    return flange

def checkInterfaceFlanges(nozzle) -> dict:

    '''

    The flanges a nozzle asks for, by end, with what each one is on the console.

    Raises:
    -------
    InvalidInputError
        See `buildInterfaceFlange`.

    '''

    built = {}
    for end in ENDS:
        if getattr(nozzle, f'{end}Flange', 'off') != 'on':
            continue
        try:
            flange = buildInterfaceFlange(nozzle, end)
        except ValueError as error:
            raise InvalidInputError(message = f'The {end} flange cannot be drawn: {error}.', parameterName = f'{end}Flange',
                                    value = 'on', validRange = 'off') from error
        if flange is None:
            continue
        built[end] = flange
        ring, joint, least = flange.joint.ring, flange.joint, worst(flange.margins)
        print(f'  {end} flange: a {flange.shape} at x = {1e3*flange.face:.1f} mm, {1e3*ring.outside:.1f} mm across and '
              f'{1e3*ring.thickness:.1f} mm thick, {joint.label} on {1e3*ring.boltCircle:.1f} mm, {joint.seal.label}')
        print(f'  {end} flange: {joint.loads["hydrostatic"]/1e3:.1f} kN to part it, least margin {least.value:+.2f} ({least.check}, '
              f'{least.mode}), rigidity index {joint.rotation:.2f}')
        for margin in flange.margins:
            if margin.value < 0.0:
                warnings.warn(f'{margin.label}: the margin of safety is {margin.value:.2f}. The stress is {margin.stress/1e6:.0f} MPa '
                              f'against {margin.strength/1e6:.0f} MPa at a factor of {margin.factor:g}.', stacklevel = 3)
    return built
