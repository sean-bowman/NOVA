# -- NOVA: Part Mark -- #

'''

The mark a printed part carries: the NOVA mark, what it was made from, and a code a reader scans.

`partMark` raises it from a face of the part or sinks it in, and `markFace` names the face: the jacket's shell or the rim of
either interface flange. It reads, from left to right with the forward end of the engine up:
- the NOVA mark, the nozzle's characteristic net;
- a Data Matrix code (`dataMatrix`) of the lines beside it;
- the NOVA version, the run's identity, the date and the serial, a line each.

**The identity** is the SHA-256 hash of the configuration as it was read, cut to `identityLength` hexadecimal digits. What
a run draws, exports and is called does not change the part, and the mark cannot hold its own hash, so those keys are left
out (`leftOut`). A switch reads the same as `true` and as `'on'`, a number the same as 2 and as 2.0, and a key set to nothing
the same as a key left out. The whole hash and the configuration are written beside the part, in `<name>PartMark.json`, so
the digits on a part lead back to what made it (`identityOf`).

**Sizes** all follow `markStroke`, the width of a line. The NOVA mark is 50 strokes wide and 37 high, a letter 8 high, and
the code as high as the mark, which gives a cell of 1.4 to 3.7 strokes. The default stroke, 0.5 mm, is about the least a
laser powder bed holds as a raised line, and wants confirming on a printed coupon.

**It wraps onto the face** in the face's own coordinates, distance round the axis and distance along the outline, so a
letter on a slope keeps its height and its spacing instead of being smeared as a projected one is. Its width follows the
radius: on a cone it is laid out at the radius of its middle, and it narrows toward the smaller end.

**Where it goes.** The middle of the largest clear patch of the face, unless `markPosition` and `markClocking` say. Clear is
nothing standing on the face, or hanging within `headroom` of it, under the mark or within `margin` of its edge. A mark
with no such patch is left out and the run says why.

**A sunk mark thins the shell.** The jacket's ring is checked again with the mark's depth taken off every station under it,
all the way round, and a mark that leaves the ring a negative margin is left out. A raised one adds metal and nothing is
checked. A flange's rim is outside its bolts and is not checked either.

**Whether a reader can make it out** is held to three rules of NASA's marking standard [1], which is closed to new designs
since 2016 but gives its numbers openly. The run says where a mark breaks one:
- a code's cells must be larger than the surface's own pits, 6.0e-5 of the roughness in millionths of an inch and 0.0067 in
  more, to 420 millionths (`roughestFor`). The 0.84 mm cells of the default mark read on a surface up to that, 10.7 um Ra;
- on a curved face a code takes no more than 5 percent of the circumference;
- a sunk mark goes no deeper than a tenth of the wall, in most uses.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

Geometry, not a physical model. The code is validated against the standard's worked example and cross-checked with an
independent reader, which also reads it off the fused part's mesh (validation/partMark). The volume the mark adds to the
mesh is held to its area times its height, and the exact part's surface is measured in the middle of every letter and
cell (`fusedPart.checkMarking`). **Whether a printed mark reads is not known**: a coupon in the part's alloy, at two or
three strokes and heights, scanned as printed and after its finish, would settle the least that does.

Lengths are millimeters in the export frame (`exports.exportFrame`), the axis on X with the forward end toward +X, unless a
name says otherwise.

References:
    [1] NASA-STD-6002D, Applying Data Matrix Identification Symbols on Aerospace Parts (2008), 4.2.1.2, 4.2.1.8, 4.2.1.9

Author: Sean Bowman

'''

# Standard library imports
import datetime
import hashlib
import json
import math
import os
import re
from dataclasses import dataclass, field
from functools import lru_cache

# Third-party imports
import numpy as np

# Local imports
from .dataMatrix import codewords, dataMatrix, mostCodewords
from .errors import InvalidInputError

__all__ = ['FACES', 'KINDS', 'PartMark', 'buildMark', 'canonical', 'checkMark', 'identityLength', 'identityOf', 'layoutOf', 'strokePolygons',
           'roughestFor', 'textLines']

KINDS = ('off', 'raised', 'sunk')
FACES = ('shell', 'injectorFlange', 'extensionFlange')
identityLength = 12             # hexadecimal digits of the hash on the part, 48 bits
longestSerial = 12              # characters
# Keys that say what a run draws, exports and is called, or that the mark itself reads
leftOut = ('plotsEnabled', 'export', 'fusedPart', 'filename', 'partMark', 'markFace', 'markDepth', 'markStroke', 'markPosition',
           'markClocking', 'markCode', 'markSerial', 'markDate')

glyphUnit = 1.2                 # [strokes] a step of the font's grid, 4 by 6
advance = 7.2                   # [strokes] from one letter to the next
between = 6.0                   # [strokes] between the mark, the code and the text
cornerGap = 0.08                # [strokes] taken off each cell's sides, so that two cells corner to corner stand apart
miterLimit = 2.0                # [half strokes] past which a line's outside corner is cut off square
margin = 4.0                    # [strokes] kept clear round the mark
headroom = 25.0                 # [mm] kept clear over the face, for a reader and a finishing tool
shallowest = -1.0               # [mm] under the face, deeper than which another body is not on it
root = 0.5                      # [mm] of a raised mark inside the face, at most
rootShare = 0.25                # [-] of the wall it stands on
mostTurn = 180.0                # [deg] of the face it may cover at its middle
widestOnCurve = 0.05            # [-] of the circumference a code may take [1]
deepestOfWall = 0.1             # [-] of the wall a sunk mark may go into, in most uses [1]
roughestTabled = 420.0          # [millionths of an inch] the roughest surface the standard sizes a cell for [1]
lineStep = 0.5                  # [mm] between the points a face is followed at
rowStep, turnSteps = 1.0, 720   # [mm] along the face and steps round it, of the map a clear patch is looked for on

#----------------------------------------------------------------------#
# -- What the part is made from -- #
#----------------------------------------------------------------------#

def canonical(configuration: dict) -> dict:

    '''

    A configuration in the one form its identity is taken from: every key that shapes the part and is set to something,
    with switches as 'on' and 'off' and numbers as floats.

    '''

    def plain(value):

        if isinstance(value, (bool, np.bool_)):
            return 'on' if value else 'off'
        if isinstance(value, (int, float, np.integer, np.floating)):
            return None if math.isnan(value) else float(value)
        if isinstance(value, str):
            # The GUI carries a list as its JSON text
            if value.lstrip()[:1] in ('[', '{'):
                try:
                    return plain(json.loads(value))
                except ValueError:
                    return value
            return value or None
        if isinstance(value, dict):
            return {str(key): plain(each) for key, each in value.items() if plain(each) is not None} or None
        if isinstance(value, (list, tuple, np.ndarray)):
            return [plain(each) for each in value] or None
        return value

    kept = {str(key): plain(value) for key, value in configuration.items() if key not in leftOut}
    return {key: kept[key] for key in sorted(kept) if kept[key] is not None}

def identityOf(configuration: dict) -> str:

    '''The SHA-256 hash of a configuration's canonical form, 64 hexadecimal digits in capitals.'''

    text = json.dumps(canonical(configuration), sort_keys = True, separators = (',', ':'), ensure_ascii = True)
    return hashlib.sha256(text.encode('ascii')).hexdigest().upper()

def readSerial(value) -> str:

    '''A serial as the part carries it, in capitals. I and O are refused, since on a part they read as 1 and 0.'''

    if isinstance(value, float) and value == int(value):
        value = int(value)
    serial = str(value).strip().upper()
    if len(serial) > longestSerial or not re.fullmatch(r'[A-HJ-NP-Z0-9./-]*', serial):
        raise InvalidInputError(message = f'The part\'s serial {serial!r} cannot be marked.', parameterName = 'markSerial', value = value,
                                validRange = f'up to {longestSerial} capital letters but I and O, digits, dots, dashes and slashes')
    return serial

def readDate(value) -> str:

    '''A date as the part carries it, year first.'''

    try:
        return datetime.date.fromisoformat(str(value).strip()).isoformat()
    except ValueError:
        raise InvalidInputError(message = f'The mark\'s date {value!r} is not a date.', parameterName = 'markDate', value = value,
                                validRange = 'year-month-day, as 2027-03-15') from None

def textLines(identity: str, version: str, date: str, serial: str) -> tuple:

    '''The mark's lines, and the text its code carries.'''

    short = identity[:identityLength]
    lines = [f'NOVA {version}', short, date, *([f'S/N {serial}'] if serial else [])]
    code = ' '.join(('NOVA', version, short, date.replace('-', ''), *([serial] if serial else [])))
    if len(codewords(code)) > mostCodewords:
        raise InvalidInputError(message = 'The mark\'s code cannot hold a serial this long.', parameterName = 'markSerial', value = serial,
                                validRange = f'a serial that leaves {code!r} within {mostCodewords} codewords')
    return lines, code

def roughestFor(cell: float) -> float | None:

    '''

    The roughest surface, Ra [um], a code with cells of some width [mm] reads on by the marking standard's line [1], no more
    than the roughest it covers; None for a cell too small on any.

    '''

    roughness = min((cell / 25.4 - 0.0067) / 6.0e-5, roughestTabled)
    return 0.0254 * roughness if roughness > 0.0 else None

#----------------------------------------------------------------------#
# -- Drawn flat -- #
#----------------------------------------------------------------------#

@lru_cache(maxsize = 1)
def _drawings() -> dict:

    '''The NOVA mark's lines and the font (`assets/partMark.json`).'''

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'assets', 'partMark.json')
    with open(path, encoding = 'utf-8') as handle:
        return json.load(handle)

def strokePolygons(points: np.ndarray, width: float) -> list:

    '''

    A line of some width as convex polygons that together cover it, each counterclockwise: a rectangle for each of its
    segments, the first and the last run on by half the width, and a wedge that fills each outside corner to its miter.

    '''

    points, half = np.asarray(points, dtype = float), 0.5 * width
    along = np.diff(points, axis = 0)
    along /= np.linalg.norm(along, axis = 1)[:, None]
    left = np.column_stack([-along[:, 1], along[:, 0]])
    found = []
    for k, (way, side) in enumerate(zip(along, left)):
        first, last = points[k], points[k + 1]
        if k == 0:
            first = first - half * way
        if k == len(along) - 1:
            last = last + half * way
        found.append(np.array([first - half * side, last - half * side, last + half * side, first + half * side]))
    for k in range(1, len(along)):
        turn = along[k - 1, 0] * along[k, 1] - along[k - 1, 1] * along[k, 0]
        if abs(turn) < 1e-9:
            continue
        # The outside of the turn is on the right of a left-hand one
        before, after = (-math.copysign(half, turn) * side for side in (left[k - 1], left[k]))
        middle = before + after
        reach = 2.0 * half**2 / max(float(middle @ middle), 1e-12)
        corner = [before, reach * middle, after] if reach * np.linalg.norm(middle) <= miterLimit * half else [before, after]
        wedge = points[k] + np.array([np.zeros(2), *(corner if turn > 0.0 else corner[::-1])])
        found.append(wedge)
    return found

def _written(text: str, corner: np.ndarray) -> list:

    '''A line of text's strokes, its first letter's lower left corner at a point, in strokes.'''

    found = []
    for k, letter in enumerate(text):
        for line in _drawings()['glyphs'][letter]:
            found += strokePolygons(corner + np.array([k * advance + 0.5, 0.5]) + glyphUnit * np.asarray(line, dtype = float), 1.0)
    return found

def layoutOf(lines: list, code: str | None, stroke: float) -> tuple:

    '''

    A mark drawn flat, its middle at the origin [mm].

    Parameters:
    -----------
    lines : list
        Of text, the first at the top.
    code : str | None
        What the Data Matrix code carries; None draws none.
    stroke : float
        Width of a line [mm].

    Returns:
    --------
    tuple
        The strokes and the code's cells, each a list of convex counterclockwise polygons of (round the axis, along it),
        some of which overlap; and the mark's (width, height).

    '''

    drawn = [(np.asarray(line['points'], dtype = float), float(line['width'])) for line in _drawings()['lines']]
    low = np.min([points.min(axis = 0) - 0.5 * width for points, width in drawn], axis = 0)
    high = np.max([points.max(axis = 0) + 0.5 * width for points, width in drawn], axis = 0)
    height, strokes, cells = float(high[1] - low[1]), [], []
    for points, width in drawn:
        strokes += strokePolygons(points - low, width)
    edge = float(high[0] - low[0]) + between

    if code is not None:
        symbol = dataMatrix(code)
        side = height / len(symbol)
        for row, dark in enumerate(symbol):
            # Each run of dark cells in a row is one rectangle
            steps = np.flatnonzero(np.diff(np.concatenate([[0], dark.astype(int), [0]])))
            top = height - row * side
            for first, last in zip(steps[::2], steps[1::2]):
                a, b = edge + side * first, edge + side * last
                cells.append(np.array([[a, top - side], [b, top - side], [b, top], [a, top]]))
        edge += height + between

    # The lines are spread over the mark's height, a letter being 6 steps of the grid and a stroke high
    tall = 6.0 * glyphUnit + 1.0
    places = [0.5 * (height - tall)] if len(lines) == 1 else np.linspace(height - tall, 0.0, len(lines))
    for text, place in zip(lines, places):
        strokes += _written(text, np.array([edge, place]))
    width = edge + max(len(text) for text in lines) * advance - (advance - 4.0 * glyphUnit - 1.0)
    middle = 0.5 * np.array([width, height])
    return [stroke * (each - middle) for each in strokes], [stroke * (each - middle) for each in cells], (stroke * width, stroke * height)

#----------------------------------------------------------------------#
# -- The face it goes on -- #
#----------------------------------------------------------------------#

@dataclass
class _Face:

    '''A face of revolution, followed along its outline.'''

    along:  np.ndarray          # [mm] distance along it
    points: np.ndarray          # [mm] (axial, radius) there
    normal: np.ndarray          # unit vectors out of it

    @classmethod
    def of(cls, axial: np.ndarray, radial: np.ndarray) -> '_Face':

        '''From an outline, forward end last, on the curve both kernels draw through it.'''

        from scipy.interpolate import splev

        from .stepWriter import fitProfileSpline

        if axial[0] > axial[-1]:
            axial, radial = axial[::-1], radial[::-1]
        share = np.linspace(0.0, 1.0, 20001)
        curve = np.column_stack(splev(share, fitProfileSpline(axial, radial)['tck']))
        run = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(curve, axis = 0), axis = 1))])
        along = np.linspace(0.0, run[-1], max(8, int(math.ceil(run[-1] / lineStep)) + 1))
        points = np.column_stack([np.interp(along, run, curve[:, k]) for k in (0, 1)])
        way = np.gradient(points, along, axis = 0)
        way /= np.linalg.norm(way, axis = 1)[:, None]
        return cls(along, points, np.column_stack([-way[:, 1], way[:, 0]]))

    def seen(self, axial: np.ndarray, radial: np.ndarray) -> tuple:

        '''Where along the face points lie, how far off it [mm], and which of them lie over it at all.'''

        from scipy.spatial import cKDTree

        flat = np.column_stack([axial, radial])
        nearest = cKDTree(self.points).query(flat)[1]
        off = flat - self.points[nearest]
        height = np.sum(off * self.normal[nearest], axis = 1)
        aside = np.abs(off[:, 0] * self.normal[nearest, 1] - off[:, 1] * self.normal[nearest, 0])
        return self.along[nearest], height, aside < 2.0 * lineStep

def _faceOf(nozzle, name: str) -> tuple:

    '''A face by name, and the joined outline of the solid of revolution it is on.'''

    from .fusedPart import jacketSection, partBodies

    if name == 'shell':
        axial, radial = jacketSection(nozzle)[0][2]
        return _Face.of(np.asarray(axial), np.asarray(radial)), partBodies(nozzle)
    end = name.removesuffix('Flange')
    flange = (getattr(nozzle, 'interfaceFlanges', None) or {}).get(end)
    if flange is None:
        raise _LeftOut(f'there is no {end} flange')
    # The rim is its outline's widest straight piece along the axis
    rims = [(np.asarray(axial), np.asarray(radial)) for axial, radial in flange.path if len(axial) == 2 and np.ptp(radial) < 1e-9]
    axial, radial = max(rims, key = lambda piece: piece[1][0])
    return _Face.of(-1e3 * axial, 1e3 * radial), partBodies(nozzle)

class _LeftOut(Exception):

    '''Why a mark has no place.'''

def _scattered(vertices: np.ndarray, triangles: np.ndarray, step: float = 3.0) -> np.ndarray:

    '''Points over a mesh's edges, no farther apart along one than `step` [mm].'''

    edges = np.unique(np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis = 1), axis = 0)
    first, last = vertices[edges[:, 0]], vertices[edges[:, 1]]
    parts = np.maximum(np.ceil(np.linalg.norm(last - first, axis = 1) / step).astype(int), 1)
    found = [vertices]
    for count in np.unique(parts[parts > 1]):
        share = np.arange(1, count) / count
        some = parts == count
        found.append((first[some][:, None] + share[None, :, None] * (last - first)[some][:, None]).reshape(-1, 3))
    return np.vstack(found)

def _standing(face: _Face, bodies) -> np.ndarray:

    '''Where a face has something on it or close over it: (rows along it, steps round it) of bool.'''

    from .fusedPart import Revolved, revolvedMesh, sweptMesh

    rows = max(2, int(math.ceil(face.along[-1] / rowStep)) + 1)
    blocked = np.zeros((rows, turnSteps), dtype = bool)
    for body in bodies.metal:
        if isinstance(body, Revolved) and body.frame is None:
            # All the way round: a flange, a shroud, a band, or the face itself, which has no height
            outline = np.vstack([np.column_stack(piece) for piece in body.pieces])
            run = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(outline, axis = 0), axis = 1))])
            fine = np.linspace(0.0, run[-1], int(run[-1] / lineStep) + 2)
            place, height, over = face.seen(*(np.interp(fine, run, outline[:, k]) for k in (0, 1)))
            # The outline joins a curve's points with straight chords, which stand a little off it
            stands = over & (height > 0.75) & (height < headroom)
            blocked[np.unique(np.rint(place[stands] / rowStep).astype(int))] = True
            continue
        mesh = sweptMesh(body, chord = 0.1) if not isinstance(body, Revolved) else revolvedMesh(body, 72, 0.1)
        points = _scattered(*mesh)
        place, height, over = face.seen(points[:, 0], np.hypot(points[:, 1], points[:, 2]))
        stands = over & (height > shallowest) & (height < headroom)
        turn = np.rint(np.arctan2(points[stands, 2], points[stands, 1]) / (2.0 * math.pi) * turnSteps).astype(int) % turnSteps
        blocked[np.rint(place[stands] / rowStep).astype(int), turn] = True
    return blocked

def _clearFor(face: _Face, blocked: np.ndarray, size: tuple, room: float) -> np.ndarray:

    '''Where a mark's middle can be for all of it to be clear: a map like `blocked`.'''

    rows, half = len(blocked), int(math.ceil((0.5 * size[1] + room) / rowStep))
    radius = np.interp(rowStep * np.arange(rows), face.along, face.points[:, 1])
    clear = np.zeros_like(blocked)
    below = np.vstack([np.zeros((1, turnSteps), dtype = int), np.cumsum(blocked, axis = 0)])
    for row in range(half, rows - half):
        taken = (below[row + half + 1] - below[row - half]) > 0
        reach = int(math.ceil((0.5 * size[0] + room) / radius[row] / (2.0 * math.pi) * turnSteps))
        if 2 * reach + 1 > turnSteps or math.degrees(size[0] / radius[row]) > mostTurn:
            continue
        run = np.concatenate([[0], np.cumsum(np.concatenate([taken[-reach:], taken, taken[:reach]]))])
        clear[row] = run[2 * reach + 1:] == run[:turnSteps]
    return clear

def _middleOf(face: _Face, clear: np.ndarray, row: int | None, turn: int | None) -> tuple | None:

    '''

    The place in a map of clear middles farthest from any that is not, by the distance on the face, held to a row or a step
    round where one is given. Of places as far, the one nearest zero clocking and then nearest the aft end.

    '''

    from scipy.ndimage import distance_transform_edt

    if not clear.any():
        return None
    # Three turns side by side make the middle one whole
    wide = np.pad(np.concatenate([clear] * 3, axis = 1), ((1, 1), (0, 0)))
    pitch = 2.0 * math.pi * float(face.points[:, 1].mean()) / turnSteps
    away = distance_transform_edt(wide, sampling = (rowStep, pitch))[1:-1, turnSteps:2 * turnSteps]
    allowed = clear.copy()
    if row is not None:
        allowed[np.arange(len(clear)) != row] = False
    if turn is not None:
        allowed[:, np.arange(turnSteps) != turn] = False
    if not allowed.any():
        return None
    best = np.argwhere(allowed & (away > np.max(away[allowed]) - 0.5 * rowStep))
    off = np.minimum(best[:, 1], turnSteps - best[:, 1])
    if turn is None and row is None and len(np.unique(best[:, 0])) > 1:
        # Middle row of those as good, so a face clear all round takes the middle of its longest clear stretch
        near = np.abs(best[:, 0] - np.median(best[:, 0]))
        return tuple(int(value) for value in best[np.lexsort((best[:, 0], near, off))[0]])
    return tuple(int(value) for value in best[np.lexsort((best[:, 0], off))[0]])

#----------------------------------------------------------------------#
# -- The mark in its place -- #
#----------------------------------------------------------------------#

@dataclass
class PartMark:

    '''

    A mark on a face of the part.

    Attributes:
    -----------
    kind, faceName : str
        'raised' or 'sunk', and one of `FACES`.
    depth, stroke : float
        How far it stands off the face or goes into it, and the width of its lines [mm].
    lines, code : list, str | None
        Its text, and what its Data Matrix code carries.
    identity : str
        The configuration's whole hash.
    configuration : dict
        That configuration (`canonical`).
    version, date, serial : str
        Of NOVA, of the part, and the part's own.
    size : tuple
        (round the axis, along the face) [mm].
    axial, radius, clocking : float
        Of its middle on the face [mm], [mm], [rad].
    body : fusedPart.Wrapped
        Its solid.
    shellMargin : float | None
        The jacket ring's least margin under a sunk mark [-].
    notes : list
        A sentence for each rule of the marking standard it breaks.

    '''

    kind:          str
    faceName:      str
    depth:         float
    stroke:        float
    lines:         list
    code:          str | None
    identity:      str
    configuration: dict
    version:       str
    date:          str
    serial:        str
    size:          tuple
    axial:         float
    radius:        float
    clocking:      float
    body:          object = field(repr = False)
    shellMargin:   float | None = None
    notes:         list = field(default_factory = list)

    @property
    def cell(self) -> float | None:

        '''The side of one of the code's cells [mm].'''

        return None if self.code is None else self.size[1] / len(dataMatrix(self.code))

    def facets(self) -> tuple:

        '''What shows of it, for a view: (points, triangles), each polygon a fan on the mark's own height.'''

        height = self.depth if self.kind == 'raised' else 0.05
        points, triangles, count = [], [], 0
        for polygon in (*self.body.strokes, *self.body.cells):
            points.append(self.body.place(polygon[:, 0], polygon[:, 1], np.full(len(polygon), height)))
            triangles += [(count, count + k, count + k + 1) for k in range(1, len(polygon) - 1)]
            count += len(polygon)
        return np.vstack(points), np.array(triangles)

    def summary(self) -> dict:

        '''The mark in plain numbers, for a report.'''

        return {'identity': self.identity[:identityLength], 'sha256': self.identity, 'novaVersion': self.version, 'date': self.date,
                'serial': self.serial or None, 'lines': self.lines, 'code': self.code, 'kind': self.kind, 'face': self.faceName,
                'depth_mm': round(self.depth, 3), 'stroke_mm': round(self.stroke, 3),
                'cell_mm': None if self.code is None else round(self.cell, 3),
                'roughestSurface_um': None if self.code is None else roughestFor(self.cell),
                'size_mm': [round(value, 1) for value in self.size],
                'axial_mm': round(self.axial, 2), 'radius_mm': round(self.radius, 2),
                'clocking_deg': round(math.degrees(self.clocking), 1),
                'shellMargin': None if self.shellMargin is None else round(self.shellMargin, 3)}

    def record(self) -> dict:

        '''What is written beside the part: the mark and the configuration its identity is the hash of.'''

        return {**self.summary(), 'configuration': self.configuration}

def _thinnedMargin(nozzle, axial: float, reach: float, depth: float) -> float | None:

    '''The jacket ring's least margin with the shell a depth thinner within a reach of an axial place, all in NOVA's frame [m].'''

    from .structuralMargins import jacketStationMargins, ringLoads

    loads = ringLoads(nozzle)
    if loads is None:
        return None
    built = getattr(nozzle, 'shellThicknessTrimmed', None)
    shell = np.full(len(loads['axial']), float(nozzle.shellThickness)) if built is None else np.array(built, dtype = float)
    if len(shell) != len(loads['axial']):
        return None
    # Every station under the mark, and the nearest one either side
    order = np.argsort(loads['axial'])
    places = loads['axial'][order]
    first = max(int(np.searchsorted(places, axial - reach)) - 1, 0)
    under = order[first:int(np.searchsorted(places, axial + reach, side = 'right')) + 1]
    shell[under] -= depth
    if np.any(shell[under] <= 0.0):
        return -1.0
    return float(np.min(jacketStationMargins(**loads, shell = shell)[under]))

def buildMark(nozzle) -> PartMark:

    '''

    The mark an engine asks for, in its place.

    Parameters:
    -----------
    nozzle : Nozzle
        A generated nozzle with a cooling jacket and everything it carries built.

    Raises:
    -------
    _LeftOut
        Where the face has no room for it.

    '''

    from . import __version__
    from .fusedPart import Wrapped, thinnestShell
    from .nozzleVolutes import shellAt

    depth, stroke = 1e3 * float(nozzle.markDepth), 1e3 * float(nozzle.markStroke)
    configuration = nozzle.markConfiguration or {}
    identity, date = identityOf(configuration), nozzle.markDate or datetime.date.today().isoformat()
    lines, code = textLines(identity, __version__, date, nozzle.markSerial or '')
    code = code if nozzle.markCode == 'on' else None
    strokes, cells, size = layoutOf(lines, code, stroke)

    face, bodies = _faceOf(nozzle, nozzle.markFace)
    room = margin * stroke
    if size[1] + 2.0 * room > face.along[-1]:
        fits = stroke * face.along[-1] / (size[1] + 2.0 * room)
        raise _LeftOut(f'it is {size[1] + 2.0 * room:.1f} mm high with the room round it and the {_named(nozzle.markFace)} '
                       f'{face.along[-1]:.1f} mm; a stroke of {math.floor(100.0 * fits) / 100.0:.2f} mm would fit')
    turn = math.degrees(size[0] / float(face.points[:, 1].max()))
    if turn > mostTurn:
        raise _LeftOut(f'it is {size[0]:.0f} mm long, {turn:.0f} degrees of the {_named(nozzle.markFace)}, and a mark covers no more '
                       f'than {mostTurn:g}')

    # -- Its place -- #
    blocked = _standing(face, bodies)
    clear = _clearFor(face, blocked, size, room)
    asked = nozzle.markPosition, nozzle.markClocking
    row = None
    if asked[0] is not None:
        axial = -1e3 * float(asked[0])
        if not face.points[0, 0] <= axial <= face.points[-1, 0]:
            raise _LeftOut(f'the {_named(nozzle.markFace)} does not reach {float(asked[0]):.4g} m from the throat')
        row = int(round(float(np.interp(axial, face.points[:, 0], face.along)) / rowStep))
    step = None if asked[1] is None else int(round(float(asked[1]) / 360.0 * turnSteps)) % turnSteps
    found = _middleOf(face, clear, row, step)
    if found is None:
        where = '' if row is None and step is None else ' at the place asked for'
        raise _LeftOut(f'no patch of the {_named(nozzle.markFace)} {size[0]:.0f} by {size[1]:.0f} mm is clear{where}')
    middle, clocking = found[0] * rowStep, 2.0 * math.pi * found[1] / turnSteps
    axial, radius = (float(np.interp(middle, face.along, face.points[:, k])) for k in (0, 1))

    # -- Its solid, a little past the mark's own height either way -- #
    near = np.abs(face.along - middle) < 0.5 * size[1] + 2.0
    if nozzle.markFace == 'shell':
        root_ = min(root, rootShare * 1e3 * thinnestShell(nozzle))
    else:
        root_ = root
    raised = nozzle.partMark == 'raised'
    body = Wrapped('part mark', strokes, cells, cornerGap * stroke, face.along[near] - middle, face.points[near], face.normal[near],
                   clocking, radius, *((-root_, depth) if raised else (-depth, root_)), raised)

    margin_ = None
    if not raised and nozzle.markFace == 'shell':
        margin_ = _thinnedMargin(nozzle, -1e-3 * axial, 0.5e-3 * size[1], 1e-3 * depth)
        if margin_ is not None and margin_ < 0.0:
            raise _LeftOut(f'sunk {depth:.2f} mm into the shell it leaves the jacket\'s ring a margin of {margin_:+.2f} under it; '
                           'raise it instead')

    # -- What the marking standard would say of it -- #
    notes = []
    if code is not None and size[1] > widestOnCurve * 2.0 * math.pi * radius:
        notes.append(f'its code is {size[1]:.1f} mm wide, {50.0 * size[1] / math.pi / radius:.0f} percent of the circumference, and '
                     f'NASA-STD-6002D gives a code on a curved face {100.0 * widestOnCurve:g}')
    wall = 1e3 * shellAt(nozzle, -1e-3 * axial)
    if not raised and nozzle.markFace == 'shell' and depth > deepestOfWall * wall:
        notes.append(f'it goes {depth:.2f} mm into a shell of {wall:.1f} mm, over the tenth NASA-STD-6002D allows in most uses')
    return PartMark(nozzle.partMark, nozzle.markFace, depth, stroke, lines, code, identity, canonical(configuration), __version__, date,
                    nozzle.markSerial or '', size, axial, radius, clocking, body, margin_, notes)

def _named(face: str) -> str:

    return {'shell': 'shell', 'injectorFlange': 'injector flange\'s rim', 'extensionFlange': 'extension flange\'s rim'}[face]

def checkMark(nozzle) -> tuple:

    '''

    An engine's mark and the run's words on it.

    Returns:
    --------
    tuple
        The mark or None, a line to print and a warning or None.

    '''

    from .errors import FusedPartError

    try:
        mark = buildMark(nozzle)
    except (_LeftOut, FusedPartError) as reason:
        return None, '  Part mark: none', f'The part carries no mark: {getattr(reason, "message", reason)}.'
    found = mark.summary()
    thinned = '' if mark.shellMargin is None else f', the ring\'s least margin under it {mark.shellMargin:+.2f}'
    into = 'on' if mark.kind == 'raised' else 'into'
    return (mark, (f'  {" / ".join(mark.lines)}: {mark.kind} {mark.depth:.2f} mm {into} the {_named(mark.faceName)}, {mark.size[0]:.0f} by '
                  f'{mark.size[1]:.0f} mm at x = {-found["axial_mm"]:.0f} mm and {found["clocking_deg"]:.0f} degrees{thinned}'),
                  'The part\'s mark: ' + '; '.join(mark.notes) + '.' if mark.notes else None)
