# -- NOVA: Instrument Ports -- #

'''

The bosses a test article's pressure taps and thermocouples screw into.

`instrumentPorts` lists them. Each stands on a volute, on a line, or on the shell over one of the jacket's channels,
and has a straight-thread O-ring port (SAE J1926 or MS33649) in its face and a small hole from the port to the coolant.

**The port** is data, `assets/instrumentPorts.json`: the thread, the counterbore its O-ring seals in, the depth its fitting
needs and the face it seats on, by tube dash size. The boss is as wide as that face.

**Where it stands.** The boss's axis passes through the middle of the passage it reads: a scroll's section at a clocking,
a channel's at an axial station, or a line's bore some way along it. The channel is the one nearest the clocking. The
axis leans from radial, in the plane through the nozzle's axis, by the least that keeps the boss's underside at the
process's overhang limit, so it prints with nothing under it. On a line it stands at that same height off the plate,
square to the way the line runs along it.

**How far out its face is.** The nearest that leaves
- `cover` of metal between the port's bottom and every passage, the one it reads among them;
- the hole at least `leastDepth` diameters long, past which a tap's reading does not change with its depth [1];
- the face clear of the wall all the way round, with room under it for a fillet.
The boss's foot is a plane along the wall it stands on, just deep enough to be inside the metal all round.

**What it must clear.** The hole keeps `infillThickness`, the metal NOVA leaves between two channels, from every passage but
its own. In front of the face a cylinder of the boss's own width and `fittingReach` long is kept free for the fitting and
the wrench. A port that fails either is left out, and the run says why.

**What is drawn** is the boss as printed, as with a flange's bolt holes: `printMachiningStock` on its face, and the port's
hole at its tap drill with a 45 degree cone at the bottom. The threads and the counterbore are cut after the build, and the
run reports their dimensions.

**What it should read** is the solution's own static pressure and temperature at that place, for comparing a test with. A
tap reads high, since the stream turns into the hole, by a number of wall shear stresses that grows with the hole's
Reynolds number d+ = d sqrt(tau/rho) / nu: 3.0 at 750, 3.7 at 2000 and 7.4 at the most measured, near 8000 [1]. The run
reports `mostTapError` shears as the size of the error, and it is an estimate where d+ is larger.

**Strength.** Two checks: the boss's wall as a thick cylinder at the counterbore (Lame), and the thread in shear under the
pressure on the seal's circle. ASME Section VIII Division 1 asks for no reinforcement round a threaded opening that stands
alone and is up to 2 3/8 in wide (UG-36(c)(3)), nearly twice the widest here, so what the port takes out of the wall it
stands in is not checked.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**The ports' dimensions are transcribed** from one handbook. The J1926 row for size 4 was read a second time from an extract
of the standard, which gives it in millimeters. The two agree within 0.15 mm but for the counterbore's depth, 2.4 mm in the
handbook and 2.6 in the extract.

**The strength checks are closed forms, not validated here**: Lame's cylinder is exact for the shape it takes, a long tube
as wide as the boss, and the thread takes half the cylinder at its diameter, as the flanges' do (`boltedJoint`). The placing
is held to closed forms in tests/testInstrumentPorts.py.

**The tap's error is a published measurement in air**, not validated for a coolant. d+ here runs past the highest measured,
where the error was still growing. A flow calibration of the printed tap would close the gap.

Not covered: the stress at the hole's mouth inside the passage, the wall's thermal strain round a cold boss, and how fast a
tap or a well answers.

Lengths are millimeters in the export frame (`exports.exportFrame`), the axis on X with the forward end toward +X, unless a
name says otherwise.

References:
    [1] McKeon, B. J. and Smits, A. J., Static Pressure Correction in High Reynolds Number Fully Developed Turbulent
        Pipe Flow, Measurement Science and Technology 13, 1608-1614 (2002)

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
from .blends import Meridional, _nearest, _outlineOf, _sections, _toPolygon
from .boltedJoint import shearYield, threadShare
from .errors import InvalidInputError
from .regenThermal import swameeJainFriction
from .structuralMargins import Margin, SafetyFactors, pressureFactor, shellMaterialOf, strengths, worst

__all__ = ['InstrumentPort', 'MEASURES', 'PLACES', 'STANDARDS', 'buildInstrumentPorts', 'checkInstrumentPorts', 'portSizes',
           'readPorts', 'tapReading']

PLACES = ('inletVolute', 'outletVolute', 'inletLine', 'outletLine', 'channel')
MEASURES = ('pressure', 'temperature')
STANDARDS = ('J1926', 'MS33649')
model = 'instrumentPorts'       # the entry in docs/validationStatus.json these margins stand on

INCH = 25.4                     # [mm]
defaultSize = 4                 # [-] dash, a 1/4 inch tube
tapBore = 1.5                   # [mm] a pressure tap's hole, where none is given
sheath, sheathRoom = 1.5875, 1.1 # [mm] a 1/16 inch thermocouple's sheath, and the hole it slides in over it
widestHole = 0.5                # [-] of the passage it opens into
cover = 2.0                     # [mm] of metal between the port's bottom and a passage
leastDepth = 2.0                # [-] hole diameters
faceStand = 4.0                 # [mm] of the face's edge off the wall, room for a fillet under it
fittingReach = 30.0             # [mm] kept free in front of the face
fittingGap = 1.0                # [mm] round that
buried = 0.4                    # [mm] of the boss's foot inside the metal all round
deepestFoot, highestFace = 25.0, 120.0 # [mm] past which no place is found
flattest = 0.35                 # [-] cosine of the widest angle a boss's axis makes with the wall's normal
mostTapError = 7.4              # [-] wall shears, the largest measured [1]
roomTemperature = 293.15        # [K]

#----------------------------------------------------------------------#
# -- What is asked for -- #
#----------------------------------------------------------------------#

@lru_cache(maxsize = 1)
def _catalog() -> dict:

    '''The standards' tables (`assets/instrumentPorts.json`).'''

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'assets', 'instrumentPorts.json')
    with open(path, encoding = 'utf-8') as handle:
        return json.load(handle)

def portSizes(standard: str) -> list:

    '''The dash sizes held of a standard.'''

    return [int(size) for size in _catalog()[standard]['sizes']]

# What an entry may carry, with the least and the most of each number
_numbers = {'clocking': (-360.0, 360.0), 'station': (-10.0, 100.0), 'size': (1, 32), 'bore': (2.0e-4, 0.02), 'lean': (-80.0, 80.0)}
_names = {'on': PLACES, 'measures': MEASURES, 'standard': STANDARDS}

def readPorts(raw) -> list:

    '''

    The ports of a configuration, each a dict with every key set.

    Parameters:
    -----------
    raw : list | str | None
        `instrumentPorts`: a list of dicts, or that list as JSON text.

    Raises:
    -------
    InvalidInputError
        For a list that cannot be read, a key or a value no port has, or a place that is missing one.

    '''

    def refuse(message: str, value, valid: str, key: str = 'instrumentPorts') -> None:

        raise InvalidInputError(message = message, parameterName = key, value = value, validRange = valid)

    if isinstance(raw, str):
        try:
            raw = json.loads(raw) if raw.strip() else []
        except ValueError as error:
            refuse(f'The instrument ports are not readable as a JSON list: {error}.', raw, 'a JSON list of ports')
    if raw is None:
        return []
    if not isinstance(raw, (list, tuple)):
        refuse('instrumentPorts is a list of ports, each a dict.', raw, 'a list of dicts, or null')
    ports = []
    for number, entry in enumerate(raw, 1):
        if not isinstance(entry, dict):
            refuse(f'Instrument port {number} is not a dict.', entry, 'a dict')
        for key, value in entry.items():
            where = f'instrumentPorts[{number - 1}].{key}'
            if key in _names:
                if value not in _names[key]:
                    refuse(f'Instrument port {number}: {key} is {value!r}.', value, ', '.join(_names[key]), where)
            elif key in _numbers:
                low, high = _numbers[key]
                if value is not None and (isinstance(value, bool) or not isinstance(value, (int, float)) or not low <= value <= high):
                    refuse(f'Instrument port {number}: {key} is {value!r}.', value, f'{low:g} to {high:g}', where)
            elif key == 'name':
                if not isinstance(value, str) or not value.strip():
                    refuse(f'Instrument port {number}: its name is {value!r}.', value, 'some text', where)
            else:
                refuse(f'Instrument port {number} has no {key!r}.', value, ', '.join(('name', *_names, *_numbers)), where)
        port = {'on': None, 'measures': 'pressure', 'standard': 'J1926', 'size': defaultSize, 'clocking': None, 'station': None,
                'bore': None, 'lean': None, 'name': f'port {number}', **{key: value for key, value in entry.items() if value is not None}}
        if port['on'] is None:
            refuse(f'Instrument port {number} does not say what it stands on.', entry, ', '.join(PLACES), 'instrumentPorts[].on')
        if port['size'] not in portSizes(port['standard']):
            refuse(f'{port["standard"]} has no size {port["size"]} port on record.', port['size'],
                   ', '.join(map(str, portSizes(port['standard']))), 'instrumentPorts[].size')
        onLine = port['on'].endswith('Line')
        if not onLine and port['clocking'] is None:
            refuse(f'Instrument port {number} stands on the {port["on"]} and has no clocking.', entry, 'degrees about the nozzle\'s axis',
                   'instrumentPorts[].clocking')
        if port['on'] == 'channel' and port['station'] is None:
            refuse(f'Instrument port {number} stands on a channel and has no station.', entry,
                   'the axial position from the throat [m]', 'instrumentPorts[].station')
        if onLine and not 0.0 <= (port['station'] if port['station'] is not None else 0.5) <= 1.0:
            refuse(f'Instrument port {number}: a line\'s station is a share of its length.', port['station'], '0 to 1',
                   'instrumentPorts[].station')
        ports.append(port)
    names = [port['name'] for port in ports]
    if len(set(names)) < len(names):
        refuse('Two instrument ports have one name.', names, 'a name of its own for each')
    return ports

#----------------------------------------------------------------------#
# -- Bodies a port stands on or must clear -- #
#----------------------------------------------------------------------#

@dataclass
class Pipe:

    '''A round line of any course as `blends.Meridional` is a ring: how far points stand off it, negative inside.'''

    centers: np.ndarray         # [mm] (stations, 3) along its centerline, close together
    radii:   np.ndarray         # [mm] of its outside at each

    @classmethod
    def of(cls, grid: np.ndarray, step: float = 0.5) -> 'Pipe':

        '''From a tube's grid (points, stations, 3), resampled every `step` along it.'''

        middle = grid[:-1].mean(axis = 0)
        radius = np.linalg.norm(grid[:-1] - middle[None], axis = -1).mean(axis = 0)
        run = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(middle, axis = 0), axis = 1))])
        fine = np.linspace(0.0, run[-1], max(2, int(math.ceil(run[-1] / step)) + 1))
        return cls(np.column_stack([np.interp(fine, run, middle[:, k]) for k in range(3)]), np.interp(fine, run, radius))

    def distance(self, points: np.ndarray) -> tuple:

        away = points[:, None] - self.centers[None]
        length = np.linalg.norm(away, axis = -1)
        nearest, rows = np.argmin(length - self.radii[None], axis = 1), np.arange(len(points))
        length = length[rows, nearest]
        return length - self.radii[nearest], away[rows, nearest] / np.maximum(length, 1e-9)[:, None]

@dataclass
class Turned:

    '''A solid of revolution about an axis of its own, as `blends.Meridional` is one about the nozzle's.'''

    origin:  np.ndarray         # [mm] on its axis
    along:   np.ndarray         # unit vector
    outline: np.ndarray         # [mm] (distance along the axis, radius) corners, closed

    def distance(self, points: np.ndarray) -> tuple:

        place = (points - self.origin) @ self.along
        out = points - self.origin - place[:, None] * self.along
        radius = np.linalg.norm(out, axis = 1)
        flat = np.column_stack([place, radius])
        value, nearest = _toPolygon(flat, self.outline)
        way = flat - nearest
        way = way / np.maximum(np.linalg.norm(way, axis = 1), 1e-9)[:, None] * np.sign(value)[:, None]
        return value, way[:, :1] * self.along + way[:, 1:] * out / np.maximum(radius, 1e-9)[:, None]

def _cylinder(low: float, high: float, radius: float) -> np.ndarray:

    '''A cylinder's outline, closed, on `Turned`'s axis.'''

    return np.array([[low, 0.0], [high, 0.0], [high, radius], [low, radius], [low, 0.0]])

def _laid(body) -> tuple:

    '''A swept passage's surface as a curve of cross sections, with their places on it, middles and sizes [mm].'''

    from scipy.interpolate import BSpline

    from .fusedPart import sweptFit

    fit = sweptFit(body)
    surface = BSpline(fit['alongKnotVector'], np.moveaxis(fit['net'], 1, 0), fit['alongDegree'])
    share = np.linspace(float(fit['alongKnots'][0]), float(fit['alongKnots'][-1]), 400)
    rows = surface(share)
    middle = rows.mean(axis = 1)
    return surface, share, middle, np.linalg.norm(rows - middle[:, None], axis = -1).max(axis = 1)

def _dense(laid: tuple, near: np.ndarray, reach: float, step: float = 0.8) -> np.ndarray:

    '''Points of a swept passage's surface within some way of a point, no farther apart than about `step` [mm].'''

    surface, share, middle, size = laid
    kept = np.flatnonzero(np.linalg.norm(middle - near, axis = 1) - size < reach)
    if not len(kept):
        return np.empty((0, 3))
    pieces = np.split(kept, np.flatnonzero(np.diff(kept) > 1) + 1)
    found = []
    for piece in pieces:
        low, high = share[max(piece[0] - 1, 0)], share[min(piece[-1] + 1, len(share) - 1)]
        length = np.linalg.norm(np.diff(middle[max(piece[0] - 1, 0):piece[-1] + 2], axis = 0), axis = 1).sum()
        found.append(surface(np.linspace(low, high, max(2, int(length / step) + 1))).reshape(-1, 3))
    return np.vstack(found)

class _Around:

    '''Everything of an engine a port is placed against: its metal, its passages and its solution, gathered once.'''

    def __init__(self, nozzle):

        from .fusedPart import Revolved, partBodies
        from .printPreparation import buildDirection

        self.nozzle, self.bodies = nozzle, partBodies(nozzle, finished = False)
        self.up = buildDirection(float(nozzle.printTilt or 0.0), float(nozzle.printClocking or 0.0))
        self.limit = math.radians(float(nozzle.printOverhangAngle or 45.0))
        self.metal, self.passages = {}, {body.name: body for body in (*self.bodies.pitch, *self.bodies.bores)}
        self.laid = {name: _laid(body) for name, body in self.passages.items()}
        for body in self.bodies.metal:
            if isinstance(body, Revolved):
                outline = _outlineOf(body.pieces)
                self.metal[body.name] = Meridional(None, outline) if body.frame is None else Turned(*body.frame, outline)
            elif body.ring:
                self.metal[body.name] = Meridional(*_sections(body)[:2])
            else:
                self.metal[body.name] = Pipe.of(body.grid)

    def off(self, points: np.ndarray) -> tuple:

        '''How far points stand off the metal and the way off it, its passages taken for solid.'''

        return _nearest(points, list(self.metal.values()))

    def passagePoints(self, target: np.ndarray, reach: float) -> dict:

        '''The surface of every passage near a point, by name, a channel's with the pitch it is in.'''

        found = {}
        for body in self.bodies.bores:
            points = _dense(self.laid[body.name], target, reach)
            if len(points):
                found[body.name] = points
        turns = np.arange(self.bodies.copies) * 2.0 * math.pi / self.bodies.copies
        for body in self.bodies.pitch:
            for k, turn in enumerate(turns):
                spin = np.array([[1.0, 0.0, 0.0], [0.0, math.cos(turn), -math.sin(turn)], [0.0, math.sin(turn), math.cos(turn)]])
                # The point is turned back rather than the passage on
                points = _dense(self.laid[body.name], target @ spin, reach)
                if len(points):
                    found[f'{body.name} {k + 1}'] = points @ spin.T
        return found

#----------------------------------------------------------------------#
# -- One port -- #
#----------------------------------------------------------------------#

def tapReading(bore: float, density: float, viscosity: float, velocity: float, friction: float) -> tuple:

    '''

    How far a wall tap reads over the static pressure [Pa], about, and its hole's Reynolds number d+.

    Parameters:
    -----------
    bore : float
        Of the hole [m].
    density, viscosity, velocity : float
        Of the stream past it [kg/m^3], [Pa s], [m/s].
    friction : float
        The Darcy friction factor of the passage's wall [-].

    '''

    shear = 0.125 * friction * density * velocity**2
    return mostTapError * shear, bore * math.sqrt(shear * density) / viscosity

@dataclass
class InstrumentPort:

    '''

    One boss and the port in it.

    Attributes:
    -----------
    asked : dict
        The configuration's entry (`readPorts`).
    row : dict
        The standard's dimensions for its size [mm, deg].
    origin, along : numpy.ndarray
        The middle of the passage it reads [mm] and the unit vector out along its axis.
    passage : str
        What it reads, 'outlet volute bore' or 'channel 12'.
    bore : float
        Of the hole to the passage [mm].
    face, stock : float
        The finished face's distance along the axis, and the machining stock on it as printed [mm].
    foot : numpy.ndarray
        Distance along the axis of the boss's foot at each of its generators [mm].
    clearance : float
        Metal between the hole and the nearest passage that is not its own [mm].
    neighbor : str
        That passage.
    wall : float
        Of what it stands on [mm].
    state : dict
        What the solution has there: 'pressure' [Pa], 'temperature' [K] and, where the stream's speed is known,
        'readsHigh' [Pa] and 'holeReynolds' [-].
    margins : list
        Of `structuralMargins.Margin`.

    '''

    asked:     dict
    row:       dict
    origin:    np.ndarray
    along:     np.ndarray
    passage:   str
    bore:      float
    face:      float
    stock:     float
    foot:      np.ndarray
    clearance: float
    neighbor:  str
    wall:      float
    state:     dict
    margins:   list = field(default_factory = list)

    @property
    def name(self) -> str:

        return self.asked['name']

    @property
    def radius(self) -> float:

        '''Of the boss [mm].'''

        return 0.5 * self.row['face']

    @property
    def drill(self) -> float:

        '''Radius of the hole the thread is cut in [mm].'''

        return drillRadius(self.row, self.asked['standard'])

    @property
    def printedFace(self) -> float:

        return self.face + self.stock

    @property
    def bottom(self) -> float:

        '''Where the port's hole ends and its cone begins, along the axis [mm].'''

        return self.face - self.row['depth']

    @property
    def axes(self) -> tuple:

        '''The axis and two unit vectors square to it and to each other.'''

        return (self.along, *_square(self.along))

    def _tube(self, along: np.ndarray, radius: np.ndarray, count: int = 41) -> np.ndarray:

        '''A round tube on the port's axis, (points, stations, 3).'''

        _, across, up = self.axes
        angle = np.linspace(0.0, 2.0 * np.pi, count)
        ring = np.cos(angle)[:, None] * across + np.sin(angle)[:, None] * up
        ring[-1] = ring[0]
        return self.origin + np.asarray(along)[None, :, None] * self.along + np.asarray(radius)[None, :, None] * ring[:, None]

    def boss(self) -> np.ndarray:

        '''The boss as printed, a tube from its foot in the wall to its face, (points, stations, 3).'''

        share = np.linspace(0.0, 1.0, 5)
        along = self.foot[:, None] + share[None] * (self.printedFace - self.foot[:, None])
        ends = self._tube(np.zeros(1), np.array([self.radius]), len(self.foot))
        return ends + along[..., None] * self.along

    def surface(self) -> np.ndarray:

        '''What shows of it: the boss, its face and the port's hole down to its cone's end, one (points, stations, 3) grid.'''

        along = np.array([self.printedFace, self.printedFace, self.bottom, self.bottom - self.drill + 0.5 * self.bore])
        inner = self._tube(along, np.array([self.radius, self.drill, self.drill, 0.5 * self.bore]), len(self.foot))
        return np.concatenate([self.boss()[:, :1], inner], axis = 1)

    def passages(self) -> list:

        '''

        What is cut through it, (name, tube): the port's hole at its tap drill, the cone it ends in and the hole on to the
        passage. Each starts inside the one before and a little narrower, so that the cuts cross and share no edge.

        '''

        half, tip = 0.5 * self.bore, self.bottom + 0.03 * self.drill
        narrow = 0.6 * half
        cone = np.linspace(0.99 * self.drill, narrow, 5)
        # The cone reaches 1.6 of the hole's radius where the hole's own end is
        inside = tip - (0.99 * self.drill - 1.6 * half)
        return [('port', self._tube(np.linspace(self.bottom, self.printedFace, 5), np.full(5, self.drill))),
                ('port cone', self._tube(tip - (0.99 * self.drill - cone), cone)),
                ('hole', self._tube(np.linspace(0.0, inside, 5), np.full(5, half)))]

    def body(self) -> Turned:

        '''The boss as something a ball or another port can touch.'''

        return Turned(self.origin, self.along, _cylinder(float(self.foot.min()), self.printedFace, self.radius))

    def summary(self) -> dict:

        '''The port in plain numbers, for a report.'''

        least = worst(self.margins)
        middle = self.origin + self.face * self.along
        return {'name': self.name, 'reads': self.asked['measures'], 'passage': self.passage,
                'port': f'{self.asked["standard"]}-{self.asked["size"]}', 'thread': self.row['thread'],
                'face_mm': [round(float(value), 3) for value in middle], 'direction': [round(float(value), 6) for value in self.along],
                'boss_mm': round(2.0 * self.radius, 2), 'tapDrill_mm': round(2.0 * self.drill, 2),
                'threadDepth_mm': round(self.row['threadDepth'], 2), 'depth_mm': round(self.row['depth'], 2),
                'counterbore_mm': round(self.row['counterbore'], 2), 'counterboreDepth_mm': round(self.row['counterboreDepth'], 2),
                'counterboreAngle_deg': self.row['counterboreAngle'], 'hole_mm': round(self.bore, 3),
                'holeLength_mm': round(self.holeLength, 2), 'clearance_mm': round(self.clearance, 2), 'neighbor': self.neighbor,
                'pressure_Pa': self.state['pressure'], 'temperature_K': self.state['temperature'],
                'readsHigh_Pa': self.state.get('readsHigh'), 'holeReynolds': self.state.get('holeReynolds'),
                'leastMargin': None if least is None else least.value}

    @property
    def holeLength(self) -> float:

        '''Of the small hole, from the passage's wall to the port's cone [mm].'''

        return self.bottom - (self.drill - 0.5 * self.bore) - self.state['wallAt']

def drillRadius(row: dict, standard: str) -> float:

    '''

    Of the hole a port's thread is cut in [mm]: the thread's least minor radius, which for a UN thread is its major
    diameter less 1.0825 pitches (ASME B1.1) and for a UNJ thread 0.9743 (ASME B1.15).

    '''

    return 0.5 * (row['major'] - (0.97427857 if standard == 'MS33649' else 1.08253175) * INCH / row['perInch'])

def _square(along: np.ndarray) -> tuple:

    '''Two unit vectors square to a direction and to each other.'''

    across = np.cross(along, [1.0, 0.0, 0.0] if abs(along[0]) < 0.9 else [0.0, 0.0, 1.0])
    across /= np.linalg.norm(across)
    return across, np.cross(along, across)

class _LeftOut(Exception):

    '''Why a port has no place.'''

def _leaned(clocking: float, lean: float | None, up: np.ndarray, limit: float) -> np.ndarray:

    '''

    The way a boss on a scroll or the shell points: in the plane through the nozzle's axis, leaned from radial by an angle
    toward the forward end [deg], or by the least that raises it to the overhang limit off the plate.

    '''

    radial = np.array([0.0, math.cos(clocking), math.sin(clocking)])

    def at(angle: float) -> np.ndarray:

        return math.cos(angle) * radial + math.sin(angle) * np.array([1.0, 0.0, 0.0])

    if lean is not None:
        return at(math.radians(lean))
    tried = np.radians(np.arange(0.0, 61.0, 0.5))
    for angle in tried:
        for way in ((angle, -angle) if up[0] >= 0.0 else (-angle, angle)):
            if at(way) @ up >= math.sin(limit) - 1e-6:
                return at(way)
    # Nothing in the plane is high enough, so it stands square to the axis and its underside takes a support
    return radial

def _onLine(tangent: np.ndarray, bearing: float, up: np.ndarray, limit: float) -> np.ndarray:

    '''The way a boss on a line points: at the overhang limit off the plate, turned about the build direction [rad] from square to the line.'''

    level = np.cross(up, tangent)
    if np.linalg.norm(level) < 1e-3:
        level = _square(up)[0]
    level /= np.linalg.norm(level)
    back = np.cross(up, level)
    return math.sin(limit) * up + math.cos(limit) * (math.cos(bearing) * level + math.sin(bearing) * back)

def _target(port: dict, row: dict, around: _Around) -> tuple:

    '''

    What a port reads and where its axis starts.

    Returns:
    --------
    tuple
        The passage's name, the middle of its section [mm], the way the boss points, the passage's width there [mm], the
        wall it stands on [mm] and the coolant's state there.

    '''

    nozzle, on = around.nozzle, port['on']
    clocking = math.radians(port['clocking'] or 0.0)
    if on.endswith('Volute'):
        side = on.removesuffix('Volute')
        name = f'{side} volute bore'
        if name not in around.passages:
            raise _LeftOut(f'there is no {side} volute')
        grid = around.passages[name].grid
        middle = grid[:-1].mean(axis = 0)
        angle = np.arctan2(middle[:, 2], middle[:, 1])
        off = (angle - clocking + math.pi) % (2.0 * math.pi) - math.pi
        # The two sections either side of it
        order = np.argsort(off)
        after = int(np.searchsorted(off[order], 0.0)) % len(order)
        low, high = order[after - 1], order[after]
        share = float(np.clip(-off[low] / max(off[high] - off[low], 1e-12), 0.0, 1.0)) if off[high] > off[low] else 0.0
        section = grid[:-1, low] + share * (grid[:-1, high] - grid[:-1, low])
        origin = section.mean(axis = 0)
        origin = np.array([origin[0], *(math.hypot(origin[1], origin[2]) * np.array([math.cos(clocking), math.sin(clocking)]))])
        width = 2.0 * float(np.linalg.norm(section - section.mean(axis = 0), axis = 1).min())
        volute = getattr(nozzle, f'{side}Volute')
        walls = 1e3 * np.atleast_1d(np.asarray(volute.wallThickness, dtype = float))
        wall = float(np.interp(low / (grid.shape[1] - 1), np.linspace(0.0, 1.0, len(walls)), walls))
        pressure, temperature = ((nozzle.coolantInitialPressure, nozzle.coolantInitialTemperature) if side == 'inlet' else
                                 (nozzle.coolantExitPressure, nozzle.coolantExitTemperature))
        state = _stream(nozzle, float(pressure), float(temperature), getattr(nozzle, f'{side}VoluteVelocity', None), width)
        return name, origin, _leaned(clocking, port['lean'], around.up, around.limit), width, wall, state

    if on.endswith('Line'):
        side = on.removesuffix('Line')
        line = getattr(nozzle, f'{side}Line', None)
        if line is None:
            raise _LeftOut(f'there is no {side} line')
        from .exports import exportFrame

        run = np.linspace(0.0, line.path.length, 400)
        points, ways = line.path.at(run)
        points, ways = (np.stack(exportFrame(*each.T, scale = scale), axis = -1) for each, scale in ((points, 1e3), (ways, 1.0)))
        # From where the line has come clear of the scroll to where the boss and its fillet still clear the fitting
        clear = around.metal[f'{side} volute shell'].distance(points)[0] > 500.0 * line.bore
        fitting, last = around.metal.get(f'{side} fitting'), len(run) - 1
        if fitting is not None:
            before = fitting.outline[:, 0].min() - (points - fitting.origin) @ fitting.along
            last = max(int(np.count_nonzero(before > 0.5 * row['face'] + faceStand)) - 1, 1)
        first = int(np.argmax(clear)) if clear[:last].any() else last
        place = run[first] + (0.5 if port['station'] is None else port['station']) * (run[last] - run[first])
        origin, tangent = (np.array([np.interp(place, run, each[:, k]) for k in range(3)]) for each in (points, ways))
        share = place / run[-1]
        pressure = line.scrollPressure + share * (line.pressure - line.scrollPressure)
        temperature = nozzle.coolantInitialTemperature if side == 'inlet' else nozzle.coolantExitTemperature
        state = _stream(nozzle, float(pressure), float(temperature), line.loss['velocity'], 1e3 * line.bore)
        return (f'{side} line bore', origin, _onLine(tangent / np.linalg.norm(tangent), clocking, around.up, around.limit),
                1e3 * line.bore, 1e3 * line.wallThickness, state)

    return _channelTarget(port, around, clocking)

def _channelTarget(port: dict, around: _Around, clocking: float) -> tuple:

    '''`_target` for a port over a channel: the one nearest the clocking at the station.'''

    from .nozzleVolutes import shellAt

    nozzle, station = around.nozzle, -1e3 * float(port['station'])
    best = None
    for body in around.bodies.pitch:
        if 'channel' not in body.name:
            continue
        middle = body.grid[:-1].mean(axis = 0)
        order = np.argsort(middle[:, 0])
        if not middle[order[0], 0] <= station <= middle[order[-1], 0]:
            continue
        at = float(np.interp(station, middle[order, 0], order.astype(float)))
        low = int(min(at, body.grid.shape[1] - 2))
        section = body.grid[:-1, low] + (at - low) * (body.grid[:-1, low + 1] - body.grid[:-1, low])
        center = section.mean(axis = 0)
        pitch = 2.0 * math.pi / around.bodies.copies
        own = math.atan2(center[2], center[1])
        copy = round((clocking - own) / pitch)
        off = abs((own + copy * pitch - clocking + math.pi) % (2.0 * math.pi) - math.pi)
        if best is None or off < best[0]:
            best = (off, body, copy % around.bodies.copies, own + copy * pitch, center, section)
    if best is None:
        raise _LeftOut(f'no channel runs at {port["station"]:.4g} m from the throat')
    _, body, copy, angle, center, section = best
    origin = np.array([center[0], *(math.hypot(center[1], center[2]) * np.array([math.cos(angle), math.sin(angle)]))])
    width = 2.0 * float(np.linalg.norm(section - center, axis = 1).min())
    circuit = getattr(nozzle, 'coolantCircuitSolution', None)
    solved = nozzle if circuit is None else (circuit.down.state if body.name == 'down channel' else circuit.up.state)
    results = solved.channelThermalResults
    axial = np.asarray(results['xHotWall3D'], dtype = float)
    order = np.argsort(axial)
    pressure, temperature, velocity = (float(np.interp(port['station'], axial[order], np.asarray(results[key], dtype = float)[order]))
                                       for key in ('pressure', 'temperature', 'velocity'))
    state = _stream(nozzle, pressure, temperature, velocity, width)
    return (f'{body.name} {copy + 1}', origin, _leaned(angle, port['lean'], around.up, around.limit), width,
            1e3 * shellAt(nozzle, float(port['station'])), state)

def _stream(nozzle, pressure: float, temperature: float, velocity: float | None, width: float) -> dict:

    '''The coolant's state for a port to read, with what a tap's error is worked out from.'''

    from .fluidProperties import fluidProps

    state = {'pressure': pressure, 'temperature': temperature}
    if velocity is None or not np.isfinite(velocity) or velocity <= 0.0:
        return state
    density, viscosity = (float(np.atleast_1d(fluidProps(nozzle.coolant, 'TP', key, temperature, pressure))[0]) for key in ('D', 'VIS'))
    reynolds = density * velocity * 1e-3 * width / viscosity
    friction = float(swameeJainFriction(reynolds, 1e3 * float(nozzle.channelSurfaceRoughness) / width))
    return {**state, 'density': density, 'viscosity': viscosity, 'velocity': float(velocity), 'friction': friction}

def _place(port: dict, around: _Around) -> InstrumentPort:

    '''One port in its place, or `_LeftOut` with why it has none.'''

    nozzle = around.nozzle
    raw = _catalog()[port['standard']]['sizes'][str(port['size'])]
    row = {key: value * INCH if isinstance(value, float) and 'Angle' not in key else value for key, value in raw.items()}
    passage, origin, along, width, wall, state = _target(port, row, around)

    # -- The hole -- #
    default = tapBore if port['measures'] == 'pressure' else sheath * sheathRoom
    bore = 1e3 * port['bore'] if port['bore'] is not None else default
    if port['bore'] is None and port['measures'] == 'pressure':
        bore = min(bore, widestHole * width)
    if bore > widestHole * width + 1e-9:
        raise _LeftOut(f'a {bore:.2f} mm hole is over half the {width:.2f} mm its {passage.rstrip("0123456789 ")} is wide there')
    if bore < 1e3 * float(nozzle.printSmallestHole):
        raise _LeftOut(f'a {bore:.2f} mm hole is under the smallest that prints, {1e3 * float(nozzle.printSmallestHole):.2f} mm')

    radius, drill = 0.5 * row['face'], drillRadius(row, port['standard'])
    across, over = _square(along)
    angle = np.linspace(0.0, 2.0 * np.pi, 49)
    ring = np.cos(angle)[:, None] * across + np.sin(angle)[:, None] * over
    ring[-1] = ring[0]

    # -- Where the axis leaves the wall, and the foot along it -- #
    march = np.arange(0.0, highestFace, 0.25)
    off = around.off(origin + march[:, None] * along)[0]
    if off[0] > 0.0 or off[-1] < 0.0:
        raise _LeftOut('its axis does not leave the part')
    leaves = float(march[np.flatnonzero(off <= 0.0)[-1]])
    exit_ = origin + leaves * along
    normal = around.off(exit_[None] + 0.2 * along)[1][0]
    if along @ normal < flattest:
        raise _LeftOut(f'it meets the wall {90.0 - math.degrees(math.acos(max(min(float(along @ normal), 1.0), -1.0))):.0f} degrees '
                       'off lying along it')
    foot = None
    for depth in np.arange(buried, deepestFoot, 0.25):
        tried = ((exit_ - origin - radius * ring) @ normal - depth) / (along @ normal)
        if np.all(around.off(origin + tried[:, None] * along + radius * ring)[0] < -buried):
            foot = tried
            break
    if foot is None:
        raise _LeftOut(f'its boss, {2.0 * radius:.1f} mm across, has no flat foot that lies inside the wall; a smaller port may fit')

    # -- How far out the face is -- #
    nearby = around.passagePoints(origin + 0.5 * leaves * along, leaves + 2.0 * radius + row['depth'])

    def polar(points: np.ndarray) -> np.ndarray:

        place = (points - origin) @ along
        return np.column_stack([place, np.linalg.norm(points - origin - place[:, None] * along, axis = 1)])

    flat = {name: polar(points) for name, points in nearby.items()}
    everything = np.vstack(list(flat.values()))
    own = flat.get(passage)
    if own is None:
        raise _LeftOut(f'its axis misses the {passage}')
    # The passage's own wall, where the hole leaves it
    rim = own[(own[:, 1] < max(0.5 * bore, 1.0)) & (own[:, 0] > 0.0)]
    wallAt = float(rim[:, 0].max()) if len(rim) else 0.5 * width
    taper = drill - 0.5 * bore
    edge = origin + radius * ring

    face = None
    for tried in np.arange(wallAt + row['depth'], highestFace, 0.25):
        bottom = tried - row['depth']
        port_ = np.array([[bottom - drill, 0.0], [highestFace, 0.0], [highestFace, drill], [bottom, drill], [bottom - drill, 0.0]])
        if bottom - taper - wallAt < leastDepth * bore or np.min(_toPolygon(everything, port_)[0]) < cover:
            continue
        if np.all(around.off(edge + tried * along)[0] > faceStand):
            face = float(tried)
            break
    if face is None:
        raise _LeftOut('no face clear of the wall leaves metal between its port and the passages')

    # -- What the hole and the fitting must clear -- #
    others = {name: points for name, points in flat.items() if name != passage}
    hole = np.array([[0.0, 0.0], [face - row['depth'], 0.0], [face - row['depth'], 0.5 * bore], [0.0, 0.5 * bore], [0.0, 0.0]])
    gaps = {name: float(np.min(_toPolygon(points, hole)[0])) for name, points in others.items()}
    neighbor = min(gaps, key = gaps.get, default = 'none')
    least = 1e3 * float(nozzle.infillThickness)
    if gaps and gaps[neighbor] < least:
        raise _LeftOut(f'its hole comes within {max(gaps[neighbor], 0.0):.1f} mm of the {neighbor}, under the {least:.1f} mm kept '
                       'between passages')
    stations = np.linspace(face + 0.5, face + fittingReach, 16)
    shell = (origin + stations[:, None, None] * along + np.concatenate([radius * ring[:-1], 0.5 * radius * ring[:-1]])[None]).reshape(-1, 3)
    for name, body in around.metal.items():
        if np.min(body.distance(shell)[0]) < fittingGap:
            raise _LeftOut(f'the {name} stands where its fitting goes')

    state['wallAt'] = wallAt
    if port['measures'] == 'pressure' and 'velocity' in state:
        state['readsHigh'], state['holeReynolds'] = tapReading(1e-3 * bore, state['density'], state['viscosity'], state['velocity'],
                                                               state['friction'])
    stock = 1e3 * float(getattr(nozzle, 'printMachiningStock', 0.0) or 0.0)
    return InstrumentPort(port, row, origin, along, passage, bore, face, stock, foot, gaps.get(neighbor, math.inf), neighbor, wall, state)

#----------------------------------------------------------------------#
# -- An engine's -- #
#----------------------------------------------------------------------#

def portMargins(port: InstrumentPort, yieldStrength: float, ultimate: float | None, factors: SafetyFactors = SafetyFactors()) -> list:

    '''

    The boss's margins: its wall round the counterbore, a thick cylinder with the pressure inside (Lame), and the thread in
    shear under the pressure on the seal's circle.

    '''

    pressure, inside, outside = port.state['pressure'], 0.5 * max(port.row['seal'], port.row['major']), port.radius
    # The greater of the two is at the bore, by Tresca
    hoop = 2.0 * pressure * outside**2 / (outside**2 - inside**2)
    engaged = port.row['threadDepth'] - port.row['counterboreDepth']
    shear = pressure * math.pi * inside**2 / (threadShare * math.pi * port.row['major'] * engaged)
    found = []
    for check, stress, share in (('its wall round the counterbore', hoop, 1.0), ('its thread in shear', shear, shearYield)):
        found.append(Margin(port.name, check, 'yield', stress, share * yieldStrength, factors.onYield, model))
        if ultimate is not None:
            found.append(Margin(port.name, check, 'ultimate', stress, share * ultimate, max(pressureFactor(None, factors),
                                                                                          factors.onUltimate), model))
    return found

def buildInstrumentPorts(nozzle) -> tuple:

    '''

    Every port an engine asks for that has a place.

    Parameters:
    -----------
    nozzle : Nozzle
        A generated nozzle with a cooling jacket, its volutes, lines and flanges built.

    Returns:
    --------
    tuple
        The ports, and a sentence for each that is left out.

    '''

    asked = readPorts(nozzle.instrumentPorts)
    if not asked:
        return [], []
    around, ports, refused = _Around(nozzle), [], []
    factors = SafetyFactors(float(nozzle.yieldFOS), float(nozzle.ultimateFOS), nozzle.pressureFOS)
    for entry in asked:
        try:
            port = _place(entry, around)
        except _LeftOut as reason:
            refused.append(f'{entry["name"]} is left out: {reason}')
            continue
        port.margins = portMargins(port, *strengths(shellMaterialOf(nozzle), max(port.state['temperature'], roomTemperature)), factors)
        ports.append(port)
        # The next one keeps clear of this one, and of the room its fitting takes
        around.metal[f'{port.name} boss'] = Turned(port.origin, port.along, _cylinder(float(port.foot.min()), port.face + fittingReach,
                                                                                      port.radius))
    return ports, refused

def checkInstrumentPorts(nozzle) -> tuple:

    '''

    An engine's instrument ports and the run's words on them.

    Returns:
    --------
    tuple
        The ports, the lines to print and a warning or None.

    '''

    from .fusedPart import FusedPartError

    try:
        ports, refused = buildInstrumentPorts(nozzle)
    except FusedPartError as error:
        return [], ['  Instrument ports: none'], f'No instrument port is placed: {error}'
    lines = []
    for port in ports:
        found = port.summary()
        high = found['readsHigh_Pa']
        error = '' if high is None else f', a tap reads about {1e-3 * high:.{1 if high < 1e4 else 0}f} kPa high'
        lines.append(f'  {port.name}: {found["port"]} ({found["thread"]}) on the {port.passage}, a {port.bore:.2f} mm hole, '
                     f'{1e-6 * found["pressure_Pa"]:.2f} MPa and {found["temperature_K"]:.0f} K there{error}, '
                     f'least margin {found["leastMargin"]:+.2f}')
    short = [margin for port in ports for margin in port.margins if margin.value < 0.0]
    said = [*refused, *(f'{margin.label}: the margin of safety is {margin.value:.2f}' for margin in short)]
    return ports, lines or ['  Instrument ports: none'], '; '.join(said) + '.' if said else None
