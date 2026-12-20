# -- NOVA: Feed and Drain Lines -- #

'''

The line that carries the coolant to an inlet volute's throat, or away from an outlet's.

A ring scroll is fed at one place, its throat, where the flow splits and runs both ways round the
axis. The line joins it there, leaves the jacket and ends in the fitting the rest of the feed system
bolts, clamps or screws to.

**The joint.** Each way round the ring carries half the flow through a section of the throat's area, so
a line that holds the scroll's velocity has twice that area: its bore is sqrt(2) times the throat's. A
line wider than the scroll cannot end inside it, so its end is a ball of the line's own radius that
rests on the ring's inner line, the line the scroll's sections all stand on. It reaches no deeper
toward the jacket than the scroll does. A narrower line ends in the same ball centered in the scroll,
which is all inside the bore. The ball's far side is cut flat at `ballOpening` off the line's axis, so
the tube it starts has a section there rather than a point.

A bore within `grazingBand` of the scroll's own would graze it along both sides, where the two bores'
surfaces are tangent and a boolean has no clean edge to find. Such a line narrows to the band's edge
where it joins.

**The route.** The line leaves in the throat's meridional plane, leaned from the radial toward the
forward end by `lean`. It can turn once, through `turn` degrees on a centerline radius of `bendRadius`
bores, toward a direction set by `clocking` about the way it left: 0 turns it further toward the
forward end, 90 the way the angle about the axis grows. It then runs straight for `length` to the
fitting. The bend starts where the line's wall is clear of the scroll's.

A line that leaves radially is a horizontal hole in a part that prints on its end, and one wider than
the process prints unsupported will not print. Leaned to the overhang limit toward the build
direction it prints with nothing inside it, which is what `lean` takes where it is not given.

**The wall** holds the pressure at the least stress the volute's factor and the factors of safety allow,
with what a bend adds at its inner side (`structuralMargins.wallFor`), and is never thinner than the
volute's floor.

**The joint's wall.** The line opens a hole in the scroll as wide as itself, and what the pressure puts on
that opening the metal near it has to carry. So the line's wall is thicker where it joins, sized by the
area-pressure balance to the same stress (`structuralMargins.junctionWall`). It keeps that thickness
through the crotch and as far past the scroll as the balance counts it, sqrt((d + s) s), and tapers back
over `jointTaper` times the difference. Behind the ball, toward the jacket, it is the line's own. The
scroll's wall is left as it is.

**The fittings.** Their dimensions are data, `assets/lineFittings.json`, with the source of each:
- `grayloc`, a clamp connector's butt weld hub, from Grayloc's catalog;
- `flared`, the 37 degree flared-tube end of MS33656, the standard AS4395 replaced;
- `flange`, an ASME B16.5 welding neck flange with a raised face, class 900 or 1500;
- `stub`, a plain end to be welded.
NOVA draws each fitting's envelope and runs its back down to the line in a 45 degree cone. The seat
that seals a hub is not dimensioned in the catalog and a thread is not drawn: both are cut after the
build, from metal that is there. Each machined surface stands `printMachiningStock` outside its
finished place. A size that is not given is the smallest whose bore is at least the line's and whose
published rating is at least its pressure. **The ratings are for the steels their sources name, not
for the part's alloy.** They pick a size; they are not a margin on a printed one.

**The pressure.** The coolant pressure a configuration gives is the scroll's. The line loses

    dp = (K_joint + K_bend + f L / D) (rho u^2 / 2)

with f the Darcy factor of Swamee and Jain's form of Colebrook at the channels' roughness, K_bend the
smooth bend of Idelchik's Diagram 6-1 (`turnaround.returnBendLossCoefficient`) less its own friction,
and K_joint Hooper's two-constant form for a stub-in tee whose flow turns into the branch,

    K_joint = 1000 / Re + 1.0 (1 + 1 / D),    D in inches,

as NASA's GFSSP manual tabulates it (NASA/TM-2013-217492, Table 7). It is charged on the faster of the
line and the scroll. The static pressure at an inlet's fitting is the scroll's plus the loss and the
difference of the two velocity heads; at an outlet's the loss comes off instead.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**The loss is unvalidated.** Each coefficient is a published correlation for pipe fittings, and no
measurement of a line printed into a ring scroll was found. tests/testFeedLines.py holds the joint's
coefficient against a second published form: the junction model of Mynard and Valen-Sendstad, as given
in eq. 3 of arXiv:2402.15651, gives 1.24 velocity heads for a flow that splits both ways at an
unchanged speed, where Hooper's gives 1.0 plus the size term, 1.3 at a 75 mm bore and 1.6 at 45 mm. The
two agree to within the scatter of such coefficients, and Hooper's is the higher. Hooper's table does
not tell a dividing flow from a combining one. A cold flow of the printed joint would close the gap.

**The geometry is held to closed forms** in tests/testFeedLines.py: the route's length and end, the
ball's reach, the wall between the two surfaces, each fitting's volume of revolution, and both kernels on
a line joined to a ring.

**The strength** of the wall and the joint, and how far it can be trusted, is `structuralMargins`'.

Lengths are meters and the frame is NOVA's own, the axis on x with the exit toward +x, unless a name
says otherwise.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import warnings
from dataclasses import dataclass, field
from functools import lru_cache

# Third-party imports
import numpy as np

# Local imports
from . import units
from .errors import InvalidInputError, VoluteGenerationError, createErrorContext
from .regenThermal import swameeJainFriction
from .structuralMargins import junctionWall, wallFor
from .turnaround import returnBendLossCoefficient

__all__ = ['FITTINGNAMES', 'FeedLine', 'LINEFITTINGS', 'buildFeedLine', 'chooseFitting', 'fittingOutline', 'fittingSizes',
           'fittingSurface', 'jointLossCoefficient', 'lineBore', 'lineLoss', 'linesClear', 'route', 'tube']

# What a line can end in. 'off' draws no line
LINEFITTINGS = ('off', 'stub', 'grayloc', 'flared', 'flange')

# What each is called before its size, for a message or a table
FITTINGNAMES = {'stub': 'plain end', 'grayloc': 'Grayloc', 'flared': 'MS33656 size', 'flange': 'B16.5 flange'}

INCH = 0.0254                   # [m]
ballOpening = math.radians(35)  # [rad] off the line's axis where the ball's far side is cut flat
ballLift = 0.06                 # [-] of the scroll's radius, how far the ball's lowest point stands off the ring's inner line
grazingBand = 0.07              # [-] either side of the scroll's bore, the line bores that would graze it
velocityLimit = 0.3             # [-] Mach number past which the loss, taken at one density, stops holding
sectionPoints = 49              # [-] points round a drawn section, the last on the first
innerShare = 0.25               # [-] of the bore, the hole down a fitting's body, inside the bore that is cut through it
jointTaper = 3.0                # [-] length over depth of the taper from a thickened joint back to the line's wall

#----------------------------------------------------------------------#
# -- Fittings -- #
#----------------------------------------------------------------------#

@lru_cache(maxsize = 1)
def _catalog() -> dict:

    '''The fitting tables, as their sources print them.'''

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'assets', 'lineFittings.json')
    with open(path, encoding = 'utf-8') as handle:
        return json.load(handle)

def fittingSizes(kind: str) -> list:

    '''The sizes a kind of fitting comes in, as `inletLineSize` names them; none for a stub.'''

    return [] if kind in ('off', 'stub') else [row['size'] for row in _catalog()[kind]['sizes']]

def _rating(kind: str, row: dict) -> float:

    '''The working pressure a size's source gives it in its own steel [Pa], infinite where it gives none.'''

    if kind == 'grayloc':
        return row['ratingPsi'] * units.toSI(1.0, 'pressure', 'psi')
    return row['ratingBar'] * 1e5 if kind == 'flange' else math.inf

def _outerLimit(kind: str, row: dict) -> float:

    '''The widest line a size's back end takes [m]: a hub's neck, a thread's major diameter, a flange's neck.'''

    return INCH * row[{'grayloc': 'neckOD', 'flared': 'threadOD', 'flange': 'neckOD'}[kind]]

def chooseFitting(kind: str, size: str | None, bore: float, pressure: float, wall, side: str = 'line') -> dict | None:

    '''

    The size of fitting a line ends in.

    Parameters:
    -----------
    kind : str
        One of `LINEFITTINGS`.
    size : str | None
        A size of that kind (`fittingSizes`); None takes the smallest that fits.
    bore : float
        The bore the line asks for [m].
    pressure : float
        In the line [Pa].
    wall : callable
        The wall thickness [m] a line of a given bore [m] takes.
    side : str
        'inlet' or 'outlet', for messages.

    Returns:
    --------
    dict | None
        The size's row with 'bore_m', the bore the line then has, and 'rating_Pa'; None for a stub.

    Raises:
    -------
    InvalidInputError
        For a size the table does not hold, or where none fits.

    '''

    if kind == 'stub':
        return None
    table = _catalog()[kind]['sizes']

    def boreOf(row: dict) -> float:

        # A flange is bored to its line; a hub and a flared end have bores of their own
        return bore if kind == 'flange' else INCH * row['bore']

    def carries(row: dict) -> bool:

        return boreOf(row) + 2.0 * wall(boreOf(row)) <= _outerLimit(kind, row)

    if size is not None:
        wanted = ' '.join(str(size).split()).lower()
        row = next((row for row in table if row['size'].lower() == wanted), None)
        if row is None:
            near = [entry['size'] for entry in table if entry['size'].lower().split()[0] == wanted.split()[0]] \
                if wanted else []
            raise InvalidInputError(
                message = f'{side}LineSize names no {kind} fitting NOVA holds: {size!r}.',
                parameterName = f'{side}LineSize', value = size,
                validRange = ', '.join(near or [entry['size'] for entry in table]))
        if not carries(row):
            raise InvalidInputError(
                message = (f'The {side} line is {1e3*(boreOf(row) + 2.0*wall(boreOf(row))):.1f} mm across its wall at '
                           f'{1e-6*pressure:.1f} MPa, wider than the {1e3*_outerLimit(kind, row):.1f} mm back end of a '
                           f'{kind} {row["size"]}.'),
                parameterName = f'{side}LineSize', value = size, validRange = 'a larger size')
        if _rating(kind, row) < pressure:
            warnings.warn(f'The {side} line runs at {1e-6*pressure:.1f} MPa and its {kind} {row["size"]} is rated for '
                          f'{1e-6*_rating(kind, row):.1f} MPa in the steel its source gives.', stacklevel = 2)
    else:
        fits = [row for row in table if _rating(kind, row) >= pressure and boreOf(row) >= bore * (1.0 - 1e-9)
                and carries(row)]
        if not fits:
            widest = max(INCH * row.get('bore', row.get('neckOD', 0.0)) for row in table)
            raise InvalidInputError(
                message = (f'No {kind} fitting NOVA holds takes the {side} line: it needs a {1e3*bore:.1f} mm bore at '
                           f'{1e-6*pressure:.1f} MPa, and the widest it has is {1e3*widest:.1f} mm. A smaller '
                           f'{side}LineBore runs the line faster; another fitting goes wider.'),
                parameterName = f'{side}LineFitting', value = kind,
                validRange = ', '.join(name for name in LINEFITTINGS if name not in ('off', kind)))
        key = {'grayloc': 'lipOD', 'flared': 'threadOD', 'flange': 'OD'}[kind]
        row = min(fits, key = lambda entry: (entry[key], entry.get('bore', 0.0)))
    return {**row, 'kind': kind, 'bore_m': boreOf(row), 'rating_Pa': _rating(kind, row)}

def _shifted(points: np.ndarray, stock: np.ndarray) -> np.ndarray:

    '''

    An open polyline with each of its edges moved out along its own normal, rejoined where they meet.

    The outside is on the left of the way the points run. Edge k, from point k to the next, moves by
    stock[k]; the two end points move with their only edge.

    '''

    along = np.diff(points, axis = 0)
    along /= np.linalg.norm(along, axis = 1)[:, None]
    normal = np.column_stack([-along[:, 1], along[:, 0]])
    level = np.einsum('ij,ij->i', normal, points[:-1]) + stock
    moved = [points[0] + stock[0] * normal[0]]
    for k in range(1, len(along)):
        moved.append(np.linalg.solve(np.vstack([normal[k - 1], normal[k]]), [level[k - 1], level[k]]))
    moved.append(points[-1] + stock[-1] * normal[-1])
    return np.array(moved)

def fittingOutline(fitting: dict, bore: float, outerRadius: float, stock: float = 0.0) -> dict:

    '''

    A fitting's body as the part prints it: a closed outline to revolve about the line's end.

    Parameters:
    -----------
    fitting : dict
        From `chooseFitting`.
    bore : float
        The line's [m].
    outerRadius : float
        Of the line's wall [m].
    stock : float
        Metal outside each machined surface [m].

    Returns:
    --------
    dict
        'outline', (distance along the line, radius) points in loop order, each edge straight [m],
        distance 0 where the fitting's back cone leaves the line; 'length', from there to the finished
        face; 'printedLength', to the face as printed; 'solidTo', the farthest the line's own wall can
        run on inside the body; 'holes', a flange's bolt holes as dicts of 'radius', 'circle', 'count',
        'start' and 'stop', or None.

    '''

    table, kind = _catalog()[fitting['kind']], fitting['kind']
    inch = {key: INCH * value for key, value in fitting.items() if isinstance(value, float) and not key.endswith(('_m', '_Pa'))}
    wall, inner, holes = outerRadius - 0.5 * bore, innerShare * bore, None

    def cone(radius: float) -> list:

        # From half a wall under the line's surface, so the two surfaces cross rather than touch
        return [(-0.5 * wall, outerRadius - 0.5 * wall), (radius - outerRadius, radius)]

    if kind == 'grayloc':
        neck, lip = 0.5 * inch['neckOD'], 0.5 * inch['lipOD']
        rise = (lip - neck) * math.tan(math.radians(table['shoulderAngle']))
        length = max(inch['length'], neck - outerRadius + rise + inch['lip'] + wall)
        points = cone(neck) + [(length - inch['lip'] - rise, neck), (length - inch['lip'], lip), (length, lip), (length, inner)]
        machined = [0, 0, 1, 1, 1]
    elif kind == 'flared':
        thread, nose, seat = 0.5 * inch['threadOD'], 0.5 * inch['noseOD'], 0.5 * inch['seatOD']
        length = inch['threadLength'] + thread - outerRadius
        points = cone(thread) + [(length - inch['noseLength'] - (thread - nose), thread), (length - inch['noseLength'], nose),
                                 (length - (nose - seat) / math.tan(math.radians(table['seatHalfAngle'])), nose),
                                 (length, seat), (length, inner)]
        machined = [0, 1, 1, 1, 1, 1]
    else:
        neck, hub, rim, face = (0.5 * inch[key] for key in ('neckOD', 'hubOD', 'OD', 'raisedFaceOD'))
        raised = INCH * table['raisedFace']
        length = inch['length'] + raised + neck - outerRadius
        back = length - raised - inch['thickness']
        points = cone(neck) + [(back, hub), (back, rim), (length - raised, rim), (length - raised, face),
                               (length, face), (length, inner)]
        machined = [0, 0, 0, 0, 1, 0, 1]
        holes = {'radius': 0.5 * inch['holeDiameter'], 'circle': 0.5 * inch['boltCircle'], 'count': int(fitting['holes']),
                 'start': back - inch['thickness'] * 0.25, 'stop': length + stock + inch['thickness'] * 0.25}

    printed = _shifted(np.array(points), stock * np.array(machined, dtype = float))
    outline = np.vstack([printed, [(printed[0, 0], inner)]])
    return {'outline': outline, 'length': float(length), 'printedLength': float(printed[-1, 0]),
            'solidTo': float(0.5 * (points[1][0] + points[2][0])), 'holes': holes}

#----------------------------------------------------------------------#
# -- The route -- #
#----------------------------------------------------------------------#

def lineBore(throatArea: float, runs: int = 2) -> float:

    '''The bore that carries what `runs` sections of the throat's area do at the same velocity [m].'''

    return 2.0 * math.sqrt(runs * throatArea / math.pi)

@dataclass
class Route:

    '''

    A line's centerline: straight from the ball, round one bend, and straight to its end.

    Attributes:
    -----------
    ball : numpy.ndarray
        Center of the ball the line starts in [m].
    leave, arrive : numpy.ndarray
        Unit directions before and after the bend.
    side : numpy.ndarray
        Unit normal of the plane the bend lies in.
    rise : float
        Straight from the ball's center to the bend [m].
    turn : float
        The bend's angle [rad].
    bendRadius : float
        Of its centerline [m].
    run : float
        Straight from the bend to where the line meets its fitting, or its end [m].

    '''

    ball:       np.ndarray
    leave:      np.ndarray
    arrive:     np.ndarray
    side:       np.ndarray
    rise:       float
    turn:       float
    bendRadius: float
    run:        float

    @property
    def length(self) -> float:

        '''Along the centerline from the ball's center to the end [m].'''

        return self.rise + self.turn * self.bendRadius + self.run

    def at(self, distance) -> tuple:

        '''

        Points and unit tangents at distances along the centerline from the ball's center [m]; before
        it and past the end the line carries straight on.

        '''

        s = np.atleast_1d(np.asarray(distance, dtype = float))
        arc = self.turn * self.bendRadius
        angle = np.clip(s - self.rise, 0.0, arc) / self.bendRadius if arc > 0.0 else np.zeros_like(s)
        # Unit vector in the bend's plane, square to the way the line left, toward the way it turns
        toward = np.cross(self.side, self.leave)
        cosine, sine = np.cos(angle)[:, None], np.sin(angle)[:, None]
        tangent = cosine * self.leave + sine * toward
        points = (self.ball + np.minimum(s, self.rise)[:, None] * self.leave
                  + self.bendRadius * (sine * self.leave + (1.0 - cosine) * toward)
                  + np.maximum(s - self.rise - arc, 0.0)[:, None] * self.arrive)
        return points, tangent

def route(ball, radial, forward, lean: float, turn: float, clocking: float, rise: float, bendRadius: float,
          run: float) -> Route:

    '''

    A line's centerline from the way it leaves and the one turn it takes.

    Parameters:
    -----------
    ball : array_like
        Center of the ball it starts in [m].
    radial, forward : array_like
        Unit vectors away from the axis at the throat and toward the nozzle's forward end.
    lean : float
        Of the way it leaves, from radial toward forward [deg].
    turn : float
        [deg], 0 for a straight line.
    clocking : float
        Which way it turns, about the way it left [deg]: 0 further toward forward, 90 the way the
        angle about the nozzle's axis grows.
    rise, bendRadius, run : float
        As `Route` [m].

    '''

    radial, forward = np.asarray(radial, dtype = float), np.asarray(forward, dtype = float)
    angle, way, bend = (math.radians(value) for value in (lean, clocking, turn))
    leave = math.cos(angle) * radial + math.sin(angle) * forward
    further = math.cos(angle) * forward - math.sin(angle) * radial
    # The way the angle about +x grows, which is against the forward direction's own hand
    around = np.cross(radial, forward)
    toward = math.cos(way) * further + math.sin(way) * around
    arrive = math.cos(bend) * leave + math.sin(bend) * toward
    return Route(np.asarray(ball, dtype = float), leave, arrive / np.linalg.norm(arrive), np.cross(leave, toward), float(rise),
                 bend, float(bendRadius), float(run))

def tube(path: Route, radius: float, stop: float, jointRadius: float | None = None, start: float | None = None,
         count: int = sectionPoints, hold: float = 0.0, depth: float | None = None) -> tuple:

    '''

    The surface of a round line: the ball it starts in, its straights and its bend.

    Parameters:
    -----------
    path : Route
        The centerline.
    radius : float
        Of the surface [m].
    stop : float
        Distance along the centerline where it ends, in a flat section [m].
    jointRadius : float | None
        Of the ball and the line at it, where the joint is narrower or thicker than the line; it
        changes to `radius` between `hold` and the end of the rise. None keeps one radius.
    start : float | None
        How far behind the ball's center the surface starts, in a flat section [m]; None takes the
        ball's far side at `ballOpening`.
    count : int
        Points round the section, the last on the first.
    hold : float
        Distance along the centerline the joint's radius is kept to [m].
    depth : float | None
        How far the ball reaches behind its center [m], where it is not round; None takes the
        joint's radius.

    Returns:
    --------
    tuple
        (x, y, z) of shape (count, stations), the section on axis 0 [m].

    '''

    ball = radius if jointRadius is None else jointRadius
    depth = ball if depth is None else depth
    start = depth * math.cos(ballOpening) if start is None else start
    opening = math.acos(min(start / depth, 1.0))

    # Stations along the ball by angle, then along the line no farther apart than the sections before
    # them call for: a spline through stations whose spacing jumps rings where it jumps
    angles = np.linspace(opening, 0.5 * np.pi, 13)
    stations = list(-depth * np.cos(angles))
    stations[-1] = 0.0
    arc = path.turn * path.bendRadius
    marks = [mark for mark in ((path.rise, path.rise + arc) if arc > 0.0 else ()) if mark < stop - 1e-9] + [stop]
    for index, mark in enumerate(marks):
        bending = arc > 0.0 and index == 1
        while stations[-1] < mark - 1e-9:
            step = 1.45 * (stations[-1] - stations[-2])
            most = math.radians(6.0) * path.bendRadius if bending else 0.5 * radius
            if hold > 0.0 and stations[-1] < path.rise:
                # A held joint changes radius over a short stretch, which takes stations of its own
                most = min(most, (path.rise - hold) / 6.0)
            left = mark - stations[-1]
            step = min(step, most)
            stations.append(stations[-1] + left / max(1, math.ceil(left / step - 1e-9)) if left / step < 4.0
                            else stations[-1] + step)
        stations[-1] = mark
    s = np.array(stations)

    profile = np.where(s < 0.0, ball * np.sqrt(np.maximum(1.0 - (np.minimum(s, 0.0) / depth)**2, 0.0)), ball)
    if ball != radius:
        share = np.clip((s - hold) / (path.rise - hold), 0.0, 1.0)
        profile = np.where(s > 0.0, ball + (radius - ball) * share**2 * (3.0 - 2.0 * share), profile)

    points, tangents = path.at(s)
    across = np.cross(path.side, tangents)
    angle = np.linspace(0.0, 2.0 * np.pi, count)
    grid = (points[None] + profile[None, :, None] * (np.cos(angle)[:, None, None] * path.side[None, None]
                                                     + np.sin(angle)[:, None, None] * across[None]))
    grid[-1] = grid[0]
    return grid[..., 0], grid[..., 1], grid[..., 2]

def fittingSurface(outline: np.ndarray, origin, direction, count: int = 97) -> tuple:

    '''A fitting's outline revolved about a line's end, (x, y, z) of shape (points, count), both ways closed [m].'''

    origin, direction = np.asarray(origin, dtype = float), np.asarray(direction, dtype = float)
    across, up = _square(direction)
    loop, angle = np.vstack([outline, outline[:1]]), np.linspace(0.0, 2.0 * np.pi, count)
    grid = (origin + loop[:, :1, None] * direction
            + loop[:, 1:2, None] * (np.cos(angle)[None, :, None] * across + np.sin(angle)[None, :, None] * up))
    return grid[..., 0], grid[..., 1], grid[..., 2]

def _square(direction: np.ndarray) -> tuple:

    '''Two unit vectors square to a direction and to each other, the first as near the nozzle's axis as it can be.'''

    across = np.array([1.0, 0.0, 0.0]) - direction[0] * direction
    if np.linalg.norm(across) < 1e-6:
        across = np.array([0.0, 0.0, 1.0])
    across /= np.linalg.norm(across)
    return across, np.cross(direction, across)

#----------------------------------------------------------------------#
# -- The loss -- #
#----------------------------------------------------------------------#

def jointLossCoefficient(reynoldsNumber: float, bore: float) -> float:

    '''

    Velocity heads lost where the line meets the ring [-]: Hooper's two constants for a stub-in tee
    whose flow turns into the branch (NASA/TM-2013-217492, Table 7).

    '''

    return 1000.0 / reynoldsNumber + 1.0 * (1.0 + INCH / bore)

def lineLoss(massFlow: float, density: float, viscosity: float, bore: float, length: float, roughness: float,
             turn: float, bendRatio: float, scrollVelocity: float) -> dict:

    '''

    What a line costs the coolant.

    Parameters:
    -----------
    massFlow : float
        [kg/s].
    density, viscosity : float
        Of the coolant in the scroll [kg/m^3], [Pa s].
    bore, length, roughness : float
        Of the line, the length along its centerline [m].
    turn : float
        Its bend [deg].
    bendRatio : float
        Centerline radius over bore [-].
    scrollVelocity : float
        Of the coolant at the scroll's throat [m/s].

    Returns:
    --------
    dict
        'velocity' [m/s], 'head' [Pa], 'reynolds', 'friction' (the Darcy factor), the coefficients
        'joint', 'bend' and 'straight' [-], 'jointDrop', 'bendDrop', 'straightDrop' and 'drop', their
        sum [Pa].

    '''

    velocity = massFlow / (density * 0.25 * math.pi * bore**2)
    reynolds = density * velocity * bore / viscosity
    friction = float(swameeJainFriction(reynolds, roughness / bore))
    joint = jointLossCoefficient(reynolds, bore)
    # The diagram's bend carries its own friction, which the line's length already counts
    bend = 0.0 if turn == 0.0 else \
        returnBendLossCoefficient(bendRatio, reynolds, friction, turn) - friction * math.radians(turn) * bendRatio
    straight = friction * length / bore
    head = 0.5 * density * velocity**2
    jointDrop = joint * 0.5 * density * max(velocity, scrollVelocity)**2
    return {'velocity': velocity, 'head': head, 'reynolds': reynolds, 'friction': friction, 'joint': joint, 'bend': bend,
            'straight': straight, 'jointDrop': jointDrop, 'bendDrop': bend * head, 'straightDrop': straight * head,
            'drop': jointDrop + (bend + straight) * head}

#----------------------------------------------------------------------#
# -- One line -- #
#----------------------------------------------------------------------#

@dataclass
class FeedLine:

    '''

    One volute's line, sized and drawn.

    Attributes:
    -----------
    side : str
        'inlet' or 'outlet'.
    kind : str
        The fitting it ends in, one of `LINEFITTINGS`.
    fitting : dict | None
        Its size, from `chooseFitting`; None for a stub.
    bore, wallThickness : float
        Of the line [m].
    jointWall : float
        Of the line where it joins the scroll [m], never thinner than the line's own.
    scrollBore, scrollWall : float
        Of the scroll at the joint, the bore measured the way the line leaves [m].
    jointOffset : float
        From the scroll's axis to the ball's center, along the line [m].
    thickenedTo : float
        Distance along the centerline from the ball's center to where the line's own wall starts [m].
    path : Route
        Its centerline.
    length : float
        Along the centerline from the ball's center to the finished face [m].
    face, direction : numpy.ndarray
        Center of the finished face [m] and the way it looks, a unit vector.
    scrollPressure, pressure : float
        Static, in the scroll and at the fitting [Pa].
    wallPressure : float
        The pressure the wall and the joint are sized to, the scroll's and an inlet's loss on top of it [Pa].
    loss : dict
        From `lineLoss`.
    passage, shell : tuple
        (x, y, z) grids of the bore and the outside of the wall, the section on axis 0 [m]. The
        passage ends in the printed face.
    body : dict | None
        From `fittingOutline`; None for a stub.
    bodyOrigin : numpy.ndarray
        Where the body's outline has its distance 0 [m].
    clearance : float
        Least gap between the line past the scroll, with its fitting, and the nozzle [m].
    momentCapacity, weakestSection : float, str
        From `structuralMargins.lineMomentCapacity` [N m], None until the run works the margins out.

    '''

    side:           str
    kind:           str
    fitting:        dict | None
    bore:           float
    wallThickness:  float
    jointWall:      float
    scrollBore:     float
    scrollWall:     float
    jointOffset:    float
    thickenedTo:    float
    path:           Route
    length:         float
    face:           np.ndarray
    direction:      np.ndarray
    scrollPressure: float
    pressure:       float
    wallPressure:   float
    loss:           dict
    passage:        tuple
    shell:          tuple
    body:           dict | None
    bodyOrigin:     np.ndarray
    clearance:      float = field(default = math.inf)
    momentCapacity: float | None = None
    weakestSection: str | None = None

    @property
    def size(self) -> str | None:

        '''The fitting's size, as its source names it.'''

        return None if self.fitting is None else self.fitting['size']

    @property
    def ending(self) -> str:

        '''The fitting and its size in words.'''

        return FITTINGNAMES[self.kind] + (f' {self.size}' if self.size else '')

    @property
    def surface(self) -> tuple | None:

        '''The fitting's body as a surface, for a view or an STL; None for a stub.'''

        return None if self.body is None else fittingSurface(self.body['outline'], self.bodyOrigin, self.direction)

    def boltHoles(self, count: int = 25) -> list:

        '''

        A flange's bolt holes as (x, y, z) grids, the section on axis 0, each run on past both faces
        [m]. They straddle the plane through the nozzle's axis, as a flange's do a pipe's centerline.

        '''

        if self.body is None or self.body['holes'] is None:
            return []
        holes = self.body['holes']
        across, up = _square(self.direction)
        angle, along = np.linspace(0.0, 2.0 * np.pi, count), np.linspace(holes['start'], holes['stop'], 5)
        grids = []
        for k in range(holes['count']):
            place = 2.0 * np.pi * (k + 0.5) / holes['count']
            center = self.bodyOrigin + holes['circle'] * (math.cos(place) * across + math.sin(place) * up)
            grid = (center + along[None, :, None] * self.direction
                    + holes['radius'] * (np.cos(angle)[:, None, None] * across + np.sin(angle)[:, None, None] * up))
            grid[-1] = grid[0]
            grids.append((grid[..., 0], grid[..., 1], grid[..., 2]))
        return grids

    def summary(self) -> dict:

        '''The line in plain numbers, for a report.'''

        return {
            'fitting': self.kind, 'size': self.size, 'bore_mm': 1e3 * self.bore, 'wall_mm': 1e3 * self.wallThickness,
            'jointWall_mm': 1e3 * self.jointWall,
            'length_mm': 1e3 * self.length, 'velocity_mps': self.loss['velocity'], 'reynolds': self.loss['reynolds'],
            'drop_Pa': self.loss['drop'], 'scrollPressure_Pa': self.scrollPressure, 'pressure_Pa': self.pressure,
            'rating_Pa': None if self.fitting is None or math.isinf(self.fitting['rating_Pa']) else self.fitting['rating_Pa'],
            'face_mm': [1e3 * float(value) for value in self.face], 'direction': [float(value) for value in self.direction],
            'clearance_mm': None if math.isinf(self.clearance) else 1e3 * self.clearance}

def _gapToProfile(points: np.ndarray, axial: np.ndarray, radial: np.ndarray) -> float:

    '''Least radial gap between points and a profile over the axial range it covers [m], infinite where none lie over it.'''

    order = np.argsort(axial)
    under = np.interp(points[:, 0], np.asarray(axial)[order], np.asarray(radial)[order], left = np.nan, right = np.nan)
    gap = np.hypot(points[:, 1], points[:, 2]) - under
    return float(np.nanmin(gap)) if np.isfinite(gap).any() else math.inf

def buildFeedLine(side: str, *, fitting: str, size: str | None, bore: float | None, lean: float, turn: float,
                  clocking: float, length: float, bendRatio: float, throatCenter, throatNormal, throatRadius: float,
                  throatArea: float, scrollSection, scrollWall: float, scrollVelocity: float, runs: int,
                  massFlow: float, density: float, viscosity: float, soundSpeed: float | None, pressure: float,
                  allowable, minWall: float, roughness: float, stock: float, profile: tuple,
                  gasWall: tuple | None = None) -> FeedLine:

    '''

    Size, route and draw one volute's line.

    Parameters:
    -----------
    side : str
        'inlet' or 'outlet'.
    fitting, size, bore, lean, turn, clocking, length, bendRatio
        The configuration's `<side>LineFitting`, `LineSize`, `LineBore` [m], `LineLean` [deg],
        `LineTurn` [deg], `LineClocking` [deg] and `LineLength` [m], and `lineBendRadius` in bores.
    throatCenter, throatNormal : array_like
        Center of the scroll's section at the throat [m], and the unit vector its sections grow along
        from the ring's inner line.
    throatRadius, throatArea : float
        Of that section [m], [m^2].
    scrollSection : array_like
        Points round the outside of that section, a roof's apex included, shape (n, 3) [m].
    scrollWall : float
        Of the scroll there [m].
    scrollVelocity : float
        [m/s].
    runs : int
        Sections of that area the flow takes from the throat, 2 for a ring.
    massFlow, density, viscosity, soundSpeed : float
        The coolant's in the scroll, [kg/s], [kg/m^3], [Pa s], [m/s].
    pressure : float
        In the scroll [Pa].
    allowable : callable | float
        The stress the wall and the joint are sized to, or what gives it for a bore [m] [Pa].
    minWall, roughness, stock : float
        [m].
    profile : tuple
        (axial, radial) of the nozzle's outside [m].
    gasWall : tuple | None
        (axial, radial) of the gas side of its wall [m], which no metal of the line may reach.

    Raises:
    -------
    InvalidInputError
        For inputs no line can be drawn from.
    VoluteGenerationError
        Where the line or its fitting would run into the nozzle or its own scroll.

    '''

    radial = np.array([0.0, throatCenter[1], throatCenter[2]], dtype = float)
    radial /= np.linalg.norm(radial)
    forward = np.array([-1.0, 0.0, 0.0])
    sign = 1.0 if side == 'inlet' else -1.0

    def wall(diameter: float) -> float:

        try:
            return max(wallFor(pressure + extra, diameter, stressFor(diameter), bendRatio * diameter if turn else None), minWall)
        except ValueError as error:
            raise InvalidInputError(
                message = f'The {side} line cannot be made to hold its pressure: {error}. A gentler bend or a narrower bore would.',
                parameterName = f'{side}LineBore', value = diameter, validRange = 'a bore the alloy can hold') from error

    def stressFor(diameter: float) -> float:

        return float(allowable(diameter)) if callable(allowable) else float(allowable)

    # An inlet's fitting sees the line's loss on top of the scroll's pressure, which the wall and the
    # rating are held to. The loss hardly depends on them, so it is taken first and once
    asked = lineBore(throatArea, runs) if bore is None else float(bore)
    extra = 0.0
    guess = lineLoss(massFlow, density, viscosity, asked, length, roughness, turn, bendRatio, scrollVelocity)
    extra = max(sign * guess['drop'], 0.0)
    chosen = chooseFitting(fitting, size, asked, pressure + extra, wall, side)
    diameter = asked if chosen is None else chosen['bore_m']
    thickness = wall(diameter)
    radius, outer = 0.5 * diameter, 0.5 * diameter + thickness

    # -- The joint -- #
    ratio = radius / throatRadius
    joint = throatRadius * (1.0 - grazingBand) if abs(ratio - 1.0) < grazingBand else radius
    middle, leave = np.asarray(throatCenter, dtype = float), math.cos(math.radians(lean)) * radial + math.sin(math.radians(lean)) * forward
    center = middle
    if joint > throatRadius:
        center = center + (joint - throatRadius * (1.0 - ballLift)) * np.asarray(throatNormal, dtype = float)
    # How far the scroll's outside stands from its center, in any direction and the way the line leaves.
    # A drawn section's points can miss its farthest, which its own radius does not
    section = np.asarray(scrollSection, dtype = float) - middle
    scrollReach = float(np.linalg.norm(section, axis = 1).max())
    scrollTop = max(float((section @ leave).max()), throatRadius + scrollWall)
    scrollBore, offset = 2.0 * (scrollTop - scrollWall), float((center - middle) @ leave)
    # The crotch holds the pressure on the opening with the metal near it, so the line's wall is
    # thicker there, as far along as that metal counts, and tapers back to its own
    try:
        jointWall = junctionWall(pressure + extra, diameter, thickness, scrollBore, scrollWall, stressFor(diameter))
    except ValueError as error:
        raise InvalidInputError(
            message = f'The joint of the {side} line cannot be made to hold its pressure: {error}. A narrower bore would.',
            parameterName = f'{side}LineBore', value = diameter, validRange = 'a bore the alloy can hold') from error
    thickened = jointWall > thickness * (1.0 + 1e-6)
    hold = max(scrollTop - offset, 0.0) + math.sqrt((diameter + jointWall) * jointWall) if thickened else 0.0
    # The bend starts once the wall is clear of the scroll's outside and back to its own thickness
    rise = max(scrollReach + 0.25 * radius, hold + jointTaper * (jointWall - thickness) if thickened else 0.0)
    back = joint * math.cos(ballOpening)

    # -- The fitting, and where everything ends -- #
    body = None if chosen is None else fittingOutline(chosen, diameter, outer, stock)
    path = route(center, radial, forward, lean, turn, clocking, rise, bendRatio * diameter, length)
    end = path.length
    finished = end + (body['length'] if body else 0.0)
    printed = end + (body['printedLength'] if body else stock)
    passage = tube(path, radius, printed, joint, hold = hold)
    # Behind the ball the wall is the line's own, so a thicker joint reaches no farther toward the jacket there
    shell = tube(path, outer, end + body['solidTo'] if body else printed, joint + jointWall, back + thickness,
                 hold = hold, depth = joint + thickness)
    origin = path.at(end)[0][0]

    loss = lineLoss(massFlow, density, viscosity, diameter, finished, roughness, turn, bendRatio, scrollVelocity)
    scrollHead = 0.5 * density * scrollVelocity**2
    atFitting = pressure + scrollHead - loss['head'] + sign * loss['drop']
    if atFitting <= 0.0:
        raise InvalidInputError(
            message = (f'The {side} line loses {1e-6*loss["drop"]:.2f} MPa at {loss["velocity"]:.0f} m/s, all the pressure '
                       f'the scroll has. Give it a wider bore.'),
            parameterName = f'{side}LineBore', value = diameter, validRange = f'above {diameter:.4g} m')
    if soundSpeed is not None and loss['velocity'] > velocityLimit * soundSpeed:
        warnings.warn(f'The coolant runs at Mach {loss["velocity"]/soundSpeed:.2f} in the {side} line, past the '
                      f'{velocityLimit:g} its loss, taken at one density, holds to. Give it a wider bore.', stacklevel = 2)

    line = FeedLine(side = side, kind = fitting, fitting = chosen, bore = diameter, wallThickness = thickness,
                    jointWall = jointWall, scrollBore = scrollBore, scrollWall = scrollWall, jointOffset = offset,
                    thickenedTo = rise if thickened else max(scrollTop - offset, 0.0), path = path,
                    length = finished, face = path.at(finished)[0][0], direction = path.arrive, scrollPressure = pressure,
                    pressure = atFitting, wallPressure = pressure + extra, loss = loss, passage = passage, shell = shell,
                    body = body, bodyOrigin = origin)

    # -- Clearances -- #
    grid = np.stack(shell, axis = -1)
    inside = math.inf if gasWall is None else _gapToProfile(grid.reshape(-1, 3), *gasWall)
    if inside < 0.0:
        raise VoluteGenerationError(
            message = (f'The {side} line\'s joint, {1e3*jointWall:.1f} mm thick, reaches {abs(inside)*1e3:.1f} mm inside the '
                       f'gas-side wall. A narrower {side}LineBore joins the scroll farther from it.'),
            context = createErrorContext(gap = inside, bore = diameter, jointWall = jointWall),
            voluteType = side, failureMode = 'lineInsideGasWall')
    along = np.linalg.norm(np.diff(grid.mean(axis = 0), axis = 0), axis = 1)
    beyond = np.concatenate([[0.0], np.cumsum(along)]) > back + thickness + rise
    outside = [grid[:, beyond].reshape(-1, 3)]
    if body:
        outside.append(np.stack(line.surface, axis = -1).reshape(-1, 3))
    outside = np.concatenate(outside)
    line.clearance = _gapToProfile(outside, *profile)
    if line.clearance < 0.0:
        raise VoluteGenerationError(
            message = (f'The {side} line runs {abs(line.clearance)*1e3:.1f} mm into the nozzle. Turn it away, with '
                       f'{side}LineLean, {side}LineTurn and {side}LineClocking, or shorten it.'),
            context = createErrorContext(clearance = line.clearance, lean = lean, turn = turn, clocking = clocking),
            voluteType = side, failureMode = 'lineInsideNozzle')
    # The ring's centerline is a circle about the axis through the throat section's center
    ring = np.hypot(throatCenter[1], throatCenter[2])
    gap = float(np.hypot(np.hypot(outside[:, 1], outside[:, 2]) - ring, outside[:, 0] - throatCenter[0]).min()) - scrollReach
    if gap < 0.0:
        raise VoluteGenerationError(
            message = (f'The {side} line or its fitting runs {abs(gap)*1e3:.1f} mm into its own volute. Give it more length, '
                       f'{side}LineLength being {1e3*length:.0f} mm, or turn it another way.'),
            context = createErrorContext(gap = gap, length = length, turn = turn, clocking = clocking),
            voluteType = side, failureMode = 'lineInsideScroll')
    return line

def linesClear(first: FeedLine, second: FeedLine) -> float:

    '''

    Least gap between two lines with their fittings [m].

    Raises:
    -------
    VoluteGenerationError
        Where they meet.

    '''

    from scipy.spatial import cKDTree

    def outside(line: FeedLine) -> np.ndarray:

        parts = [np.stack(line.shell, axis = -1).reshape(-1, 3)]
        if line.body:
            parts.append(np.stack(line.surface, axis = -1).reshape(-1, 3))
        return np.concatenate(parts)

    def inside(points: np.ndarray, line: FeedLine) -> bool:

        # Within the wall of the other line, or within its fitting's widest radius
        s = np.linspace(0.0, line.length, 200)
        centers = line.path.at(s)[0]
        reach = np.full(len(s), 0.5 * line.bore + line.wallThickness)
        if line.body:
            reach[s > line.path.length] = float(line.body['outline'][:, 1].max())
        distance, index = cKDTree(centers).query(points)
        return bool(np.any(distance < reach[index]))

    a, b = outside(first), outside(second)
    if inside(a, second) or inside(b, first):
        raise VoluteGenerationError(
            message = 'The inlet and outlet lines run into each other. Turn one away, with its LineTurn and LineClocking.',
            context = createErrorContext(inletFace = first.face.tolist(), outletFace = second.face.tolist()),
            voluteType = 'both', failureMode = 'linesMeet')
    return float(cKDTree(a).query(b)[0].min())
