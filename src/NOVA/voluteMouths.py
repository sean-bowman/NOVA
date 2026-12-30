# -- NOVA: Volute Mouths -- #

'''

The strength of the jacket where its channels open into a volute.

At the mouth the shell ends. What is left to hold the jacket on one side of the scroll to the part on the other is the scroll's
own crown, the ribs between the channels as they climb, and the hot wall. The coolant's pressure on the open scroll pulls them
apart along the axis, with the pull the jacket carries there. Moving one side of the part along the axis stretches nothing round
it, so no hoop strength resists.

Each check is kinematic: a way for the part to come apart, the work its metal takes and the work the loads do as it moves. The
loads could grow by k, the first over the second, and the way that gives least is the one the part would go. The stress the
margins carry is S / k, on yield, and the same on ultimate with the ultimate strengths. Three ways are tried.

**Parting** (`leastSplit`). One side moves straight off the other on a surface that starts at the gas side, passes through the
metal and the scroll's bore, and leaves through the scroll's wall. Over one channel pitch, on a surface that rises dr and runs dx
along the axis through a width w of metal, the metal resists with

    dR = S w sqrt(dr^2 + dx^2 / 3),

its yield strength S in tension across the axis and S / sqrt(3) in shear along it, by von Mises. Where the surface passes through
coolant instead, the pressure p on the width opened pulls with p w dr. The jacket's own pull F joins that, so

    k = min(sum of dR / (F + sum of p w dr))

over every surface there is.

**Tearing** (`leastOpening`). The ribs tear apart from the scroll's bore down, most at the bore and not at all at some depth. The
free half of the climb swings about a hinge in what is left there, between the tear and the climb's outer face, and the scroll's wall
folds to follow it. This governs where the climb runs out radially under a scroll that is wide beside it.

**Spreading** (`leastOpening`). The ribs part up to the scroll's bore, as in the first way, and the scroll opens round them like a
clamp. This governs where the scroll is too thick to shear through and a flange or a thick climb keeps the ribs from tearing.

**The scroll's wall.** In the last two the wall is what holds, and the pressure has it in tension already. A wall t thick that turns
at a fold by theta and stretches there by e takes the work

    S w (t^2 theta / 4 + e^2 / theta)

as long as e is under t theta / 2. Pulled with N it stretches by N theta / (2 S w), and what is left to resist the fold is

    S w t^2 / 4 (1 - (N / (S w t))^2),

the plastic limit of a rectangle under both. The wall is held to that limit at 41 sections, wherever it folds, and to S round the axis
between them (`_Arch`). One state of the wall has to hold off every tear and every parted surface at once, since the part can do some
of each.

**The section.** It is read off the bodies the run draws: the jacket's outline with its shroud and its flange, the scroll's shell
and bore at each clocking, a port collar, and the passages of one pitch, whose width at each place is measured round the axis. So
a leaning channel, two channels a pitch and a rib between circles all count as drawn. Each is read on the curve both kernels draw
through its stations (`fusedPart.drawnPieces`, `fusedPart.drawnGrid`), which stands up to 0.5 mm off the straight lines between them
at the shipped engine's inlet. The fillets are left out, which errs to the safe side. Finer curves, cells, clockings, tears and
sections of the wall each move the examples' and the shipped engine's margins by 0.01 at the most.

**What holds the part.** Where the injector's or the extension's flange is drawn, its metal is in the section. Where none is, the
gas side is taken to run on as a neck, as whatever joins the part there would, and the scroll and the climb hang free of it. No
surface parts the neck.

**The pull.** The gas's push on the walls downstream, as in the ring's check (`structuralMargins.jacketStresses`). Forward of
the throat it pulls the jacket apart. Over the bell it presses the two sides together, and there it is counted as nothing,
since the coolant can be at pressure with no gas in the chamber.

**The strengths.** The hot wall at its metal's temperature over the cooled length, and everything else at the warmest of the
coolant and room temperature, where the part is proof tested. With a jacket of a second alloy (`bimetalJacket`) the metal under the
bond has the liner's strength, the metal over it the jacket's, and the bond itself what joints of the two have been measured to hold.
Past an end where the bond turns in behind a flange's neck all of it is the jacket's.

**What is left out:** heat, which is self-equilibrated and does not move a limit; the ribs splitting along the channels, which is
the ribs' check (`jacketRibs`); and the stress a sharp corner gathers, which matters to fatigue.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Cross-checked, not validated.** Finite elements took 28 slices of the fused part to collapse, round four scrolls of three
engines and with each way of holding them (`validation/partCut`). The check gives 0.75 to 0.98 of the load each collapses at, with
one strength for all the metal, and 0.80 to 0.98 where each scroll is weakest. Meshes finer at the mouth take up to 4 percent off the
solution's load.

What puts it under is mostly the ribs. As a rib parts it cannot draw in along the cut, so it resists up to 2 / sqrt(3) times the plain
tension counted here. The shear across the scroll's wall is not counted where it folds, which puts a thick wall's limit too high.

tests/testVoluteMouths.py holds parting to closed forms for a bar pulled, sheared and opened by pressure, the wall to those for a
clamped strip pulled, pushed and both at once, tearing and spreading to mechanisms worked out by hand for a round scroll whose folds can
stretch, and the widths to a circle's chords. No printed part taken to burst was found.

All units SI unless marked. Author: Sean Bowman

'''

# Standard library imports
import math
from dataclasses import dataclass, replace

# Third-party imports
import numpy as np
from scipy.optimize import linprog

# Local imports
from .bimetalJacket import bondTurns, interfaceCurve
from .materials import bondStrength
from .stepWriter import gridCloses
from .structuralMargins import Margin, pressureFactor, ringLoads, strengths, worst

__all__ = ['MouthSection', 'Split', 'checkVoluteMouths', 'leastOpening', 'leastSplit', 'mouthMargins', 'mouthSections', 'openedRound']

cellsThroughWall = 5        # [-] raster cells across the hot wall
finerBy = 3                 # [-] samples a cell takes each way of an outline
offTheGas = 0.4             # [-] of the hot wall's thickness, how far off the gas side a wall has begun to climb
neckThickness = 0.7         # [-] of the hot wall's thickness, the neck that holds a part with no flange drawn
clockings = 12              # [-] places round the scroll that are read
furthestShift = 5           # [-] columns a surface can run along the axis while it rises one row
coarseStep = 4              # [-] cells between the tears tried first
hingesTried = 12            # [-] places across a row a hinge is tried at first
sectionsTried = 41          # [-] sections of a scroll's wall that are held to its limit
chordsTaken = 8             # [-] straight lines the limit under tension and bending is taken as
drawnTo = 0.01              # [-] of a raster cell, how far the straight lines a body is read by may lie off its surface
atOnce = 500000             # [-] cells a passage's pieces are held against at a time

@dataclass(frozen = True)
class Split:

    '''

    The way a part comes apart for the least load.

    Attributes:
    -----------
    times : float
        What the loads could be multiplied by [-].
    load, resistance : float
        Over one pitch [N].
    path : numpy.ndarray
        (n, 2) axial and radial places [mm], in the export frame: a parting surface from the gas side out, as far as the bore where the
        scroll spreads, or a tear's hinge, foot and top.
    way : str
        'parting', 'tearing' or 'spreading'.
    folds : numpy.ndarray | None
        (n, 2) axial and radial places [mm] the scroll's wall folds at as it tears or spreads, from the side that moves round to the other.

    '''

    times:      float
    load:       float
    resistance: float
    path:       np.ndarray
    way:        str = 'parting'
    folds:      np.ndarray | None = None

@dataclass(frozen = True)
class MouthSection:

    '''

    The part round a scroll at one clocking, on a raster in the export frame.

    Attributes:
    -----------
    axial, radial : numpy.ndarray
        The cells' centers [mm].
    metal, opened : numpy.ndarray
        (axial, radial) widths round the axis in one pitch that are metal and that the coolant fills [mm].
    flange : numpy.ndarray
        (axial, radial) cells that only a flange's metal fills.
    gasSide : numpy.ndarray
        Which columns the hot wall still runs along the gas in, before it climbs to the scroll.
    starts : numpy.ndarray
        The row a split starts from in each column: the gas, or the outer face of a neck that runs on along it where the wall climbs.
    bore, shell : numpy.ndarray
        (n, 2) axial and radial places round the scroll's bore and the outside of its wall [mm].
    within : slice
        The columns the scroll's bore spans, with the jacket beside it, which a split can run through.
    clocking : float
        Of the scroll's section [deg].

    '''

    axial:    np.ndarray
    radial:   np.ndarray
    metal:    np.ndarray
    opened:   np.ndarray
    flange:   np.ndarray
    gasSide:  np.ndarray
    starts:   np.ndarray
    bore:     np.ndarray
    shell:    np.ndarray
    within:   slice
    clocking: float

#----------------------------------------------------------------------#
# -- The least split -- #
#----------------------------------------------------------------------#

class _Surfaces:

    '''

    Every surface of revolution that parts a section along its axis, read row by row from the gas side out.

    From each cell a surface goes on to one of the next row's, up to `furthestShift` columns to either side, or along its own row in
    shear.

    Parameters:
    -----------
    axial, radial, metal, opened, strength, pressure, pull, starts :
        As in `leastSplit`.

    '''

    def __init__(self, axial, radial, metal, opened, strength, pressure: float, pull, starts = 0):

        cell = float(radial[1] - radial[0])
        columns, rows = metal.shape
        cost = np.asarray(strength, dtype = float) * metal
        self.axial, self.radial, self.here = axial, radial, np.arange(columns)
        self.pushed = pressure * cell * 0.5 * (opened[:, :-1] + opened[:, 1:])
        shifts = np.arange(-furthestShift, furthestShift + 1)
        lengths = cell * np.sqrt(1.0 + shifts**2 / 3.0)
        source = self.here[None, :] - shifts[:, None]
        outside = (source < 0) | (source >= columns)
        self.source = source = np.clip(source, 0, columns - 1)
        self.pull, self.starts = (np.broadcast_to(np.asarray(values), (columns,)) for values in (pull, starts))
        # The metal's strength summed along each row, and from it the mean under each step, so no step passes over a thin wall
        summed = np.concatenate([np.zeros((1, rows)), np.cumsum(0.5 * (cost[1:] + cost[:-1]), axis = 0)])
        means = [cost if shift == 0 else np.abs(summed - summed[from_]) / abs(shift) for shift, from_ in zip(shifts, source)]
        self.steps = np.stack([0.5 * length * (mean[from_, :-1] + mean[:, 1:] if shift == 0 else mean[:, :-1] + mean[:, 1:])
                               for shift, from_, mean, length in zip(shifts, source, means, lengths)])
        self.steps[outside] = np.inf
        self.along = summed * cell / math.sqrt(3.0)

    def least(self, times: float, held: float = 0.0) -> tuple | None:

        '''

        The surface of least R - k L at a trial multiple k: its load L and resistance R [N], `held` counted in, and its way back.

        '''

        here, source, along, starts, pull = self.here, self.source, self.along, self.starts, self.pull
        columns, rows = along.shape
        least, load = np.where(starts == 0, held - times * pull, np.inf), pull.astype(float)
        cameFrom, ranAlong = np.empty((rows, columns), dtype = int), np.empty((rows, columns), dtype = int)
        cameFrom[0], ranAlong[0] = here, here
        for j in range(1, rows):
            tried = least[source] + self.steps[:, :, j - 1]
            pick = np.argmin(tried, axis = 0)
            came = source[pick, here]
            gained = 0.5 * (self.pushed[came, j - 1] + self.pushed[:, j - 1])
            least, load = tried[pick, here] - times * gained, load[came] + gained
            fresh = starts == j
            least[starts > j], came[fresh] = np.inf, here[fresh]
            least[fresh], load[fresh] = held - times * pull[fresh], pull[fresh]
            # Along the row either way, as a running least
            ran = here
            for turn in (slice(None), slice(None, None, -1)):
                shear = along[turn, j] if turn.step is None else along[-1, j] - along[turn, j]
                values = least[turn] - shear
                lowest = np.minimum.accumulate(values)
                start = np.maximum.accumulate(np.where(values <= lowest, here, 0))
                least = (lowest + shear)[turn]
                start = here[turn][start][turn]
                load, ran = load[start], ran[start]
            cameFrom[j], ranAlong[j] = came, ran
        end = int(np.argmin(least))
        if least[end] == np.inf:
            return None
        return float(load[end]), float(least[end] + times * load[end]), (end, cameFrom, ranAlong)

    def path(self, back: tuple) -> np.ndarray:

        '''The places one of `least`'s surfaces passes [mm], from where it starts.'''

        k, cameFrom, ranAlong = back
        path = []
        for j in range(len(self.radial) - 1, -1, -1):
            path.append((self.axial[k], self.radial[j]))
            if ranAlong[j, k] != k:
                k = ranAlong[j, k]
                path.append((self.axial[k], self.radial[j]))
            if self.starts[k] == j:
                break
            k = cameFrom[j, k]
        return np.array(path[::-1])

def leastSplit(axial, radial, metal, opened, strength, pressure: float, pull, starts = 0, under: float | None = None) -> Split | None:

    '''

    The surface of revolution that parts a section along its axis for the least load.

    For a trial multiple k the least of R - k L over every surface is found, R the resistance and L the load, and the next k is R / L
    there (Dinkelbach's method), until it stands still.

    Parameters:
    -----------
    axial, radial : numpy.ndarray
        The cells' centers [mm], evenly spaced and alike in both.
    metal, opened : numpy.ndarray
        (axial, radial) widths of metal and of what the pressure opens [mm].
    strength : numpy.ndarray or float
        The metal's in tension, one for all or (axial, radial) [MPa].
    pressure : float
        [MPa].
    pull : array-like or float
        The load that crosses besides the pressure's, by the column a surface starts in, one for all or at each [N]. None starts
        where it is -inf.
    starts : array-like or int
        The row a surface starts from, one for all or at each column. None passes under it.
    under : float | None
        The most the loads may be multiplied by for a surface to count [-].

    Returns:
    --------
    Split | None
        None where no surface goes under `under`, which one pass over the rows settles, or where none may start.

    '''

    surfaces = _Surfaces(axial, radial, metal, opened, strength, pressure, pull, starts)
    times, best = 10.0 if under is None else under, None
    for _ in range(30):
        found = surfaces.least(times)
        if best is None and (found is None or under is not None and found[1] >= times * found[0]):
            return None
        load, resistance, back = found
        if best is not None and abs(resistance / load - times) < 1e-6 * times:
            break
        times, best = resistance / load, found
    load, resistance, back = best
    return Split(times, load, resistance, surfaces.path(back))

def _fromEither(section: MouthSection, metal: np.ndarray, pull: np.ndarray) -> list:

    '''

    What a parting surface runs through from the gas side, and what one does from the neck's outer face.

    One from the gas side takes the jacket's pull with it. If it left the wall for the empty space under the scroll it would cut the
    neck, and coming back in it would take half the scroll off as well. Those are two ways for a part to come apart, and both at once
    give a multiple between the two, never the least. A surface from the neck finds the second. The first is not the mouth's to answer
    for, since the neck stands for metal that is not drawn. So that space is shut to a surface from the gas side.

    Returns:
    --------
    list
        Of the metal's widths [mm], the rows surfaces start from and the pull by column [N], for `leastSplit`.

    '''

    filled = section.metal + section.opened
    pitch = filled.max(axis = 0)
    space = (filled < 0.5 * pitch) & ~section.gasSide[:, None] & (section.radial < section.bore[:, 1].min())
    shut = np.where(space[:, :metal.shape[1]], 1e3 * pitch.max(), metal)
    return [(shut, np.where(section.gasSide, section.starts, 0), np.where(section.gasSide, pull, -np.inf)),
            (metal, section.starts, np.where(section.gasSide, -np.inf, pull))]

def _roundScroll(bore: np.ndarray, shell: np.ndarray, x: np.ndarray, r: np.ndarray, solid: np.ndarray) -> tuple:

    '''

    A scroll read from the bottom of its bore up the +x side and over the crown, at places no more than a cell apart.

    The outlines are drawn with few points, and a skirt's are far apart, so the wall is measured to the shell's edges and not to its
    points.

    Returns:
    --------
    tuple
        The bore's places [mm], the wall's thickness and its middle at each [mm], and whether nothing in `solid` stands against the
        wall's outer face there.

    '''

    cell = r[1] - r[0]
    middle = bore[np.argmax(bore[:, 1]), 0]
    edges = np.roll(bore, -1, axis = 0) - bore
    # An outline that ends where it starts has an edge of no length, which gets no places
    parts = np.ceil(np.linalg.norm(edges, axis = 1) / cell - 1e-6).astype(int)
    each = np.repeat(np.arange(len(bore)), parts)
    share = (np.arange(len(each)) - (np.cumsum(parts) - parts)[each]) / parts[each]
    bore = bore[each] + share[:, None] * edges[each]
    bore = np.roll(bore, -int(np.argmin(bore[:, 1])), axis = 0)
    if bore[len(bore) // 4, 0] < middle:
        bore = np.roll(bore[::-1], 1, axis = 0)
    # The nearest place on each of the shell's edges, and the nearest of those
    edges = np.roll(shell, -1, axis = 0) - shell
    share = np.sum((bore[:, None] - shell) * edges, axis = 2) / np.maximum(np.sum(edges**2, axis = 1), 1e-12)
    nearest = shell + np.clip(share, 0.0, 1.0)[..., None] * edges
    apart = np.linalg.norm(nearest - bore[:, None], axis = 2)
    on = np.argmin(apart, axis = 1)
    outside, wall = nearest[np.arange(len(bore)), on], apart[np.arange(len(bore)), on]
    out = bore + (outside - bore) * (1.0 + 1.5 * cell / wall)[:, None]
    i, j = np.searchsorted(x, out[:, 0]), np.searchsorted(r, out[:, 1])
    bare = (i == 0) | (i >= len(x)) | (j >= len(r)) | ~solid[np.minimum(i, len(x) - 1), np.minimum(j, len(r) - 1)]
    return bore, wall, 0.5 * (bore + outside), bare

def _cross(one: np.ndarray, other: np.ndarray) -> np.ndarray:

    return one[..., 0] * other[..., 1] - one[..., 1] * other[..., 0]

class _Arch:

    '''

    A stretch of a scroll's wall over one pitch, clamped at both ends, as an arch that yields.

    At a section the wall carries a force T and a moment M. With N the part of T along the wall, a wall t thick and w wide yields where

        |M| / (S w t^2 / 4) + (N / (S w t))^2 = 1,

    the plastic limit of a rectangle under both. Between sections the coolant's pressure pushes on the bore, and the stress round the
    axis, anywhere within -S and S, pulls the wall in or props it out. T and M at one end and the stress round the axis over each
    stretch settle the rest, so the most the loads can be multiplied by with every section within its limit is a linear program. The
    square is taken as `chordsTaken` chords, which err to the safe side.

    Parameters:
    -----------
    bore, wall, line : numpy.ndarray
        As `_roundScroll` gives them [mm].
    strength : float
        The wall's in tension [MPa].
    around : float
        One pitch [rad].
    pressure : float
        [MPa].

    '''

    def __init__(self, bore: np.ndarray, wall: np.ndarray, line: np.ndarray, strength: float, around: float, pressure: float):

        at = np.unique(np.linspace(0, len(line) - 1, sectionsTried).astype(int))
        self.line = places = line[at]
        self.count = count = len(at)
        # The pressure's force on each stretch and its moment about the first section, and the same of the stress round the axis
        middle, step = 0.5 * (bore[1:] + bore[:-1]), np.diff(bore, axis = 0)
        push = pressure * around * middle[:, 1:] * np.column_stack([step[:, 1], -step[:, 0]])
        middles, lengths = 0.5 * (line[1:] + line[:-1]), np.linalg.norm(np.diff(line, axis = 0), axis = 1)
        inward = -strength * around * lengths * 0.5 * (wall[1:] + wall[:-1])
        pushed, hooped = (np.vstack([np.zeros(3), np.cumsum(values, axis = 0)])[at] for values in (
            np.column_stack([push, _cross(middle - line[0], push)]),
            np.column_stack([np.zeros(len(inward)), inward, inward * (middles[:, 0] - line[0, 0])])))
        # T and its moment about the first section at each, by what they are at the first, the stretches' shares of S and the multiple
        beyond = np.zeros((count, 3, count + 3))
        beyond[:, [0, 1, 2], [0, 1, 2]] = 1.0
        for k, stretch in enumerate(np.diff(hooped, axis = 0)):
            beyond[k + 1:, :, 3 + k] -= stretch
        beyond[:, :, -1] -= pushed
        along = np.gradient(line, axis = 0)[at]
        along /= np.linalg.norm(along, axis = 1)[:, None]
        tension = np.einsum('ij,ijk->ik', along, beyond[:, :2])
        away = places - places[0]
        moment = beyond[:, 2] - away[:, :1] * beyond[:, 1] + away[:, 1:] * beyond[:, 0]
        width = around * places[:, 1]
        full, self.fold = strength * wall[at] * width, 0.25 * strength * wall[at]**2 * width
        chords = np.linspace(-1.0, 1.0, chordsTaken + 1)
        self.rows = np.concatenate([turn * moment / self.fold[:, None] + (low + high) * tension / full[:, None]
                                    for turn in (1.0, -1.0) for low, high in zip(chords[:-1], chords[1:])])
        self.limits = np.repeat(np.tile(1.0 + chords[:-1] * chords[1:], 2), count)
        # The solver is given numbers near one
        self.scale = np.array([full.max(), full.max(), self.fold.max()] + [1.0] * count)

    def most(self, against: np.ndarray, under: float) -> tuple:

        '''

        The most the loads can be multiplied by with the wall within its limit and each of some ways to come apart held off.

        Parameters:
        -----------
        against : numpy.ndarray
            (n, 5): what each way takes of the wall's force at its first section, of its moment there and of the multiple, and what the
            metal it parts resists with.
        under : float
            The most to try [-].

        Returns:
        --------
        tuple
            The multiple, the force and moment at the first section, how far each section turns and how much of each way there is, both
            as the part comes apart with the loads' work one.

        '''

        size = against[:, 4]
        ways = np.zeros((len(against), self.count + 3))
        ways[:, [0, 1, 2, -1]] = against[:, :4]
        gain = np.zeros(self.count + 3)
        gain[-1] = -1.0
        found = linprog(gain, A_ub = np.vstack([self.rows * self.scale, ways * self.scale / size[:, None]]),
                        b_ub = np.append(self.limits, np.ones(len(against))),
                        bounds = [(None, None)] * 3 + [(-1.0, 1.0)] * (self.count - 1) + [(0.0, under)], method = 'highs')
        if found.x is None:
            raise RuntimeError(f'The limit of a scroll\'s wall was not found: {found.message}')
        turned = -found.ineqlin.marginals[:len(self.rows)].reshape(2, chordsTaken, self.count).sum(axis = 1)
        shares = -found.ineqlin.marginals[len(self.rows):] / size
        return float(found.x[-1]), found.x[:3] * self.scale[:3], (turned[0] - turned[1]) / self.fold, shares

    def folds(self, turned: np.ndarray) -> np.ndarray:

        '''Where the wall folds [mm]: the middle of each run of sections that turn the same way.'''

        turning = np.sign(turned) * (np.abs(turned) > 0.02 * np.max(np.abs(turned)))
        found, last = [], 0.0
        for k in np.nonzero(turning)[0]:
            if turning[k] != last:
                found.append([])
            found[-1].append(k)
            last = turning[k]
        return np.array([np.average(self.line[run], axis = 0, weights = np.abs(turned[run])) for run in found])

class _Tears:

    '''

    The ribs under a scroll torn apart from its bore down, for each place a tear can start, depth and hinge.

    A tear runs radially from the bore's bottom to a row a height h below it, and opens in proportion to the height above that row, by
    one at the bore. The climb's free half turns by 1 / h about a hinge H in that row, between the tear and the climb's outer face, and
    the scroll's wall goes with it at its first bare section. The metal's work, the wall's aside, is

    - S w sqrt(u^2 + v^2 / 3) dr down the tear, u its opening and v what the hinge's place slides it by;
    - S w |x - x_H| / h dx across the row;
    - S A |x - x_H| / (r h) over the climb's free half, stretched round the axis.

    The pressure's is p w times the opening down the tear, p w (x_H - x) / h across the row, whose near side the coolant lifts, and that
    on the bore as far as the wall's first bare section. Tears are tried within a quarter of the bore's height of the scroll's middle.

    Parameters:
    -----------
    section : MouthSection
        With its free half toward +x.
    strength : numpy.ndarray
        (axial, radial) of the metal in tension [MPa].
    pressure : float
        [MPa].
    around : float
        One pitch [rad].
    solid : numpy.ndarray
        (axial, radial) cells that are filled by metal other than a flange's, or by coolant.
    corner, root : numpy.ndarray
        The bore's place at the wall's first bare section, and the wall's middle there [mm].

    '''

    def __init__(self, section: MouthSection, strength: np.ndarray, pressure: float, around: float, solid: np.ndarray, corner: np.ndarray,
                 root: np.ndarray):

        self.section, self.pressure, self.around, self.solid, self.corner, self.root = section, pressure, around, solid, corner, root
        self.cell = cell = section.radial[1] - section.radial[0]
        metal, opened, bore, r = section.metal, section.opened, section.bore, section.radial
        middle, top = bore[np.argmax(bore[:, 1])]
        lowest = float(bore[:, 1].min())
        pitch = (metal + opened).max(axis = 0)
        # Where a flange is one with the climb or the scroll, nothing above can swing
        beside = np.zeros_like(solid)
        beside[1:] |= solid[:-1]
        beside[:-1] |= solid[1:]
        beside[:, 1:] |= solid[:, :-1]
        beside[:, :-1] |= solid[:, 1:]
        joined = np.any(section.flange & beside, axis = 0)
        self.held = int(np.nonzero(joined)[0][-1]) if joined.any() else 0
        self.cost = np.where(section.flange, 0.0, strength * metal)
        # Down from halfway up the bore, the first row the coolant does not have the whole pitch of
        seat = int(np.searchsorted(r, 0.5 * (top + lowest)))
        self.bottoms = seat - 1 - np.argmax(opened[:, seat - 1::-1] < 0.98 * pitch[seat - 1::-1], axis = 1)
        # The metal's strength over the radius, summed up each column
        self.hoops = np.concatenate([np.zeros((metal.shape[0], 1)), np.cumsum(self.cost / r, axis = 1)], axis = 1)
        # What swings is all that lies past the tear, so the wall comes free of the climb past it too
        self.near = np.nonzero((np.abs(section.axial - middle) < 0.25 * (top - lowest)) & (section.axial < corner[0]))[0]
        self.known, self.table, self.step = set(), np.empty((0, 9)), coarseStep
        self.add([(c, low) for c in self.near[::self.step] for low in range(self.bottoms[c] - 1, 0, -self.step)], hingesTried)

    def add(self, places: list, hinges: int | None = None) -> None:

        '''Puts the tears at some columns and depths on the table, with every hinge in their rows or so many.'''

        new = []
        for c, low in places:
            if (c, low) not in self.known and self.near[0] <= c <= self.near[-1] and low > 0:
                self.known.add((c, low))
                entry = self._at(c, low, hinges)
                if entry is not None:
                    new.append(entry)
        if new:
            self.table = np.vstack([self.table, *new])

    def finer(self, chosen: np.ndarray) -> bool:

        '''Adds the tears between those tried about some of them. False where every cell has been.'''

        if self.step == 1:
            return False
        self.step //= 2
        reach = self.step * np.arange(-3, 4)
        self.add([(int(c) + i, int(low) + j) for c, low in chosen for i in reach for j in reach])
        return True

    def _at(self, c: int, low: int, hinges: int | None) -> np.ndarray | None:

        '''

        One column and depth's tears, a row for each hinge: what it takes of the wall's force and moment and of the multiple, what its
        metal resists with, the hinge [mm], and the column and row of its foot.

        '''

        x, r, cell, solid, starts, opened = (self.section.axial, self.section.radial, self.cell, self.solid, self.section.starts,
                                             self.section.opened)
        first = self.bottoms[c] + 1
        if not max(self.held, starts[c]) < low < first - 1 or not solid[c, low]:
            return None
        ends = np.nonzero(~solid[c:, low])[0]
        if not len(ends) or ends[0] < 2 or np.any(low <= starts[c:c + ends[0]]):
            return None
        row = np.arange(c, c + ends[0])
        place = x[row] if hinges is None else x[row[::max(len(row) // hinges, 1)]]
        base = r[first] - 0.5 * cell
        height = base - r[low]
        tear, away = (r[low:first] - r[low]) / height, x[row][None, :] - place[:, None]
        slid = (place - x[c]) / height
        resists = np.sqrt(tear[None, :]**2 + slid[:, None]**2 / 3.0) @ self.cost[c, low:first] * cell
        resists += np.abs(away) @ (self.cost[row, low] + (self.hoops[row, first] - self.hoops[row, low]) * cell) * cell / height
        load = self.pressure * (np.sum(opened[c, low:first] * tear) - away @ opened[row, low] / height) * cell
        reach = (self.corner[0] - place)**2 + (self.corner[1] - r[low])**2 - (x[c] - place)**2 - height**2
        load = load + 0.25 * self.pressure * self.around * reach / height * (base + self.corner[1])
        level = np.full(len(place), r[low])
        # The climb's half turns clockwise, so the wall beyond holds it back by the moment of its force about the hinge
        return np.column_stack([(self.root[1] - level) / height, (place - self.root[0]) / height, np.full(len(place), -1.0 / height), load,
                                resists, place, level, np.tile([c, low], (len(place), 1))])

    def path(self, tear: np.ndarray) -> np.ndarray:

        '''A tear's hinge, foot and top [mm].'''

        foot = self.section.axial[int(tear[7])]
        return np.array([tear[5:7], [foot, tear[6]], [foot, self.section.radial[self.bottoms[int(tear[7])] + 1] - 0.5 * self.cell]])

def _mirrored(section: MouthSection) -> MouthSection:

    '''A section read the other way along the axis.'''

    count = len(section.axial)
    return replace(section, axial = -section.axial[::-1], metal = section.metal[::-1], opened = section.opened[::-1],
                   flange = section.flange[::-1], gasSide = section.gasSide[::-1], starts = section.starts[::-1],
                   bore = section.bore * [-1.0, 1.0], shell = section.shell * [-1.0, 1.0],
                   within = slice(count - section.within.stop, count - section.within.start))

def leastOpening(section: MouthSection, strength: np.ndarray, pressure: float, pull, under: float | None = None,
                 ways: tuple = ('tearing', 'spreading'), scroll: float | None = None) -> Split | None:

    '''

    The mouth opened under a scroll whose wall bends, for the least load.

    The scroll's wall ties the two sides of the mouth together over the crown. One side can go in two ways: the climb's free half swings
    as the ribs tear (`_Tears`), or the whole side moves off along the axis as the ribs part from the gas side to the bore (`_Surfaces`,
    on a raster that ends there). It can do some of both at once. The wall holds it back by the force and moment at its first bare
    section, as far as its own limit under the pressure allows (`_Arch`).

    The loads can be multiplied by k as long as one state of the wall holds off every tear and every parted surface. The most is found
    with a few of them, then the ones that state does not hold off are added, until there are none. What the last program's multipliers
    weigh is the way the part goes.

    Parameters:
    -----------
    section : MouthSection
        Where the part comes apart.
    strength : numpy.ndarray
        (axial, radial) of the metal in tension [MPa].
    pressure : float
        [MPa].
    pull : array-like
        The load that crosses besides the pressure's, by the column a surface starts in [N].
    under : float | None
        The most the loads may be multiplied by for a way to count [-].
    ways : tuple
        Which of the two to try.
    scroll : float | None
        The scroll's wall in tension [MPa], None for the strongest metal in the section.

    Returns:
    --------
    Split | None
        None where nothing goes under `under`, where nothing is free to move, or where the pressure alone bursts the scroll's wall first,
        which its own margin is for (`structuralMargins.voluteMargins`). `way` is the one whose ribs do more of the work.

    '''

    free = ~section.gasSide
    turned = free.any() and section.axial[free].mean() < section.bore[np.argmax(section.bore[:, 1]), 0]
    pull = np.broadcast_to(np.asarray(pull, dtype = float), section.axial.shape)
    if turned:
        # Read with the free half toward +x
        section, strength, pull = _mirrored(section), strength[::-1], pull[::-1]
    x, r, metal, opened, part = section.axial, section.radial, section.metal, section.opened, section.within
    pitch = (metal + opened).max(axis = 0)
    around = float(pitch[-1] / r[-1]) if pitch[-1] > 0.0 else float(np.max(pitch / r))
    filled = metal + opened > 0.5 * pitch
    bore, wall, line, bare = _roundScroll(section.bore, section.shell, x, r, filled)
    crown, joined = int(np.argmax(bore[:, 1])), np.nonzero(~bare)[0]
    if not bare[crown] or not len(joined):
        return None
    # The stretch with nothing against its outer face, from the side that moves over the crown to the other. It can run on past the
    # bottom of the bore, where the outline is read from
    first = joined[joined < crown][-1] + 1 if joined[0] < crown else joined[-1] + 1 - len(bare)
    last = joined[joined > crown][0] if joined[-1] > crown else joined[0] + len(bare)
    if last - first < 3:
        return None
    stretch = np.arange(first, last) % len(bare)
    arch = _Arch(bore[stretch], wall[stretch], line[stretch], float(np.max(strength)) if scroll is None else scroll, around, pressure)
    tears, surfaces, moved = None, [], 0.0
    if 'tearing' in ways and free.any():
        tears = _Tears(section, strength, pressure, around, filled & ~section.flange, bore[stretch[0]], line[stretch[0]])
    if 'spreading' in ways:
        # The raster ends halfway up the bore, where a surface has to have come into it, and the wall that moves takes over from there
        seat = int(np.searchsorted(r, 0.5 * (bore[crown, 1] + bore[0, 1])))
        moved = 0.5 * pressure * around * (bore[stretch[0], 1]**2 - r[seat]**2)
        ribs = metal[:, :seat + 1].copy()
        inside = opened[part] > 0.98 * pitch
        ribs[part][~inside[:, seat], seat] = 1e3 * pitch[seat]
        surfaces = [_Surfaces(x[part], r[:seat + 1], width[part], opened[part, :seat + 1], strength[part, :seat + 1], pressure,
                              pulled[part] + moved, starts[part]) for width, starts, pulled in _fromEither(section, ribs, pull)]

    # A little over what counts, since a tear between those tried first can take less than they do
    most = 1e2 if under is None else 1.02 * under
    against, known = np.empty((0, 5)), []
    while True:
        times, state, turns, shares = arch.most(against, most)
        new = []
        if tears is not None and len(tears.table):
            table = tears.table
            short = (table[:, :4] @ np.append(state, times) - table[:, 4]) / table[:, 4]
            worst = int(np.argmax(short))
            if short[worst] > 1e-4:
                new.append((table[worst, :5], ('tearing', table[worst])))
        # A pass over the surfaces takes longest, so they wait until every tear is held off
        for one in [] if new else surfaces:
            # The wall holds a side that moves off by one back by its force along the axis
            found = one.least(times, -state[0])
            if found is not None and times * found[0] - found[1] > 1e-4 * (found[1] + state[0]):
                new.append((np.array([1.0, 0.0, 0.0, found[0], found[1] + state[0]]), ('spreading', (one, found[2]))))
        if new:
            against = np.vstack([against, *[row for row, _ in new]])
            known += [way for _, way in new]
            continue
        if tears is None or not len(tears.table):
            break
        # Finer about the tears that bear on the wall and the one that comes nearest to it
        chosen = [told for (way, told), share in zip(known, shares) if share > 0.0 and way == 'tearing'] + [table[worst]]
        if not tears.finer(np.array(chosen)[:, 7:9]):
            break
    if not shares.any() or under is not None and times >= under:
        return None

    # The one whose metal does more of the work is told of. The loads can work against the ribs alone and still pull through the wall
    work = shares * against[:, 4]
    way = max(('tearing', 'spreading'), key = lambda name: sum(done for done, (kind, _) in zip(work, known) if kind == name))
    told = max((entry for entry in zip(work, known) if entry[1][0] == way), key = lambda entry: entry[0])[1][1]
    if way == 'tearing':
        path = tears.path(told)
    else:
        path = told[0].path(told[1])
        # It is drawn as far as the bore
        half = 0.5 * (r[1] - r[0])
        column, row = np.searchsorted(x[part], path[:, 0] - half), np.searchsorted(r, path[:, 1] - half)
        path = path[:int(np.argmax(inside[column, row])) + 1]
    folds, back = arch.folds(turns), np.array([-1.0 if turned else 1.0, 1.0])
    # The loads' work over how far the ribs open
    load = 1.0 / float(shares.sum())
    return Split(times, load, times * load, path * back, way, folds * back)

#----------------------------------------------------------------------#
# -- The section -- #
#----------------------------------------------------------------------#

def _spans(tube: np.ndarray, axial: np.ndarray, radial: np.ndarray) -> tuple:

    '''

    Where a tube starts and stops round the axis at each cell of a raster [rad], NaN where it is not.

    Parameters:
    -----------
    tube : numpy.ndarray
        (m, n, 3) points [mm], round the section on axis 0 and along the tube on axis 1, each section closed on itself.

    Returns:
    --------
    tuple
        Two (axial, radial) arrays, against the angle of the tube's middle section, and that angle.

    '''

    x, y, z = np.moveaxis(tube, -1, 0)
    angle = np.arctan2(y, z)
    middle = float(np.angle(np.exp(1j * angle[:, tube.shape[1] // 2]).mean()))
    points = np.stack([x, np.hypot(y, z), np.angle(np.exp(1j * (angle - middle)))], axis = -1)
    if np.allclose(points[0], points[-1], atol = 1e-6):
        points = points[:-1]
    cell = radial[1] - radial[0]
    # Sections away from the raster are dropped
    reach = (points[..., 0].min(axis = 0) <= axial[-1] + cell) & (points[..., 0].max(axis = 0) >= axial[0] - cell)
    reach &= (points[..., 1].min(axis = 0) <= radial[-1] + cell)
    kept = np.nonzero(reach[:-1] | reach[1:])[0]
    shape = (len(axial), len(radial))
    low, high = np.full(shape, np.inf), np.full(shape, -np.inf)
    if not len(kept):
        return np.full(shape, np.nan), np.full(shape, np.nan), middle
    centers, beside = points.mean(axis = 0), np.roll(points, -1, axis = 0)
    count = len(points)
    a, b, a2, b2 = (values.reshape(-1, 3) for values in (points[:, kept], beside[:, kept], points[:, kept + 1], beside[:, kept + 1]))
    c, c2 = (np.broadcast_to(values[None], (count, len(kept), 3)).reshape(-1, 3) for values in (centers[kept], centers[kept + 1]))
    # Each stretch between two sections is a ring of prisms about its middle line, and each prism three tetrahedra
    corners = np.concatenate([np.stack(four, axis = 1) for four in ((c, a, b, b2), (c, a, a2, b2), (c, c2, a2, b2))])
    edges = corners[:, 1:] - corners[:, :1]
    size = np.linalg.det(edges)
    corners, edges = corners[np.abs(size) > 1e-12], edges[np.abs(size) > 1e-12]
    # A point's shares of the four corners, linear in its place
    slopes = np.linalg.inv(edges).transpose(0, 2, 1)
    slopes = np.concatenate([-slopes.sum(axis = 1, keepdims = True), slopes], axis = 1)
    first = [np.clip(np.ceil((corners[..., k].min(axis = 1) - line[0]) / cell).astype(int), 0, len(line))
             for k, line in ((0, axial), (1, radial))]
    last = [np.clip(np.floor((corners[..., k].max(axis = 1) - line[0]) / cell).astype(int), -1, len(line) - 1)
            for k, line in ((0, axial), (1, radial))]
    wide, tall = np.maximum(last[0] - first[0] + 1, 0), np.maximum(last[1] - first[1] + 1, 0)
    cells = wide * tall
    # Pieces that reach no cell are passed over, and the rest taken so many cells at a time
    some = np.nonzero(cells)[0]
    for block in np.split(some, np.nonzero(np.diff(np.cumsum(cells[some]) // atOnce))[0] + 1) if len(some) else ():
        each = np.repeat(block, cells[block])
        within = np.arange(len(each)) - np.repeat(np.cumsum(cells[block]) - cells[block], cells[block])
        i, j = first[0][each] + within // tall[each], first[1][each] + within % tall[each]
        share = (slopes[each, :, 0] * (axial[i] - corners[each, 0, 0])[:, None]
                 + slopes[each, :, 1] * (radial[j] - corners[each, 0, 1])[:, None])
        share[:, 0] += 1.0
        rise = slopes[each, :, 2]
        with np.errstate(divide = 'ignore', invalid = 'ignore'):
            bound = -share / rise
        starts = np.where(rise > 1e-12, bound, -np.inf).max(axis = 1)
        stops = np.where(rise < -1e-12, bound, np.inf).min(axis = 1)
        inside = (stops >= starts) & np.all((np.abs(rise) > 1e-12) | (share >= -1e-9), axis = 1)
        i, j, base = i[inside], j[inside], corners[each[inside], 0, 2]
        np.minimum.at(low, (i, j), base + starts[inside])
        np.maximum.at(high, (i, j), base + stops[inside])
    empty = low > high
    low[empty], high[empty] = np.nan, np.nan
    return low, high, middle

def openedRound(tubes: list, copies: int, axial: np.ndarray, radial: np.ndarray) -> np.ndarray:

    '''

    How much of one pitch round the axis a set of passages opens at each cell of a raster [rad].

    Parameters:
    -----------
    tubes : list
        Of (m, n, 3) grids [mm], one pitch's passages. Where two overlap they count once.
    copies : int
        Pitches round the axis.
    axial, radial : numpy.ndarray
        The cells' centers [mm], spaced evenly and alike.

    '''

    pitch = 2.0 * math.pi / copies
    starts, stops = [], []
    for tube in tubes:
        low, high, middle = _spans(tube, axial, radial)
        # Moved onto the pitch it stands in, and once to either side for what reaches over the ends
        whole = np.floor((0.5 * (low + high) + middle) / pitch) * pitch - middle
        for shift in (-pitch, 0.0, pitch):
            starts.append(np.clip(low - whole + shift, 0.0, pitch))
            stops.append(np.clip(high - whole + shift, 0.0, pitch))
    if not starts:
        return np.zeros((len(axial), len(radial)))
    starts, stops = np.nan_to_num(np.stack(starts), nan = pitch), np.nan_to_num(np.stack(stops), nan = pitch)
    order = np.argsort(starts, axis = 0)
    starts, stops = np.take_along_axis(starts, order, axis = 0), np.take_along_axis(stops, order, axis = 0)
    covered = np.concatenate([np.zeros((1, *starts.shape[1:])), np.maximum.accumulate(stops, axis = 0)[:-1]])
    return np.maximum(stops - np.maximum(starts, covered), 0.0).sum(axis = 0)

def _share(polygon: np.ndarray, axial: np.ndarray, radial: np.ndarray) -> np.ndarray:

    '''How much of each cell of a raster lies in a closed polygon [-].'''

    from .interfaceFlanges import _filled

    cell = radial[1] - radial[0]
    fine = _filled(polygon, np.array([axial[0], radial[0]]) - 0.5 * cell, (finerBy * len(axial), finerBy * len(radial)), cell / finerBy)
    return fine.reshape(len(axial), finerBy, len(radial), finerBy).mean(axis = (1, 3))

def _lowest(polygon: np.ndarray, low: float, high: float) -> float:

    '''The least radius of a closed polygon between two places along the axis, infinite where it has none there.'''

    start, stop = polygon, np.roll(polygon, -1, axis = 0)
    within = [start[(start[:, 0] >= low) & (start[:, 0] <= high), 1]]
    for place in (low, high):
        across = (start[:, 0] < place) != (stop[:, 0] < place)
        a, b = start[across], stop[across]
        within.append(a[:, 1] + (place - a[:, 0]) / (b[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))
    return float(np.concatenate(within).min(initial = np.inf))

def mouthSections(nozzle, side: str, count: int = clockings) -> list:

    '''

    The part round one of a run's volutes, at places spaced evenly round it.

    The raster runs the length of the scroll's shell, and one channel's depth farther where the jacket goes on.

    Parameters:
    -----------
    nozzle : Nozzle
        With its channels and that volute drawn.
    side : str
        'inlet' or 'outlet'.
    count : int
        Places [-].

    Returns:
    --------
    list
        Of `MouthSection`.

    '''

    from .exports import exportFrame, voluteArrays, voluteSectionDegree
    from .fusedPart import Swept, drawnGrid, drawnOutline, jacketSection, pitchPassages
    from .interfaceFlanges import ENDS, _GasLine, joinFlange

    hotWall = 1e3 * float(nozzle.hotWallThickness)
    cell = hotWall / cellsThroughWall

    def scroll(body: str) -> np.ndarray:

        '''A volute's bore or shell at the sections it was built by, (sections, points round each, 3), the first not repeated.'''

        name = f'{side.capitalize()}{body}'
        given = np.stack(exportFrame(*voluteArrays(nozzle, name)), axis = -1).transpose(1, 0, 2)
        ring = gridCloses(given, axis = 1, tolerance = 1e-3)
        drawn = drawnGrid(Swept(name, given, voluteSectionDegree(nozzle, side.capitalize()), ring = ring), None, drawnTo * cell, True)
        return drawn.transpose(1, 0, 2)

    bore, shell = scroll('Volute'), scroll('VoluteShell')
    jacket = -1e3 * np.asarray(nozzle.xRegenNozzleTrimmed, dtype = float)
    wall = 1e3 * np.asarray(nozzle.rRegenNozzleTrimmed, dtype = float)
    depth = 1e3 * float(np.max(nozzle.channelDepthTrimmed))
    _, joined, others = jacketSection(nozzle)
    bodies = [drawnOutline(outline, drawnTo * cell)
              for outline in (joined, others.get(f'{side}CollarOutline')) if outline is not None]
    flanged = joined
    for end, flange in (getattr(nozzle, 'interfaceFlanges', None) or {}).items():
        flanged = joinFlange(flanged, [(-1e3 * a, 1e3 * b) for a, b in flange.path], ENDS[end])
    circuit = getattr(nozzle, 'coolantCircuitSolution', None)
    copies = int(circuit.up.channelCount if circuit is not None else nozzle.nChannel)
    tubes = []
    for body in pitchPassages(nozzle):
        tube = drawnGrid(body, None, drawnTo * cell)
        if body.name == 'return bend':
            # A bend runs out along one channel and back along the next, so it is read as its two halves
            crest = body.grid[:-1, body.grid.shape[1] // 2].mean(axis = 0)
            half = int(np.argmin(np.linalg.norm(tube.mean(axis = 0) - crest, axis = 1)))
            tubes += [tube[:, :half + 1], tube[:, half:]]
        else:
            tubes.append(tube)
    found = []
    places = np.unique(np.linspace(0, len(bore), count + 1).astype(int)[:-1])

    def within(axial: np.ndarray) -> tuple:

        '''A bore's stretch of the axis, and one channel's depth more where the jacket goes on.'''

        low, high = float(axial.min()), float(axial.max())
        return (low if low < jacket.min() else max(low - depth, jacket.min()),
                high if high > jacket.max() else min(high + depth, jacket.max()))

    low, high = within(shell[..., 0])
    axial = np.arange(low, high, cell) + 0.5 * cell
    floor = min(_lowest(outline, low, high) for outline in bodies)
    top = float(np.hypot(shell[..., 1], shell[..., 2]).max())
    radial = np.arange(floor - 2.0 * cell, top + 2.0 * cell, cell) + 0.5 * cell
    opened = openedRound(tubes, copies, axial, radial)
    # Where the wall still runs along the gas side, by the jacket's lowest metal in each column
    gas = _GasLine.of(nozzle)(axial)
    solid = np.max([_share(outline, axial, radial) for outline in bodies], axis = 0)
    lowest = radial[np.argmax(solid > 0.5, axis = 1)]
    gasSide = np.any(solid > 0.5, axis = 1) & (np.abs(lowest - gas) < offTheGas * hotWall)
    starts = np.where(gasSide, 0, np.clip(np.searchsorted(radial, gas + neckThickness * hotWall), 0, len(radial) - 1))
    ring = np.zeros_like(solid)
    if flanged is not joined:
        ring = _share(drawnOutline(flanged, drawnTo * cell), axial, radial)
    pitch = 2.0 * math.pi / copies
    for k in places:
        rings = [np.column_stack([body[k, :, 0], np.hypot(body[k, :, 1], body[k, :, 2])]) for body in (bore, shell)]
        inside, wrapped = (_share(ring, axial, radial) for ring in rings)
        filled = np.maximum(np.maximum(solid, wrapped), ring)
        alone = (ring > 0.5) & (np.maximum(solid, wrapped) < 0.5)
        metal = np.minimum(filled, 1.0 - inside) * (pitch - opened) * radial
        wet = np.maximum(inside * pitch, np.minimum(filled, 1.0) * opened + inside * (pitch - opened)) * radial
        clocking = math.degrees(np.angle(np.exp(1j * np.arctan2(bore[k, :, 1], bore[k, :, 2])).mean()))
        columns = slice(*(int(np.searchsorted(axial, place)) for place in within(rings[0][:, 0])))
        found.append(MouthSection(axial, radial, metal, np.minimum(wet, pitch * radial), alone, gasSide, starts, *rings, columns, clocking))
    return found

#----------------------------------------------------------------------#
# -- The margins -- #
#----------------------------------------------------------------------#

def _outsideLiner(axial: np.ndarray, radial: np.ndarray, places: np.ndarray, bonded: np.ndarray, turns: list) -> np.ndarray:

    '''

    How far each cell of a section stands outside the liner [mm], negative in it. The liner ends where the bond turns in.

    Parameters:
    -----------
    axial, radial : numpy.ndarray
        The columns' and rows' places [mm], the first along the export frame's X.
    places, bonded : numpy.ndarray
        The bond's line [mm], its places rising.
    turns : list
        Of `bimetalJacket.bondTurns`.

    '''

    over = radial[None, :] - np.interp(axial, places, bonded)[:, None]
    for outward, stop in turns:
        over = np.maximum(over, outward * (axial - 1e3 * stop)[:, None])
    return over

def mouthMargins(nozzle, side: str, sections: list | None = None, strength: float | None = None) -> tuple | None:

    '''

    The margins against the jacket coming apart at one volute's mouth, at the clocking where they are least.

    Parameters:
    -----------
    nozzle : Nozzle
        With its jacket solved and its volutes drawn.
    side : str
        'inlet' or 'outlet'.
    sections : list | None
        The `MouthSection`s to read, in place of `clockings` round the scroll.
    strength : float | None
        On yield, one for all the metal in place of the alloy's at its temperatures [Pa], as a solution on one strength asks for.

    Returns:
    --------
    tuple | None
        Of `Margin`, on yield and, where the alloy has one on record, on ultimate, and the `Split` and `MouthSection` of each;
        None where that volute is not drawn or the jacket is not solved.

    '''

    from .fusedPart import drawnPieces

    loads = ringLoads(nozzle)
    if loads is None or getattr(nozzle, f'{side}Volute', None) is None or np.ndim(getattr(nozzle, 'xChannel', None)) != 2:
        return None
    pressure = float(nozzle.coolantInitialPressure if side == 'inlet' else nozzle.coolantExitPressure)
    circuit = getattr(nozzle, 'coolantCircuitSolution', None)
    copies = int(circuit.up.channelCount if circuit is not None else nozzle.nChannel)
    sections = sections or mouthSections(nozzle, side)
    # The stations run aft to forward in the export frame's sense, which the interpolation asks for
    order = np.argsort(-loads['axial'])
    stations = -1e3 * loads['axial'][order]
    push = 0.5 * (loads['gasPressure'][:-1] + loads['gasPressure'][1:]) * math.pi * np.diff(loads['gasRadius']**2)
    forward = loads['beyond'] + np.concatenate([np.cumsum(push[::-1])[::-1], [0.0]])
    cold = outer = strengths(loads['material'], loads['shellTemperature'])
    warm = [strengths(loads['material'], float(value)) for value in loads['hotWallTemperature'][order]]
    if strength is not None:
        cold, warm = (strength, None), [(strength, None)] * len(warm)
        outer = cold
    factors, bonded = loads['factors'], None
    if loads['shellMaterial'] and strength is None:
        outer = strengths(loads['shellMaterial'], loads['shellTemperature'])
        held = bondStrength(loads['material'], loads['shellMaterial'], loads['shellTemperature'])
        line = 1e3 * np.column_stack(interfaceCurve(nozzle, beyond = 0.1)).T * [[-1.0], [1.0]]
        # Drawn as the kernels divide the part: a curve over the stations and straight past them
        (place, over), = drawnPieces([tuple(line[:, 1:-1])])
        places, bonded = np.column_stack([line[:, 0], [place, over], line[:, -1]])
        rising = np.argsort(places)
        places, bonded, turns = places[rising], bonded[rising], bondTurns(nozzle)

    def least(k: int) -> tuple:

        '''The least way through any of the sections and the section it is in, on yield or on ultimate.'''

        best, place, load = None, None, 1e-6 * pressure
        for section in sections:
            # The hot wall is warm over the length the gas heats
            inner = np.interp(section.axial, stations, 1e3 * loads['gasRadius'][order]) + 1e3 * loads['hotWall']
            heated = (section.axial >= stations[0]) & (section.axial <= stations[-1])
            wall = np.interp(section.axial, stations, [entry[k] for entry in warm])
            field = 1e-6 * np.where(heated[:, None] & (section.radial[None, :] < inner[:, None]), wall[:, None], cold[k])
            if bonded is not None:
                over = _outsideLiner(section.axial, section.radial, places, bonded, turns)
                field = np.where(over > 0.0, 1e-6 * outer[k], field)
                if held is not None:
                    # The bond is the cell it runs through
                    field = np.where(np.abs(over) <= 0.5 * (section.radial[1] - section.radial[0]), 1e-6 * min(held[k], cold[k], outer[k]), field)
            pull = np.where(section.gasSide, np.maximum(-np.interp(section.axial, stations, forward[order]), 0.0) / copies, 0.0)
            part = section.within
            for metal, starts, pulled in _fromEither(section, section.metal, pull):
                apart = leastSplit(section.axial[part], section.radial, metal[part], section.opened[part], field[part], load,
                                   pulled[part], starts[part], None if best is None else best.times)
                if apart is not None:
                    best, place = apart, section
            opening = leastOpening(section, field, load, pull, None if best is None else best.times, scroll = 1e-6 * outer[k])
            if opening is not None:
                best, place = opening, section
        return best, place

    rows = [('yield', 0, factors.onYield)]
    if cold[1] is not None and outer[1] is not None and all(entry[1] is not None for entry in warm):
        rows.append(('ultimate', 1, max(pressureFactor(None, factors), factors.onUltimate)))
    body = 'inlet manifold' if side == 'inlet' and circuit is not None else f'{side} volute'
    margins, splits = [], []
    for mode, k, factor in rows:
        # The place is the yield margin's, whose strengths stand in nearly the same proportion
        split, section = least(k)
        sections = [section]
        margins.append(Margin(body, 'pull across the channels\' mouth', mode, outer[k] / split.times, outer[k], factor, 'mouthMargins'))
        splits.append((split, section))
    return margins, splits

def checkVoluteMouths(nozzle) -> tuple | None:

    '''

    The margins at the mouths of a run's volutes and the run's words on them.

    Returns:
    --------
    tuple | None
        The margins, a line to print and a warning or None; None where no volute is drawn.

    '''

    found = {side: entry[0] for side, entry in ((side, mouthMargins(nozzle, side)) for side in ('inlet', 'outlet')) if entry is not None}
    if not found:
        return None
    margins, warned = [margin for entry in found.values() for margin in entry], []
    for side, entry in found.items():
        margin = worst(entry)
        if margin.value < 0.0:
            ribs = 'ribMargin' if getattr(nozzle, 'ribSizing', None) == 'sized' else 'infillThickness'
            said, scroll = f'{margin.label}: the margin of safety is {margin.value:.2f}. Thicker ribs ({ribs})', 'a thicker scroll (voluteFOS)'
            if getattr(nozzle, f'{side}ShroudOutline', None) is None:
                warned.append(f'{said} and {scroll} raise it.')
                continue
            end, flange = ('extension', 'extensionFlange') if side == 'inlet' else ('injector', 'injectorFlange')
            free = '' if end in (getattr(nozzle, 'interfaceFlanges', None) or {}) else (
                f' With no flange drawn there, nothing holds the scroll but the jacket ({flange}).')
            warned.append(f'{said}, a thicker wall under the climb (climbWallThickness) and {scroll} raise it.{free}')
    least = worst(margins)
    return margins, f'  Channels\' mouths: least margin {least.value:+.2f} ({least.body}, {least.mode})', ' '.join(warned) or None
