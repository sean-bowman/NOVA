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

**Tearing** (`leastTear`). The ribs tear apart from the scroll's bore down, most at the bore and not at all at some depth. The free
half of the climb swings about a hinge in what is left there, between the tear and the climb's outer face. The scroll's wall folds
where it leaves the climb and again farther round, and the arc between the folds swings with it. This governs where the climb runs
out radially under a scroll that is wide beside it.

**Spreading** (`leastSpread`). The ribs part up to the scroll's bore, as in the first way, and the scroll opens round them like a
clamp: its wall folds in three places, and the two arcs between the folds turn as one side moves off the other. This governs where the
scroll is too thick to shear through and a flange or a thick climb keeps the ribs from tearing.

**The section.** It is read off the bodies the run draws: the jacket's outline with its shroud and its flange, the scroll's shell
and bore at each clocking, a port collar, and the passages of one pitch, whose width at each place is measured round the axis. So
a leaning channel, two channels a pitch and a rib between circles all count as drawn. The fillets are left out, which errs to the
safe side. The scroll is drawn with 40 points round it, so its outlines are read a raster cell at a time between them. Finer
cells, clockings, folds and channels each move the examples' and the shipped engine's least margins by 0.015 at the most.

**What holds the part.** Where the injector's or the extension's flange is drawn, its metal is in the section. Where none is, the
gas side is taken to run on as a neck, as whatever joins the part there would, and the scroll and the climb hang free of it. No
surface parts the neck.

**The pull.** The gas's push on the walls downstream, as in the ring's check (`structuralMargins.jacketStresses`). Forward of
the throat it pulls the jacket apart. Over the bell it presses the two sides together, and there it is counted as nothing,
since the coolant can be at pressure with no gas in the chamber.

**The strengths.** The hot wall at its metal's temperature over the cooled length, and everything else at the warmest of the
coolant and room temperature, where the part is proof tested.

**What is left out:** heat, which is self-equilibrated and does not move a limit; the ribs splitting along the channels, which is
the ribs' check (`jacketRibs`); and the stress a sharp corner gathers, which matters to fatigue.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Cross-checked, not validated.** Finite elements took 28 slices of the fused part to collapse, round four scrolls of three
engines and with each way of holding them (`validation/partCut`). The check gives 0.80 to 1.08 of the load each collapses at, with
one strength for all the metal. Where each scroll is weakest it gives 0.87 to 1.08 of it for a part that parts or tears, and 0.83 to
0.86 for one that spreads. Meshes finer at the mouth take up to 4 percent off the solution's load.

Two things pull it either way. Ribs that part cannot draw in along the cut, and so resist up to 2 / sqrt(3) times the plain tension
counted here. A scroll's wall carries the pressure's tension while it folds, which leaves less of it to resist the fold, and that is
not counted. The second wins on the shipped engine's outlet with no flange beside it, the only mouth the check puts too high, by 5 to
8 percent.

tests/testVoluteMouths.py holds parting to closed forms for a bar pulled, sheared and opened by pressure, tearing and spreading to
the same mechanisms worked out by hand for a round scroll, and the widths to a circle's chords. No printed part taken to burst was
found.

All units SI unless marked. Author: Sean Bowman

'''

# Standard library imports
import math
from dataclasses import dataclass
from itertools import combinations

# Third-party imports
import numpy as np

# Local imports
from .structuralMargins import Margin, pressureFactor, ringLoads, strengths, worst

__all__ = ['MouthSection', 'Split', 'checkVoluteMouths', 'leastSplit', 'leastSpread', 'leastTear', 'mouthMargins', 'mouthSections', 'openedRound']

cellsThroughWall = 5        # [-] raster cells across the hot wall
finerBy = 3                 # [-] samples a cell takes each way of an outline
offTheGas = 0.4             # [-] of the hot wall's thickness, how far off the gas side a wall has begun to climb
neckThickness = 0.7         # [-] of the hot wall's thickness, the neck that holds a part with no flange drawn
clockings = 12              # [-] places round the scroll that are read
furthestShift = 5           # [-] columns a surface can run along the axis while it rises one row
coarseStep = 4              # [-] cells between the tears tried first
hingesTried = 12            # [-] places across a row a hinge is tried at first
foldsTried = 26             # [-] places round a scroll its wall is tried folding at
passages = ('Channel', 'ChannelDown', 'ChannelSplitA', 'ChannelSplitB', 'ReturnBend', 'InletPort')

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
        scroll spreads, or a tear's hinge, foot and top and the scroll's two folds.
    way : str
        'parting', 'tearing' or 'spreading'.
    folds : numpy.ndarray | None
        (3, 2) axial and radial places [mm] a spreading scroll folds at.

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

def leastSplit(axial, radial, metal, opened, strength, pressure: float, pull, starts = 0, under: float | None = None,
               held: float = 0.0) -> Split | None:

    '''

    The surface of revolution that parts a section along its axis for the least load.

    Rows are taken from the gas side out. From each cell a surface goes on to one of the next row's, up to `furthestShift` columns
    to either side, or along its own row in shear. For a trial multiple k the least of R - k L is found row by row, R the
    resistance and L the load, and the next k is R / L there (Dinkelbach's method), until it stands still.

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
    held : float
        What resists whatever the surface, beside its metal [N].

    Returns:
    --------
    Split | None
        None where no surface goes under `under`, which one pass over the rows settles, or where none may start.

    '''

    cell = float(radial[1] - radial[0])
    columns, rows = metal.shape
    cost = np.asarray(strength, dtype = float) * metal
    pushed = pressure * cell * 0.5 * (opened[:, :-1] + opened[:, 1:])
    shifts = np.arange(-furthestShift, furthestShift + 1)
    lengths = cell * np.sqrt(1.0 + shifts**2 / 3.0)
    here = np.arange(columns)
    source = here[None, :] - shifts[:, None]
    outside = (source < 0) | (source >= columns)
    source = np.clip(source, 0, columns - 1)
    pull, starts = (np.broadcast_to(np.asarray(values), (columns,)) for values in (pull, starts))
    # The metal's strength summed along each row, and from it the mean under each step, so no step passes over a thin wall
    summed = np.concatenate([np.zeros((1, rows)), np.cumsum(0.5 * (cost[1:] + cost[:-1]), axis = 0)])
    means = [cost if shift == 0 else np.abs(summed - summed[from_]) / abs(shift) for shift, from_ in zip(shifts, source)]
    steps = np.stack([0.5 * length * (mean[from_, :-1] + mean[:, 1:] if shift == 0 else mean[:, :-1] + mean[:, 1:])
                      for shift, from_, mean, length in zip(shifts, source, means, lengths)])
    steps[outside] = np.inf
    along = summed * cell / math.sqrt(3.0)
    times, best = 10.0 if under is None else under, None
    for _ in range(30):
        least, load = np.where(starts == 0, held - times * pull, np.inf), pull.astype(float)
        cameFrom, ranAlong = np.empty((rows, columns), dtype = int), np.empty((rows, columns), dtype = int)
        cameFrom[0], ranAlong[0] = here, here
        for j in range(1, rows):
            tried = least[source] + steps[:, :, j - 1]
            pick = np.argmin(tried, axis = 0)
            came = source[pick, here]
            gained = 0.5 * (pushed[came, j - 1] + pushed[:, j - 1])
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
        if best is None and (least[end] == np.inf or under is not None and least[end] >= 0.0):
            return None
        resistance = float(least[end] + times * load[end])
        found = resistance / float(load[end])
        if best is not None and abs(found - times) < 1e-6 * times:
            break
        times, best = found, (float(load[end]), resistance, end, cameFrom, ranAlong)
    load, resistance, k, cameFrom, ranAlong = best
    path = []
    for j in range(rows - 1, -1, -1):
        path.append((axial[k], radial[j]))
        if ranAlong[j, k] != k:
            k = ranAlong[j, k]
            path.append((axial[k], radial[j]))
        if starts[k] == j:
            break
        k = cameFrom[j, k]
    return Split(times, load, resistance, np.array(path[::-1]))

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

def leastTear(section: MouthSection, strength: np.ndarray, pressure: float) -> Split | None:

    '''

    The ribs under a scroll torn apart from its bore down, for the least load.

    The tear runs radially from the bore's bottom to a row a height h below it, and opens in proportion to the height above that
    row, by one at the bore. The climb's free half turns by 1 / h about a hinge H in that row, between the tear and the climb's
    outer face. The scroll's wall folds at J, where it leaves the climb, and at Q farther round. The arc between turns about Q, by
    |JH| / |QJ| for each unit the climb's half turns by. J moves square to both HJ and JQ, so Q is where the line from H through J
    meets the wall again. The metal's work is

    - S w sqrt(u^2 + v^2 / 3) dr down the tear, u its opening and v what the hinge's place slides it by;
    - S w |x - x_H| / h dx across the row;
    - S A |x - x_H| / (r h) over the climb's free half, stretched round the axis, and the same over the arc about Q;
    - S t^2 / 4 in the scroll's wall t for each unit it folds by.

    The pressure's work is p w times the opening down the tear, p w (x_H - x) / h across the row, whose near side the coolant lifts,
    and that on the bore as far as Q. Tears are tried within a quarter of the bore's height of the scroll's middle.

    Parameters:
    -----------
    section : MouthSection
        Where the part comes apart.
    strength : numpy.ndarray
        (axial, radial) of the metal in tension [MPa].
    pressure : float
        [MPa].

    Returns:
    --------
    Split | None
        None where there is no free half to swing: the wall runs on along the gas, or a flange's metal is one with the climb.

    '''

    x, r, starts, free = section.axial, section.radial, section.starts, ~section.gasSide
    metal, opened, flange, bore, shell = section.metal, section.opened, section.flange, section.bore, section.shell
    if not free.any():
        return None
    middle, top = bore[np.argmax(bore[:, 1])]
    turned = x[free].mean() < middle
    if turned:
        # Read with the free half toward +x
        x, metal, opened, flange, strength = -x[::-1], metal[::-1], opened[::-1], flange[::-1], strength[::-1]
        starts, middle, bore, shell = starts[::-1], -middle, bore * [-1.0, 1.0], shell * [-1.0, 1.0]
    cell = r[1] - r[0]
    pitch = (metal + opened).max(axis = 0)
    around = float(pitch[-1] / r[-1]) if pitch[-1] > 0.0 else float(np.max(pitch / r))
    solid = (metal + opened > 0.5 * pitch) & ~flange
    # Where a flange is one with the climb or the scroll, nothing above can swing
    beside = np.zeros_like(solid)
    beside[1:] |= solid[:-1]
    beside[:-1] |= solid[1:]
    beside[:, 1:] |= solid[:, :-1]
    beside[:, :-1] |= solid[:, 1:]
    joined = np.any(flange & beside, axis = 0)
    held = int(np.nonzero(joined)[0][-1]) if joined.any() else 0
    cost, cold = np.where(flange, 0.0, strength * metal), float(np.max(strength))

    bore, wall, line, bare = _roundScroll(bore, shell, x, r, solid)
    # The corner is the first place whose wall has nothing against its outer face
    corner = int(np.argmax(bare & (bore[:, 0] > middle)))
    if not bare[corner] or line[corner, 0] <= middle:
        return None
    arc, J = line[corner:3 * len(line) // 4], line[corner]
    middles, lengths = 0.5 * (arc[1:] + arc[:-1]), np.linalg.norm(np.diff(arc, axis = 0), axis = 1)
    sheet = cold * around * lengths * 0.5 * (wall[corner:][1:len(arc)] + wall[corner:][:len(arc) - 1])
    bend = (cold * around * wall**2 / 4.0)[corner:]
    # What the arc's stretching and the pressure on it come to with the wall folded at each place, as sums from the corner on
    stretch = np.append(0.0, np.diagonal(np.cumsum(sheet[:, None] * np.abs(middles[:, :1] - arc[None, 1:, 0]), axis = 0)))
    wetted = bore[corner:3 * len(line) // 4]
    steps = 0.5 * (wetted[1:, 1:] + wetted[:-1, 1:]) * np.diff(np.column_stack([wetted, np.sum(wetted**2, axis = 1)]), axis = 0)
    swept = np.vstack([np.zeros(3), np.cumsum(steps, axis = 0)])

    # Down from halfway up the bore, the first row the coolant does not have the whole pitch of
    seat = int(np.searchsorted(r, 0.5 * (top + bore[0, 1])))
    bottoms = seat - 1 - np.argmax(opened[:, seat - 1::-1] < 0.98 * pitch[seat - 1::-1], axis = 1)
    # The metal's strength over the radius, summed up each column
    hoops = np.concatenate([np.zeros((len(x), 1)), np.cumsum(cost / r, axis = 1)], axis = 1)

    def tried(c: int, low: int, fine: bool) -> tuple:

        '''The least load for one column of the tear and one depth, over the hinges in that row.'''

        nothing = (np.inf, 0.0, 0.0, None)
        first = bottoms[c] + 1
        if not max(held, starts[c]) < low < first - 1 or not solid[c, low]:
            return nothing
        ends = np.nonzero(~solid[c:, low])[0]
        if not len(ends) or ends[0] < 2 or np.any(low <= starts[c:c + ends[0]]):
            return nothing
        row = np.arange(c, c + ends[0])
        place = x[row] if fine else x[row[::max(len(row) // hingesTried, 1)]]
        base = r[first] - 0.5 * cell
        height = base - r[low]
        hinge = np.column_stack([place, np.full(len(place), r[low])])
        tear, away = (r[low:first] - r[low]) / height, x[row][None, :] - place[:, None]
        slid = (place - x[c]) / height
        resists = np.sqrt(tear[None, :]**2 + slid[:, None]**2 / 3.0) @ cost[c, low:first] * cell
        resists += np.abs(away) @ (cost[row, low] + (hoops[row, first] - hoops[row, low]) * cell) * cell / height
        load = pressure * (np.sum(opened[c, low:first] * tear) - away @ opened[row, low] / height) * cell
        # The line from each hinge through the corner, and where it meets the wall again
        along, each = J - hinge, np.arange(len(place))
        side = along[:, :1] * (arc[None, :, 1] - J[1]) - along[:, 1:] * (arc[None, :, 0] - J[0])
        past = side[:, 1:] > 0.0
        k = np.argmax(past, axis = 1) + 1
        meets = past.any(axis = 1) & (k > 1)
        before, after = side[each, k - 1], side[each, k]
        share = np.clip(before / np.minimum(before - after, -1e-12), 0.0, 1.0)

        def there(values: np.ndarray) -> np.ndarray:

            '''What is known at the arc's places, where the wall folds.'''

            return (values[k - 1].T + share * (values[k] - values[k - 1]).T).T

        fold = there(arc)
        swing = np.linalg.norm(along, axis = 1) / np.maximum(np.linalg.norm(fold - J, axis = 1), cell) / height
        resists += swing * there(stretch) + bend[0] * J[1] * (swing + 1.0 / height) + there(bend) * fold[:, 1] * swing
        # The pressure on the bore: on the climb's half as far as the corner, and on the arc
        toFold = there(swept)
        onArc = (2.0 * np.sum(fold * toFold[:, :2], axis = 1) - toFold[:, 2]) * swing
        onClimb = (np.sum((wetted[0] - hinge)**2, axis = 1) - (x[c] - place)**2 - height**2) / height * 0.5 * (base + wetted[0, 1])
        load = load + pressure * around * 0.5 * (onArc + onClimb)
        times = np.where(meets & (load > 0.0), resists / np.maximum(load, 1e-12), np.inf)
        q = int(np.argmin(times))
        return float(times[q]), float(load[q]), float(resists[q]), np.array([hinge[q], [x[c], r[low]], [x[c], base], fold[q], J])

    # Every few cells first, and then cell by cell about the least of them
    near = np.nonzero(np.abs(x - middle) < 0.25 * (top - bore[0, 1]))[0]
    step = coarseStep
    found = {(c, low): tried(c, low, False) for c in near[::step] for low in range(bottoms[c] - 1, 0, -step)}
    if not found or not np.isfinite(min(entry[0] for entry in found.values())):
        return None
    at = min(found, key = lambda key: found[key][0])
    found = {at: tried(*at, True)}
    while step > 0:
        for c in (at[0] - step, at[0], at[0] + step):
            for low in (at[1] - step, at[1], at[1] + step):
                if (c, low) not in found and near[0] <= c <= near[-1] and low > 0:
                    found[c, low] = tried(c, low, True)
        least = min(found, key = lambda key: found[key][0])
        step, at = step // 2 if least == at else step, least
    best = found[at]
    times, load, resistance, path = best
    return Split(times, load, resistance, path * [-1.0, 1.0] if turned else path, 'tearing')

def leastSpread(section: MouthSection, strength: np.ndarray, pressure: float, pull, under: float | None = None) -> Split | None:

    '''

    The ribs parted from the gas side to a scroll's bore while the scroll opens round them, for the least load.

    One side of the mouth moves off the other along the axis by one. The scroll's wall goes with each side as far as a fold, A on the
    side that moves and B on the other, and folds once more at Q between them. The arc from A to Q turns by a and the one from Q to B by
    b. Q is on both, which settles them:

        (1, 0) + a x (Q - A) = b x (Q - B).

    The metal's work is that of `leastSplit` on the surface up to the bore, and in the scroll's wall t

    - S t^2 / 4 for each unit it folds by, |a| at A, |a - b| at Q and |b| at B;
    - S t |v| / r over the arcs, stretched round the axis by the radial speed v.

    The pressure's work is that on the surface, on the bore's wall as far as A, and on the two arcs. The surface and the folds do not
    bear on each other but through the multiple k both make up, so for a trial k the folds of least R - k L are found first, and then
    the surface beside them.

    Parameters:
    -----------
    section : MouthSection
        Where the part comes apart.
    strength : numpy.ndarray
        (axial, radial) of the metal in tension [MPa].
    pressure : float
        [MPa].
    pull : numpy.ndarray
        The load that crosses besides the pressure's, by the column a surface starts in [N].
    under : float | None
        The most the loads may be multiplied by for a way to count [-].

    Returns:
    --------
    Split | None
        None where nothing goes under `under`, or where the scroll's crown is not free to fold.

    '''

    x, r, part, metal, opened = section.axial, section.radial, section.within, section.metal, section.opened
    cell, pitch = r[1] - r[0], (metal + opened).max(axis = 0)
    around = float(pitch[-1] / r[-1]) if pitch[-1] > 0.0 else float(np.max(pitch / r))
    bore, wall, line, bare = _roundScroll(section.bore, section.shell, x, r, metal + opened > 0.5 * pitch)
    # The arc with nothing against its outer face, from the side that moves over the crown to the other
    crown, lowest = int(np.argmax(bore[:, 1])), float(bore[0, 1])
    if not bare[crown]:
        return None
    first = crown + 1 - int(np.argmin(np.append(bare[crown::-1], False)))
    last = crown + int(np.argmin(np.append(bare[crown:], False)))
    seat = int(np.searchsorted(r, 0.5 * (bore[crown, 1] + lowest)))
    bore, wall, line = bore[first:last], wall[first:last], line[first:last]
    places = np.unique(np.linspace(0, len(line) - 1, foldsTried).astype(int))
    if len(places) < 3:
        return None
    a, q, b = np.array(list(combinations(places, 3))).T
    (xA, rA), (xB, rB) = (line[q] - line[a]).T, (line[q] - line[b]).T
    turns = xB * rA - xA * rB
    # Folds in one line lock
    a, q, b, xA, xB, turns = (values[turns > 1e-6] for values in (a, q, b, xA, xB, turns))
    turnA, turnB = xB / turns, xA / turns
    cold = float(np.max(strength))
    bend = cold * around * wall**2 / 4.0 * line[:, 1]
    sheet = cold * around * np.linalg.norm(np.diff(line, axis = 0), axis = 1) * 0.5 * (wall[1:] + wall[:-1])
    # An arc's stretching as it turns about each place by one, and the pressure's work on it, are sums along the wall
    reach = sheet[:, None] * np.abs(0.5 * (line[1:, :1] + line[:-1, :1]) - line[None, :, 0])
    stretch = np.vstack([np.zeros(len(line)), np.cumsum(reach, axis = 0)])
    steps = 0.5 * (bore[1:, 1:] + bore[:-1, 1:]) * np.diff(np.column_stack([bore, 0.5 * np.sum(bore**2, axis = 1)]), axis = 0)
    swept = np.vstack([np.zeros(3), np.cumsum(steps, axis = 0)])

    def turned(first: np.ndarray, last: np.ndarray, about: np.ndarray) -> np.ndarray:

        '''The pressure's work on the wall between two places as it turns by one about a third.'''

        along = swept[last] - swept[first]
        return np.sum(line[about] * along[:, :2], axis = 1) - along[:, 2]

    resists = np.abs(turnA) * (stretch[q, a] - stretch[a, a]) + np.abs(turnB) * (stretch[b, b] - stretch[q, b])
    resists += bend[a] * np.abs(turnA) + bend[q] * np.abs(turnA - turnB) + bend[b] * np.abs(turnB)
    # The surface counts the pressure from the gas side to halfway up the bore, and the wall that goes with the side that moves from there
    pushed = pressure * around * (swept[q, 1] - swept[a, 1] + turnA * turned(a, q, a) + turnB * turned(q, b, b)
                                  + 0.5 * (bore[a, 1]**2 - r[seat]**2))

    # A raster that ends halfway up the bore, where a surface has to have come into it
    ribs = metal[:, :seat + 1].copy()
    inside = opened[part] > 0.98 * pitch
    ribs[part][~inside[:, seat], seat] = 1e3 * pitch[seat]
    beginnings = _fromEither(section, ribs, pull)
    times, found = under, None
    for _ in range(20):
        k = int(np.argmin(resists - (1.0 if times is None else times) * pushed))
        split = None
        for width, starts, pulled in beginnings:
            split = leastSplit(x[part], r[:seat + 1], width[part], opened[part, :seat + 1], strength[part, :seat + 1], pressure,
                               pulled[part] + pushed[k], starts[part], times if split is None else split.times, float(resists[k])) or split
        if split is None or (found is not None and split.times > (1.0 - 1e-6) * times):
            break
        times, found = split.times, (split, k)
    if found is None:
        return None
    split, k = found
    # It is drawn as far as the bore
    column, row = (np.searchsorted(values, places - 0.5 * cell) for values, places in ((x[part], split.path[:, 0]), (r, split.path[:, 1])))
    into = int(np.argmax(inside[column, row]))
    return Split(split.times, split.load, split.resistance, split.path[:into + 1], 'spreading', line[[a[k], q[k], b[k]]])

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
    each = np.repeat(np.arange(len(corners)), wide * tall)
    within = np.arange(len(each)) - np.repeat(np.cumsum(wide * tall) - wide * tall, wide * tall)
    i, j = first[0][each] + within // np.maximum(tall[each], 1), first[1][each] + within % np.maximum(tall[each], 1)
    share = slopes[each, :, 0] * (axial[i] - corners[each, 0, 0])[:, None] + slopes[each, :, 1] * (radial[j] - corners[each, 0, 1])[:, None]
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

    from .exports import exportFrame, voluteArrays
    from .fusedPart import jacketSection
    from .interfaceFlanges import ENDS, _GasLine, joinFlange

    def grid(body: str) -> np.ndarray:

        return np.stack(exportFrame(*voluteArrays(nozzle, body)), axis = -1)

    bore, shell = grid(f'{side.capitalize()}Volute'), grid(f'{side.capitalize()}VoluteShell')
    hotWall = 1e3 * float(nozzle.hotWallThickness)
    cell = hotWall / cellsThroughWall
    jacket = -1e3 * np.asarray(nozzle.xRegenNozzleTrimmed, dtype = float)
    wall = 1e3 * np.asarray(nozzle.rRegenNozzleTrimmed, dtype = float)
    depth = 1e3 * float(np.max(nozzle.channelDepthTrimmed))
    _, joined, others = jacketSection(nozzle)
    bodies = [np.vstack([np.column_stack(piece)[:-1] for piece in outline])
              for outline in (joined, others.get(f'{side}CollarOutline')) if outline is not None]
    flanged = joined
    for end, flange in (getattr(nozzle, 'interfaceFlanges', None) or {}).items():
        flanged = joinFlange(flanged, [(-1e3 * a, 1e3 * b) for a, b in flange.path], ENDS[end])
    circuit = getattr(nozzle, 'coolantCircuitSolution', None)
    copies = int(circuit.up.channelCount if circuit is not None else nozzle.nChannel)
    tubes = [grid(body) for body in passages if np.size(getattr(nozzle, f'x{body}', None)) > 1]
    if np.size(getattr(nozzle, 'xReturnBend', None)) > 1:
        # A bend runs out along one channel and back along the next, so it is read as its two halves
        bend = tubes.pop([body for body in passages if np.size(getattr(nozzle, f'x{body}', None)) > 1].index('ReturnBend'))
        half = bend.shape[1] // 2
        tubes += [bend[:, :half + 1], bend[:, half:]]
    found = []
    places = np.unique(np.linspace(0, len(bore) - 1, count + 1).astype(int)[:-1])

    def within(axial: np.ndarray) -> tuple:

        '''A bore's stretch of the axis, and one channel's depth more where the jacket goes on.'''

        low, high = float(axial.min()), float(axial.max())
        return (low if low < jacket.min() else max(low - depth, jacket.min()),
                high if high > jacket.max() else min(high + depth, jacket.max()))

    low, high = within(shell[..., 0])
    axial = np.arange(low, high, cell) + 0.5 * cell
    floor = min(float(outline[:, 1][(outline[:, 0] > low) & (outline[:, 0] < high)].min(initial = wall.max())) for outline in bodies)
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
        ring = _share(np.vstack([np.column_stack(piece)[:-1] for piece in flanged]), axial, radial)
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
    cold = strengths(loads['material'], loads['shellTemperature'])
    warm = [strengths(loads['material'], float(value)) for value in loads['hotWallTemperature'][order]]
    if strength is not None:
        cold, warm = (strength, None), [(strength, None)] * len(warm)
    factors = loads['factors']

    def least(k: int) -> tuple:

        '''The least way through any of the sections and the section it is in, on yield or on ultimate.'''

        best, place, load = None, None, 1e-6 * pressure
        for section in sections:
            # The hot wall is warm over the length the gas heats
            inner = np.interp(section.axial, stations, 1e3 * loads['gasRadius'][order]) + 1e3 * loads['hotWall']
            heated = (section.axial >= stations[0]) & (section.axial <= stations[-1])
            wall = np.interp(section.axial, stations, [entry[k] for entry in warm])
            field = 1e-6 * np.where(heated[:, None] & (section.radial[None, :] < inner[:, None]), wall[:, None], cold[k])
            pull = np.where(section.gasSide, np.maximum(-np.interp(section.axial, stations, forward[order]), 0.0) / copies, 0.0)
            torn, part = leastTear(section, field, load), section.within
            if torn is not None and (best is None or torn.times < best.times):
                best, place = torn, section
            for metal, starts, pulled in _fromEither(section, section.metal, pull):
                apart = leastSplit(section.axial[part], section.radial, metal[part], section.opened[part], field[part], load,
                                   pulled[part], starts[part], None if best is None else best.times)
                if apart is not None:
                    best, place = apart, section
            spread = leastSpread(section, field, load, pull, None if best is None else best.times)
            if spread is not None:
                best, place = spread, section
        return best, place

    rows = [('yield', 0, factors.onYield)]
    if cold[1] is not None and all(entry[1] is not None for entry in warm):
        rows.append(('ultimate', 1, max(pressureFactor(None, factors), factors.onUltimate)))
    body = 'inlet manifold' if side == 'inlet' and circuit is not None else f'{side} volute'
    margins, splits = [], []
    for mode, k, factor in rows:
        # The place is the yield margin's, whose strengths stand in nearly the same proportion
        split, section = least(k)
        sections = [section]
        margins.append(Margin(body, 'pull across the channels\' mouth', mode, cold[k] / split.times, cold[k], factor, 'mouthMargins'))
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
