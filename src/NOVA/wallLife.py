# -- NOVA: Hot Wall Cyclic Life -- #

'''

How many firings the hot wall over a cooling channel lasts.

A channel's hot wall is a ligament between two ribs. The jacket behind it stays cold, so each firing
squeezes the ligament past yield as it heats and pulls it past yield as it cools. The coolant's pressure
bends it while it yields, and a section that yields under a bending load bends a little further every
cycle. The ligament bulges into the chamber, thins at its middle, and in the end tears there. That is how
every one of NASA's cycled cylinders failed (Quentmeyer, NASA TM X-73665, 1977).

**The method** is Porowski, Badlani and Kasraie's (NASA CR-165585, 1981). With l the ligament's width, w
the rib's, t its thickness, H = t / 2, p the coolant's pressure over the gas's, S the yield, E the modulus,
a the expansion coefficient and v Poisson's ratio:

    e'  = a D(Ti - To) - 2 S / E                     plastic strain of the section, each half cycle
    e'' = E (a dT)^2 / (12 (1 - v)^2 S)              what the drop through the ligament adds
    R   = H / (2 (e' + e''))                         radius the section bends to in a cycle
    d   = 2 R (1 - cos A) + (e' + e'') p l^2 / (2 H S),   sin A = l / (4 R)

with D(Ti - To) the range of the ligament's mean temperature over the jacket's in a cycle, dT the drop
through the ligament, and d the bulge a cycle leaves. Metal keeps its volume, so after N cycles the middle
is thinner by N d w / (l + w) and the edge thicker by N d l w / (l + w)^2.

The bulge is written here as the source's examples use it, for a pressure whose own bending is small.
`cycleBulge` keeps the flow rule whole, within 1 percent of that in the examples and well over it where the
pressure comes near yielding the wall alone.

Two things can end it:

- *Thinning.* A bar of a metal that hardens as strain to the power n necks once it has thinned to
  t exp(-n), with n = 0.2 ((Su - S) / S)^0.6 off its strengths at the cold end of the cycle.
- *Fatigue.* The strain gathers at the thinnest section, as (local thickness)^(-1/n) over the ligament.
  With the same free strain along the jacket the equivalent range is
  (2 / sqrt 3) sqrt(e1^2 + e1 e2 + e2^2), read against the alloy's strain-life curve and summed by Miner.

Thinning stops after about 750 n^1.25 cycles as the metal hardens. A ligament that has not torn by then
keeps its shape and ends in fatigue. The source adds the fatigue life at that shape to the cycles of
thinning; here Miner's sum runs from the first cycle, which takes 7 percent off its own example.

**A round channel** has no flat ligament. It is read as the flat one whose bending stress under the same
pressure is the same (`structuralMargins.ligamentRatio`), about 2 sqrt(r t) wide for a deep circle, with
the thickness the circle leaves over that width. The strain gathers at the thin middle from the first
cycle.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Compared with test data, and outside any acceptance criterion** (`validation/hotWallLife`). The method
reproduces both of its source's worked examples within 1 percent, and the lines its program lists within
0.1. That shows the method is written down right, and not that it is right.

Against 17 of the copper cylinders NASA cycled to failure it is a rule to design by and not a prediction.
With the jacket at the coolant's inlet temperature, as an engine is run here, it gives 0.04 to 1.4 times the
measured cycles. Walls it says thin and tear lasted 4 to 26 times longer. Walls it says crack in fatigue ran
from 0.7 to 4.6 times its life, and the half-hard Amzirc among them is where it is over. With the standard's
factors on it, 1.15 on strain and 4 on life, it is under the measured life of every cylinder, by 3.8 times
or more.

Three things stand behind that spread:

- The rule for when thinning stops, 750 n^1.25, is the source's own fit, partly to finite-element results. A
  wall that necks just before it fails at tens of cycles and one just after at hundreds, so a small change in
  a wall can move its life tenfold. The source's agreement for NARloy-Z rests on 89 cycles against 87.
- The source's yield is one number for a cycle that spans hundreds of kelvin.
- The coolant's pressure in the cylinders is not reported.

**A round channel read as a flat one, and printed GRCop-42, have no test behind them.** The fatigue curve is
the printed alloy's own. A cycled chamber of either would close the gap.

All units SI. Author: Sean Bowman

'''

# Standard library imports
import math
from dataclasses import dataclass
from typing import Callable

# Third-party imports
import numpy as np

# Local imports
from .materials import fatigueLife, fatigueSource, wallMaterialCurves
from .structuralMargins import Margin, channelSpans, ligamentRatio, ringLoads, strengths

poisson = 0.3               # [-] the source's value for copper and its alloys
fatigueFactor = 1.15        # [-] on the strain read against the fatigue curve, NASA-STD-5012C 8.2
lifeFactor = 4.0            # [-] on the life a part must show, NASA-STD-5012C 8.2
places = np.linspace(0.0, 1.0, 101)     # [-] over the half ligament, middle to rib

@dataclass(frozen = True)
class LigamentLife:

    '''

    One ligament's life.

    Attributes:
    -----------
    cycles : float
        Firings to failure [-].
    mode : str
        'thinning' where the wall necks and tears, 'fatigue' where it cracks, 'pressure' where the coolant's
        pressure alone yields it and there is no life to count.
    plasticStrain : float
        Range of plastic strain a cycle puts through the section, e' + e'' [-].
    bulge : float
        What a cycle adds at the middle [m].
    thinning : float
        What a cycle takes off the thickness at the middle [m].
    toNeck : float
        Cycles that would thin the middle to where it necks [-].
    toHarden : float
        Cycles after which thinning stops [-].
    strain : float
        Equivalent strain range at the thinnest section when it fails [-].

    '''

    cycles:        float
    mode:          str
    plasticStrain: float
    bulge:         float
    thinning:      float
    toNeck:        float
    toHarden:      float
    strain:        float

def hardeningExponent(yieldStrength: float, ultimate: float) -> float:

    '''The exponent n of a metal that hardens as strain^n, off its yield and ultimate strengths [-].'''

    return 0.2 * max(ultimate / yieldStrength - 1.0, 0.0)**0.6

def cycleStrain(temperatureRange: float, drop: float, yieldStrength: float, modulus: float, expansion: float) -> tuple:

    '''

    The plastic strain range of a ligament's section in a cycle, (e', e'') [-].

    A range too small to yield the section both ways gives no e'.

    '''

    membrane = expansion * temperatureRange - 2.0 * yieldStrength / modulus
    bending = modulus * (expansion * drop)**2 / (12.0 * (1.0 - poisson)**2 * yieldStrength)
    return max(membrane, 0.0), bending

def cycleBulge(width: float, wall: float, pressure: float, yieldStrength: float, plasticStrain: float) -> float:

    '''

    The bulge a cycle leaves at the middle of a flat ligament, in bending and in shear [m].

    The section yields along the ligament at a force n and under the pressure's moment m and shear s, each
    over what the section holds alone. With k = sqrt(1 - s^2) its limit is m + n^2 / k = k, and flow square to
    that limit turns the plastic strain e into a curvature 2 k e / (n H) and a shear of
    2 (2 s - m s / k) e / n. The curvature changes sign at the quarter span.

    Infinite where the pressure's own moment is more than the section holds.

    '''

    half = 0.5 * wall
    along = 0.5 * width * places
    moment = np.abs(pressure * (0.5 * along**2 - width**2 / 24.0)) / (half**2 * yieldStrength)
    shear = pressure * along / (half * yieldStrength)
    if shear.max() >= 1.0:
        return math.inf
    held = np.sqrt(1.0 - shear**2)
    if (moment >= held).any():
        return math.inf
    force = np.sqrt(held * (held - moment))
    curvature = 2.0 * held * plasticStrain / (force * half)
    slide = 2.0 * (2.0 * shear - moment * shear / held) * plasticStrain / force
    arm = np.minimum(along, 0.5 * width - along)
    return float(np.trapezoid(curvature * arm + slide, along))

def thinnestStrain(strain: float, across: float, thickness, hardening: float) -> float:

    '''

    Equivalent strain range at a ligament's thinnest section [-].

    One force runs through the whole ligament, so a metal that hardens as strain^n strains as
    thickness^(-1/n) along it, and the thinnest section takes more than the mean. For a thickness that
    falls evenly from t2 to t1, T = t2 / t1, the ratio is the source's

        ((n - 1) / n) (T - 1) / (T^((n - 1) / n) - 1).

    Parameters:
    -----------
    strain, across : float
        The mean strain range along the ligament's width, and the range along the jacket's axis [-].
    thickness : np.ndarray
        At `places`, middle to rib [m].
    hardening : float
        The exponent n [-].

    '''

    share = (thickness.min() / thickness)**(1.0 / hardening)
    gathered = strain * (places[-1] - places[0]) / float(np.trapezoid(share, places))
    return 2.0 / math.sqrt(3.0) * math.sqrt(gathered**2 + gathered * across + across**2)

def ligamentLife(width: float, rib: float, wall: float, pressure: float, temperatureRange: float, drop: float,
                 yieldStrength: float, modulus: float, expansion: float, hardening: float, fatigue: Callable,
                 strainFactor: float = 1.0, profile = None) -> LigamentLife:

    '''

    Firings a ligament lasts.

    Parameters:
    -----------
    width, rib, wall : float
        The ligament's width, the rib's, and the ligament's thickness at its middle [m].
    pressure : float
        The coolant's over the gas's [Pa].
    temperatureRange : float
        Range in a cycle of the ligament's mean temperature over the jacket's [K].
    drop : float
        Through the ligament at temperature [K].
    yieldStrength, modulus : float
        Average over the cycle [Pa].
    expansion : float
        [1/K].
    hardening : float
        The exponent n (`hardeningExponent`) [-].
    fatigue : callable
        Cycles to failure at an equivalent strain range.
    strainFactor : float
        On the strain read against the fatigue curve [-].
    profile : np.ndarray | None
        The ligament's thickness at `places` over that at its middle [-]; None for a flat one.

    Returns:
    --------
    LigamentLife

    '''

    plastic = sum(cycleStrain(temperatureRange, drop, yieldStrength, modulus, expansion))
    bulge = cycleBulge(width, wall, pressure, yieldStrength, plastic)
    pitch = width + rib
    thinning, thickening = bulge * rib / pitch, bulge * width * rib / pitch**2
    toHarden = 750.0 * hardening**1.25
    if not math.isfinite(bulge):
        return LigamentLife(0.0, 'pressure', plastic, bulge, thinning, 0.0, toHarden, math.inf)
    toNeck = wall * (1.0 - math.exp(-hardening)) / thinning if thinning > 0.0 else math.inf
    free = expansion * temperatureRange
    drawn = wall * (np.ones_like(places) if profile is None else np.asarray(profile, dtype = float))

    # Miner's sum over the cycles the shape still moves in, by the trapezoid on a few of them
    count = np.linspace(0.0, min(toNeck, toHarden), 25)
    change = np.outer(count, -thinning + (thinning + thickening) * places)
    strain = np.array([thinnestStrain(free, free, drawn + moved, hardening) for moved in change])
    rate = np.array([1.0 / fatigue(strainFactor * value) for value in strain])
    used = np.concatenate([[0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1]) * np.diff(count))])
    if used[-1] >= 1.0:
        cycles, mode, last = float(np.interp(1.0, used, count)), 'fatigue', float(np.interp(1.0, used, strain))
    elif toNeck <= toHarden:
        cycles, mode, last = toNeck, 'thinning', float(strain[-1])
    else:
        cycles, mode, last = float(count[-1] + (1.0 - used[-1]) / rate[-1]), 'fatigue', float(strain[-1])
    return LigamentLife(cycles, mode, plastic, bulge, thinning, toNeck, toHarden, last)

def flatLigament(width: float, corner: float, wall: float) -> tuple:

    '''

    The flat ligament a channel's hot wall is read as: its width [m] and its thickness at `places` over
    that at its middle [-].

    The width is the one whose greatest bending stress as a fixed beam, p l^2 / (2 t^2), is the channel's own
    (`structuralMargins.ligamentRatio`). A channel with sharp corners keeps its width and a deep circle gives
    2 sqrt(r t). The thickness is the channel's over that width.

    '''

    corner = min(max(corner, 0.0), 0.5 * width)
    flat = min(wall * math.sqrt(2.0 * ligamentRatio(width / wall, corner / wall)[0]), width)
    into = np.clip(0.5 * flat * places - (0.5 * width - corner), 0.0, corner)
    return flat, 1.0 + (corner - np.sqrt(corner**2 - into**2)) / wall

#----------------------------------------------------------------------#
# -- On an engine -- #
#----------------------------------------------------------------------#

@dataclass(frozen = True)
class HotWallLife:

    '''

    The hot wall's life on an engine, at the station where it is least.

    Attributes:
    -----------
    cycles : float
        Firings to failure [-].
    mode : str
        As `LigamentLife.mode`.
    place : float
        Of the least life along the axis [m].
    designCycles : float
        Firings the wall is good for within the standard's factors, 1.15 on the strain read against the
        fatigue curve and 4 on the life [-].
    axial, stationCycles, stationDesignCycles : np.ndarray
        Each station, the least of the channels that pass it [m], [-].
    ligament : LigamentLife
        At the least station.

    '''

    cycles:              float
    mode:                str
    place:               float
    designCycles:        float
    axial:               np.ndarray
    stationCycles:       np.ndarray
    stationDesignCycles: np.ndarray
    ligament:            LigamentLife

def wallFamilies(nozzle) -> list:

    '''

    The channels that cool the wall, one entry a pass: stations, the channels' width and corner radius [m], the rib beside
    each less any corner [m], and the metal's temperature at the ligament's two faces [K].

    '''

    circuit = getattr(nozzle, 'coolantCircuitSolution', None)
    every = np.arange(len(nozzle.xRegenNozzleTrimmed))
    if circuit is None:
        width, corner = channelSpans(nozzle)
        families = [(every, width, corner, nozzle.channelThermalResults)]
    else:
        families = [(entry.stations, 2.0 * np.asarray(entry.state.channelRadius, dtype = float),
                     np.asarray(entry.state.channelRadius, dtype = float), entry.results) for entry in (circuit.up, circuit.down)]
    if nozzle.channelType == 'circle':
        # Round the wall the channels sit side by side, the two passes' between each other where both run
        count = np.full(len(every), float(nozzle.nChannel))
        if circuit is not None:
            count[:] = 0.0
            for entry in (circuit.up, circuit.down):
                count[entry.stations] += entry.channelCount
        blend = getattr(nozzle, 'channelSplitBlend', None)
        if blend is not None:
            count = np.where(np.asarray(blend, dtype = float) > 0.0, 2.0 * count, count)
        pitch = 2.0 * np.pi * (np.asarray(nozzle.rRegenNozzleTrimmed, dtype = float) + nozzle.hotWallThickness) / count
    else:
        pitch = families[0][1] + float(nozzle.infillThickness)
    found = []
    for stations, width, corner, results in families:
        surface = np.asarray(results.get('metalWallTemperature', results['wallTemperature']), dtype = float)
        found.append({'stations': np.asarray(stations), 'width': np.asarray(width, dtype = float),
                      'corner': np.broadcast_to(np.asarray(corner, dtype = float), np.shape(width)),
                      'pitch': pitch[stations], 'gasSide': surface,
                      'coolantSide': np.asarray(results['coldWallTemperature'], dtype = float)})
    return found

def hotWallLife(nozzle) -> HotWallLife | None:

    '''

    The hot wall's life on a solved engine; None where there is no jacket, or its alloy has no fatigue curve or ultimate
    strength on record.

    The jacket is taken at the coolant's inlet temperature through the whole cycle, the coldest it can be, and the
    coolant at its inlet pressure. The yield is the mean of its values at the ligament's mean temperature and at
    room temperature, and the hardening exponent is room temperature's, as cold as the store's yield reaches.

    '''

    loads = ringLoads(nozzle)
    if loads is None or channelSpans(nozzle) is None:
        return None
    material, wall = loads['material'], loads['hotWall']
    coldest = float(nozzle.coolantInitialTemperature)
    room = max(293.15, coldest)
    coldYield, coldUltimate = strengths(material, room)
    if coldUltimate is None or fatigueLife(material, 0.01, room, room) is None:
        return None
    hardening = hardeningExponent(coldYield, coldUltimate)
    curves = wallMaterialCurves(material)
    axial = loads['axial']
    least, design, kept = np.full(len(axial), np.inf), np.full(len(axial), np.inf), [None] * len(axial)
    for family in wallFamilies(nozzle):
        for j, k in enumerate(family['stations']):
            hot, cold = float(family['gasSide'][j]), float(family['coolantSide'][j])
            mean = 0.5 * (hot + cold)
            span = curves['temperatureK'][(curves['temperatureK'] > coldest) & (curves['temperatureK'] < mean)]
            expansion = float(np.interp([coldest, mean, *span], curves['temperatureK'], curves['cte']).max())
            flat, profile = flatLigament(float(family['width'][j]), float(family['corner'][j]), wall)
            given = dict(width = flat, rib = max(float(family['pitch'][j]) - flat, 0.0), wall = wall,
                         pressure = max(loads['coolantPressure'] - float(loads['gasPressure'][k]), 0.0),
                         temperatureRange = max(mean - coldest, 0.0), drop = abs(hot - cold),
                         yieldStrength = 0.5 * (strengths(material, mean)[0] + coldYield), modulus = curves['elasticModulus'],
                         expansion = expansion, hardening = hardening, profile = profile,
                         fatigue = lambda strain, hot = hot: fatigueLife(material, strain, coldest, hot))
            life = ligamentLife(**given)
            if life.cycles < least[k]:
                least[k], kept[k] = life.cycles, life
            design[k] = min(design[k], ligamentLife(**given, strainFactor = fatigueFactor).cycles / lifeFactor)
    k = int(np.argmin(least))
    if kept[k] is None:
        return None
    return HotWallLife(float(least[k]), kept[k].mode, float(axial[k]), float(design.min()), axial, least, design, kept[k])

def checkHotWallLife(nozzle) -> tuple | None:

    '''

    The hot wall's life on a solved engine, its margin where the engine names the firings it is to stand
    (`firingCycles`), and the run's words on both.

    Returns:
    --------
    tuple | None
        The life or None, the margins, a line to print and a warning or None; None where there is no jacket
        to check.

    '''

    if ringLoads(nozzle) is None or channelSpans(nozzle) is None:
        return None
    asked = getattr(nozzle, 'firingCycles', None)
    life = hotWallLife(nozzle)
    if life is None:
        lacks = 'fatigue curve' if fatigueSource(nozzle.material) is None else 'ultimate strength'
        missing = f'{nozzle.material} has no {lacks} on record, so none is given'
        warning = f'No margin on the {float(asked):.0f} firings asked for: {missing}.' if asked is not None else None
        return None, [], f'  Hot wall life: {missing}', warning
    where = f'at x = {1e3*life.place:.0f} mm'
    if life.mode == 'pressure':
        summary = f'  Hot wall life: none, the coolant\'s pressure alone yields the wall {where}'
    else:
        summary = (f'  Hot wall life: {life.cycles:.0f} firings to failure by {life.mode} {where}, '
                   f'{life.designCycles:.0f} within the standard\'s factors')
    if asked is None:
        return life, [], summary, None
    # The margin is on the life with the standard's factor on strain already in it
    margin = Margin('hot wall', f'life {where}', life.mode, float(asked), max(lifeFactor * life.designCycles, 1e-9), lifeFactor,
                    'wallLife', 'cycles')
    warning = None
    if margin.value < 0.0:
        warning = (f'The hot wall is good for {life.designCycles:.0f} firings within the standard\'s factors, under the '
                   f'{float(asked):.0f} asked for, and fails by {life.mode} {where}; a cooler wall, narrower channels or a '
                   f'thicker hot wall lengthens its life.')
    return life, [margin], summary, warning
