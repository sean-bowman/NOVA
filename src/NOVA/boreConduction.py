
# -- NOVA: Conduction From the Hot Wall Into a Round Channel -- #

'''

How a round channel's wall carries heat from the gas to the film on its bore.

A round bore stands closest to the hot wall under its middle. The heat that enters there meets one film's worth of bore
for its width, and the heat that enters beside it has the bore's flank and the web to go to. How much of the outline the
wall can feed depends on how freely the metal conducts along it: a thin wall over a wide bore runs hot over the middle,
and a small bore in a good conductor is fed nearly all the way round.

The temperatures come from a plane solution of half a pitch, from the middle of a bore to the middle of the web, with one
film on the hot face, one round the whole bore and no heat through the closeout's outer face. In bore radii four groups
fix it: the wall over the bore, half the web, and the two films' Biot numbers h r / k. The gas's film matters in a poor
conductor, where the hot spots turn some of the heat away. The solutions are tabulated (`assets/boreConduction.npz`,
written by validation/boreConduction/cell.py) and read here by cubic interpolation in the logarithms. Past the table's
ends the logarithms run on straight. Twice as far as an end they stay within 5 percent of the solution, except over webs
of twenty bore radii, where the web's own temperature is 12 percent out.

**The wedge.** The section round a nozzle is a wedge and the table's a strip. The map x = c theta, y = c ln(rho / c),
with c the axis's distance to the bore's middle, carries one onto the other and leaves conduction as it was. It
stretches a length at radius rho by c / rho. The wall over the bore is stretched so, the pitch is taken at c, and the
films are scaled by their own radii over c, the coolant's at its value under the bore's middle. The bore stays round to
second order in r / c.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**The conduction is checked in closed form.** The plane solution reproduces a row of line sinks under a uniformly heated
face within 0.2 percent where the bore is a fortieth of the pitch, and the difference falls with the square of the
bore's size, as it must between a line and a bore. Metal at one temperature sits 1 / (pi Bi) over the coolant within
0.02 percent. The table read between its points agrees with the solution within the figures in
validation/boreConduction/README.md.

**Cross-checked against CalculiX.** On the films, metal and shape of 30 stations of an engine's jacket
(validation/pitchSection) the hottest hot face, its mean and the bore's face all land within 4 K.

**No jacket with round channels has been compared with a measurement.** The film is the open question: one coefficient
stands on the whole bore, while a coolant heated from one side runs hotter there and its film is weaker. Neither the
heat along the channel nor the metal's change of conductivity across the section is counted; the conductivity is one
value, the mean between the hot face and the bore.

All units are mass base SI:
    - Length       [m]
    - Temperature  [K]
    - Heat         [W], or [W/m] along the channel

Author: Sean Bowman

'''

# Standard library imports
import math
import os
from dataclasses import dataclass
from functools import lru_cache

# Third-party imports
import numpy as np

__all__ = ['BoreWall', 'boreWall', 'shapes', 'thinnestWeb']

tablePath = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'assets', 'boreConduction.npz')

# The hot face over the bore's middle, its mean and over the web's middle, and the bore's face under its middle
quantities = ('middle', 'mean', 'web', 'bore')

# Half the web, in bore radii, that a channel touching its neighbor is given. Two circles through a channel split come
# apart from one, and while they overlap there is no web to measure.
thinnestWeb = 0.02

@lru_cache(maxsize = 1)
def _table() -> tuple:

    '''Each axis's first logarithm, spacing and count, and the logarithms of the four quantities.'''

    with np.load(tablePath) as data:
        axes  = [np.log(data[name]) for name in ('wallRatio', 'webRatio', 'coolantBiot', 'gasBiot')]
        table = data['logarithms'].astype(float)

    return tuple((float(axis[0]), float(axis[1] - axis[0]), len(axis)) for axis in axes), table

def _weights(value: float, axis: tuple) -> tuple:

    '''The first of four points on one axis and their weights: cubic between the axis's ends, straight past them.'''

    first, step, count = axis
    place = (math.log(value) - first)/step
    if place <= 0.0:
        return 0, (1.0 - place, place, 0.0, 0.0)
    if place >= count - 1:
        over = place - (count - 1)
        return count - 4, (0.0, 0.0, -over, 1.0 + over)
    start = min(max(int(place) - 1, 0), count - 4)
    u = place - start

    return start, (-(u - 1.0)*(u - 2.0)*(u - 3.0)/6.0, u*(u - 2.0)*(u - 3.0)/2.0,
                   -u*(u - 1.0)*(u - 3.0)/2.0, u*(u - 1.0)*(u - 2.0)/6.0)

def shapes(wall: float, web: float, coolant: float, gas: float) -> list:

    '''

    The cell's temperatures over the coolant's, times the conductivity, for one watt per meter through half a pitch.

    Parameters:
    -----------
    wall : float
        Metal between the hot face and the bore, in bore radii [-].
    web : float
        Half the metal between two bores, in bore radii [-].
    coolant, gas : float
        The films' Biot numbers on the bore's radius, h r / k [-].

    Returns:
    --------
    list
        The hot face over the bore's middle, its mean, over the web's middle, and the bore's face under its middle [-].

    '''

    axes, table = _table()
    (i, a), (j, b), (k, c), (m, d) = [_weights(value, axis) for value, axis in zip((wall, web, coolant, gas), axes)]
    block = table[i:i + 4, j:j + 4, k:k + 4, m:m + 4].reshape(4, 256)
    block = (np.array(a)@block).reshape(4, 64)
    block = (np.array(b)@block).reshape(4, 16)
    block = (np.array(c)@block).reshape(4, 4)

    return np.exp(np.array(d)@block).tolist()

@dataclass(frozen = True)
class BoreWall:

    '''

    Temperatures over the coolant's for one watt per meter of channel into one bore.

    Attributes:
    -----------
    hottest : float
        The hot face where it is hottest, over the bore's middle or the web's [K m/W].
    mean : float
        The hot face's mean, which is what the gas's film works against [K m/W].
    coolantSide : float
        The bore's face where it is hottest, under its middle [K m/W].
    overWeb : bool
        True where the hot face is hottest over the web, which a smaller bore makes wider.

    '''

    hottest:     float
    mean:        float
    coolantSide: float
    overWeb:     bool

def boreWall(boreRadius: float, wallThickness: float, wallRadius: float, pitch: float, coolantCoefficient: float,
             gasCoefficient: float, conductivity: float) -> BoreWall:

    '''

    The wall behind one round channel, from the metal's hot face to the coolant.

    Parameters:
    -----------
    boreRadius : float
        Radius of the channel [m].
    wallThickness : float
        Metal between its hot face and the bore [m].
    wallRadius : float
        Radius of the metal's hot face from the nozzle's axis [m].
    pitch : float
        Width of hot face one bore owns, measured square to the channel [m].
    coolantCoefficient : float
        Film on the bore [W/m^2 K].
    gasCoefficient : float
        Film on the metal's hot face, with whatever coats it [W/m^2 K].
    conductivity : float
        The metal's conductivity [W/m K].

    Returns:
    --------
    BoreWall

    '''

    center = wallRadius + wallThickness + boreRadius
    stretch = center/(wallRadius + 0.5*wallThickness)
    web = max(0.5*pitch*center/(wallRadius*boreRadius) - 1.0, thinnestWeb)
    size = boreRadius/(conductivity*center)
    middle, mean, over, bore = shapes(wallThickness*stretch/boreRadius, web, coolantCoefficient*(center - boreRadius)*size,
                                      gasCoefficient*wallRadius*size)

    # The table's cell is half a pitch, so one watt per meter into the bore puts half in each
    share = 0.5/conductivity

    return BoreWall(hottest = max(middle, over)*share, mean = mean*share, coolantSide = bore*share, overWeb = over > middle)
