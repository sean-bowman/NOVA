# -- NOVA: Jacket Ribs -- #

'''

The thickness of the ribs between the cooling channels, at each station of the jacketed wall.

The coolant's pressure pushes the shell off the hot wall over the width a channel opens, and the rib beside it holds the
two together. A channel sized to the heat is narrow at the throat and wide toward the exit, so one thickness from end to end
is either too thin over the bell or takes flow area at the throat that its load does not ask for. `ribSizing` says how the
ribs are set:

    uniform   `infillThickness` at every station.

    sized     The thinnest rib at each station whose check meets `ribMargin` (`structuralMargins.ribMargins`), and never
              thinner than `infillThickness`, which is then the thinnest rib the process prints.

**The ratio.** A rib of thickness t beside a width w carries p w / t. The check meets its margin where

    t >= k w,   k = p (1 + margin) max(factor / strength),

over yield and ultimate, each at the temperature of the metal at the rib's root and p the coolant's pressure at the jacket's
inlet, as the check takes them. So the widest channel in a pitch P is the lesser of P - t_least and P / (1 + k).

**With the sizing march.** k follows the root's temperature, which follows the channel's size. The march solves a station,
reads k off the temperature it came to and solves it again until k stands still (`channelSizing`).

**A leaning channel.** A circle smaller than its share of the wall leans round it until the channel and its rib fill the
pitch square to it, so the rib there is the one asked for and no thicker.

**Through a split.** Both daughters pull on the metal in the parent's pitch until they stand clear of each other. The width
they open is the lesser of two diameters and one diameter and their separation, as in the check (`structuralMargins.channelRibs`).

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Nothing here is a physical model beyond the rib check**, whose status is the ribs' entry in `structuralMargins`: a statement of
equilibrium, cross-checked against finite-element sections of the shipped engine and unvalidated against a printed jacket taken
to burst. The arithmetic is exact, and tests/testJacketRibs.py holds the ribs it leaves to the check's own margin.

All units SI. Author: Sean Bowman

'''

# Third-party imports
import numpy as np

# Local imports
from .structuralMargins import SafetyFactors, pressureFactor, strengths

__all__ = ['RIBSIZINGMODES', 'leanCosine', 'ribBeside', 'ribRatio', 'widestChannel']

# How the ribs' thickness is set along the jacket
RIBSIZINGMODES = ('uniform', 'sized')

def ribRatio(coolantPressure: float, temperature: float, material, margin: float = 0.0, factors: SafetyFactors = SafetyFactors()) -> float:

    '''

    The rib's thickness over the width beside it at which the rib check has a margin [-].

    Parameters:
    -----------
    coolantPressure : float
        [Pa].
    temperature : float
        Of the metal at the rib's root [K].
    material : str
    margin : float
        The least margin of safety on yield and on ultimate [-].
    factors : SafetyFactors

    '''

    onYield, onUltimate = strengths(material, float(temperature))
    weakest = factors.onYield / onYield
    if onUltimate is not None:
        weakest = max(weakest, max(pressureFactor(None, factors), factors.onUltimate) / onUltimate)
    return float(coolantPressure) * (1.0 + float(margin)) * weakest

def ribBeside(width, least: float, ratio = 0.0):

    '''The rib beside a channel of a width [m]: `ratio` of the width, and `least` at the least.'''

    return np.maximum(least, np.asarray(ratio, dtype = float) * np.asarray(width, dtype = float))

def widestChannel(pitch, least: float, ratio = 0.0, separation = 0.0):

    '''

    The widest channel that leaves its rib in a pitch [m].

    Parameters:
    -----------
    pitch : array-like
        Center to center of the ribs either side, square to the channel [m]; through a split, the parent's.
    least : float
        The thinnest rib [m].
    ratio : array-like
        The rib's thickness over the width beside it (`ribRatio`) [-].
    separation : array-like
        Between the centers of a split channel's two daughters [m].

    '''

    opened = np.asarray(pitch, dtype = float) / (1.0 + np.asarray(ratio, dtype = float))
    return np.minimum(pitch - least - separation, np.maximum(0.5 * opened, opened - separation))

def leanCosine(width, pitch, least: float, ratio = 0.0, separation = 0.0):

    '''

    The cosine of the angle a channel leans by to fill its share of the wall [-], one where it fills it upright.

    A pitch round the wall is shorter square to a channel that leans, by this cosine, and so is a split's separation. The
    channel leans until the pitch square to it holds the channel and its rib and no more.

    Parameters are `widestChannel`'s, and the channel's width [m].

    '''

    width, pitch, ratio, separation = (np.asarray(values, dtype = float) for values in (width, pitch, ratio, separation))
    held = (width + least) / (pitch - separation)
    # Two diameters open while the daughters stand clear, and one with their separation while they overlap
    room = pitch - (1.0 + ratio) * separation
    clear, joined = 2.0 * (1.0 + ratio) * width / pitch, np.where(room > 0.0, (1.0 + ratio) * width / np.where(room > 0.0, room, 1.0), np.inf)
    carried = np.where(ratio > 0.0, np.minimum(clear, joined), 0.0)
    return np.minimum(1.0, np.maximum(held, carried))
