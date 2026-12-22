# -- NOVA: Jacket Shell -- #

'''

The thickness of the shell that closes the cooling channels, at each station of the jacketed wall.

The gas's pressure on the wall falls by more than an order of magnitude from the chamber to the exit,
and the shell carries most of it, so one thickness from end to end is either too thin over the chamber
or heavier than it needs to be over the nozzle. `shellSizing` says how the shell is set:

    uniform   `shellThickness` at every station.

    profile   Read off `shellProfile`, a list of [key, thickness] pairs [m] in the key `shellProfileKey`
              names: the signed area ratio or the fraction along the jacket, the keys a manual channel
              profile is written in (`channelProfile.stationKeys`). Linear in the key between the points
              and flat at the nearest point outside them. One number is a uniform shell.

    sized     The thinnest shell at each station whose ring check meets `shellMargin`
              (`structuralMargins.jacketShellProfile`), and never thinner than `shellThickness`, which is
              then the thinnest shell the process prints.

The shell is set on the jacketed wall's stations once the channels are sized, since a sized shell reads
the solved wall temperatures and the depth the shell closes over. Everything built from the shell reads
it there: the jacket's outline and solid, the shroud round each flare's climb, the inlet manifold's
ports and the ring check. A flare's turn into its volute is scaled on `shellThickness`, because the turn
sets the stations the jacket is solved on.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Nothing here is a physical model beyond the ring check**, whose status is the jacket's entry in
`structuralMargins`: its forces are statics, held to the plain cylinder and the cone, and the check is
unvalidated against a printed jacket taken to burst. The profile is a linear interpolation, exact, and
the sizing a bisection on the check; tests/testJacketShell.py holds every sized station above the floor
to the target margin and every profile to its points.

All units SI. Author: Sean Bowman

'''

# Standard library imports
import json

# Third-party imports
import numpy as np

# Local imports
from .channelProfile import PROFILEKEYS, stationKeys
from .errors import InvalidInputError
from .structuralMargins import jacketShellProfile, ringLoads

__all__ = ['SHELLSIZINGMODES', 'readShellProfile', 'shellAlongJacket']

# How the shell's thickness is set along the jacket
SHELLSIZINGMODES = ('uniform', 'profile', 'sized')

def readShellProfile(entry) -> np.ndarray:

    '''

    A shell profile's control points from what the configuration carried.

    Parameters:
    -----------
    entry : float | Sequence | str
        One thickness [m], a list of [key, thickness] pairs, or either written as text, the form a text
        entry field hands over.

    Returns:
    --------
    numpy.ndarray
        (n, 2): key, thickness [m], keys strictly increasing.

    Raises:
    -------
    InvalidInputError
        If the entry does not read as a thickness or a list of pairs, a thickness is not positive, or
        the keys do not rise.

    '''

    expected = 'A thickness [m], or a list of [key, thickness] pairs with rising keys and positive thicknesses'

    def refuse(message: str) -> InvalidInputError:

        return InvalidInputError(message = message, parameterName = 'shellProfile', value = entry, validRange = expected)

    points = entry
    if isinstance(entry, str):
        try:
            points = json.loads(entry.strip().replace('(', '[').replace(')', ']'))
        except ValueError as failure:
            raise refuse(f'The shell profile {entry!r} does not read as a thickness or a list of '
                         f'[key, thickness] pairs: {failure}.') from failure
    if isinstance(points, bool) or points is None:
        raise refuse('The shell profile is a thickness or a list of [key, thickness] pairs.')
    if isinstance(points, (int, float)):
        points = [[0.0, float(points)]]
    try:
        table = np.asarray(points, dtype = float)
    except (TypeError, ValueError) as failure:
        raise refuse('The shell profile is a thickness or a list of [key, thickness] pairs.') from failure
    if table.ndim != 2 or table.shape[1] != 2 or len(table) == 0:
        raise refuse('Each point of the shell profile is a [key, thickness] pair.')
    if not np.all(np.isfinite(table)) or np.any(table[:, 1] <= 0.0):
        raise refuse('Every thickness in the shell profile is a positive number of meters.')
    if np.any(np.diff(table[:, 0]) <= 0.0):
        raise refuse('The keys of the shell profile rise from one point to the next.')
    return table

def shellAlongJacket(state) -> np.ndarray:

    '''

    The shell at each station of the jacketed wall [m].

    Parameters:
    -----------
    state : RegenChannelState
        With the channels sized, `channelDepthTrimmed` set and the shell's inputs: `shellThickness`,
        `shellSizing` and, by mode, `shellProfile` and `shellProfileKey` or `shellMargin`.

    Returns:
    --------
    numpy.ndarray
        One thickness per station of `xRegenNozzleTrimmed`.

    Raises:
    -------
    InvalidInputError
        If the mode is not one of SHELLSIZINGMODES, a profile does not read, or the ring check's inputs
        are missing for a sized shell.

    '''

    mode = state.shellSizing or 'uniform'
    axial = np.asarray(state.xRegenNozzleTrimmed, dtype = float)
    if mode == 'uniform':
        return np.full(len(axial), float(state.shellThickness))
    if mode == 'profile':
        table = readShellProfile(state.shellProfile)
        keyName = state.shellProfileKey or 'areaRatio'
        if keyName not in PROFILEKEYS:
            raise InvalidInputError(message = f"A shell profile is keyed on {' or '.join(PROFILEKEYS)}.",
                                    parameterName = 'shellProfileKey', value = keyName, validRange = ', '.join(PROFILEKEYS))
        keys = stationKeys(keyName, axial, state.rRegenNozzleTrimmed, state.nozzleScalingFactor)
        return np.interp(keys, table[:, 0], table[:, 1])
    if mode == 'sized':
        loads = ringLoads(state)
        if loads is None:
            raise InvalidInputError(message = 'A sized shell reads the solved jacket, and the build has not solved it.',
                                    parameterName = 'shellSizing', value = mode, validRange = ', '.join(SHELLSIZINGMODES))
        return jacketShellProfile(**loads, floor = float(state.shellThickness), margin = float(state.shellMargin or 0.0))
    raise InvalidInputError(message = f"shellSizing must be one of {', '.join(SHELLSIZINGMODES)}.",
                            parameterName = 'shellSizing', value = mode, validRange = ', '.join(SHELLSIZINGMODES))
