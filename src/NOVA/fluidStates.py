# -- Fluid States -- #

'''

A pure fluid's properties over many states at once, for drawing: a state, a line of them or a grid.

`evaluateStates` takes any pair of inputs in `STATEPAIRS` as arrays and returns each property asked
for as an array, with the phase of every state. `fluidProperties.fluidProps` is the accessor the
solvers call, one state at a time, and raises on a state it cannot answer. A plot wants the rest of
its grid, so here a state with no answer reads NaN.

The values are the equation of state's own, from REFPROP where it is installed and CoolProp where it
is not. What this module adds is where they apply, the same on both backends, which do not refuse the
same states:

    outside the equation    below the fluid's minimum temperature, above its maximum temperature or
                            pressure. CoolProp extrapolates methane to 5000 K without a word
    frozen                  colder than the melting line at the state's pressure. REFPROP reports
                            methane at 50 K as a subcooled liquid, with an error code beside it
    two-phase               specific heats, speed of sound, viscosity, conductivity and Prandtl number
                            have no one value in a mixture of liquid and vapor. CoolProp returns one

`fluidLandmarks` gives what a diagram is read against: the critical point, the saturation line, and
the pseudo-critical line above the critical pressure, where the specific heat peaks along an isobar
and the fluid passes from liquid-like to gas-like.

Validation, in tests/testFluidStates.py on each backend installed:

    Density, the specific heats, the speed of sound, and differences of enthalpy and entropy lie within
    0.001 percent of the NIST Chemistry WebBook (SRD 69) at 28 liquid, gas and supercritical states of seven
    fluids, on REFPROP and on CoolProp.

    Viscosity and conductivity lie within 0.001 percent of the same states on REFPROP. CoolProp's own
    correlations put viscosity up to 2.2 percent and conductivity up to 0.6 percent from them.

    Water's saturation pressure lies within 0.012 percent of IAPWS R7-97(2012), Table 35.

    Water's pseudo-critical temperature lies within 0.04 K of Pioro and Mokry (2011), Table 2, from 23 to
    35 MPa.

The WebBook and Pioro and Mokry's table come from the reference equations the backends carry, so those
checks show that this module asks for the right state and returns the answer whole. The IAPWS release is
an equation of its own. Mixtures are not covered: the saturation line of a mixture is two lines.

Author: Sean Bowman
Date:   12/03/2026

'''

# Standard library imports
import functools
import glob
import os
from dataclasses import dataclass

# Third-party imports
import numpy as np

# Local imports
from .errors import InvalidInputError
from .fluidProperties import REFPROPMARKERS, refpropLibrary
from .units import convert

@dataclass(frozen = True)
class Quantity:

    '''

    One quantity of a fluid's state.

    Attributes:
    -----------
    label : str
        What it is called on an axis.
    si : str
        The unit it is computed in.
    units : tuple
        The units it can be shown in, the default first, each as (shown name, registry name).
    twoPhase : bool
        Whether a mixture of liquid and vapor has one value of it.

    '''

    label:    str
    si:       str
    units:    tuple
    twoPhase: bool = True

_energy  = (('kJ/kg', 'kJ / kg'), ('J/kg', 'J / kg'), ('Btu/lbm', 'Btu_it / pound'))
_perMassKelvin = (('kJ/(kg K)', 'kJ / (kg * kelvin)'), ('J/(kg K)', 'J / (kg * kelvin)'),
                  ('Btu/(lbm R)', 'Btu_it / (pound * delta_degF)'))
_plain   = (('-', None),)

# By REFPROP's code for each
QUANTITIES = {
    'T':       Quantity('Temperature', 'K', (('K', 'kelvin'), ('degC', 'degC'), ('degR', 'degR'), ('degF', 'degF'))),
    'P':       Quantity('Pressure', 'Pa', (('MPa', 'MPa'), ('Pa', 'Pa'), ('kPa', 'kPa'), ('bar', 'bar'), ('psi', 'psi'),
                                          ('atm', 'atm'))),
    'D':       Quantity('Density', 'kg/m^3', (('kg/m^3', 'kg / m ** 3'), ('lbm/ft^3', 'pound / foot ** 3'))),
    'H':       Quantity('Enthalpy', 'J/kg', _energy),
    'S':       Quantity('Entropy', 'J/(kg K)', _perMassKelvin),
    'Q':       Quantity('Vapor quality', '-', _plain),
    'E':       Quantity('Internal energy', 'J/kg', _energy),
    'Cp':      Quantity('Specific heat, constant pressure', 'J/(kg K)', _perMassKelvin, twoPhase = False),
    'Cv':      Quantity('Specific heat, constant volume', 'J/(kg K)', _perMassKelvin, twoPhase = False),
    'Cp/Cv':   Quantity('Specific heat ratio', '-', _plain, twoPhase = False),
    'W':       Quantity('Speed of sound', 'm/s', (('m/s', 'm / s'), ('ft/s', 'foot / s')), twoPhase = False),
    'VIS':     Quantity('Viscosity', 'Pa s', (('uPa s', 'micropascal * s'), ('Pa s', 'Pa * s'),
                                             ('lbm/(ft s)', 'pound / (foot * s)')), twoPhase = False),
    'TCX':     Quantity('Thermal conductivity', 'W/(m K)', (('W/(m K)', 'W / (m * kelvin)'),
                                                           ('Btu/(h ft R)', 'Btu_it / (hour * foot * delta_degF)')),
                        twoPhase = False),
    'PRANDTL': Quantity('Prandtl number', '-', _plain, twoPhase = False),
}

# The registry's name of each SI unit above
_siRegistry = {'K': 'kelvin', 'Pa': 'Pa', 'kg/m^3': 'kg / m ** 3', 'J/kg': 'J / kg', 'J/(kg K)': 'J / (kg * kelvin)',
               'm/s': 'm / s', 'Pa s': 'Pa * s', 'W/(m K)': 'W / (m * kelvin)'}

# The pairs of inputs that fix a state, as the backends spell them. Temperature with enthalpy is left
# out: two states can share both.
STATEPAIRS = ('TP', 'TD', 'TS', 'TQ', 'PD', 'PH', 'PS', 'PQ', 'DH', 'DS', 'HS')

PHASES = ('', 'liquid', 'gas', 'supercritical', 'two-phase')
BACKENDS = ('REFPROP', 'CoolProp')

# Fluids an engine carries, listed before the rest: each backend's own name for it
COMMONFLUIDS = {
    'REFPROP':  ('HYDROGEN', 'PARAHYD', 'OXYGEN', 'METHANE', 'C12', 'PROPANE', 'ETHANOL', 'AMMONIA', 'N2O', 'NITROGEN',
                 'HELIUM', 'ARGON', 'CO2', 'WATER'),
    'CoolProp': ('Hydrogen', 'ParaHydrogen', 'Oxygen', 'Methane', 'n-Dodecane', 'n-Propane', 'Ethanol', 'Ammonia',
                 'NitrousOxide', 'Nitrogen', 'Helium', 'Argon', 'CarbonDioxide', 'Water'),
}

# CoolProp's key for each quantity, and for the constants of a fluid
_coolPropKeys = {'T': 'T', 'P': 'P', 'D': 'D', 'H': 'H', 'S': 'S', 'Q': 'Q', 'E': 'U', 'Cp': 'C', 'Cv': 'O', 'W': 'A',
                 'VIS': 'V', 'TCX': 'L', 'PRANDTL': 'PRANDTL'}

# The EOS stops reading at its own limits; this much past them is rounding
_limitSlack = 1e-9

#--------------------------------------------------------------------------------------------------------------------------#
# -- Units -- #
#--------------------------------------------------------------------------------------------------------------------------#

def unitTable() -> dict:

    '''

    Every quantity's display units as `si = scale * shown + offset`, in the form the GUI's unit
    helpers read: {code: {'si': str, 'units': [{'unit', 'scale', 'offset'}]}}, the default unit first.

    '''

    table = {}
    for code, quantity in QUANTITIES.items():
        entries = []
        for shown, registry in quantity.units:
            if registry is None:
                entries.append({'unit': shown, 'scale': 1.0, 'offset': 0.0})
                continue
            si = _siRegistry[quantity.si]
            offset = float(convert(0.0, registry, si))
            entries.append({'unit': shown, 'scale': float(convert(1.0, registry, si)) - offset, 'offset': offset})
        table[code] = {'si': quantity.si, 'units': entries}

    return table

@functools.lru_cache(maxsize = 1)
def _units() -> dict:

    return {code: {entry['unit']: entry for entry in row['units']} for code, row in unitTable().items()}

def shownIn(code: str, values, unit: str):

    '''A quantity's SI values in one of its display units.'''

    entry = _units()[code][unit]
    return (np.asarray(values, dtype = float) - entry['offset']) / entry['scale']

#--------------------------------------------------------------------------------------------------------------------------#
# -- Backends and fluids -- #
#--------------------------------------------------------------------------------------------------------------------------#

@functools.lru_cache(maxsize = 1)
def installedBackends() -> tuple:

    '''The backends that answer on this machine, REFPROP first.'''

    found = []
    try:
        refpropLibrary()
        found.append('REFPROP')
    except Exception:                                      # noqa: BLE001 -- no REFPROP, or no ctREFPROP
        pass
    try:
        import CoolProp.CoolProp                           # noqa: F401
        found.append('CoolProp')
    except ImportError:
        pass

    return tuple(found)

def _backend(backend: str | None) -> str:

    installed = installedBackends()
    if backend is None:
        if not installed:
            raise InvalidInputError('No property backend is installed. Install CoolProp with "pip install CoolProp".')
        return installed[0]
    if backend not in installed:
        raise InvalidInputError(f'{backend} is not installed; this machine has {", ".join(installed) or "no property backend"}.')

    return backend

def _refpropFolder() -> str:

    for root in (os.path.join(os.path.expanduser('~'), 'REFPROP'), 'C:\\Program Files (x86)\\REFPROP'):
        if os.path.isdir(root):
            return root

    return ''

@functools.lru_cache(maxsize = 4)
def availableFluids(backend: str = None) -> tuple:

    '''

    The pure fluids a backend knows, those an engine carries first and the rest by name.

    Returns:
    --------
    tuple : of {'name': the backend's name, 'label': what to call it, 'common': bool}

    '''

    backend = _backend(backend)
    labels = {}
    if backend == 'REFPROP':
        for path in glob.glob(os.path.join(_refpropFolder(), 'FLUIDS', '*.FLD')):
            name = os.path.splitext(os.path.basename(path))[0].upper()
            # The file opens with the fluid's short name, then a comment
            with open(path, encoding = 'latin-1') as handle:
                labels[name] = handle.readline().split('!')[0].strip() or name
    else:
        import CoolProp.CoolProp as CP

        labels = {name: name for name in CP.get_global_param_string('FluidsList').split(',')}

    common = [name for name in COMMONFLUIDS[backend] if name in labels]
    rest = sorted((name for name in labels if name not in common), key = lambda name: labels[name].lower())

    return tuple({'name': name, 'label': labels[name], 'common': name in common} for name in common + rest)

def matchFluid(name: str, backend: str = None) -> str | None:

    '''

    A backend's own name for a fluid named as a configuration names it ('Hydrogen', 'CH4'), or None.

    '''

    backend = _backend(backend)
    fluids = availableFluids(backend)
    # 'NITROUS' is the one name NOVA's configurations use that neither backend lists
    name = {'nitrous': 'N2O'}.get(str(name).strip().lower(), str(name).strip())
    wanted = {name.lower()}
    try:
        import CoolProp.CoolProp as CP

        # CoolProp knows each fluid's other names
        wanted |= {CP.get_fluid_param_string(name, key).lower() for key in ('name', 'REFPROP_name')}
    except Exception:                                      # noqa: BLE001 -- a name CoolProp does not know
        pass
    for fluid in fluids:
        if {fluid['name'].lower(), fluid['label'].lower()} & wanted:
            return fluid['name']

    return None

#--------------------------------------------------------------------------------------------------------------------------#
# -- States -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _refpropStates(fluid: str, pair: str, first: np.ndarray, second: np.ndarray, codes: list) -> tuple:

    '''The raw values REFPROP gives, NaN where it gives none, and each state's quality.'''

    library, units = refpropLibrary()
    asked = ' '.join(codes)
    values = np.full((len(first), len(codes)), np.nan)
    quality = np.full(len(first), np.nan)
    for index, (one, two) in enumerate(zip(first, second)):
        if not (np.isfinite(one) and np.isfinite(two)):
            continue
        result = library.REFPROPdll(fluid, pair, asked, units, 1, 0, float(one), float(two), [1.0])
        # A negative code is a warning; a positive one is a state REFPROP does not stand behind, such
        # as one below the triple point, whose values it returns all the same
        if result.ierr > 0:
            continue
        row = np.array(result.Output[:len(codes)], dtype = float)
        row[np.isin(row, list(REFPROPMARKERS))] = np.nan
        values[index] = row
        quality[index] = result.q

    return {code: values[:, column] for column, code in enumerate(codes)}, quality

def _coolPropStates(fluid: str, pair: str, first: np.ndarray, second: np.ndarray, codes: list) -> tuple:

    '''The raw values CoolProp gives, NaN where it gives none, and each state's quality.'''

    import CoolProp.CoolProp as CP

    keys = [_coolPropKeys[letter] for letter in pair]
    usable = np.isfinite(first) & np.isfinite(second)

    def ask(key: str) -> np.ndarray:
        values = np.full(len(first), np.nan)
        if usable.any():
            try:
                values[usable] = np.atleast_1d(CP.PropsSI(key, keys[0], first[usable], keys[1], second[usable], fluid))
            except ValueError:
                # Raised only when no state of the array answers: a fluid with no viscosity model, for one
                pass
        values[~np.isfinite(values)] = np.nan
        return values

    found = {code: ask(_coolPropKeys[code]) for code in codes if code != 'Cp/Cv'}
    if 'Cp/Cv' in codes:
        found['Cp/Cv'] = (found['Cp'] if 'Cp' in found else ask('C')) / (found['Cv'] if 'Cv' in found else ask('O'))

    return found, ask('Q')

@dataclass(frozen = True)
class FluidLimits:

    '''Where a fluid's equation of state applies, and its critical point. SI units.'''

    minTemperature:      float
    maxTemperature:      float
    maxPressure:         float
    criticalTemperature: float
    criticalPressure:    float
    criticalDensity:     float

@functools.lru_cache(maxsize = 64)
def fluidLimits(fluid: str, backend: str = None) -> FluidLimits:

    '''

    A fluid's range and critical point.

    Raises:
    -------
    InvalidInputError
        If the backend has no such fluid.

    '''

    backend = _backend(backend)
    if backend == 'REFPROP':
        library, units = refpropLibrary()
        # The constants of a fluid need no state, so the input pair is blank
        result = library.REFPROPdll(fluid, ' ', 'TMIN TMAX PMAX TCRIT PCRIT DCRIT', units, 1, 0, 0.0, 0.0, [1.0])
        constants = [float(value) for value in result.Output[:6]]
        if result.ierr > 0 or any(value in REFPROPMARKERS for value in constants):
            raise InvalidInputError(f'REFPROP has no fluid {fluid!r}: {str(result.herr).strip()}')
    else:
        import CoolProp.CoolProp as CP

        try:
            constants = [float(CP.PropsSI(key, fluid)) for key in ('Tmin', 'Tmax', 'pmax', 'Tcrit', 'pcrit', 'rhocrit')]
        except ValueError as error:
            raise InvalidInputError(f'CoolProp has no fluid {fluid!r}: {error}') from error

    return FluidLimits(*constants)

@functools.lru_cache(maxsize = 64)
def meltingLine(fluid: str, backend: str = None) -> tuple:

    '''

    A fluid's melting temperature against pressure, as (pressures [Pa], temperatures [K]), or a pair of
    empty arrays for a fluid whose melting line the backend does not carry.

    '''

    backend = _backend(backend)
    limits = fluidLimits(fluid, backend)
    pressures = np.geomspace(1.0e4, limits.maxPressure, 60)
    temperatures = np.full(len(pressures), np.nan)
    if backend == 'REFPROP':
        library, units = refpropLibrary()
        for index, pressure in enumerate(pressures):
            result = library.REFPROPdll(fluid, 'PMELT', 'T', units, 1, 0, float(pressure), 0.0, [1.0])
            if result.ierr <= 0 and float(result.Output[0]) not in REFPROPMARKERS:
                temperatures[index] = float(result.Output[0])
    else:
        import CoolProp.CoolProp as CP

        state = CP.AbstractState('HEOS', fluid)
        if state.has_melting_line():
            for index, pressure in enumerate(pressures):
                try:
                    temperatures[index] = state.melting_line(CP.iT, CP.iP, pressure)
                except ValueError:
                    continue
    known = np.isfinite(temperatures)

    return pressures[known], temperatures[known]

@dataclass(frozen = True)
class StateSet:

    '''

    The properties of a set of states.

    Attributes:
    -----------
    values : dict
        Each quantity asked for, by its code, SI units, NaN where a state has none.
    phase : numpy.ndarray
        Each state's phase, an index into `PHASES`; 0 where the state does not exist.

    '''

    values: dict
    phase:  np.ndarray

def evaluateStates(fluid: str, pair: str, first, second, codes, backend: str = None) -> StateSet:

    '''

    Evaluate a fluid's properties at every state given.

    Parameters:
    -----------
    fluid : str
        The backend's name of the fluid (`availableFluids`).
    pair : str
        The two inputs, one of `STATEPAIRS`.
    first, second : array_like
        Their values, SI units, of one length.
    codes : sequence of str
        The quantities to return, keys of `QUANTITIES`.
    backend : str, optional
        'REFPROP' or 'CoolProp'; the first installed by default.

    Returns:
    --------
    StateSet

    Raises:
    -------
    InvalidInputError
        For an unknown fluid, pair or quantity.

    '''

    backend = _backend(backend)
    if pair not in STATEPAIRS:
        raise InvalidInputError(f'{pair!r} does not fix a state; the pairs are {", ".join(STATEPAIRS)}.')
    unknown = [code for code in codes if code not in QUANTITIES]
    if unknown:
        raise InvalidInputError(f'{unknown[0]!r} is not a fluid quantity; they are {", ".join(QUANTITIES)}.')
    limits = fluidLimits(fluid, backend)
    first, second = np.broadcast_arrays(np.atleast_1d(np.asarray(first, dtype = float)),
                                        np.atleast_1d(np.asarray(second, dtype = float)))
    shape, first, second = first.shape, first.ravel(), second.ravel()

    # Temperature, pressure and density place every state in its phase and inside the limits; quality
    # comes back with the state
    solved = [code for code in dict.fromkeys(['T', 'P', 'D', *codes]) if code != 'Q']
    solve = _refpropStates if backend == 'REFPROP' else _coolPropStates
    values, quality = solve(fluid, pair, first, second, solved)

    temperature, pressure, density = values['T'], values['P'], values['D']
    mixed = (quality >= 0.0) & (quality <= 1.0)
    slack = 1.0 + _limitSlack
    with np.errstate(invalid = 'ignore'):
        exists = (np.isfinite(temperature) & np.isfinite(pressure) & np.isfinite(density)
                  & (temperature * slack >= limits.minTemperature) & (temperature <= limits.maxTemperature * slack)
                  & (pressure <= limits.maxPressure * slack))
        meltPressure, meltTemperature = meltingLine(fluid, backend)
        if len(meltPressure):
            frozen = temperature * (1.0 + 1e-4) < np.interp(np.log(np.maximum(pressure, 1.0)), np.log(meltPressure), meltTemperature)
            exists &= ~(frozen & ~mixed)
        # A single-phase state below the critical temperature is liquid if it is denser than the critical
        # point: the saturated liquid is denser than that all the way up, and the saturated vapor lighter
        phase = np.where(mixed, 4,
                         np.where(temperature >= limits.criticalTemperature,
                                  np.where(pressure >= limits.criticalPressure, 3, 2),
                                  np.where(density >= limits.criticalDensity, 1, 2)))
    phase = np.where(exists, phase, 0)

    inside = mixed & (quality > 0.0) & (quality < 1.0)
    answer = {}
    for code in codes:
        if code == 'Q':
            column = np.where(mixed, quality, np.nan)
        else:
            column = values[code].copy()
        column[~exists] = np.nan
        if not QUANTITIES[code].twoPhase:
            column[inside] = np.nan
        answer[code] = column.reshape(shape)

    return StateSet(values = answer, phase = phase.reshape(shape))

#--------------------------------------------------------------------------------------------------------------------------#
# -- Landmarks -- #
#--------------------------------------------------------------------------------------------------------------------------#

# The quantities a landmark is given in: those a diagram's axes can be
_axisCodes = ('T', 'P', 'D', 'H', 'S')

def saturationLine(fluid: str, backend: str = None, codes = (), count: int = 60) -> dict:

    '''

    The saturation line as one path: the saturated liquid from the coldest state up to the critical
    point, then the saturated vapor back down.

    Parameters:
    -----------
    codes : sequence of str
        Quantities to give along the path besides T, P, D, H and S. Those but the five are NaN at the
        critical point, where the specific heats have no limit.

    Returns:
    --------
    dict : each quantity along the path, SI units; `peak` is the critical point's index

    '''

    backend = _backend(backend)
    limits = fluidLimits(fluid, backend)
    # Spaced closer toward the critical point, where the line turns
    span = limits.criticalTemperature - limits.minTemperature
    temperature = limits.criticalTemperature - span * np.linspace(1.0, 0.01, count)**2
    temperature[0] = limits.minTemperature * (1.0 + 1e-9)
    every = tuple(dict.fromkeys((*_axisCodes, *codes)))
    liquid = evaluateStates(fluid, 'TQ', temperature, 0.0, every, backend).values
    vapor = evaluateStates(fluid, 'TQ', temperature, 1.0, every, backend).values
    known = {'liquid': np.all([np.isfinite(liquid[code]) for code in _axisCodes], axis = 0),
             'vapor':  np.all([np.isfinite(vapor[code]) for code in _axisCodes], axis = 0)}
    branches = {code: (liquid[code][known['liquid']], vapor[code][known['vapor']][::-1]) for code in every}

    # The critical point is the fluid's own constant. A few equations stop just short of it, and give no
    # enthalpy or entropy there; the two branches meet, so their last states stand on either side
    critical = evaluateStates(fluid, 'TD', limits.criticalTemperature, limits.criticalDensity, ('H', 'S'), backend).values
    point = {'T': limits.criticalTemperature, 'P': limits.criticalPressure, 'D': limits.criticalDensity}
    for code in ('H', 'S'):
        value = float(critical[code][0])
        point[code] = value if np.isfinite(value) else 0.5 * float(branches[code][0][-1] + branches[code][1][0])
    path = {code: np.concatenate([branches[code][0], [point.get(code, np.nan)], branches[code][1]]) for code in every}

    return {**path, 'peak': len(branches['T'][0])}

def pseudocriticalLine(fluid: str, backend: str = None, pressures = None) -> dict:

    '''

    The pseudo-critical line: at each pressure above the critical, the state where the specific heat at
    constant pressure is greatest along the isobar.

    Parameters:
    -----------
    pressures : array_like, optional
        Pressures to find it at [Pa]; by default from just above the critical pressure to ten times it.

    Returns:
    --------
    dict : each of T, P, D, H and S along the line, SI units, NaN at a pressure with no peak

    '''

    backend = _backend(backend)
    limits = fluidLimits(fluid, backend)
    if pressures is None:
        pressures = np.geomspace(1.02 * limits.criticalPressure, min(10.0 * limits.criticalPressure, limits.maxPressure), 20)
    pressures = np.atleast_1d(np.asarray(pressures, dtype = float))

    # Each round samples every isobar's bracket and closes the bracket on the samples beside the peak
    low = np.full(len(pressures), limits.criticalTemperature)
    high = np.full(len(pressures), min(2.0 * limits.criticalTemperature, limits.maxTemperature))
    start, end = low.copy(), high.copy()
    samples = 21
    for _ in range(5):
        steps = np.linspace(0.0, 1.0, samples)
        temperature = low[:, None] + (high - low)[:, None] * steps[None, :]
        heat = evaluateStates(fluid, 'TP', temperature, pressures[:, None], ('Cp',), backend).values['Cp']
        best = np.argmax(np.where(np.isfinite(heat), heat, -np.inf), axis = 1)
        rows = np.arange(len(pressures))
        low, high = temperature[rows, np.maximum(best - 1, 0)], temperature[rows, np.minimum(best + 1, samples - 1)]
    peak = 0.5 * (low + high)
    # A greatest value at either end of the search is not a peak
    peak[(peak - start < 1e-3) | (end - peak < 1e-3)] = np.nan
    line = evaluateStates(fluid, 'TP', peak, pressures, _axisCodes, backend).values

    return dict(line)

@functools.lru_cache(maxsize = 64)
def fluidLandmarks(fluid: str, backend: str = None) -> dict:

    '''

    What a diagram of a fluid is read against, and the ranges it opens on.

    Returns:
    --------
    dict : 'critical' (the critical point), 'saturation' (`saturationLine`), 'pseudocritical'
        (`pseudocriticalLine`), 'limits' (`FluidLimits`) and 'ranges', each quantity an axis can be as
        (low, high); SI units

    '''

    backend = _backend(backend)
    limits = fluidLimits(fluid, backend)
    saturation = saturationLine(fluid, backend)
    critical = {code: float(saturation[code][saturation['peak']]) for code in _axisCodes}

    # Room temperature belongs on the plot of a cryogen, and some room above the dome on every plot
    top = min(limits.maxTemperature, max(2.0 * limits.criticalTemperature, 300.0))
    ranges = {'T': (float(np.min(saturation['T'])), float(top)),
              'P': (limits.criticalPressure / 100.0, min(4.0 * limits.criticalPressure, limits.maxPressure)),
              'Q': (0.0, 1.0)}
    corners = evaluateStates(fluid, 'TP', [ranges['T'][0], top, top], [ranges['P'][1], ranges['P'][0], ranges['P'][1]],
                             ('D', 'H', 'S'), backend).values
    for code in ('D', 'H', 'S'):
        known = np.concatenate([saturation[code], corners[code]])
        ranges[code] = (float(np.nanmin(known)), float(np.nanmax(known)))

    return {'critical': critical, 'saturation': saturation, 'pseudocritical': pseudocriticalLine(fluid, backend),
            'limits': limits, 'ranges': ranges}
