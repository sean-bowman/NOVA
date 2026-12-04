# -- NOVA GUI Fluid Property Viewer -- #

'''

The states the Fluids workspace draws: reading a request, solving it in a worker process, and keeping
what was solved.

A request names a fluid, two state inputs and the quantities to draw. Each input is a value or a range,
and how many are ranges sets what comes back:

    none    'point'   every quantity at the state
    one     'line'    each quantity asked for against the input that varies
    two     'map'     each quantity asked for over both

    {'fluid': str, 'inputs': [{'quantity': 'P', 'value': float} or
                              {'quantity': 'T', 'low': float, 'high': float, 'count': int, 'log': bool}, ...],
     'outputs': [codes], 'run': a kept run whose coolant to draw over a map, or None}

Values are SI. The codes are `NOVA.fluidStates.QUANTITIES`, and that module computes the states.

The property backends hold the interpreter while they work, and a wide grid takes seconds, so they run in
a process of their own (`FluidWorker`) and the server goes on answering. It starts with the first
request, takes one at a time, and is started again if it dies. What it solved is kept, the least recently
drawn going first, so a change of unit, palette or rendering draws without solving again.

novaGui.fluidFigures draws the results.

Author: Sean Bowman
Date:   12/03/2026

'''

# Standard library imports
import collections
import json
import math
import multiprocessing
import threading

# Third-party imports
import numpy as np

maxAxisCount = 161        # states along one axis of a map; a full map of them is 26 thousand
maxLineCount = 1001       # states along a line
maxOutputs = 6            # quantities drawn at once
keptResults = 24          # solved requests kept for drawing again

# The axis each quantity takes on a map: the later of the two is drawn upward, so pressure stands over
# temperature and enthalpy, temperature over entropy, and enthalpy over entropy
axisOrder = ('Q', 'S', 'D', 'H', 'T', 'P')

#--------------------------------------------------------------------------------------------------------------------------#
# -- Requests -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _number(value, what: str) -> float:

    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f'{what} needs a number') from None
    if not math.isfinite(number):
        raise ValueError(f'{what} needs a finite number')

    return number

def readRequest(body: dict) -> dict:

    '''

    A request from the browser, checked and completed.

    Raises:
    -------
    ValueError : with what is wrong, in words for the form

    '''

    from NOVA.fluidStates import QUANTITIES, STATEPAIRS

    if not isinstance(body, dict) or not isinstance(body.get('inputs'), list) or len(body['inputs']) != 2:
        raise ValueError('A state takes two inputs.')
    inputs = []
    for entry in body['inputs']:
        code = entry.get('quantity') if isinstance(entry, dict) else None
        if code not in axisOrder:
            raise ValueError(f'{code!r} is not a state input.')
        name = QUANTITIES[code].label
        if 'value' in entry:
            inputs.append({'quantity': code, 'value': _number(entry['value'], name)})
            continue
        low, high = _number(entry.get('low'), f'{name}, from'), _number(entry.get('high'), f'{name}, to')
        if not high > low:
            raise ValueError(f'{name} has to run from a lower value to a higher one.')
        log = bool(entry.get('log'))
        if log and low <= 0.0:
            raise ValueError(f'{name} has to start above zero to be spaced by ratio.')
        inputs.append({'quantity': code, 'low': low, 'high': high, 'count': int(_number(entry.get('count', 61), f'{name}, states')),
                       'log': log})

    codes = [entry['quantity'] for entry in inputs]
    if codes[0] == codes[1]:
        raise ValueError(f'Both inputs are {QUANTITIES[codes[0]].label.lower()}; a state takes two different ones.')
    if ''.join(codes) not in STATEPAIRS and ''.join(reversed(codes)) not in STATEPAIRS:
        raise ValueError(f'{QUANTITIES[codes[0]].label} and {QUANTITIES[codes[1]].label.lower()} do not fix one state.')
    ranged = [entry for entry in inputs if 'low' in entry]
    most = maxAxisCount if len(ranged) == 2 else maxLineCount
    for entry in ranged:
        if not 2 <= entry['count'] <= most:
            raise ValueError(f'{QUANTITIES[entry["quantity"]].label} takes 2 to {most} states here.')

    outputs = [code for code in dict.fromkeys(body.get('outputs') or []) if code in QUANTITIES]
    if ranged and not outputs:
        raise ValueError('Choose a property to draw.')
    if len(outputs) > maxOutputs:
        raise ValueError(f'Draw at most {maxOutputs} properties at once.')

    return {'fluid': str(body.get('fluid') or ''), 'inputs': inputs, 'outputs': outputs,
            'run': body.get('run') if len(ranged) == 2 else None}

#--------------------------------------------------------------------------------------------------------------------------#
# -- In the worker -- #
#--------------------------------------------------------------------------------------------------------------------------#

def catalog() -> dict:

    '''What the form offers: the backend, its fluids, the quantities with their units, and the input pairs.'''

    from NOVA import fluidStates

    return {'backend': fluidStates.installedBackends()[0], 'fluids': list(fluidStates.availableFluids()),
            'quantities': [{'code': code, 'label': quantity.label, 'input': code in axisOrder}
                           for code, quantity in fluidStates.QUANTITIES.items()],
            'units': fluidStates.unitTable(), 'pairs': list(fluidStates.STATEPAIRS),
            'maxAxisCount': maxAxisCount, 'maxLineCount': maxLineCount, 'maxOutputs': maxOutputs}

def describeFluid(name: str) -> dict:

    '''A fluid's limits, critical point and the ranges its diagrams open on, SI units.'''

    from dataclasses import asdict

    from NOVA import fluidStates

    marks = fluidStates.fluidLandmarks(name)

    return {'name': name, 'limits': asdict(marks['limits']), 'critical': marks['critical'],
            'ranges': {code: list(bounds) for code, bounds in marks['ranges'].items()}}

def matchCoolant(name: str) -> str | None:

    from NOVA import fluidStates

    return fluidStates.matchFluid(name)

def coolantStates(fluid: str, passes: list, codes: tuple) -> list:

    '''

    Quantities along a run's coolant, from the temperature and pressure the jacket solve keeps.

    Parameters:
    -----------
    passes : list
        {'label', 'temperature', 'pressure'} of each pass, station by station.

    Returns:
    --------
    list : {'label', 'values': {code: array}, 'missing': stations with no state}, each pass running from
        its colder end, where the coolant comes in

    '''

    from NOVA import fluidStates

    drawn = []
    for entry in passes:
        temperature, pressure = np.asarray(entry['temperature'], float), np.asarray(entry['pressure'], float)
        if temperature[0] > temperature[-1]:
            temperature, pressure = temperature[::-1], pressure[::-1]
        states = fluidStates.evaluateStates(fluid, 'TP', temperature, pressure, codes)
        drawn.append({'label': entry['label'], 'values': states.values, 'missing': int(np.count_nonzero(states.phase == 0))})

    return drawn

def coolantRanges(fluid: str, passes: list) -> dict:

    '''The least and greatest of each quantity an axis can be along a run's coolant, SI units.'''

    codes = ('T', 'P', 'D', 'H', 'S')
    states = [entry['values'] for entry in coolantStates(fluid, passes, codes)]
    every = {code: np.concatenate([values[code] for values in states]) for code in codes}

    return {code: [float(np.nanmin(values)), float(np.nanmax(values))] for code, values in every.items() if np.isfinite(values).any()}

def _axis(entry: dict) -> np.ndarray:

    if entry['log']:
        return np.geomspace(entry['low'], entry['high'], entry['count'])

    return np.linspace(entry['low'], entry['high'], entry['count'])

def _acrossSaturation(fluid: str, axis: np.ndarray, values: dict, phase: np.ndarray, varies: str, held: float) -> tuple:

    '''

    A line of temperature or pressure that passes from liquid straight to gas, with the two saturated
    states put in where it does and a gap between them, so each side runs to the saturation line and
    nothing joins them.

    '''

    from NOVA import fluidStates

    jumps = [index for index in range(len(axis) - 1) if {int(phase[index]), int(phase[index + 1])} == {1, 2}]
    if not jumps:
        return axis, values, phase, None
    at = jumps[0]
    pair = 'PQ' if varies == 'T' else 'TQ'
    codes = tuple(dict.fromkeys([varies, *values]))
    saturated = fluidStates.evaluateStates(fluid, pair, held, [0.0, 1.0], codes).values
    place = float(saturated[varies][0])
    if not axis[at] <= place <= axis[at + 1]:
        return axis, values, phase, None
    order = [0, 1] if phase[at] == 1 else [1, 0]
    split = at + 1

    def joined(column, between):
        return np.concatenate([column[:split], between, column[split:]])

    values = {code: joined(column, [saturated[code][order[0]], np.nan, saturated[code][order[1]]]) for code, column in values.items()}

    return (joined(axis, [place, place, place]), values, joined(phase, [phase[at], 0, phase[at + 1]]), place)

def solve(request: dict, passes: list) -> dict:

    '''

    Solve a request (`readRequest`).

    Parameters:
    -----------
    passes : list
        The coolant passes to draw over a map (`coolantStates`), or an empty list.

    Returns:
    --------
    dict : 'kind', 'fluid', 'backend', 'critical', and by kind
        point   'values' {code: float} and 'phase' (its name)
        line    'axis' {'code', 'log', 'values'}, 'held' {'code', 'value'}, 'values' {code: array}, 'phases',
                'saturation' (where the line crosses it, or None)
        map     'axes' [across, up], 'values' {code: array by row}, 'phases', 'saturation' and
                'pseudocritical' (NOVA.fluidStates), 'passes'
        and 'missing', the states with no answer, out of 'states'

    '''

    from NOVA import fluidStates

    fluid = request['fluid']
    marks = fluidStates.fluidLandmarks(fluid)
    label = next((entry['label'] for entry in fluidStates.availableFluids() if entry['name'] == fluid), fluid)
    common = {'fluid': label, 'backend': fluidStates.installedBackends()[0], 'critical': marks['critical']}
    inputs = {entry['quantity']: entry for entry in request['inputs']}
    codes = list(inputs)
    pair = ''.join(codes) if ''.join(codes) in fluidStates.STATEPAIRS else ''.join(reversed(codes))
    ranged = [code for code in codes if 'low' in inputs[code]]

    if not ranged:
        states = fluidStates.evaluateStates(fluid, pair, inputs[pair[0]]['value'], inputs[pair[1]]['value'], list(fluidStates.QUANTITIES))
        return {**common, 'kind': 'point', 'values': {code: float(column[0]) for code, column in states.values.items()},
                'phase': fluidStates.PHASES[int(states.phase[0])], 'missing': int(states.phase[0] == 0), 'states': 1}

    if len(ranged) == 1:
        varies, held = ranged[0], next(code for code in codes if code not in ranged)
        axis = _axis(inputs[varies])
        first, second = (axis, inputs[held]['value']) if pair[0] == varies else (inputs[held]['value'], axis)
        states = fluidStates.evaluateStates(fluid, pair, first, second, request['outputs'])
        missing = int(np.count_nonzero(states.phase == 0))
        values, phase, crossing = states.values, states.phase, None
        if pair == 'TP':
            axis, values, phase, crossing = _acrossSaturation(fluid, axis, values, phase, varies, inputs[held]['value'])
        return {**common, 'kind': 'line', 'axis': {'code': varies, 'log': inputs[varies]['log'], 'values': axis},
                'held': {'code': held, 'value': inputs[held]['value']}, 'values': values, 'phases': phase,
                'saturation': crossing, 'missing': missing, 'states': inputs[varies]['count']}

    across, up = sorted(codes, key = axisOrder.index)
    x, y = _axis(inputs[across]), _axis(inputs[up])
    gridX, gridY = np.meshgrid(x, y)
    first, second = (gridX, gridY) if pair[0] == across else (gridY, gridX)
    states = fluidStates.evaluateStates(fluid, pair, first, second, request['outputs'])
    drawn = tuple(dict.fromkeys([across, up, *request['outputs']]))
    pathCodes = tuple(code for code in drawn if code != 'Q')
    pseudo = marks['pseudocritical']
    known = np.isfinite(pseudo['T'])

    return {**common, 'kind': 'map',
            'axes': [{'code': code, 'log': inputs[code]['log'], 'values': values} for code, values in ((across, x), (up, y))],
            'values': states.values, 'phases': states.phase,
            'saturation': fluidStates.saturationLine(fluid, codes = pathCodes),
            'pseudocritical': fluidStates.evaluateStates(fluid, 'TP', pseudo['T'][known], pseudo['P'][known], pathCodes).values,
            'passes': coolantStates(fluid, passes, drawn), 'missing': int(np.count_nonzero(states.phase == 0)), 'states': gridX.size}

_jobs = {function.__name__: function for function in (catalog, describeFluid, matchCoolant, coolantRanges, solve)}

def serveJobs(connection) -> None:

    '''

    The worker's loop: take a job's name and arguments, answer (True, result) or (False, what went wrong).
    It ends when the server goes.

    '''

    import os

    os.environ.setdefault('NOVA_HEADLESS', '1')
    while True:
        try:
            name, arguments = connection.recv()
        except (EOFError, OSError):
            return
        try:
            answer = (True, _jobs[name](*arguments))
        except Exception as error:                         # noqa: BLE001 -- any failure is the job's answer
            # NOVA's own errors carry their sentence apart from the banner they print
            answer = (False, str(getattr(error, 'message', '') or error).strip() or type(error).__name__)
        connection.send(answer)

#--------------------------------------------------------------------------------------------------------------------------#
# -- In the server -- #
#--------------------------------------------------------------------------------------------------------------------------#

class FluidWorker:

    '''One process that solves fluid states, one job at a time.'''

    # -- Constructor -- #
    def __init__(self):

        self._context = multiprocessing.get_context('spawn')
        self._lock = threading.Lock()
        self._process = None
        self._connection = None
        self._closed = False

    # -- Private Helper Methods -- #
    def _start(self) -> None:

        self._connection, theirs = self._context.Pipe()
        self._process = self._context.Process(target = serveJobs, args = (theirs,), name = 'novaFluids', daemon = True)
        self._process.start()
        theirs.close()

    # -- Public Methods -- #
    def call(self, name: str, *arguments):

        '''

        Run a job in the worker and return its result.

        Raises:
        -------
        ValueError : with the job's own reason
        RuntimeError : if the worker died; the next call starts another

        '''

        with self._lock:
            if self._closed:
                raise RuntimeError('NOVA is closing')
            if self._process is None or not self._process.is_alive():
                self._start()
            try:
                self._connection.send((name, arguments))
                while not self._connection.poll(0.25):
                    if not self._process.is_alive() and not self._connection.poll(0.0):
                        raise EOFError
                solved, answer = self._connection.recv()
            except (EOFError, OSError) as error:
                code = self._process.exitcode
                self._process = None
                raise RuntimeError(f'the property worker stopped (exit code {code})') from error
        if not solved:
            raise ValueError(answer)

        return answer

    def shutdown(self) -> None:

        self._closed = True
        process = self._process
        if process is not None and process.is_alive():
            process.terminate()
            process.join(timeout = 5.0)

class FluidViewer:

    '''

    Answers the Fluids workspace's requests, keeping what was solved.

    Parameters:
    -----------
    worker : FluidWorker, optional
        Where the jobs run.

    '''

    # -- Constructor -- #
    def __init__(self, worker = None):

        self.worker = worker if worker is not None else FluidWorker()
        self._lock = threading.Lock()
        self._kept = collections.OrderedDict()             # job as JSON: result

    # -- Private Helper Methods -- #
    def _once(self, name: str, *arguments):

        '''A job's result, from what was solved before where it can be.'''

        key = json.dumps([name, arguments], sort_keys = True, default = list)
        with self._lock:
            if key in self._kept:
                self._kept.move_to_end(key)
                return self._kept[key]
        result = self.worker.call(name, *arguments)
        with self._lock:
            self._kept[key] = result
            while len(self._kept) > keptResults:
                self._kept.popitem(last = False)

        return result

    # -- Public Methods -- #
    def catalog(self) -> dict:

        return self._once('catalog')

    def fluid(self, name: str) -> dict:

        return self._once('describeFluid', name)

    def match(self, name: str) -> str | None:

        '''The backend's name for a fluid a config names, or None.'''

        return self._once('matchCoolant', name)

    def coolant(self, fluid: str, passes: list) -> dict:

        '''The states a run's coolant runs between (`coolantRanges`).'''

        return self._once('coolantRanges', fluid, passes)

    def solve(self, body: dict, passesOf = None) -> dict:

        '''

        Solve a request from the browser.

        Parameters:
        -----------
        passesOf : callable, optional
            Gives a kept run's coolant passes for a fluid, `passesOf(runId, fluid)`, as `coolantStates`
            takes them.

        '''

        request = readRequest(body)
        run = request.pop('run')
        passes = passesOf(run, request['fluid']) if run is not None and passesOf is not None else []

        return self._once('solve', request, passes)

    def shutdown(self) -> None:

        self.worker.shutdown()
