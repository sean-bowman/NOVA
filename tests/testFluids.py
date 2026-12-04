# -- NOVA: Fluids Workspace Tests -- #

'''

The server side of the GUI's Fluids workspace (novaGui.fluids, novaGui.fluidFigures): the requests it
refuses, what each kind of request solves, the figures, the table and the CSV drawn from it, a run's
coolant over a map, the routes, and the worker process that does the solving.

The jobs run in this process except in the one test of the worker, which starts it, stops it and starts
it again. `tests/testFluidStates.py` holds the values themselves to their references.

Author: Sean Bowman

'''

# Standard library imports
import csv
import io
import json
import types

# Third-party imports
import numpy as np
import pytest

pytest.importorskip('CoolProp')
pytest.importorskip('fastapi')

from fastapi.testclient import TestClient

# Local imports
from novaGui import fluidFigures, fluids
from novaGui.server import createApp
from novaGui.session import RunRecord, RunSession

class DirectWorker:

    '''Runs the worker's jobs in this process and counts them, its answers those of the real one.'''

    def __init__(self):

        self.calls = []

    def call(self, name: str, *arguments):

        self.calls.append(name)
        try:
            return fluids._jobs[name](*arguments)
        except Exception as error:                         # noqa: BLE001 -- as the worker answers
            raise ValueError(getattr(error, 'message', '') or str(error)) from error

    def shutdown(self) -> None:

        pass

@pytest.fixture(scope = 'module')
def viewer():

    return fluids.FluidViewer(DirectWorker())

@pytest.fixture(scope = 'module')
def methane(viewer):

    return viewer.match('Methane')

def _range(code: str, low: float, high: float, count: int = 21, log: bool = False) -> dict:

    return {'quantity': code, 'low': low, 'high': high, 'count': count, 'log': log}

def _held(code: str, value: float) -> dict:

    return {'quantity': code, 'value': value}

def _map(fluid: str, outputs: list = ('D',)) -> dict:

    return {'fluid': fluid, 'inputs': [_range('P', 1e5, 2e7, log = True), _range('T', 120.0, 350.0, 24)], 'outputs': list(outputs)}

#--------------------------------------------------------------------------------------------------------------------------#
# -- Requests -- #
#--------------------------------------------------------------------------------------------------------------------------#

@pytest.mark.parametrize('inputs, outputs, reason', [
    ([_held('T', 300.0)], ['D'], 'two inputs'),
    ([_held('T', 300.0), _held('T', 310.0)], ['D'], 'two different ones'),
    ([_held('T', 300.0), _held('H', 1e5)], ['D'], 'do not fix one state'),
    ([_held('HT', 300.0), _held('P', 1e5)], ['D'], 'not a state input'),
    ([_held('T', 'warm'), _held('P', 1e5)], ['D'], 'needs a number'),
    ([_held('T', float('nan')), _held('P', 1e5)], ['D'], 'finite'),
    ([_range('T', 300.0, 200.0), _held('P', 1e5)], ['D'], 'lower value to a higher'),
    ([_range('H', -1.0, 2.0, log = True), _held('P', 1e5)], ['D'], 'above zero'),
    ([_range('T', 200.0, 300.0), _held('P', 1e5)], [], 'Choose a property'),
    ([_range('T', 200.0, 300.0, 5000), _held('P', 1e5)], ['D'], 'takes 2 to'),
    ([_range('T', 200.0, 300.0, 500), _range('P', 1e5, 1e6)], ['D'], 'takes 2 to'),
    ([_range('T', 200.0, 300.0), _held('P', 1e5)], ['D', 'H', 'S', 'E', 'Cp', 'Cv', 'W'], 'at most'),
])
def testARequestThatCannotBeDrawnSaysWhy(inputs, outputs, reason):

    with pytest.raises(ValueError, match = reason):
        fluids.readRequest({'fluid': 'x', 'inputs': inputs, 'outputs': outputs})

def testARunIsDrawnOnlyOverAMap():

    over = {'fluid': 'x', 'outputs': ['D'], 'run': 3}
    assert fluids.readRequest({**over, 'inputs': [_range('T', 1.0, 2.0), _range('P', 1.0, 2.0)]})['run'] == 3
    assert fluids.readRequest({**over, 'inputs': [_range('T', 1.0, 2.0), _held('P', 1.0)]})['run'] is None

#--------------------------------------------------------------------------------------------------------------------------#
# -- What each kind solves and draws -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testTwoValuesGiveATableOfTheState(viewer, methane):

    result = viewer.solve({'fluid': methane, 'inputs': [_held('P', 1e7), _held('T', 300.0)]})
    rows = {row['code']: row for row in fluidFigures.table(result, {'P': 'psi'})}

    assert result['kind'] == 'point' and result['phase'] == 'supercritical' and fluidFigures.figures(result, {}, 'dark') == []
    assert rows['D']['value'] == pytest.approx(75.17549, rel = 1e-5)         # NIST WebBook
    assert rows['P'] == {'code': 'P', 'label': 'Pressure', 'unit': 'psi', 'value': pytest.approx(1450.377, rel = 1e-5)}
    assert rows['Q']['value'] is None

def testALineStopsAndStartsAtTheSaturationLine(viewer, methane):

    result = viewer.solve({'fluid': methane, 'inputs': [_range('T', 120.0, 300.0, 50), _held('P', 2e6)], 'outputs': ['D', 'Cp']})
    figure = fluidFigures.figures(result, {}, 'dark')[0]
    y = figure['data'][0]['y']
    gap = y.index(None)

    # The saturated liquid on one side of the gap and the saturated vapor on the other, at one temperature
    assert result['saturation'] == pytest.approx(165.9, abs = 0.1)
    assert figure['data'][0]['x'][gap - 1] == figure['data'][0]['x'][gap + 1] and y[gap - 1] > 5.0 * y[gap + 1]
    assert 'saturation' in figure['layout']['annotations'][0]['text'] and len(y) == 53

def testALineAboveTheCriticalPressureIsWhole(viewer, methane):

    result = viewer.solve({'fluid': methane, 'inputs': [_range('T', 120.0, 300.0, 50), _held('P', 1e7)], 'outputs': ['D']})

    assert result['saturation'] is None and None not in fluidFigures.figures(result, {}, 'dark')[0]['data'][0]['y']

def testAMapPutsPressureUpward(viewer, methane):

    result = viewer.solve(_map(methane))
    figure = fluidFigures.figures(result, {'T': 'degC'}, 'dark')[0]
    contour, layout = figure['data'][0], figure['layout']

    assert [axis['code'] for axis in result['axes']] == ['T', 'P']
    assert len(contour['x']) == 24 and len(contour['y']) == 21 and contour['x'][0] == pytest.approx(-153.15)
    assert layout['yaxis']['type'] == 'log' and layout['xaxis']['title']['text'] == 'Temperature [degC]'
    # Density spans decades here, so its color runs by the logarithm and the hover reads the value itself
    assert contour['customdata'][0][-1] == pytest.approx(10.0**contour['z'][0][-1], rel = 1e-4)
    assert {trace.get('name') for trace in figure['data']} >= {'saturation', 'pseudo-critical', 'critical point'}

@pytest.mark.parametrize('mode', ['dark', 'light'])
@pytest.mark.parametrize('surface', [False, True])
def testEveryFigureIsPlainJson(viewer, methane, mode, surface):

    # A browser's JSON has no NaN, and the specific heat is blank in the dome
    request = {'fluid': methane, 'inputs': [_range('H', 0.0, 9e5), _range('P', 1e5, 1e7, log = True)], 'outputs': ['Cp', 'T']}
    figures = fluidFigures.figures(viewer.solve(request), {}, mode, surface)

    assert [figure['key'] for figure in figures] == ['Cp', 'T']
    assert figures[0]['data'][0]['type'] == ('surface' if surface else 'contour')
    json.dumps(figures, allow_nan = False)

def testBlankStatesAreCounted(viewer, methane):

    result = viewer.solve({'fluid': methane, 'inputs': [_range('T', 50.0, 130.0, 9), _held('P', 1e7)], 'outputs': ['D']})

    assert result['missing'] == 5 and fluidFigures.notes(result)[0].startswith('5 of 9 states are blank')
    assert fluidFigures.notes(viewer.solve(_map(methane))) == []

def testTheCsvCarriesEveryStateDrawn(viewer, methane):

    result = viewer.solve(_map(methane, ['D', 'T']))
    rows = list(csv.reader(io.StringIO(fluidFigures.csvText(result, {}))))

    # Temperature is an axis already, so it is not a column twice
    assert rows[1] == ['Temperature [K]', 'Pressure [MPa]', 'Density [kg/m^3]', 'Phase'] and len(rows) == 2 + 24 * 21
    assert rows[2][0] == '120' and float(rows[2][1]) == pytest.approx(0.1) and rows[2][3] == 'gas'

    line = viewer.solve({'fluid': methane, 'inputs': [_range('T', 120.0, 300.0, 50), _held('P', 2e6)], 'outputs': ['D']})
    lines = list(csv.reader(io.StringIO(fluidFigures.csvText(line, {}))))
    # Fifty states and the saturated two, without the gap between them
    assert len(lines) == 2 + 52 and all(row[2] for row in lines[2:])

def testTheStatusFollowsWhatIsShown(viewer, methane):

    density = {**viewer.solve(_map(methane))}
    viscosity = {**density, 'values': {'VIS': np.ones(2)}}

    assert fluidFigures.validationModels({**density, 'backend': 'CoolProp'}) == ['fluidStates']
    assert fluidFigures.validationModels({**viscosity, 'backend': 'CoolProp'}) == ['fluidStates', 'fluidTransport']
    assert fluidFigures.validationModels({**viscosity, 'backend': 'REFPROP'}) == ['fluidStates']

def testASecondDrawingSolvesNothing(methane):

    worker = DirectWorker()
    viewer = fluids.FluidViewer(worker)
    first = viewer.solve({**_map(methane), 'units': {'T': 'K'}})

    assert viewer.solve({**_map(methane), 'units': {'T': 'degF'}}) is first and worker.calls == ['solve']

#--------------------------------------------------------------------------------------------------------------------------#
# -- A run's coolant, and the routes -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _cooledNozzle() -> types.SimpleNamespace:

    '''What the coolant path reads of a run: a single-pass methane jacket, warming toward the injector.'''

    stations = np.linspace(0.0, 1.0, 12)
    results = {'xHotWall3D': stations, 'temperature': np.linspace(420.0, 130.0, 12), 'pressure': np.linspace(1.5e7, 1.8e7, 12)}

    return types.SimpleNamespace(coolant = 'Methane', nChannel = 100, maxWallTemperature = 800.0, channelThermalResults = results)

@pytest.fixture
def client(viewer):

    session = RunSession()
    for runId, nozzle in ((1, _cooledNozzle()), (2, types.SimpleNamespace())):
        record = RunRecord(runId, {'ok': True, 'runName': 'engine', 'picklePath': 'held in memory', 'elapsedSec': 1.0})
        record._nozzle = nozzle
        session.adopt(record)
    app = createApp(session, warm = False)
    app.state.fluids = viewer
    yield TestClient(app)
    session.shutdown()

def testTheCatalogOffersWhatTheFormNeeds(client):

    offered = client.get('/api/fluids').json()

    assert offered['backend'] in ('REFPROP', 'CoolProp') and len(offered['fluids']) > 100 and offered['fluids'][0]['common']
    assert {quantity['code'] for quantity in offered['quantities'] if quantity['input']} == set('TPDHSQ')
    assert offered['units']['T']['units'][0] == {'unit': 'K', 'scale': 1.0, 'offset': 0.0}

def testAStateComesBackWithItsValidation(client, methane):

    solved = client.post('/api/fluids/states?mode=light', json = {**_map(methane), 'units': {'P': 'bar'}}).json()

    assert solved['kind'] == 'map' and solved['figures'][0]['layout']['yaxis']['title']['text'] == 'Pressure [bar]'
    assert solved['validation']['status'] == 'validated'

@pytest.mark.parametrize('path, body, code, reason', [
    ('/api/fluids/NOPE', None, 400, 'NOPE'),
    ('/api/fluids/states', {'fluid': 'x', 'inputs': []}, 400, 'two inputs'),
    ('/api/runs/2/coolant', None, 404, 'no cooling channels'),
    ('/api/runs/9/coolant', None, 404, 'not kept'),
])
def testARefusalCarriesItsReason(client, path, body, code, reason):

    answer = client.get(path) if body is None else client.post(path, json = body)

    assert answer.status_code == code and reason in answer.json()['detail']

def testARunsCoolantIsDrawnOverAMapOfItsFluid(client, methane):

    coolant = client.get('/api/runs/1/coolant').json()
    assert coolant['fluid'] == methane and coolant['passes'] == ['Jacket']
    assert coolant['ranges']['T'] == [130.0, 420.0] and coolant['ranges']['H'][0] < coolant['ranges']['H'][1]

    figure = client.post('/api/fluids/states', json = {**_map(methane), 'run': 1}).json()['figures'][0]
    path = next(trace for trace in figure['data'] if trace.get('name') == 'Jacket')
    # From the cold end, where the coolant comes in, past the map's own 350 K, which the axis opens to hold
    assert path['x'][0] == 130.0 and path['x'][-1] == 420.0 and figure['layout']['xaxis']['range'] == [120.0, 420.0]
    assert figure['layout']['annotations'][0]['text'] == 'Jacket, in'

def testAnotherFluidsMapHasNoCoolantOnIt(client, viewer):

    oxygen = {**_map(viewer.match('Oxygen')), 'run': 1}
    names = {trace.get('name') for trace in client.post('/api/fluids/states', json = oxygen).json()['figures'][0]['data']}

    assert 'Jacket' not in names and 'saturation' in names

#--------------------------------------------------------------------------------------------------------------------------#
# -- The worker -- #
#--------------------------------------------------------------------------------------------------------------------------#

def testTheWorkerAnswersRefusesAndStartsAgain():

    worker = fluids.FluidWorker()
    try:
        found = worker.call('matchCoolant', 'Water')
        assert worker.call('describeFluid', found)['critical']['T'] == pytest.approx(647.096, abs = 0.01)
        with pytest.raises(ValueError, match = 'NOPE'):
            worker.call('describeFluid', 'NOPE')

        # A backend can take its process down with it; the next job starts another
        first = worker._process
        first.terminate()
        first.join(timeout = 10.0)
        assert worker.call('matchCoolant', 'Water') == found and worker._process is not first
    finally:
        worker.shutdown()
    with pytest.raises(RuntimeError, match = 'closing'):
        worker.call('matchCoolant', 'Water')
