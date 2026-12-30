# -- Instrument Ports: Their Dimensions, Where They Stand, the Part and Wiring -- #

'''

The bosses pressure taps and thermocouples screw into (`NOVA.instrumentPorts`).

The dimensions are held to what a port has to be and to one row of the standard's own table. A tap's error and the boss's
strength are held to sums done by hand. On an engine each boss is then held to what it promises: it points at the passage
it reads, prints without a support, keeps its metal, and both the passages' networks and their openings come out as counted.

'''

# Standard library imports
import json
import math
import os
import sys
from types import SimpleNamespace

# Third-party imports
import numpy as np
import pytest

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(repositoryRoot, 'src'))
sys.path.insert(0, repositoryRoot)

# Local imports
from NOVA import Nozzle, blends, figures, fusedPart, instrumentPorts, printPreparation   # noqa: E402
from NOVA.errors import InvalidInputError                                                 # noqa: E402
from novaGui.analysis import resultRows                                                   # noqa: E402
from novaGui.viewCatalog import availableViews                                            # noqa: E402

inch = 25.4     # [mm]

asked = [{'on': 'inletVolute', 'clocking': 200, 'name': 'inlet pressure'},
         {'on': 'outletVolute', 'clocking': 250, 'measures': 'temperature', 'name': 'outlet temperature'},
         {'on': 'inletLine', 'name': 'line pressure'},
         {'on': 'channel', 'clocking': 180, 'station': 0.45, 'name': 'bell', 'standard': 'MS33649', 'size': 3},
         {'on': 'channel', 'clocking': 180, 'station': -0.15, 'name': 'chamber'}]

def shippedConfig(**changes) -> dict:

    with open(os.path.join(repositoryRoot, 'src', 'NOVA', 'assets', 'NOVANozzle.json'), encoding = 'utf-8') as handle:
        return json.load(handle) | changes

def run(folder: str, request, **changes) -> Nozzle:

    original, Nozzle._getOutputRoot = Nozzle._getOutputRoot, lambda self: folder
    request.addfinalizer(lambda: setattr(Nozzle, '_getOutputRoot', original))
    nozzle = Nozzle()
    nozzle.generateNozzle(configPath = shippedConfig(
        filename = 'ports', divergingSectionType = 'cone', plotsEnabled = False, fusedPart = False, export = False,
        plumeAmbientPressure = None) | changes)
    return nozzle

@pytest.fixture(scope = 'module')
def engine(tmp_path_factory, request):

    '''The shipped engine with a stub on its inlet and a port on each kind of body.'''

    return run(str(tmp_path_factory.mktemp('ports')), request, inletLineFitting = 'stub', instrumentPorts = asked)

@pytest.fixture(scope = 'module')
def around(engine):

    return instrumentPorts._Around(engine)

def placed(engine, around, **port) -> instrumentPorts.InstrumentPort:

    return instrumentPorts._place(instrumentPorts.readPorts([port])[0], around)

class TestTheStandards:

    @pytest.mark.parametrize('standard', instrumentPorts.STANDARDS)
    def testEachPartOfAPortFitsInTheNext(self, standard):

        for size in instrumentPorts.portSizes(standard):
            row = instrumentPorts._catalog()[standard]['sizes'][str(size)]
            assert row['tube'] == pytest.approx(size / 16.0, abs = 6e-4)
            drill = 2.0 * instrumentPorts.drillRadius({**row, 'major': row['major'] * inch}, standard) / inch
            assert row['passage'] < drill < row['major'] < row['counterbore'] <= row['seal'] + 1e-9 < row['face']
            assert row['counterboreDepth'] < row['threadDepth'] < row['depth']

    @pytest.mark.parametrize('standard', instrumentPorts.STANDARDS)
    def testALargerTubeTakesALargerPort(self, standard):

        rows = [instrumentPorts._catalog()[standard]['sizes'][str(size)] for size in instrumentPorts.portSizes(standard)]
        for key in ('major', 'counterbore', 'face', 'threadDepth', 'depth'):
            assert all(np.diff([row[key] for row in rows]) >= 0.0), key

    def testARowOfTheStandardItself(self):

        '''SAE J1926/1's own 7/16-20 row, in millimeters: face 21, counterbore 12.45, thread 11.5 deep, tap drill 14 deep.'''

        row = instrumentPorts._catalog()['J1926']['sizes']['4']
        assert row['thread'].startswith('7/16-20')
        for key, held in (('face', 21.0), ('counterbore', 12.45), ('threadDepth', 11.5), ('depth', 14.0)):
            assert inch * row[key] == pytest.approx(held, abs = 0.15), key
        assert row['counterboreAngle'] == 12.0

    def testTheTapDrillIsTheThreadsLeastMinorDiameter(self):

        '''ASME B1.1 gives a 7/16-20 UNF internal thread a least minor diameter of 0.383 in.'''

        row = {'major': 0.4375 * inch, 'perInch': 20}
        assert 2.0 * instrumentPorts.drillRadius(row, 'J1926') / inch == pytest.approx(0.383, abs = 5e-4)

class TestTheList:

    def testWhatIsLeftOutTakesItsDefault(self):

        port, = instrumentPorts.readPorts([{'on': 'channel', 'clocking': 10, 'station': 0.1}])
        assert (port['measures'], port['standard'], port['size'], port['name']) == ('pressure', 'J1926', 4, 'port 1')
        assert port['bore'] is None and port['lean'] is None

    def testTheFormsTextIsTheSameList(self):

        assert instrumentPorts.readPorts(json.dumps(asked)) == instrumentPorts.readPorts(asked)
        assert instrumentPorts.readPorts('') == instrumentPorts.readPorts(None) == []
        assert instrumentPorts.readPorts(instrumentPorts.readPorts(asked)) == instrumentPorts.readPorts(asked)

    @pytest.mark.parametrize('raw', [
        '[{', {'on': 'channel'}, ['channel'], [{'clocking': 3}], [{'on': 'nozzle', 'clocking': 3}], [{'on': 'inletVolute'}],
        [{'on': 'channel', 'clocking': 3}], [{'on': 'inletLine', 'station': 1.5}], [{'on': 'inletVolute', 'clocking': '3'}],
        [{'on': 'inletVolute', 'clocking': 3, 'size': 7}], [{'on': 'inletVolute', 'clocking': 3, 'color': 'red'}],
        [{'on': 'inletLine', 'name': 'a'}, {'on': 'outletLine', 'name': 'a'}], [{'on': 'inletLine', 'bore': 0.5}]])
    def testWhatItRefuses(self, raw):

        with pytest.raises(InvalidInputError):
            instrumentPorts.readPorts(raw)

    def testItNeedsACooledJacket(self):

        with pytest.raises(InvalidInputError, match = 'channels are off'):
            Nozzle().setInputs(inputsPath = shippedConfig(instrumentPorts = asked, makeCoolingChannels = False))

    def testNoneUnlessAskedFor(self):

        nozzle = Nozzle()
        nozzle.setInputs(inputsPath = shippedConfig())
        assert nozzle.instrumentPorts == [] and nozzle.placedPorts == []

class TestATapsError:

    def testASumDoneByHand(self):

        '''Water at 10 m/s with a friction factor of 0.02 has a wall shear of 250 Pa, and a 1 mm hole a d+ of 500.'''

        high, plus = instrumentPorts.tapReading(1e-3, 1000.0, 1e-3, 10.0, 0.02)
        assert plus == pytest.approx(500.0)
        assert high == pytest.approx(7.4 * 250.0)

    def testTheErrorIsNoLessThanAnyMeasuredOne(self):

        '''McKeon and Smits collect 3.0 wall shears at a d+ of 750, 3.7 at 2000 and 7.4 at the most.'''

        assert instrumentPorts.mostTapError >= max(3.0, 3.7, 7.4)

class TestABosssStrength:

    def port(self, pressure: float) -> SimpleNamespace:

        row = {'major': 10.0, 'seal': 12.0, 'threadDepth': 12.0, 'counterboreDepth': 2.0}
        return SimpleNamespace(name = 'port', row = row, radius = 12.0, state = {'pressure': pressure, 'temperature': 300.0})

    def testItsWallIsLamesCylinder(self):

        '''Twice as wide outside as in, Lame's hoop stress at the bore is 5/3 of the pressure, and Tresca adds the pressure.'''

        wall, thread = instrumentPorts.portMargins(self.port(30e6), 200e6, None)
        assert wall.stress == pytest.approx((5.0 / 3.0 + 1.0) * 30e6)
        # The seal's 113.1 mm^2 over half of the thread's cylinder, 314.2 mm^2
        assert thread.stress == pytest.approx(30e6 * math.pi * 36.0 / (instrumentPorts.threadShare * math.pi * 10.0 * 10.0))

    def testTheMarginsFallWithThePressure(self):

        found = [[margin.value for margin in instrumentPorts.portMargins(self.port(pressure), 200e6, 300e6)]
                 for pressure in (10e6, 20e6, 40e6)]
        assert np.all(np.diff(np.array(found), axis = 0) < 0.0) and np.array(found).shape == (3, 4)

class TestTheBodiesItKeepsClearOf:

    def testAPipeIsATube(self):

        angle = np.linspace(0.0, 2.0 * np.pi, 33)
        run_ = np.linspace(0.0, 40.0, 9)
        grid = np.stack([np.broadcast_to(run_, (33, 9)), np.outer(5.0 * np.cos(angle), np.ones(9)),
                         np.outer(5.0 * np.sin(angle), np.ones(9))], axis = -1)
        pipe = instrumentPorts.Pipe.of(grid)
        value, way = pipe.distance(np.array([[20.0, 8.0, 0.0], [20.0, 0.0, 1.0]]))
        assert value == pytest.approx([3.0, -4.0], abs = 1e-3)
        assert way[0] == pytest.approx([0.0, 1.0, 0.0], abs = 1e-6)

    def testATurnedBodyIsOneAboutItsOwnAxis(self):

        along = np.array([1.0, 1.0, 0.0]) / math.sqrt(2.0)
        body = instrumentPorts.Turned(np.array([1.0, 2.0, 3.0]), along, instrumentPorts._cylinder(-5.0, 10.0, 4.0))
        across, _ = instrumentPorts._square(along)
        value, way = body.distance(np.array([body.origin + 3.0 * along + 7.0 * across, body.origin + 12.0 * along]))
        assert value == pytest.approx([3.0, 2.0])
        assert way[0] == pytest.approx(across) and way[1] == pytest.approx(along)

class TestOnAnEngine:

    def testEveryPortHasAPlace(self, engine):

        assert [port.name for port in engine.placedPorts] == [port['name'] for port in asked]
        assert [port.passage.rstrip('0123456789 ') for port in engine.placedPorts] == [
            'inlet volute bore', 'outlet volute bore', 'inlet line bore', 'channel', 'channel']

    def testABossPrintsWithoutASupport(self, engine, around):

        for port in engine.placedPorts:
            assert port.along @ around.up >= math.sin(around.limit) - 1e-6
            assert np.linalg.norm(port.along) == pytest.approx(1.0)

    def testItsAxisPassesThroughTheMiddleOfWhatItReads(self, engine, around):

        for port in engine.placedPorts:
            away = around.passagePoints(port.origin, 60.0)[port.passage] - port.origin
            far = np.linalg.norm(away, axis = 1)
            assert far.min() > 0.5
            # The passage's wall lies on both sides of its axis, whichever way one looks
            for side in port.axes[1:]:
                off = away[far < 2.0 * far.min()] @ side
                assert off.min() < 0.0 < off.max()

    def testTheChannelIsTheOneAtItsClocking(self, engine, around):

        for port in engine.placedPorts[3:]:
            angle = math.degrees(math.atan2(port.origin[2], port.origin[1])) % 360.0
            assert abs(angle - port.asked['clocking']) <= 0.5 * 360.0 / around.bodies.copies + 1e-6
            assert port.origin[0] == pytest.approx(-1e3 * port.asked['station'], abs = 0.5)

    def testTheMetalItPromises(self, engine, around):

        '''Under the port and beside its hole, on every passage's own surface.'''

        for port in engine.placedPorts:
            for name, points in around.passagePoints(port.origin + 0.5 * port.face * port.along, 80.0).items():
                place = (points - port.origin) @ port.along
                out = np.linalg.norm(points - port.origin - place[:, None] * port.along, axis = 1)
                inPort = (place > port.bottom - instrumentPorts.cover) & (out < port.drill)
                assert not inPort.any(), (port.name, name)
                if name != port.passage:
                    beside = (place > 0.0) & (place < port.bottom) & (out < 0.5 * port.bore + 1e3 * engine.infillThickness)
                    assert not beside.any(), (port.name, name)
            assert port.holeLength >= instrumentPorts.leastDepth * port.bore - 1e-9

    def testItsFootIsInTheMetalAndItsFaceIsClear(self, engine, around):

        for port in engine.placedPorts:
            boss = port.boss()
            assert np.all(around.off(boss[:, 0])[0] < 0.0)
            assert np.all(around.off(port._tube(np.array([port.face]), np.array([port.radius]))[:, 0])[0] > instrumentPorts.faceStand - 1e-6)
            assert boss.shape[1] == 5 and np.allclose(boss[0], boss[-1])

    def testWhatItShouldReadIsTheSolutions(self, engine):

        inlet, outlet, line, bell, chamber = engine.placedPorts
        assert inlet.state['pressure'] == engine.coolantInitialPressure
        assert outlet.state['temperature'] == engine.coolantExitTemperature
        assert inlet.state['pressure'] < line.state['pressure'] <= engine.inletLine.pressure
        # The coolant warms and loses pressure on its way up
        assert bell.state['pressure'] > chamber.state['pressure'] > engine.coolantExitPressure
        assert bell.state['temperature'] < chamber.state['temperature'] < engine.coolantExitTemperature
        assert 'readsHigh' not in outlet.state and 0.0 < chamber.state['readsHigh'] < 0.01 * chamber.state['pressure']

    def testAThermocouplesHoleTakesItsSheath(self, engine):

        '''A 1/16 in sheath with a tenth over, 1.75 mm; a tap's is 1.5 mm.'''

        assert [port.bore for port in engine.placedPorts] == pytest.approx([1.5, 1.74625, 1.5, 1.5, 1.5])

class TestWhatHasNoPlace:

    @pytest.mark.parametrize('port, why', [
        ({'on': 'outletLine'}, 'there is no outlet line'),
        ({'on': 'channel', 'clocking': 0, 'station': 5.0}, 'no channel runs'),
        ({'on': 'channel', 'clocking': 180, 'station': 0.45, 'bore': 0.01}, 'over half'),
        ({'on': 'channel', 'clocking': 180, 'station': -0.15, 'bore': 0.0003}, 'under the smallest that prints'),
        ({'on': 'channel', 'clocking': 180, 'station': -0.15, 'lean': 80.0}, 'lying along it')])
    def testItSaysWhy(self, engine, around, port, why):

        with pytest.raises(instrumentPorts._LeftOut, match = why):
            placed(engine, around, **port)

    def testTwoPortsInOnePlace(self, engine):

        engine.instrumentPorts = instrumentPorts.readPorts([asked[4], {**asked[4], 'name': 'again'}])
        try:
            ports, lines, warning = instrumentPorts.checkInstrumentPorts(engine)
        finally:
            engine.instrumentPorts = instrumentPorts.readPorts(asked)
        assert [port.name for port in ports] == ['chamber'] and len(lines) == 1
        assert warning.startswith('again is left out')

class TestThePart:

    def testThePassagesJoinAndEachPortOpens(self, engine):

        '''One network through the volutes, and an opening for the line and for each port.'''

        bodies = fusedPart.partBodies(engine)
        assert (bodies.networks, bodies.openings) == (1, 1 + len(asked))
        part = fusedPart.checkedMesh(bodies)
        assert len(part.networks()) == 1 and part.openings() == 1 + len(asked)
        assert part.metal.genus() == 1 or len(part.metal.decompose()) == 1
        bare = fusedPart.partBodies(engine, finished = False)
        assert len(bodies.metal) - len(bare.metal) >= len(asked) and len(bodies.bores) - len(bare.bores) == 3 * len(asked)
        assert [port['name'] for port in bodies.ports] == [port['name'] for port in asked]
        # The hole is the narrowest of a port, not the tip its cone is drawn down to inside it
        sizes = {name: size for name, size, _ in printPreparation.passageSizes(bodies)}
        assert sizes['chamber hole'] == pytest.approx(1.5, rel = 0.01) and sizes['chamber port cone'] > 1.5

    def testAJacketAloneKeepsANetworkForEachPitch(self, tmp_path, request):

        '''A port on one channel of a jacket without volutes opens that channel and joins no two.'''

        nozzle = run(str(tmp_path), request, makeInletVolute = False, makeOutletVolute = False, coolantCircuit = 'singlePass',
                     printDatums = False, instrumentPorts = [{'on': 'channel', 'clocking': 90, 'station': -0.12}])
        bodies = fusedPart.partBodies(nozzle)
        part = fusedPart.checkedMesh(bodies)
        assert len(part.networks()) == bodies.networks == bodies.copies
        assert part.openings() == bodies.openings == 2 * bodies.copies + 1

class TestItsFillet:

    def testItIsRolledRoundTheBoss(self, engine, monkeypatch):

        monkeypatch.setattr(blends, 'ringBlends', lambda *each: [])
        monkeypatch.setattr(blends, '_lineBlends', lambda *each: [])
        monkeypatch.setattr(engine, 'placedPorts', engine.placedPorts[4:])
        found, refused = blends.buildBlends(engine)
        fillet, = [blend for blend in found if blend.name == 'chamber port blend']
        port, = engine.placedPorts
        assert not refused and fillet.factor <= engine.blendStressFactor + 0.01
        # Its face leaves the boss and lies past it
        points = fillet.face().reshape(-1, 3) - port.origin
        out = np.linalg.norm(points - (points @ port.along)[:, None] * port.along, axis = 1)
        assert out.min() == pytest.approx(port.radius, abs = 0.01) and out.max() > port.radius + 0.9 * fillet.radius.min()
        assert (points @ port.along).max() < port.face

    def testABossOverAnEdgeIsFollowedDownIt(self):

        '''A tube across the edge of a step: the corner turns over the edge and down to the lower level, where the ball meets it.'''

        upper = blends.Meridional(None, blends._closed(box((0.0, 0.0), (20.0, 100.0))))
        lower = blends.Meridional(None, blends._closed(box((0.0, 0.0), (8.0, 200.0))))
        axes = (np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0]))
        profile = np.array([[2.0, 6.0], [40.0, 6.0]])
        settings = blends.BlendSettings(radius = 1.0, up = np.array([1.0, 0.0, 0.0]))
        on = blends.loopBlend('boss', np.array([0.0, 60.0, 0.0]), axes, profile, [upper, lower], 2.0, settings)
        assert on.face()[..., 0].min() == pytest.approx(20.0, abs = 0.01) and not on.stops
        over = blends.loopBlend('boss', np.array([0.0, 100.0, 0.0]), axes, profile, [upper, lower], 2.0, settings)
        above, below = sorted((body.grid[2:2 + blends.arcPoints] for body in over.bodies), key = lambda face: -face[..., 0].max())
        assert len(over.stops) == 2 and below[..., 0].min() == pytest.approx(8.0, abs = 0.01) and below[..., 0].max() < 9.1
        # One run stands on the upper level and goes down the step on both sides to within a radius of the lower one
        assert above[..., 0].max() == pytest.approx(21.0, abs = 0.1)
        for side in (-1.0, 1.0):
            assert 8.0 < above[..., 0][side * above[..., 2] > 5.0].min() < 10.0

    def testABossPastTheEndOfWhatItStandsOnTakesNone(self):

        disk = blends.Meridional(None, blends._closed(box((0.0, 0.0), (20.0, 100.0))))
        axes = (np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0]))
        with pytest.raises(blends.BlendError):
            blends.loopBlend('boss', np.array([0.0, 100.0, 0.0]), axes, np.array([[2.0, 6.0], [40.0, 6.0]]), [disk], 2.0,
                             blends.BlendSettings(radius = 1.0, up = np.array([1.0, 0.0, 0.0])))

def box(low: tuple, high: tuple) -> np.ndarray:

    return np.array([low, (high[0], low[1]), high, (low[0], high[1])], dtype = float)

class TestTheWiring:

    def testTheMarginsAreKept(self, engine):

        labels = [margin.label for margin in engine.structuralMargins if margin.model == 'instrumentPorts']
        assert len(labels) >= 2 * len(asked) and all(any(port['name'] in label.lower() for label in labels) for port in asked)

    def testTheResultsAndTheViewCarryThem(self, engine):

        rows = [label for label, _ in dict(resultRows(engine)[1])['Instrument ports']]
        assert 'Inlet pressure' in rows and rows.count('  tap drill') == len(asked)
        assert 'volute' in availableViews(engine)
        names = [trace.name for trace in figures.volutesFigure(engine).data]
        assert set(port['name'] for port in asked) <= set(names)
