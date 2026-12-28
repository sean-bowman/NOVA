# -- Tests: The Part's Mark -- #

'''

The Data Matrix code against the standard's worked example, the identity a configuration gives, the mark drawn flat and
wrapped, the place it finds, and what both kernels make of it.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import pickle
import sys
from dataclasses import replace

# Third-party imports
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'src'))

# Local imports
from NOVA import Nozzle, figures, fusedPart, partMark                              # noqa: E402
from NOVA.dataMatrix import capacity, codewords, dataMatrix, errorCorrection       # noqa: E402
from NOVA.errors import FusedPartError, InvalidInputError                          # noqa: E402
from novaGui.analysis import resultRows                                            # noqa: E402
from novaGui.viewCatalog import availableViews                                     # noqa: E402

needsKernels = pytest.mark.skipif(not fusedPart.kernelsInstalled(), reason = 'needs the cad extra')
shipped = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'src', 'NOVA', 'assets', 'NOVANozzle.json')

#----------------------------------------------------------------------#
# -- The code -- #
#----------------------------------------------------------------------#

class TestTheCode:

    def testTheStandardsWorkedExample(self):

        # ISO/IEC 16022, Annex O: 123456 in a 10 by 10 symbol
        assert codewords('123456') == [142, 164, 186]
        assert errorCorrection([142, 164, 186], 5) == [114, 25, 5, 88, 102]

    def testTheExamplesSymbol(self):

        symbol = dataMatrix('123456')
        drawn = ['1010101010',
                 '1100101101',
                 '1100000100',
                 '1100011101',
                 '1100001000',
                 '1000001111',
                 '1110110000',
                 '1111011001',
                 '1001110100',
                 '1111111111']
        assert [''.join('1' if dark else '0' for dark in row) for row in symbol] == drawn

    def testItsEdgesAreTheStandards(self):

        for text in ('A', 'A' * 20, 'A' * 44):
            symbol = dataMatrix(text)
            side = len(symbol)
            assert symbol[:, 0].all() and symbol[-1].all()
            assert np.array_equal(symbol[0], np.arange(side) % 2 == 0)
            assert np.array_equal(symbol[:, -1], np.arange(side) % 2 == 1)

    def testTheSmallestSymbolThatHoldsTheText(self):

        for side, (data, _) in capacity.items():
            assert len(dataMatrix('A' * data)) == side
            # Two digits take one codeword
            assert len(dataMatrix('1' * 2 * data)) == side

    def testTheCorrectionDividesOut(self):

        # Data and correction together are a multiple of the divisor, so every one of its roots is a root of them
        powers, value = [], 1
        for _ in range(255):
            powers.append(value)
            value = value * 2 ^ (0x12D if value > 127 else 0)
        logs = {power: k for k, power in enumerate(powers)}
        words = codewords('NOVA 0.1.13')
        words += errorCorrection(words, 12)
        for root in range(1, 13):
            total = 0
            for word in words:
                total = (powers[(logs[total] + root) % 255] if total else 0) ^ word
            assert total == 0

    @pytest.mark.parametrize('text', ['', 'A' * 45, 'caf\u00e9'])
    def testATextItCannotHoldIsRefused(self, text):

        with pytest.raises(InvalidInputError):
            dataMatrix(text)

#----------------------------------------------------------------------#
# -- What it says -- #
#----------------------------------------------------------------------#

class TestTheIdentity:

    def testItIsTheHashOfTheConfigurationsPlainForm(self):

        # SHA-256 of {"a":2.0,"b":"on"}
        import hashlib
        assert partMark.identityOf({'a': 2, 'b': True}) == hashlib.sha256(b'{"a":2.0,"b":"on"}').hexdigest().upper()

    def testTheSameConfigurationWrittenTwoWaysIsOne(self):

        one = {'a': 2, 'b': True, 'c': None, 'ports': [{'on': 'channel', 'clocking': 3}]}
        two = {'ports': '[{"clocking": 3.0, "on": "channel"}]', 'b': 'on', 'a': 2.0, 'd': float('nan'), 'e': ''}
        assert partMark.identityOf(one) == partMark.identityOf(two)

    def testWhatShapesThePartChangesItAndWhatDoesNotDoesNot(self):

        base = {'a': 2.0, 'filename': 'one', 'partMark': 'raised', 'markSerial': '001'}
        assert partMark.identityOf({**base, 'filename': 'two', 'markSerial': '002', 'export': False}) == partMark.identityOf(base)
        assert partMark.identityOf({**base, 'a': 2.0000001}) != partMark.identityOf(base)

    def testTheRecordLeadsBackToIt(self):

        with open(shipped, encoding = 'utf-8') as handle:
            configuration = json.load(handle)
        kept = json.loads(json.dumps(partMark.canonical(configuration)))
        assert partMark.identityOf(kept) == partMark.identityOf(configuration)
        assert not set(kept) & set(partMark.leftOut)

    def testItsLinesAndItsCode(self):

        lines, code = partMark.textLines('0123456789ABCDEF' * 4, '0.1.13', '2027-03-15', 'A7')
        assert lines == ['NOVA 0.1.13', '0123456789AB', '2027-03-15', 'S/N A7']
        assert code == 'NOVA 0.1.13 0123456789AB 20270315 A7'
        assert partMark.textLines('0' * 64, '0.1.13', '2027-03-15', '')[0][-1] == '2027-03-15'

    def testTheLongestSerialStillFits(self):

        _, code = partMark.textLines('ABCDEFABCDEF' + '0' * 52, '0.1.13', '2027-03-15', 'A' * partMark.longestSerial)
        assert len(dataMatrix(code)) == 26

    @pytest.mark.parametrize('serial', ['I1', 'O2', 'A' * 13, 'A_1', 'A 1'])
    def testASerialThatReadsWrongIsRefused(self, serial):

        with pytest.raises(InvalidInputError):
            partMark.readSerial(serial)

    def testASerialIsReadInCapitalsAndFromANumber(self):

        assert partMark.readSerial(' a-7 ') == 'A-7' and partMark.readSerial(12.0) == '12' and partMark.readSerial('') == ''

#----------------------------------------------------------------------#
# -- Drawn flat and wrapped -- #
#----------------------------------------------------------------------#

def area(polygon: np.ndarray) -> float:

    x, y = np.asarray(polygon).T
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))

def wrapped(raised: bool = True, slope: float = 0.0, strokes: list | None = None, cells: list | None = None) -> fusedPart.Wrapped:

    '''A drawing on a cylinder or a cone 60 mm in radius at its middle, 40 mm along the axis.'''

    along = np.linspace(-13.0, 13.0, 40)
    way = np.array([math.cos(slope), -math.sin(slope)])
    line = np.array([40.0, 60.0]) + along[:, None] * way
    normal = np.tile([math.sin(slope), math.cos(slope)], (len(along), 1))
    if strokes is None:
        lines, code = partMark.textLines('0123456789AB' + '0' * 52, '0.1.13', '2027-03-15', '001')
        strokes, cells, _ = partMark.layoutOf(lines, code, 0.5)
    return fusedPart.Wrapped('part mark', strokes, cells or [], 0.04, along, line, normal, 0.3, 60.0,
                             *((-0.5, 0.4) if raised else (-0.4, 0.5)), raised)

class TestDrawnFlat:

    def testAStrokesPolygonsCoverIt(self):

        # A right angle: two rectangles 11 and 11 by 1 that share a quarter of the corner's square, and the miter's own quarter
        polygons = partMark.strokePolygons([[0.0, 0.0], [10.0, 0.0], [10.0, 10.0]], 1.0)
        assert len(polygons) == 3 and all(area(polygon) > 0.0 for polygon in polygons)
        assert [area(polygon) for polygon in polygons] == pytest.approx([10.5, 10.5, 0.25])
        assert polygons[-1].max(axis = 0) == pytest.approx([10.5, 0.0]) and polygons[-1].min(axis = 0) == pytest.approx([10.0, -0.5])

    def testAnAcuteCornerIsCutOff(self):

        wedge = partMark.strokePolygons([[0.0, 0.0], [10.0, 0.0], [0.0, 1.0]], 1.0)[-1]
        assert len(wedge) == 3 and np.linalg.norm(wedge - [10.0, 0.0], axis = 1).max() == pytest.approx(0.5)

    def testEveryLetterIsDrawnInItsPlace(self):

        glyphs = partMark._drawings()['glyphs']
        assert set('0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ-./ ') == set(glyphs)
        for lines in glyphs.values():
            for line in lines:
                points = np.array(line, dtype = float)
                assert points.min() >= 0.0 and points[:, 0].max() <= 4.0 and points[:, 1].max() <= 6.0

    def testItScalesWithItsStrokeAndIsCentered(self):

        lines, code = partMark.textLines('A' * 64, '0.1.13', '2027-03-15', '001')
        (small, _, size), (large, _, double) = (partMark.layoutOf(lines, code, stroke) for stroke in (0.5, 1.0))
        assert double == pytest.approx([2.0 * value for value in size])
        assert np.vstack(large) == pytest.approx(2.0 * np.vstack(small))
        # A slanted line's square end pokes a fifth of a stroke past the letters' box
        points = np.vstack(small)
        assert points.max(axis = 0) == pytest.approx(np.array(size) / 2.0, abs = 0.15)
        assert points.min(axis = 0) == pytest.approx(-np.array(size) / 2.0, abs = 0.15)

    def testItsPolygonsAllTurnOneWay(self):

        strokes, cells, _ = partMark.layoutOf(['NOVA', 'BQ8'], 'NOVA', 0.5)
        assert min(area(polygon) for polygon in (*strokes, *cells)) > 0.0

    def testTheCodeIsAsHighAsTheMark(self):

        _, cells, size = partMark.layoutOf(['NOVA'], 'NOVA 0.1.13', 0.5)
        side = len(dataMatrix('NOVA 0.1.13'))
        assert np.ptp(np.vstack(cells)[:, 1]) == pytest.approx(size[1])
        assert sum(area(cell) for cell in cells) == pytest.approx(dataMatrix('NOVA 0.1.13').sum() * (size[1] / side)**2)

class TestWrapped:

    def testItReadsAlongTheAxisWithTheForwardEndUp(self):

        body = wrapped(strokes = [], cells = [])
        middle, right, up = body.place(np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0]), np.zeros(3))
        out = np.array([0.0, math.cos(0.3), math.sin(0.3)])
        assert middle == pytest.approx([40.0, *(60.0 * out[1:])])
        assert up - middle == pytest.approx([1.0, 0.0, 0.0], abs = 1e-9)
        # Seen from outside, right is the way toward the reader's look crossed with up
        assert (right - middle) @ np.cross(-out, up - middle) == pytest.approx(1.0, rel = 1e-3)

    def testItsHeightIsOffTheFaceAndNotOffTheAxis(self):

        body = wrapped(slope = 0.5, strokes = [], cells = [])
        low, high = body.place(np.zeros(2), np.array([3.0, 3.0]), np.array([0.0, 2.0]))
        assert np.linalg.norm(high - low) == pytest.approx(2.0)
        assert high[0] - low[0] == pytest.approx(2.0 * math.sin(0.5))

@needsKernels
class TestItsSolid:

    def testARectanglesVolumeIsAShellSectors(self):

        # 10 mm round and 8 along on a 60 mm cylinder, 0.4 high: an angle of 1/6 of the ring between 60 and 60.4
        body = wrapped(strokes = [np.array([[-5.0, -4.0], [5.0, -4.0], [5.0, 4.0], [-5.0, 4.0]])])
        assert fusedPart.markedVolume(body) == pytest.approx(0.5 * (10.0 / 60.0) * (60.4**2 - 60.0**2) * 8.0, rel = 1e-9)
        body = wrapped(False, strokes = body.strokes)
        assert fusedPart.markedVolume(body) == pytest.approx(0.5 * (10.0 / 60.0) * (60.0**2 - 59.6**2) * 8.0, rel = 1e-9)

    def testOnAConeItIsTheFrustumsShell(self):

        # Pappus: the parallelogram's area times the arc its middle runs, 0.2 mm off a face sloped 0.5 rad
        body = wrapped(slope = 0.5, strokes = [np.array([[-5.0, -4.0], [5.0, -4.0], [5.0, 4.0], [-5.0, 4.0]])])
        assert fusedPart.markedVolume(body) == pytest.approx(8.0 * 0.4 * (60.0 + 0.2 * math.cos(0.5)) * 10.0 / 60.0, rel = 1e-9)

    def testCellsCornerToCornerStandApart(self):

        square = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
        pieces = fusedPart.drawingOf(wrapped(strokes = [], cells = [square, square + 1.0])).decompose()
        assert len(pieces) == 2 and sum(piece.area() for piece in pieces) == pytest.approx(2.0 * 0.92**2, rel = 1e-6)

    def testAPointIsInsideEachPieceAndEachHollow(self):

        ring = partMark.strokePolygons([[0.0, 0.0], [4.0, 0.0], [4.0, 6.0], [0.0, 6.0], [0.0, 0.0]], 1.0)
        pieces, ground = fusedPart.flatPoints(wrapped(strokes = ring))
        assert len(pieces) == 1 and len(ground) == 2
        assert ((ground > [0.5, 0.5]) & (ground < [3.5, 5.5])).all(axis = 1).sum() == 1

    @pytest.mark.parametrize('raised', [True, False])
    def testBothKernelsCarryItOnAPart(self, raised, tmp_path):

        from testPrintPreparation import throughChannels

        lines = ['B0', '7']
        strokes, cells, _ = partMark.layoutOf(lines, None, 0.5)
        bodies = throughChannels(4.0)
        bare = fusedPart.MeshPart(throughChannels(4.0))
        bodies.mark = wrapped(raised, strokes = strokes, cells = cells)
        report = fusedPart.buildPart(bodies, str(tmp_path / 'part'))
        marking = report['mark']
        # The NOVA mark's lines are one piece, and each letter another
        assert marking['pieces'] == 4 and marking['heightError_mm'] < 1e-4
        assert abs(marking['difference']['value']) < marking['difference']['limit']
        assert (fusedPart.MeshPart(bodies).volume > bare.volume) == raised
        assert report['print']['prints']

    @pytest.mark.parametrize('raised', [True, False])
    @pytest.mark.parametrize('slope', [0.0, 0.5])
    @pytest.mark.parametrize('turn', [0.0, 2.0])
    def testAMarkOnOneFaceIsBuiltOntoIt(self, raised, slope, turn):

        '''A ring or a frustum, its seam turned as the join's retries turn it. The B and the 0 have hollows.'''

        from OCP.BRepCheck import BRepCheck_Analyzer

        from testPrintPreparation import throughChannels

        strokes, _, _ = partMark.layoutOf(['B0', '7'], None, 0.5)
        square = np.array([[-20.0, -2.0], [-19.0, -2.0], [-19.0, -1.0], [-20.0, -1.0]])
        body = replace(wrapped(raised, slope, strokes = strokes, cells = [square, square + 1.0]), angle = math.pi)
        way = np.array([math.cos(slope), -math.sin(slope)])
        ends = np.array([40.0, 60.0]) + np.array([[-20.0], [20.0]]) * way
        corners = np.array([[ends[0, 0], 30.0], ends[0], ends[1], [ends[1, 0], 30.0], [ends[0, 0], 30.0]])
        pieces = [(corners[k:k + 2, 0], corners[k:k + 2, 1]) for k in range(4)]
        part = fusedPart.ExactPart(throughChannels(4.0))
        part.shape = bare = part._revolved(fusedPart.Revolved('ring', pieces, seam = turn))
        size, surfaces = fusedPart.sizesOf(bare)[0], fusedPart.exactSurfaces(bare)
        shape = part._built(body)
        added = fusedPart.sizesOf(shape)[0] - size
        assert added == pytest.approx(fusedPart.markedVolume(body) * (1.0 if raised else -1.0), rel = 1e-4)
        assert fusedPart.markedOffsets(shape, body)[0].max() < 1e-5
        assert fusedPart.exactSurfaces(shape) == surfaces and BRepCheck_Analyzer(shape).IsValid()

    @pytest.mark.parametrize('angle, along, whole', [(math.pi, 0.0, True), (0.0, 0.0, False), (math.pi, 40.0, False)])
    def testAMarkOverAnEdgeIsNotBuiltOn(self, angle, along, whole):

        # Within the face, over its seam, and over the part's forward end
        from testPrintPreparation import throughChannels

        body = replace(wrapped(), angle = angle)
        body.line = body.line + np.array([along, 0.0])
        assert (fusedPart.ExactPart(throughChannels(4.0)).cut()._built(body) is not None) == whole

    def testAJoinThatDropsMetalIsTakenAgain(self, monkeypatch):

        # The mark whole and the part short, as the boolean can leave them without an error
        from testPrintPreparation import throughChannels

        strokes, _, _ = partMark.layoutOf(['0'], None, 0.5)
        bodies = throughChannels(4.0)
        bodies.mark = replace(wrapped(strokes = strokes), angle = 0.0)
        measured, tries = fusedPart.sizesOf, []

        def short(shape) -> tuple:

            volume, area = measured(shape)
            tries.append(volume)
            return volume - (5.0 if len(tries) == 2 else 0.0), area

        monkeypatch.setattr(fusedPart, 'sizesOf', short)
        part = fusedPart.ExactPart(bodies)
        tries.clear()
        part.cut()
        assert len(tries) == 3

    @pytest.mark.parametrize('fault', ['loose', 'missing'])
    def testAPieceTheKernelDropsIsJoinedAgain(self, fault, monkeypatch):

        # A character left beside the part as a solid of its own, or left out, as the boolean can do without an error
        from OCP.BRep import BRep_Builder
        from OCP.TopAbs import TopAbs_SOLID
        from OCP.TopoDS import TopoDS_Compound

        from testPrintPreparation import throughChannels

        # The mark straddles the seam of the face, so it is joined and not built on
        strokes, _, _ = partMark.layoutOf(['0'], None, 0.5)
        bodies = throughChannels(4.0)
        bare = fusedPart.ExactPart(bodies).cut().shape
        bodies.mark = replace(wrapped(strokes = strokes), angle = 0.0)
        part, places = fusedPart.ExactPart(bodies), []
        build, join = part._wrapped, part._boolean

        def built(mark) -> list:

            places.append(mark.angle)
            return build(mark)

        def dropping(operation, arguments: list, tools: list):

            if len(places) != 1:
                return join(operation, arguments, tools)
            builder, both = BRep_Builder(), TopoDS_Compound()
            builder.MakeCompound(both)
            for shape in arguments + (tools if fault == 'loose' else []):
                builder.Add(both, shape)
            return both

        monkeypatch.setattr(part, '_wrapped', built)
        monkeypatch.setattr(part, '_boolean', dropping)
        shape = part.cut().shape
        assert len(places) == 2 and (places[1] - places[0]) * bodies.mark.radius == pytest.approx(fusedPart.markNudge)
        assert len(fusedPart._shapesOf(shape, TopAbs_SOLID)) == 1
        added = fusedPart.sizesOf(shape)[0] - fusedPart.sizesOf(bare)[0]
        assert added == pytest.approx(fusedPart.markedVolume(bodies.mark), rel = 1e-3)

    def testAPieceMissingFromTheExactPartIsFound(self, tmp_path):

        from testPrintPreparation import throughChannels

        strokes, _, _ = partMark.layoutOf(['7'], None, 0.5)
        bodies = throughChannels(4.0)
        exact = fusedPart.ExactPart(bodies).cut()
        bodies.mark = wrapped(strokes = strokes)
        with pytest.raises(FusedPartError, match = 'as drawn'):
            fusedPart.checkMarking(exact.shape, bodies.mark, fusedPart.MeshPart(bodies))

    def testAMarkHangingOffItsFaceIsFound(self):

        from testPrintPreparation import throughChannels

        # The part ends 40 mm forward of the mark's middle, and the mark is moved to straddle that end
        bodies = throughChannels(4.0)
        strokes, _, _ = partMark.layoutOf(['7'], None, 0.5)
        bodies.mark = wrapped(strokes = strokes)
        bodies.mark.line = bodies.mark.line + np.array([40.0, 0.0])
        exact = fusedPart.ExactPart(bodies).cut()
        with pytest.raises(FusedPartError):
            fusedPart.checkMarking(exact.shape, bodies.mark, fusedPart.MeshPart(bodies))

#----------------------------------------------------------------------#
# -- The place it finds -- #
#----------------------------------------------------------------------#

def face(length: float = 200.0, radius: float = 80.0) -> partMark._Face:

    return partMark._Face.of(np.array([0.0, length]), np.array([radius, radius]))

class TestItsPlace:

    def testWithNothingRoundItTheMiddleOfTheFace(self):

        blocked = np.zeros((201, partMark.turnSteps), dtype = bool)
        clear = partMark._clearFor(face(), blocked, (60.0, 20.0), 2.0)
        assert clear.any(axis = 1).nonzero()[0].tolist() == list(range(12, 189))
        assert partMark._middleOf(face(), clear, None, None) == (100, 0)

    def testItKeepsClearByItsOwnSizeAndTheRoom(self):

        blocked = np.zeros((201, partMark.turnSteps), dtype = bool)
        blocked[100, 0] = True
        clear = partMark._clearFor(face(), blocked, (60.0, 20.0), 2.0)
        # 32 mm on an 80 mm radius is 45.8 steps of half a degree
        assert not clear[100, 46] and clear[100, 47] and not clear[100, -46] and clear[100, -47]
        assert not clear[112, 0] and clear[113, 0]
        # As far from what stands there as from the face's ends, 88 mm, and no farther round from zero than that takes
        row, turn = partMark._middleOf(face(), clear, None, None)
        assert row == 100 and 2.0 * math.pi * 80.0 * turn / partMark.turnSteps == pytest.approx(32.0 + 88.0, abs = 1.5)

    def testWhereItIsAsked(self):

        clear = partMark._clearFor(face(), np.zeros((201, partMark.turnSteps), dtype = bool), (60.0, 20.0), 2.0)
        assert partMark._middleOf(face(), clear, 40, 90) == (40, 90)
        assert partMark._middleOf(face(), clear, 5, None) is None

    def testAFacesNormalsPointOutOfIt(self):

        # A cone narrowing forward, given forward end first
        sloped = partMark._Face.of(np.array([100.0, 0.0]), np.array([50.0, 80.0]))
        assert sloped.points[0] == pytest.approx([0.0, 80.0]) and sloped.along[-1] == pytest.approx(math.hypot(100.0, 30.0))
        assert sloped.normal[50] == pytest.approx(np.array([30.0, 100.0]) / math.hypot(100.0, 30.0))
        place, height, over = sloped.seen(np.array([50.0 + 3.0]), np.array([65.0 + 10.0]))
        assert height == pytest.approx(math.hypot(3.0, 10.0), abs = 1e-3) and over.all()

#----------------------------------------------------------------------#
# -- On an engine -- #
#----------------------------------------------------------------------#

def marked(**changes) -> Nozzle:

    nozzle = Nozzle()
    with open(shipped, encoding = 'utf-8') as handle:
        configuration = json.load(handle)
    configuration.update({'plotsEnabled': False, 'export': False, 'fusedPart': False, 'partMark': 'raised', 'markSerial': '001',
                          'markDate': '2027-03-15', **changes})
    nozzle.generateNozzle(configuration)
    return nozzle

@pytest.fixture(scope = 'module')
def engine() -> Nozzle:

    return marked()

def again(engine, **changes):

    '''The engine's mark placed again with other settings.'''

    copy = pickle.loads(pickle.dumps(engine))
    copy.placedMark = None
    for key, value in changes.items():
        setattr(copy, key, value)
    return partMark.checkMark(copy)

class TestTheMarkingStandard:

    # NASA-STD-6002D, Table 4: the least cell [in] a surface of some roughness [millionths of an inch] takes
    @pytest.mark.parametrize('roughness, cell', [(20, 0.0075), (60, 0.009), (120, 0.015), (200, 0.020), (300, 0.025), (420, 0.030)])
    def testTheRoughestSurfaceFollowsItsTable(self, roughness, cell):

        # The line drawn through the table passes within 0.002 in of each row
        line = 6.0e-5 * roughness + 0.0067
        assert line == pytest.approx(cell, abs = 2.5e-3)
        assert partMark.roughestFor(25.4 * line) == pytest.approx(0.0254 * roughness)

    def testItStopsAtTheRoughestTheTableCovers(self):

        assert partMark.roughestFor(5.0) == pytest.approx(10.668) and partMark.roughestFor(0.1) is None

class TestAnEngine:

    def testItIsPlacedOnTheShellClearOfEverything(self, engine):

        mark = engine.placedMark
        assert mark is not None and mark.faceName == 'shell' and mark.kind == 'raised'
        # Every body but the jacket itself is over 2 mm from every point of it
        points = np.vstack([mark.body.place(p[:, 0], p[:, 1], np.full(len(p), 0.4)) for p in (*mark.body.strokes, *mark.body.cells)])
        from scipy.spatial import cKDTree
        for body in fusedPart.partBodies(engine).metal:
            if isinstance(body, fusedPart.Swept):
                assert cKDTree(fusedPart.sweptMesh(body, chord = 0.2)[0]).query(points)[0].min() > 2.0, body.name

    def testACodeTooWideForItsCurveIsSaid(self, engine):

        # 27.8 mm of code is 5 percent of a circumference at a radius of 88 mm, and the throat's shell is within that
        mark, _, warning = again(engine, markStroke = 0.75e-3, markPosition = 0.0)
        assert mark is None or (mark.radius < 88.0) == ('percent of the circumference' in (warning or ''))

    def testItSaysWhatTheRunWas(self, engine):

        with open(shipped, encoding = 'utf-8') as handle:
            configuration = json.load(handle)
        mark = engine.placedMark
        assert mark.identity == partMark.identityOf(configuration)
        assert mark.lines[1:] == [mark.identity[:12], '2027-03-15', 'S/N 001']
        record = json.loads(json.dumps(mark.record()))
        assert partMark.identityOf(record['configuration']) == record['sha256']

    def testTheRecordIsWrittenBesideThePart(self, engine, tmp_path, monkeypatch):

        monkeypatch.setattr(fusedPart, 'fusePart', lambda bodies, stem: {})
        stem = str(tmp_path / 'enginePart')
        fusedPart.exportFusedPart(engine, stem)
        with open(stem + 'Mark.json', encoding = 'utf-8') as handle:
            record = json.load(handle)
        assert record == json.loads(json.dumps(engine.placedMark.record()))
        # The part carries the first digits of the hash
        assert partMark.identityOf(record['configuration']).startswith(record['identity'])
        assert len(record['identity']) == partMark.identityLength
        # A part without a mark leaves no record of another part's behind
        monkeypatch.setattr(engine, 'placedMark', None)
        fusedPart.exportFusedPart(engine, stem)
        assert not (tmp_path / 'enginePartMark.json').exists()

    def testItIsOnThePartsBodies(self, engine):

        assert fusedPart.partBodies(engine).mark is engine.placedMark.body
        assert fusedPart.partBodies(engine, finished = False).mark is None

    def testASunkOneTakesItsDepthFromTheRingsMargin(self, engine):

        mark, line, warning = again(engine, partMark = 'sunk')
        assert mark is not None and 'into the shell' in line
        # 0.4 mm into a shell of 2 to 4 is over the standard's tenth
        assert 'over the tenth' in warning
        assert again(engine, partMark = 'sunk', markDepth = 0.2e-3)[2] is None
        deeper, _, _ = again(engine, partMark = 'sunk', markDepth = 0.8e-3)
        assert deeper.shellMargin < mark.shellMargin

    def testOneThatWouldThinTheShellTooFarIsLeftOut(self, engine):

        mark, _, warning = again(engine, partMark = 'sunk', markDepth = 2.0e-3)
        assert mark is None and 'raise it instead' in warning

    def testWithNoFaceOrNoRoomOnItIsLeftOut(self, engine):

        mark, _, warning = again(engine, markFace = 'injectorFlange')
        assert mark is None and 'there is no injector flange' in warning
        # 915 mm is over half way round the throat
        mark, _, warning = again(engine, markStroke = 5.0e-3, markPosition = 0.0)
        assert mark is None and 'is clear at the place asked for' in warning

    def testItIsShownInTheViewAndTheResults(self, engine):

        assert 'volute' in availableViews(engine)
        names = [trace.name for trace in figures.volutesFigure(engine).data]
        assert ' / '.join(engine.placedMark.lines) in names
        rows = str(resultRows(engine))
        assert engine.placedMark.identity in rows and '2027-03-15' in rows

    def testWithNoneAskedForNothingIsKept(self):

        nozzle = Nozzle()
        with open(shipped, encoding = 'utf-8') as handle:
            nozzle.setInputs({**json.load(handle), 'export': False})
        assert nozzle.partMark == 'off' and nozzle.markConfiguration is None and nozzle.placedMark is None

class TestWhatIsRefused:

    @pytest.mark.parametrize('changes', [{'partMark': 'embossed'}, {'markFace': 'volute'}, {'markStroke': 1.0e-5}, {'markDepth': 0.01},
                                         {'markSerial': 'IO'}, {'markDate': '15 March'}, {'makeCoolingChannels': False,
                                                                                         'makeInletVolute': False, 'makeOutletVolute': False}])
    def testASettingThatCannotBe(self, changes):

        with open(shipped, encoding = 'utf-8') as handle:
            configuration = json.load(handle)
        with pytest.raises(InvalidInputError):
            Nozzle().setInputs({**configuration, 'export': False, 'partMark': 'raised', **changes})
