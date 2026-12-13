
# -- Tests: STEP Writer -- #

'''

The STEP writer held to closed forms and to an independent reader.

Without a kernel, the fits are held to their source points and the files to the structure a reader
needs: every referenced entity defined, and every edge of a closed shell used once in each
direction. With OpenCASCADE installed (`cadquery-ocp-novtk`, in tests/requirements.txt), every body
written is read back and must pass `BRepCheck_Analyzer`, transfer without a repair, and match its
closed-form area and volume.

The kernel's volume comes from its Gauss-Kronrod integral. Its adaptive integral wanders by about
1e-6 between requested tolerances on these solids, which would read as a geometry error.

'''

import re

import numpy as np
import pytest
from scipy.interpolate import BSpline, NdBSpline, splev

from NOVA import stepWriter

# -- Independent references -- #

def gaussPoints(knots: np.ndarray, order: int = 12) -> tuple:

    '''Gauss-Legendre points and weights on every span of a knot vector, exact for its polynomials.'''

    nodes, weights = np.polynomial.legendre.leggauss(order)
    spans = np.unique(knots)
    points = [0.5 * (b - a) * nodes + 0.5 * (a + b) for a, b in zip(spans[:-1], spans[1:])]
    scaled = [0.5 * (b - a) * weights for a, b in zip(spans[:-1], spans[1:])]
    return np.concatenate(points), np.concatenate(scaled)

def revolvedMeasures(fits: list) -> tuple:

    '''

    Volume and boundary area a closed outline of fitted profiles sweeps, by Pappus's theorem.

    The volume is 2*pi times the outline's first moment about the axis, taken round its boundary
    by Green's theorem as the integral of -r^2/2 da; the area is the integral of 2*pi*r ds. Both
    integrands are polynomials on every knot span, so the quadrature is exact.

    '''

    volume = area = 0.0
    for fit in fits:
        knots, coefficients, degree = fit['tck']
        axial = BSpline(knots, np.asarray(coefficients[0]), degree)
        radial = BSpline(knots, np.asarray(coefficients[1]), degree)
        u, w = gaussPoints(knots)
        r, da, dr = radial(u), axial.derivative()(u), radial.derivative()(u)
        volume += float(np.sum(w * (-np.pi * r**2 * da)))
        area += float(np.sum(w * 2.0 * np.pi * r * np.hypot(da, dr)))
    return abs(volume), area

def sweptArea(fit: dict) -> float:

    '''Area of a fitted tensor-product surface, by Gauss quadrature on every knot span.'''

    knots = (fit['aroundKnotVector'], fit['alongKnotVector'])
    surface = NdBSpline(knots, fit['net'], (fit['aroundDegree'], fit['alongDegree']))
    u, wu = gaussPoints(knots[0])
    v, wv = gaussPoints(knots[1])
    uu, vv = np.meshgrid(u, v, indexing = 'ij')
    points = np.stack([uu.ravel(), vv.ravel()], axis = -1)
    normal = np.cross(surface(points, nu = (1, 0)), surface(points, nu = (0, 1)))
    jacobian = np.linalg.norm(normal, axis = -1).reshape(uu.shape)
    return float(np.sum(wu[:, None] * wv[None, :] * jacobian))

def evaluateFit(fit: dict, u: np.ndarray, v: np.ndarray, nu: tuple = (0, 0)) -> np.ndarray:

    knots = (fit['aroundKnotVector'], fit['alongKnotVector'])
    surface = NdBSpline(knots, fit['net'], (fit['aroundDegree'], fit['alongDegree']))
    uu, vv = np.meshgrid(u, v, indexing = 'ij')
    values = surface(np.stack([uu.ravel(), vv.ravel()], axis = -1), nu = nu)
    return values.reshape(uu.shape + (3,))

# -- The physical file, read without a kernel -- #

def entities(path) -> dict:

    '''Every entity of a written file, by instance name.'''

    text = open(path, encoding = 'utf-8').read()
    data = text.split('DATA;', 1)[1].rsplit('ENDSEC;', 1)[0]
    found = {}
    for line in data.strip().split(';'):
        match = re.match(r'\s*(#\d+)\s*=\s*(.*)', line, flags = re.S)
        if match:
            found[match.group(1)] = match.group(2)
    return found

def edgeUses(table: dict) -> dict:

    '''The senses each edge is traversed in, over every face's loop.'''

    uses = {}
    for text in table.values():
        match = re.match(r"ORIENTED_EDGE\('',\*,\*,(#\d+),\.(T|F)\.\)", text)
        if match:
            uses.setdefault(match.group(1), []).append(match.group(2))
    return uses

# -- Bodies with closed forms -- #

def pipeGrid(radius: float, length: float, around: int = 41, along: int = 11) -> np.ndarray:

    '''A circular pipe along Z, its section closed on axis 0.'''

    angles = np.linspace(0.0, 2.0 * np.pi, around)
    heights = np.linspace(0.0, length, along)
    angle, height = np.meshgrid(angles, heights, indexing = 'ij')
    return np.stack([radius * np.cos(angle), radius * np.sin(angle), height], axis = -1)

def squarePipeGrid(half: float, length: float, along: int = 11) -> np.ndarray:

    '''A square pipe along Z whose section is its four corners and the first again.'''

    corners = np.array([[half, half], [-half, half], [-half, -half], [half, -half], [half, half]])
    heights = np.linspace(0.0, length, along)
    grid = np.zeros((len(corners), along, 3))
    grid[..., 0] = corners[:, 0, None]
    grid[..., 1] = corners[:, 1, None]
    grid[..., 2] = heights[None, :]
    return grid

def torusGrid(ringRadius: float, sectionRadius: float, around: int = 41, along: int = 61) -> np.ndarray:

    '''A torus about Z, round its section on axis 0 and round the axis on axis 1.'''

    phi = np.linspace(0.0, 2.0 * np.pi, around)
    theta = np.linspace(0.0, 2.0 * np.pi, along)
    p, t = np.meshgrid(phi, theta, indexing = 'ij')
    reach = ringRadius + sectionRadius * np.cos(p)
    return np.stack([reach * np.cos(t), reach * np.sin(t), sectionRadius * np.sin(p)], axis = -1)

def conicalAnnulus() -> tuple:

    '''

    An annular solid between radii 10 and 14 over 30 units of axis, its aft end a cone, as four
    straight pieces, with its closed-form volume and area.

    '''

    corners = np.array([[0.0, 10.0], [-30.0, 10.0], [-28.0, 14.0], [0.0, 14.0]])
    pieces = [(np.array([a[0], b[0]]), np.array([a[1], b[1]]))
              for a, b in zip(corners, np.roll(corners, -1, axis = 0))]

    # Pappus on a polygon: the first moment of each edge's trapezoid about the axis, exactly
    a, r = corners[:, 0], corners[:, 1]
    aNext, rNext = np.roll(a, -1), np.roll(r, -1)
    volume = abs(2.0 * np.pi * np.sum((a * rNext - aNext * r) * (r + rNext)) / 6.0)
    area = float(np.sum(np.pi * (r + rNext) * np.hypot(aNext - a, rNext - r)))
    return pieces, volume, area

def bowedRegion() -> list:

    '''A solid between two curved profiles joined by straight ends.'''

    s = np.linspace(0.0, 1.0, 31)
    inner = (-60.0 * s, 10.0 + 2.0 * np.sin(np.pi * s) + 4.0 * s**2)
    outer = (-60.0 * s[::-1], (16.0 + 1.5 * np.sin(np.pi * s) + 4.0 * s**2)[::-1])
    return [inner,
            (np.array([inner[0][-1], outer[0][0]]), np.array([inner[1][-1], outer[1][0]])),
            outer,
            (np.array([outer[0][-1], inner[0][0]]), np.array([outer[1][-1], inner[1][0]]))]

# -- OpenCASCADE -- #

# OpenCASCADE converts every closed B-spline surface it reads to a periodic one and records that
# it did; the conversion keeps the geometry, which the area checks below confirm
expectedMessages = {'warning: Surface forced to be periodic'}

class Kernel:

    '''OpenCASCADE's read of a STEP file, and the measures of what it read.'''

    def __init__(self):

        from OCP.BRepCheck import BRepCheck_Analyzer
        from OCP.BRepGProp import BRepGProp
        from OCP.GProp import GProp_GProps
        from OCP.IFSelect import IFSelect_RetDone
        from OCP.STEPControl import STEPControl_Reader
        from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID
        from OCP.TopExp import TopExp_Explorer
        from OCP.BRep import BRep_Tool
        from OCP.TopoDS import TopoDS

        self.analyzer = BRepCheck_Analyzer
        self.properties = BRepGProp
        self.props = GProp_GProps
        self.done = IFSelect_RetDone
        self.reader = STEPControl_Reader
        self.face, self.solid = TopAbs_FACE, TopAbs_SOLID
        self.explorer = TopExp_Explorer
        self.tool = BRep_Tool
        self.topoDS = TopoDS

    def read(self, path) -> tuple:

        '''The shape a file holds, and every warning and failure the transfer recorded.'''

        reader = self.reader()
        assert reader.ReadFile(str(path)) == self.done
        reader.TransferRoots()

        messages = set()
        session = reader.WS()
        for checks in (session.TransferReader().TransientProcess().CheckList(False),
                       session.ModelCheckList()):
            checks.Start()
            while checks.More():
                check = checks.Value()
                messages.update(f'warning: {check.CWarning(i)}' for i in range(1, check.NbWarnings() + 1))
                messages.update(f'fail: {check.CFail(i)}' for i in range(1, check.NbFails() + 1))
                checks.Next()

        return reader.OneShape(), messages

    def valid(self, shape) -> bool:

        return self.analyzer(shape).IsValid()

    def count(self, shape, kind) -> int:

        explorer, found = self.explorer(shape, kind), 0
        while explorer.More():
            found += 1
            explorer.Next()
        return found

    def surfaceTypes(self, shape) -> set:

        explorer, kinds = self.explorer(shape, self.face), set()
        while explorer.More():
            face = self.topoDS.Face(explorer.Current())
            kinds.add(self.tool.Surface_s(face).DynamicType().Name())
            explorer.Next()
        return kinds

    def area(self, shape) -> float:

        props = self.props()
        self.properties.SurfaceProperties_s(shape, props, 1e-10)
        return props.Mass()

    def volume(self, shape) -> float:

        props = self.props()
        self.properties.VolumePropertiesGK_s(shape, props, 1e-10)
        return props.Mass()

@pytest.fixture(scope = 'module')
def kernel():

    pytest.importorskip('OCP')
    return Kernel()

# -- Tests -- #

class TestTheFits:

    def testAProfileFitPassesThroughEveryStation(self):

        s = np.linspace(0.0, 1.0, 25)
        axial, radial = -100.0 * s, 20.0 + 5.0 * np.sin(np.pi * s) + 3.0 * s**2
        fit = stepWriter.fitProfileSpline(axial, radial)
        onCurve = splev(fit['parameters'], fit['tck'])

        assert np.max(np.hypot(onCurve[0] - axial, onCurve[1] - radial)) < 1e-10

    def testATwoPointProfileIsAStraightEdge(self):

        fit = stepWriter.fitProfileSpline([0.0, -10.0], [5.0, 7.0])

        assert fit['degree'] == 1
        np.testing.assert_allclose(fit['controlAxial'], [0.0, -10.0])
        np.testing.assert_allclose(fit['controlRadial'], [5.0, 7.0])

    @pytest.mark.parametrize('grid, closedSweep', [(pipeGrid(2.0, 50.0), False),
                                                   (torusGrid(30.0, 4.0), True)],
                             ids = ['tube', 'ring'])
    def testASweptFitPassesThroughEveryGridPoint(self, grid, closedSweep):

        fit = stepWriter.fitSweptSurface(grid, closedSweep = closedSweep)
        onSurface = evaluateFit(fit, fit['aroundParameters'], fit['alongParameters'])

        assert np.max(np.linalg.norm(onSurface - grid, axis = -1)) < 1e-10

    @pytest.mark.parametrize('grid, closedSweep', [(pipeGrid(2.0, 50.0), False),
                                                   (torusGrid(30.0, 4.0), True)],
                             ids = ['tube', 'ring'])
    def testEveryClosedDirectionIsTangentContinuousAcrossItsSeam(self, grid, closedSweep):

        fit = stepWriter.fitSweptSurface(grid, closedSweep = closedSweep)
        v = np.linspace(0.0, 1.0, 7)
        start = evaluateFit(fit, np.array([0.0]), v, nu = (1, 0))
        end = evaluateFit(fit, np.array([1.0]), v, nu = (1, 0))
        np.testing.assert_allclose(start, end, rtol = 1e-9, atol = 1e-9)

        if closedSweep:
            u = np.linspace(0.0, 1.0, 7)
            start = evaluateFit(fit, u, np.array([0.0]), nu = (0, 1))
            end = evaluateFit(fit, u, np.array([1.0]), nu = (0, 1))
            np.testing.assert_allclose(start, end, rtol = 1e-9, atol = 1e-9)

    def testASectionWithCornersIsFittedAsItsPolyline(self):

        grid = squarePipeGrid(3.0, 40.0)
        fit = stepWriter.fitSweptSurface(grid, sectionDegree = 1)

        # Halfway along each side, the surface is on the straight line between its corners
        middles = 0.5 * (fit['aroundParameters'][:-1] + fit['aroundParameters'][1:])
        onSurface = evaluateFit(fit, middles, fit['alongParameters'])
        expected = 0.5 * (grid[:-1] + grid[1:])

        assert fit['aroundDegree'] == 1
        assert np.max(np.linalg.norm(onSurface - expected, axis = -1)) < 1e-10

    def testAPointRepeatedInEverySectionIsDropped(self):

        grid = pipeGrid(2.0, 50.0)
        repeated = np.insert(grid, 6, grid[5], axis = 0)

        fit = stepWriter.fitSweptSurface(repeated)
        plain = stepWriter.fitSweptSurface(grid)

        np.testing.assert_allclose(fit['net'], plain['net'], atol = 1e-12)

    def testAGridOpenRoundItsSectionIsRefused(self, tmp_path):

        grid = pipeGrid(2.0, 50.0)[:-1]

        with pytest.raises(ValueError, match = 'does not close'):
            stepWriter.writeSweptSurface(str(tmp_path / 'open.step'), grid, scale = 1.0)

class TestTheFiles:

    @pytest.fixture(scope = 'class')
    def written(self, tmp_path_factory):

        folder = tmp_path_factory.mktemp('stepFiles')
        pieces, _, _ = conicalAnnulus()
        paths = {'contour': folder / 'contour.step', 'solid': folder / 'solid.step',
                 'tube': folder / 'tube.step', 'ring': folder / 'ring.step'}
        results = {
            'contour': stepWriter.writeRevolvedContour(str(paths['contour']), [0.0, -30.0],
                                                       [10.0, 12.0], scale = 1.0),
            'solid': stepWriter.writeRevolvedSolid(str(paths['solid']), pieces, scale = 1.0),
            'tube': stepWriter.writeSweptSurface(str(paths['tube']), pipeGrid(2.0, 50.0), scale = 1.0),
            'ring': stepWriter.writeSweptSurface(str(paths['ring']), torusGrid(30.0, 4.0), scale = 1.0)}
        return paths, results

    @pytest.mark.parametrize('body', ['contour', 'solid', 'tube', 'ring'])
    def testEveryReferencedEntityIsDefined(self, written, body):

        paths, _ = written
        table = entities(paths[body])
        referenced = set()
        for text in table.values():
            referenced.update(re.findall(r'#\d+', text))
        text = open(paths[body], encoding = 'utf-8').read()

        assert not referenced - set(table)
        assert text.startswith('ISO-10303-21;') and text.rstrip().endswith('END-ISO-10303-21;')

    @pytest.mark.parametrize('body', ['solid', 'ring'])
    def testEveryEdgeOfAClosedShellIsUsedOnceEachWay(self, written, body):

        paths, _ = written
        uses = edgeUses(entities(paths[body]))

        assert uses and all(sorted(senses) == ['F', 'T'] for senses in uses.values())

    def testASolidIsWrittenAsOneManifoldSolid(self, written):

        paths, _ = written
        kinds = [text.split('(')[0] for text in entities(paths['solid']).values()]

        assert kinds.count('MANIFOLD_SOLID_BREP') == 1
        assert kinds.count('CLOSED_SHELL') == 1
        assert kinds.count('ADVANCED_FACE') == 4
        assert kinds.count('ADVANCED_BREP_SHAPE_REPRESENTATION') == 1

    @pytest.mark.parametrize('turn', ['clockwise', 'counterclockwise'])
    def testASolidOutlineIsWrittenClockwise(self, tmp_path, turn):

        pieces, _, _ = conicalAnnulus()
        if turn == 'counterclockwise':
            pieces = [(a[::-1], r[::-1]) for a, r in reversed(pieces)]
        fits = stepWriter.writeRevolvedSolid(str(tmp_path / 'solid.step'), pieces, scale = 1.0)['pieces']

        axial = np.concatenate([fit['controlAxial'][:-1] for fit in fits])
        radial = np.concatenate([fit['controlRadial'][:-1] for fit in fits])
        assert stepWriter.signedArea(axial, radial) < 0.0

    def testAnOutlineThatDoesNotCloseIsRefused(self, tmp_path):

        pieces, _, _ = conicalAnnulus()
        pieces[2] = (pieces[2][0], pieces[2][1] + 0.5)

        with pytest.raises(ValueError, match = 'does not close'):
            stepWriter.writeRevolvedSolid(str(tmp_path / 'open.step'), pieces, scale = 1.0)

    def testAProfileOnTheAxisIsRefused(self, tmp_path):

        with pytest.raises(ValueError, match = 'revolution axis'):
            stepWriter.writeRevolvedContour(str(tmp_path / 'axis.step'), [0.0, -10.0], [0.0, 5.0],
                                            scale = 1.0)

class TestAgainstOpenCascade:

    def testAConicalAnnulusMatchesItsClosedForm(self, kernel, tmp_path):

        pieces, volume, area = conicalAnnulus()
        path = tmp_path / 'annulus.step'
        stepWriter.writeRevolvedSolid(str(path), pieces, scale = 1.0)
        shape, messages = kernel.read(path)

        assert kernel.valid(shape) and not messages
        assert kernel.count(shape, kernel.solid) == 1 and kernel.count(shape, kernel.face) == 4
        assert kernel.surfaceTypes(shape) == {'Geom_SurfaceOfRevolution'}
        assert kernel.volume(shape) == pytest.approx(volume, rel = 1e-9)
        assert kernel.area(shape) == pytest.approx(area, rel = 1e-9)

    def testACurvedSolidMatchesPappusOnItsProfiles(self, kernel, tmp_path):

        path = tmp_path / 'bowed.step'
        fits = stepWriter.writeRevolvedSolid(str(path), bowedRegion(), scale = 1.0)['pieces']
        volume, area = revolvedMeasures(fits)
        shape, messages = kernel.read(path)

        assert kernel.valid(shape) and not messages
        assert kernel.volume(shape) == pytest.approx(volume, rel = 1e-9)
        assert kernel.area(shape) == pytest.approx(area, rel = 1e-9)

    def testARevolvedFrustumMatchesItsClosedForm(self, kernel, tmp_path):

        path = tmp_path / 'frustum.step'
        stepWriter.writeRevolvedContour(str(path), [0.0, -30.0], [10.0, 12.0], scale = 1.0)
        shape, messages = kernel.read(path)

        assert kernel.valid(shape) and not messages
        assert kernel.surfaceTypes(shape) == {'Geom_SurfaceOfRevolution'}
        assert kernel.area(shape) == pytest.approx(np.pi * 22.0 * np.hypot(30.0, 2.0), rel = 1e-9)

    @pytest.mark.parametrize('body', ['pipe', 'squarePipe', 'torus'])
    def testASweptSurfaceMatchesItsFitAndItsClosedForm(self, kernel, tmp_path, body):

        # The closed form holds the fit; the fit's own integral holds the transcription
        grid, sectionDegree, exact, fitError = {
            'pipe':       (pipeGrid(2.0, 50.0), 3, 2.0 * np.pi * 2.0 * 50.0, 2e-6),
            'squarePipe': (squarePipeGrid(3.0, 40.0), 1, 8.0 * 3.0 * 40.0, 1e-12),
            'torus':      (torusGrid(30.0, 4.0), 3, 4.0 * np.pi**2 * 30.0 * 4.0, 2e-6)}[body]
        path = tmp_path / f'{body}.step'
        fit = stepWriter.writeSweptSurface(str(path), grid, scale = 1.0, sectionDegree = sectionDegree)
        shape, messages = kernel.read(path)
        area = kernel.area(shape)

        assert kernel.valid(shape) and messages <= expectedMessages
        assert kernel.count(shape, kernel.face) == 1
        assert kernel.surfaceTypes(shape) == {'Geom_BSplineSurface'}
        assert area == pytest.approx(sweptArea(fit), rel = 1e-9)
        assert area == pytest.approx(exact, rel = fitError)
