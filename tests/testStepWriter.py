
# -- Tests: STEP Writer -- #

'''

The STEP writer held to closed forms and to an independent reader.

Without a kernel, the fits are held to their source points and the files to the structure a reader
needs: every referenced entity defined, every edge of a closed shell used once in each direction,
and every face of a solid pointing out of its material. OpenCASCADE quietly turns an inverted shell
or loop the right way round as it reads, so orientation is checked in the file itself: the swept
face by the sign of its fit's enclosed volume, each flat cap by its plane's normal. With
OpenCASCADE installed (`cadquery-ocp-novtk`, in tests/requirements.txt), every body written is read
back and must pass `BRepCheck_Analyzer`, transfer without a repair, and match its closed-form area
and volume.

The kernel has two volume integrals, and each fails where the other holds. Its Gauss-Kronrod
integral wanders by less than 1e-12 on smooth faces, where its adaptive integral wanders by about
1e-6 between requested tolerances. Across the creases of a surface fitted at degree one, the
Gauss-Kronrod integral misses by up to 1e-5, and the adaptive one holds to 1e-9.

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

def sweptVolume(fit: dict) -> float:

    '''

    Volume a fitted swept surface encloses, by the divergence theorem, signed by the way it faces.

    The volume is a third of the flux of the position vector out through the boundary. Over the
    swept face that is the integral of S . (S_u x S_v); over each flat cap of an open sweep it is
    the position of any point of the cap dotted with the vector area its edge encloses, half the
    integral of C x C', walked as the cap walks it: the start edge backward, the end edge forward.
    Every integrand is a polynomial on every knot span, so the quadrature is exact. The result is
    positive when the surface's normal points out.

    '''

    knots = (fit['aroundKnotVector'], fit['alongKnotVector'])
    surface = NdBSpline(knots, fit['net'], (fit['aroundDegree'], fit['alongDegree']))
    u, wu = gaussPoints(knots[0])
    v, wv = gaussPoints(knots[1])
    uu, vv = np.meshgrid(u, v, indexing = 'ij')
    points = np.stack([uu.ravel(), vv.ravel()], axis = -1)
    flux = np.sum(surface(points) * np.cross(surface(points, nu = (1, 0)), surface(points, nu = (0, 1))),
                  axis = -1).reshape(uu.shape)
    volume = float(np.sum(wu[:, None] * wv[None, :] * flux))

    if not fit['closedSweep']:
        for end, sense in ((0.0, -1.0), (1.0, 1.0)):
            edge = np.stack([u, np.full_like(u, end)], axis = -1)
            vectorArea = 0.5 * np.sum(wu[:, None] * np.cross(surface(edge), surface(edge, nu = (1, 0))),
                                      axis = 0)
            volume += sense * float(surface(edge[:1])[0] @ vectorArea)

    return volume / 3.0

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

def coordinates(table: dict, reference: str) -> np.ndarray:

    '''The numbers of a CARTESIAN_POINT or DIRECTION.'''

    values = re.search(r"\('[^']*',\(([^()]*)\)\)", table[reference]).group(1)
    return np.array([float(value) for value in values.split(',')])

def caps(table: dict) -> list:

    '''

    Every flat face of a file: its plane's normal and location, and the control points of its edge
    in the order the face walks it.

    '''

    found = []
    for text in table.values():
        match = re.match(r"ADVANCED_FACE\('',\((#\d+)\),(#\d+),\.T\.\)", text)
        if not match or not table[match.group(2)].startswith('PLANE'):
            continue
        placement = re.search(r'(#\d+)', table[match.group(2)]).group(1)
        location, axis, _ = re.findall(r'#\d+', table[placement])
        loop = re.findall(r'#\d+', table[match.group(1)])[0]
        oriented = re.findall(r'#\d+', table[loop])
        assert len(oriented) == 1
        edge, sense = re.match(r"ORIENTED_EDGE\('',\*,\*,(#\d+),\.(T|F)\.\)", table[oriented[0]]).groups()
        curve = re.findall(r'#\d+', table[edge])[2]
        points = np.array([coordinates(table, point) for point in re.findall(r'#\d+', table[curve])])
        found.append({'normal': coordinates(table, axis), 'location': coordinates(table, location),
                      'points': points if sense == 'T' else points[::-1]})
    return found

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

def helixTubeGrid(coilRadius: float, pitch: float, turns: float, radius: float, around: int = 41,
                  along: int = 121) -> tuple:

    '''

    A circular tube round a helix about Z, each section square to the helix and centered on it,
    with its closed-form volume. A tube whose sections are square to its path and centered on it
    encloses its section area times the path's length, for any path that never bends tighter than
    the section's radius; the helix's curvature radius here is more than ten times the tube's.

    '''

    t = np.linspace(0.0, 2.0 * np.pi * turns, along)
    rise = pitch / (2.0 * np.pi)
    path = np.stack([coilRadius * np.cos(t), coilRadius * np.sin(t), rise * t], axis = -1)
    tangent = np.stack([-coilRadius * np.sin(t), coilRadius * np.cos(t), np.full_like(t, rise)], axis = -1)
    tangent /= np.linalg.norm(tangent, axis = 1)[:, None]
    normal = np.stack([-np.cos(t), -np.sin(t), np.zeros_like(t)], axis = -1)
    binormal = np.cross(tangent, normal)
    phi = np.linspace(0.0, 2.0 * np.pi, around)[:, None, None]
    grid = path[None] + radius * (np.cos(phi) * normal[None] + np.sin(phi) * binormal[None])
    return grid, np.pi * radius**2 * turns * np.hypot(2.0 * np.pi * coilRadius, pitch)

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
        from OCP.BRepExtrema import BRepExtrema_DistShapeShape
        from OCP.BRepGProp import BRepGProp
        from OCP.GProp import GProp_GProps
        from OCP.IFSelect import IFSelect_RetDone
        from OCP.STEPControl import STEPControl_Reader
        from OCP.TopAbs import TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
        from OCP.TopExp import TopExp_Explorer
        from OCP.BRep import BRep_Tool
        from OCP.TopoDS import TopoDS

        self.analyzer = BRepCheck_Analyzer
        self.distance = BRepExtrema_DistShapeShape
        self.properties = BRepGProp
        self.props = GProp_GProps
        self.done = IFSelect_RetDone
        self.reader = STEPControl_Reader
        self.face, self.shell, self.solid = TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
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

    def volume(self, shape, creased: bool = False) -> float:

        '''

        The volume a shape encloses, by Gauss-Kronrod on smooth faces and by the adaptive integral
        on a face fitted at degree one, whose creases the Gauss-Kronrod integral misses.

        '''

        props = self.props()
        if creased:
            self.properties.VolumeProperties_s(shape, props, 1e-10)
        else:
            self.properties.VolumePropertiesGK_s(shape, props, 1e-10)
        return props.Mass()

    def shells(self, shape) -> list:

        explorer, found = self.explorer(shape, self.shell), []
        while explorer.More():
            found.append(explorer.Current())
            explorer.Next()
        return found

    def gap(self, first, second) -> float:

        '''The least distance between two shapes.'''

        return self.distance(first, second).Value()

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

    @pytest.mark.parametrize('write', ['surface', 'solid'])
    def testAGridOpenRoundItsSectionIsRefused(self, tmp_path, write):

        grid = pipeGrid(2.0, 50.0)[:-1]
        writer = {'surface': stepWriter.writeSweptSurface, 'solid': stepWriter.writeSweptSolid}[write]

        with pytest.raises(ValueError, match = 'does not close'):
            writer(str(tmp_path / 'open.step'), grid, scale = 1.0)

    @pytest.mark.parametrize('value, text', [(1e-13, '1.E-13'), (-3e-15, '-3.E-15'), (2.5e-14, '2.5E-14'),
                                             (0.0, '0.'), (12.0, '12.'), (-0.125, '-0.125')])
    def testEveryRealIsWrittenWithADecimalPoint(self, value, text):

        # ISO 10303-21 requires the point in every real's mantissa, exponent or not
        assert stepWriter._real(value) == text
        assert re.fullmatch(r'-?\d+\.\d*(E[-+]\d+)?', text)

class TestTheFiles:

    @pytest.fixture(scope = 'class')
    def written(self, tmp_path_factory):

        folder = tmp_path_factory.mktemp('stepFiles')
        pieces, _, _ = conicalAnnulus()
        helix, _ = helixTubeGrid(20.0, 15.0, 1.5, 2.0)
        paths = {name: folder / f'{name}.step' for name in
                 ('contour', 'solid', 'tube', 'ring', 'cappedPipe', 'cappedHelix', 'torus', 'torusShell')}
        results = {
            'contour': stepWriter.writeRevolvedContour(str(paths['contour']), [0.0, -30.0],
                                                       [10.0, 12.0], scale = 1.0),
            'solid': stepWriter.writeRevolvedSolid(str(paths['solid']), pieces, scale = 1.0),
            'tube': stepWriter.writeSweptSurface(str(paths['tube']), pipeGrid(2.0, 50.0), scale = 1.0),
            'ring': stepWriter.writeSweptSurface(str(paths['ring']), torusGrid(30.0, 4.0), scale = 1.0),
            'cappedPipe': stepWriter.writeSweptSolid(str(paths['cappedPipe']), pipeGrid(2.0, 50.0),
                                                     scale = 1.0),
            'cappedHelix': stepWriter.writeSweptSolid(str(paths['cappedHelix']), helix, scale = 1.0),
            'torus': stepWriter.writeSweptSolid(str(paths['torus']), torusGrid(30.0, 4.0), scale = 1.0),
            'torusShell': stepWriter.writeSweptSolid(str(paths['torusShell']), torusGrid(30.0, 6.0),
                                                     scale = 1.0, voids = (torusGrid(30.0, 4.0),))}
        return paths, results

    @pytest.mark.parametrize('body', ['contour', 'solid', 'tube', 'ring', 'cappedPipe', 'torusShell'])
    def testEveryReferencedEntityIsDefined(self, written, body):

        paths, _ = written
        table = entities(paths[body])
        referenced = set()
        for text in table.values():
            referenced.update(re.findall(r'#\d+', text))
        text = open(paths[body], encoding = 'utf-8').read()

        assert not referenced - set(table)
        assert text.startswith('ISO-10303-21;') and text.rstrip().endswith('END-ISO-10303-21;')

    @pytest.mark.parametrize('body', ['solid', 'ring', 'cappedPipe', 'cappedHelix', 'torus', 'torusShell'])
    def testEveryEdgeOfAClosedShellIsUsedOnceEachWay(self, written, body):

        paths, _ = written
        uses = edgeUses(entities(paths[body]))

        assert uses and all(sorted(senses) == ['F', 'T'] for senses in uses.values())

    @pytest.mark.parametrize('body, solid, shells, faces, planes', [
        ('solid', 'MANIFOLD_SOLID_BREP', 1, 4, 0),
        ('cappedPipe', 'MANIFOLD_SOLID_BREP', 1, 3, 2),
        ('torus', 'MANIFOLD_SOLID_BREP', 1, 1, 0),
        ('torusShell', 'BREP_WITH_VOIDS', 2, 2, 0)])
    def testASolidIsWrittenAsOneSolid(self, written, body, solid, shells, faces, planes):

        paths, _ = written
        table = entities(paths[body])
        kinds = [text.split('(')[0] for text in table.values()]

        assert kinds.count(solid) == 1
        assert kinds.count('MANIFOLD_SOLID_BREP') + kinds.count('BREP_WITH_VOIDS') == 1
        assert kinds.count('CLOSED_SHELL') == shells
        assert kinds.count('ADVANCED_FACE') == faces
        assert kinds.count('PLANE') == planes
        assert kinds.count('ADVANCED_BREP_SHAPE_REPRESENTATION') == 1

    def testAVoidIsItsShellTurnedInsideOut(self, written):

        paths, _ = written
        table = entities(paths['torusShell'])
        solid = next(text for text in table.values() if text.startswith('BREP_WITH_VOIDS'))
        outer, *voids = re.findall(r'#\d+', solid)

        assert table[outer].startswith('CLOSED_SHELL') and len(voids) == 1
        inverted = re.match(r"ORIENTED_CLOSED_SHELL\('',\*,(#\d+),\.F\.\)", table[voids[0]])
        assert inverted and table[inverted.group(1)].startswith('CLOSED_SHELL')

    @pytest.mark.parametrize('body', ['cappedPipe', 'cappedHelix', 'torus', 'torusShell'])
    def testEverySweptFacePointsOutOfItsRegion(self, written, body):

        # The face has its surface's sense, so the fit's enclosed volume carries the face's way.
        # A void's shell faces out of the void, and the solid turns it inside out.
        _, results = written

        assert all(sweptVolume(fit) > 0.0 for fit in [results[body]['body'], *results[body]['voids']])

    @pytest.mark.parametrize('body', ['cappedPipe', 'cappedHelix'])
    def testEveryCapFacesOutOfItsTube(self, written, body):

        paths, results = written
        net = results[body]['body']['net']
        ends = [(net[:, 0].mean(axis = 0), net[:, 0].mean(axis = 0) - net[:, 1].mean(axis = 0)),
                (net[:, -1].mean(axis = 0), net[:, -1].mean(axis = 0) - net[:, -2].mean(axis = 0))]
        found = caps(entities(paths[body]))

        assert len(found) == 2
        for cap in found:
            centre, outward = min(ends, key = lambda end: np.linalg.norm(end[0] - cap['location']))
            walked = cap['points']
            vectorArea = 0.5 * np.sum(np.cross(walked[:-1], walked[1:]), axis = 0)
            # The loop runs counterclockwise about the normal, the normal points out of the tube, and
            # the edge lies in the plane
            assert cap['normal'] @ vectorArea > 0.0
            assert cap['normal'] @ outward > 0.0
            assert np.abs((walked - cap['location']) @ cap['normal']).max() < stepWriter.fileUncertainty

    @pytest.mark.parametrize('body', ['pipe', 'torus'])
    def testASweptSolidFacesOutWhicheverWayItsSectionRuns(self, tmp_path, body):

        grid = {'pipe': pipeGrid(2.0, 50.0), 'torus': torusGrid(30.0, 4.0)}[body]
        volumes = [sweptVolume(stepWriter.writeSweptSolid(str(tmp_path / f'{k}.step'), g, scale = 1.0)['body'])
                   for k, g in enumerate((grid, grid[::-1]))]

        assert min(volumes) > 0.0
        assert volumes[0] == pytest.approx(volumes[1], rel = 1e-12)

    def testATubeWhoseEndIsNotFlatIsRefused(self, tmp_path):

        grid = pipeGrid(2.0, 50.0)
        grid[5, -1, 2] += 0.01

        with pytest.raises(ValueError, match = 'leaves its plane'):
            stepWriter.writeSweptSolid(str(tmp_path / 'bent.step'), grid, scale = 1.0)

    def testAVoidOutsideItsBodyIsRefused(self, tmp_path):

        outside = torusGrid(30.0, 4.0) + np.array([100.0, 0.0, 0.0])

        with pytest.raises(ValueError, match = 'reaches outside'):
            stepWriter.writeSweptSolid(str(tmp_path / 'void.step'), torusGrid(30.0, 6.0), scale = 1.0,
                                       voids = (outside,))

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

    @pytest.mark.parametrize('body', ['pipe', 'squarePipe', 'helix', 'torus', 'torusShell'])
    def testASweptSolidMatchesItsFitAndItsClosedForm(self, kernel, tmp_path, body):

        # The closed form holds the fit; the fit's own integral holds the transcription. A circle
        # fitted cubic through 40 intervals encloses about 1e-6 less than the circle.
        helix, helixVolume = helixTubeGrid(20.0, 15.0, 1.5, 2.0)
        grid, sectionDegree, voids, exact, fitError, faces = {
            'pipe':       (pipeGrid(2.0, 50.0), 3, (), np.pi * 4.0 * 50.0, 3e-6, 3),
            'squarePipe': (squarePipeGrid(3.0, 40.0), 1, (), 36.0 * 40.0, 1e-9, 3),
            'helix':      (helix, 3, (), helixVolume, 3e-6, 3),
            'torus':      (torusGrid(30.0, 4.0), 3, (), 2.0 * np.pi**2 * 30.0 * 16.0, 3e-6, 1),
            'torusShell': (torusGrid(30.0, 6.0), 3, (torusGrid(30.0, 4.0),),
                           2.0 * np.pi**2 * 30.0 * (36.0 - 16.0), 3e-6, 2)}[body]
        path = tmp_path / f'{body}.step'
        result = stepWriter.writeSweptSolid(str(path), grid, scale = 1.0, sectionDegree = sectionDegree,
                                            voids = voids)
        fitVolume = sweptVolume(result['body']) - sum(sweptVolume(fit) for fit in result['voids'])
        shape, messages = kernel.read(path)
        volume = kernel.volume(shape, creased = sectionDegree == 1)

        assert kernel.valid(shape) and messages <= expectedMessages
        assert kernel.count(shape, kernel.solid) == 1 and len(kernel.shells(shape)) == 1 + len(voids)
        assert kernel.count(shape, kernel.face) == faces
        assert volume == pytest.approx(fitVolume, rel = 1e-9)
        assert volume == pytest.approx(exact, rel = fitError)

    def testAVoidIsHeldClearOfItsBody(self, kernel, tmp_path):

        path = tmp_path / 'torusShell.step'
        stepWriter.writeSweptSolid(str(path), torusGrid(30.0, 6.0), scale = 1.0,
                                   voids = (torusGrid(30.0, 4.0),))
        shape, _ = kernel.read(path)
        outer, inner = kernel.shells(shape)

        assert kernel.gap(outer, inner) == pytest.approx(2.0, rel = 1e-5)
