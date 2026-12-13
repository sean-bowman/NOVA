
# -- NOVA: STEP Writer -- #

'''

Writing NOVA's geometry to STEP as the exact surfaces it is made of.

STL is a tessellation: a wall becomes thousands of flat facets and the curve that generated them is
gone, so a CAD package cannot offset it by a thickness, fillet it into a flange or section it and
get a smooth edge. STEP (ISO 10303-21, application protocol 214) carries the surfaces themselves.
Every NOVA body takes one of three forms, and each has an exact STEP statement:

    revolved    A 2D profile swept about the nozzle axis: a SURFACE_OF_REVOLUTION over a
                B_SPLINE_CURVE_WITH_KNOTS interpolating the profile. The hot wall.
    tube        A closed section carried along a path and held as a structured grid: a
                tensor-product B_SPLINE_SURFACE_WITH_KNOTS interpolating the grid, closed round
                the section and open along the sweep. The channels.
    ring        The same, closed in both directions. The volutes, their shells and print
                supports, and the turnaround.

A closed meridional outline of revolved pieces closes into a solid, a MANIFOLD_SOLID_BREP: the
jacket between the hot wall and the shell is one. Every other body is written as the surface it
is. Nothing is trimmed against or united with anything else, since that needs the intersection of
two surfaces, which is what a B-rep kernel is for. The file is assembled as text and imports no
CAD kernel.

Conventions:

    units       Millimeters. Every writer scales its input by `scale`, 1e3 for meters.
    frame       The writer places points where the caller puts them. A revolved profile is given
                as (axial, radial) and lies in the file's XZ plane, revolved about the X axis.
    seams       A closed direction is fitted clamped, with the seam tangent pinned from a periodic
                fit of the same points: tangent-continuous across the seam, with the clamped knot
                vectors CAD readers handle consistently.
    degree      Cubic, unless the caller asks for degree one, the polyline through the points. A
                section drawn from straight runs and arcs gets degree one, since a cubic rings near
                every join between a run and an arc (`exports._sectionDegree`).
    faces       Every face has the same sense as its surface, with its outer loop running
                counterclockwise in the surface's (u, v) parameters, which puts the face on the
                left of the loop seen from the side its normal points to (ISO 10303-42). A
                revolved face's normal lies to the left of its profile's direction in the
                (axial, radial) half plane, so a solid's outline runs clockwise there and every
                face points out of the material. OpenCASCADE's own writer encodes a revolved
                B-spline face the same way.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Checked against an independent B-rep kernel and closed-form references.** OpenCASCADE (OCP
8.0.1.1) reads back every body `tests/testStepWriter.py` writes, and the 51 bodies eight engines
export: the six cooling showcase engines, among them split channels, a turnaround ring and the
SSME's rectangular channels, and two small runs with squircle volutes and with both kinds of print
support. Each one passes `BRepCheck_Analyzer`, keeps its exact surface type
(`Geom_SurfaceOfRevolution` or `Geom_BSplineSurface`) and transfers with no failure. The transfer
record matters for the solid: OpenCASCADE repairs a face oriented against its shell and records
that it did, so a solid that transfers with no warning has its faces oriented as written. The one
warning recorded is OpenCASCADE converting each closed B-spline surface to a periodic one, which
keeps the geometry: the areas below are measured after it.

    annular solid with a conical end    volume 2e-15 and area 2e-16 from the closed form, its
                                        straight pieces at degree one
    frustum                             area 2e-16 from the closed form
    square pipe, section at degree one  area 2e-15 from perimeter times length
    curved revolved solid               volume 4e-13 and area 7e-11 from Pappus's theorem,
                                        integrated exactly on the fitted profiles
    circular pipe, 40 intervals round   area 4e-13 from the fitted surface's own integral, which
                                        is 8.5e-7 under 2*pi*r*L: the cubic's error on a circle
    torus, 40 by 60 intervals           area 5e-11 from the fit's integral, which is 1.1e-6 under
                                        4*pi^2*R*r

On the engines, every body's area matches the integral of its own fit to 4e-9, one jacket's to
2e-8, and every jacket's volume matches Pappus's theorem on its fitted profiles to 2e-9. The
kernel's volume comes from its Gauss-Kronrod integral; its adaptive one wanders by 1e-6 between
requested tolerances on these solids. Every fit passes through its source points to rounding.

What is not validated: no commercial CAD package has read these files. SolidWorks opened a revolved
wall written with the same header, units, product structure and surface entities, whose face loop
ran clockwise; both it and OpenCASCADE accept either sense. A profile that reaches the axis closes
its surface to a point, which needs a degenerate seam the writer does not emit, so it raises.

Author: Sean Bowman

'''

import numpy as np
from scipy.interpolate import make_interp_spline, splprep

closureTolerance = 1e-9     # [m] how near a grid's last row must come to its first to close

#----------------------------------------------------------------------#
# -- The physical file -- #
#----------------------------------------------------------------------#

def _real(value: float) -> str:

    '''STEP reals must carry a decimal point or an exponent, which %G does not guarantee.'''

    text = f'{float(value):.12G}'
    if 'E' not in text and '.' not in text:
        text += '.'
    return text

def _point(values) -> str:

    return '(' + ','.join(_real(value) for value in values) + ')'

def _integers(values) -> str:

    return '(' + ','.join(str(int(value)) for value in values) + ')'

def _reals(values) -> str:

    return '(' + ','.join(_real(value) for value in values) + ')'

class StepFile:

    '''

    Entity table that hands out instance names and renders the physical file.

    STEP references entities by name rather than by position, so every line has to know its own
    number before anything can point at it. Appending through `add` and taking back the reference
    it returns keeps that bookkeeping in one place.

    '''

    def __init__(self, name: str, schema: str = 'AUTOMOTIVE_DESIGN'):

        self.name = name
        self.schema = schema
        self.lines = []

    def add(self, text: str) -> str:

        '''Append one entity, returning its instance name for other entities to reference.'''

        reference = f'#{len(self.lines) + 1}'
        self.lines.append(f'{reference} = {text};')
        return reference

    def render(self, timestamp: str = '1970-01-01T00:00:00') -> str:

        '''The complete ISO 10303-21 text, header through terminator.'''

        header = ('ISO-10303-21;\n'
                  'HEADER;\n'
                  "FILE_DESCRIPTION(('STEP AP214'),'1');\n"
                  f"FILE_NAME('{self.name}','{timestamp}',(''),(''),"
                  "'NOVA','NOVA nozzle design suite','');\n"
                  f"FILE_SCHEMA(('{self.schema}'));\n"
                  'ENDSEC;\n'
                  'DATA;\n')

        return header + '\n'.join(self.lines) + '\nENDSEC;\nEND-ISO-10303-21;\n'

    def write(self, path: str) -> None:

        with open(path, 'w', encoding = 'utf-8', newline = '\n') as handle:
            handle.write(self.render())

def _writeUnitsAndFrame(step: StepFile) -> tuple:

    '''Millimeter, radian and steradian, plus the frame the representation is placed in.'''

    lengthUnit = step.add('(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))')
    angleUnit = step.add('(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))')
    solidAngleUnit = step.add('(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())')
    uncertainty = step.add(f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),{lengthUnit},"
                           "'distance_accuracy_value','confusion accuracy')")
    context = step.add(f'(GEOMETRIC_REPRESENTATION_CONTEXT(3)'
                       f'GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({uncertainty}))'
                       f'GLOBAL_UNIT_ASSIGNED_CONTEXT(({lengthUnit},{angleUnit},'
                       f"{solidAngleUnit}))REPRESENTATION_CONTEXT('',''))")

    origin = step.add(f"CARTESIAN_POINT('',{_point((0.0, 0.0, 0.0))})")
    frameAxis = step.add(f"DIRECTION('',{_point((0.0, 0.0, 1.0))})")
    frameReference = step.add(f"DIRECTION('',{_point((1.0, 0.0, 0.0))})")
    worldFrame = step.add(f"AXIS2_PLACEMENT_3D('',{origin},{frameAxis},{frameReference})")

    return context, worldFrame

def _writeProduct(step: StepFile, name: str, representation: str, item: str, worldFrame: str,
                  context: str) -> None:

    '''

    The product structure that makes a file openable rather than merely parseable.

    A reader needs the chain from PRODUCT down to SHAPE_DEFINITION_REPRESENTATION to find any
    geometry at all, so this is the same for every body written.

    Parameters:
    -----------
    representation : str
        MANIFOLD_SURFACE_SHAPE_REPRESENTATION for a surface model, or
        ADVANCED_BREP_SHAPE_REPRESENTATION for a solid
    item : str
        The SHELL_BASED_SURFACE_MODEL or MANIFOLD_SOLID_BREP the representation holds

    '''

    applicationContext = step.add("APPLICATION_CONTEXT('automotive design')")
    step.add("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',"
             f'2000,{applicationContext})')
    productContext = step.add(f"PRODUCT_CONTEXT('',{applicationContext},'mechanical')")
    product = step.add(f"PRODUCT('{name}','{name}','',({productContext}))")
    step.add(f"PRODUCT_RELATED_PRODUCT_CATEGORY('part','',({product}))")
    formation = step.add(f"PRODUCT_DEFINITION_FORMATION('','',{product})")
    definitionContext = step.add(
        f"PRODUCT_DEFINITION_CONTEXT('part definition',{applicationContext},'design')")
    definition = step.add(f"PRODUCT_DEFINITION('design','',{formation},{definitionContext})")
    definitionShape = step.add(f"PRODUCT_DEFINITION_SHAPE('','',{definition})")
    shapeRepresentation = step.add(f"{representation}('{name}',({worldFrame},{item}),{context})")
    step.add(f'SHAPE_DEFINITION_REPRESENTATION({definitionShape},{shapeRepresentation})')

#----------------------------------------------------------------------#
# -- Fits -- #
#----------------------------------------------------------------------#

def _usableDegree(count: int, degree: int) -> int:

    '''The requested degree, or one when there are too few points to carry it.'''

    return degree if count > degree else 1

def _collapse(knotVector: np.ndarray, degree: int) -> tuple:

    '''

    A full knot vector as STEP states it: distinct knots and their multiplicities.

    Raises:
    -------
    ValueError : if an interior knot repeats more often than the degree, which breaks the curve at
        that knot and which a reader may refuse; points that nearly repeat cause it

    '''

    distinct, multiplicities = np.unique(np.round(knotVector, 12), return_counts = True)
    if np.any(multiplicities[1:-1] > degree):
        raise ValueError('interior knots fall together, which nearly repeated points cause')
    return distinct, multiplicities

def _dropRepeatedPoints(grid: np.ndarray, axis: int) -> np.ndarray:

    '''

    A grid without the points that repeat their neighbor in every row along one axis.

    NOVA draws some sections by joining mirrored halves, which repeats the point where they meet.
    A step of zero length gives the chord parameters a repeated value and the spline a repeated
    knot, so the repeat goes. The last point stays, since it closes a closed direction.

    '''

    ordered = np.moveaxis(grid, axis, 0)
    steps = np.linalg.norm(np.diff(ordered, axis = 0), axis = -1).reshape(ordered.shape[0] - 1, -1)
    if steps.max() <= 0.0:
        return grid

    repeated = np.nonzero(np.all(steps <= 1e-9 * steps.max(), axis = 1))[0]
    keep = np.ones(ordered.shape[0], dtype = bool)
    for step in repeated:
        keep[step + 1 if step + 1 < ordered.shape[0] - 1 else step] = False

    if keep.sum() < 2:
        raise ValueError('every point along a direction of the grid repeats the first')
    return np.moveaxis(ordered[keep], 0, axis)

def fitProfileSpline(axial: np.ndarray, radial: np.ndarray, degree: int = 3) -> dict:

    '''

    Interpolating B-spline through a 2D profile, in the form STEP states a spline in.

    scipy returns the knot vector with its end knots already repeated degree + 1 times, the
    clamped form STEP expects, so the conversion only collapses that vector into distinct knots and
    their multiplicities. A profile of two points is a straight line, fitted at degree one.

    Parameters:
    -----------
    axial, radial : np.ndarray
        The profile, in the units the file is written in
    degree : int
        Spline degree, 3 for the cubic every CAD package handles natively

    Returns:
    --------
    dict : control points, distinct knots, multiplicities, the scipy tck and its parameters

    '''

    axial = np.asarray(axial, dtype = float)
    radial = np.asarray(radial, dtype = float)

    (knotVector, coefficients, resolvedDegree), parameters = splprep(
        [axial, radial], s = 0, k = _usableDegree(axial.size, degree))

    numControlPoints = len(knotVector) - resolvedDegree - 1
    distinctKnots, multiplicities = _collapse(knotVector, resolvedDegree)

    return {
        'degree':           resolvedDegree,
        'controlAxial':     np.asarray(coefficients[0])[:numControlPoints],
        'controlRadial':    np.asarray(coefficients[1])[:numControlPoints],
        'knots':            distinctKnots,
        'multiplicities':   multiplicities,
        'tck':              (knotVector, coefficients, resolvedDegree),
        'parameters':       parameters}

def _averagedChordParameters(grid: np.ndarray, axis: int) -> np.ndarray:

    '''

    Chord-length parameters along one direction of a grid, averaged over the other.

    A tensor-product surface needs one knot vector per direction, shared by every row. Fitting
    each row on its own parameters would give each a different one, so the parameters are averaged
    first, which is the standard construction and keeps the fit close to arc length.

    '''

    ordered = np.moveaxis(grid, axis, 0)
    steps = np.linalg.norm(np.diff(ordered, axis = 0), axis = -1)
    steps = steps.reshape(steps.shape[0], -1)

    cumulative = np.concatenate([np.zeros((1, steps.shape[1])), np.cumsum(steps, axis = 0)])
    total = cumulative[-1]

    if np.any(total <= 0.0):
        raise ValueError('a row of the grid has zero length, so it cannot be parameterized')

    parameters = (cumulative / total).mean(axis = 1)

    if np.any(np.diff(parameters) <= 0.0):
        raise ValueError('averaged parameters are not strictly increasing')

    return parameters

def _interpolate(parameters: np.ndarray, values: np.ndarray, degree: int, closed: bool):

    '''

    Clamped interpolating spline through values that may close on themselves.

    A closed run of points is fitted with the seam tangent pinned at both ends to the tangent of a
    periodic fit through the same points. That gives the tangent continuity of a periodic spline
    with a clamped knot vector. At degree one there is no tangent to pin.

    '''

    if not closed or degree == 1:
        return make_interp_spline(parameters, values, k = degree)

    periodic = make_interp_spline(parameters, values, k = degree, bc_type = 'periodic')
    tangent = periodic(parameters[0], nu = 1)
    return make_interp_spline(parameters, values, k = degree,
                              bc_type = ([(1, tangent)], [(1, tangent)]))

def fitSweptSurface(grid: np.ndarray, sectionDegree: int = 3, sweepDegree: int = 3,
                    closedSweep: bool = False) -> dict:

    '''

    Tensor-product B-spline interpolating a structured grid of points.

    Axis 0 runs round the closed section and axis 1 along the sweep, which closes too for a ring.
    Interpolation is separable, so the surface is built in two passes: a curve through the points
    of every section, then a curve through those control points along the sweep. The result passes
    through every original point.

    Parameters:
    -----------
    grid : np.ndarray
        (m, n, 3) points, with grid[0] and grid[-1] coincident
    sectionDegree, sweepDegree : int
        Spline degree round the section and along the sweep. A direction with too few points for
        the degree asked is fitted at degree one.
    closedSweep : bool
        Whether grid[:, 0] and grid[:, -1] coincide too, which makes the surface a ring

    Returns:
    --------
    dict : the control net, and the degree, knots and multiplicities of each direction

    '''

    grid = np.asarray(grid, dtype = float)

    if grid.ndim != 3 or grid.shape[2] != 3:
        raise ValueError(f'expected an (m, n, 3) grid of points, got {grid.shape}')
    if min(grid.shape[0], grid.shape[1]) < 2:
        raise ValueError(f'a surface needs two points in each direction, and the grid is '
                         f'{grid.shape[0]} by {grid.shape[1]}')

    # Closed directions close to rounding already; the fit needs them to close exactly
    grid = grid.copy()
    grid[-1] = grid[0]
    if closedSweep:
        grid[:, -1] = grid[:, 0]
    grid = _dropRepeatedPoints(_dropRepeatedPoints(grid, axis = 0), axis = 1)

    aroundDegree = _usableDegree(grid.shape[0], sectionDegree)
    alongDegree = _usableDegree(grid.shape[1], sweepDegree)
    aroundParameters = _averagedChordParameters(grid, axis = 0)
    alongParameters = _averagedChordParameters(grid, axis = 1)

    # -- Pass one: round each section -- #
    sections = [_interpolate(aroundParameters, grid[:, j, :], aroundDegree, closed = True)
                for j in range(grid.shape[1])]
    aroundKnots = sections[0].t
    intermediate = np.stack([section.c for section in sections], axis = 1)

    # -- Pass two: along the sweep, through the control points pass one produced -- #
    rows = [_interpolate(alongParameters, intermediate[i], alongDegree, closed = closedSweep)
            for i in range(intermediate.shape[0])]
    alongKnots = rows[0].t
    net = np.stack([row.c for row in rows], axis = 0)

    aroundDistinct, aroundMultiplicities = _collapse(aroundKnots, aroundDegree)
    alongDistinct, alongMultiplicities = _collapse(alongKnots, alongDegree)

    return {
        'aroundDegree':           aroundDegree,
        'alongDegree':            alongDegree,
        'net':                    net,
        'aroundKnots':            aroundDistinct,
        'aroundMultiplicities':   aroundMultiplicities,
        'alongKnots':             alongDistinct,
        'alongMultiplicities':    alongMultiplicities,
        'aroundKnotVector':       aroundKnots,
        'alongKnotVector':        alongKnots,
        'aroundParameters':       aroundParameters,
        'alongParameters':        alongParameters,
        'closedSweep':            closedSweep}

def gridCloses(grid: np.ndarray, axis: int, tolerance: float = closureTolerance) -> bool:

    '''Whether a grid's last row along an axis returns to its first, to within a tolerance [m].'''

    grid = np.asarray(grid, dtype = float)
    first, last = np.take(grid, 0, axis = axis), np.take(grid, -1, axis = axis)
    return bool(np.abs(first - last).max() < tolerance)

#----------------------------------------------------------------------#
# -- Topology -- #
#----------------------------------------------------------------------#

def _bsplineCurve(step: StepFile, points, degree: int, knots, multiplicities) -> str:

    references = ','.join(step.add(f"CARTESIAN_POINT('',{_point(point)})") for point in points)
    return step.add(f"B_SPLINE_CURVE_WITH_KNOTS('',{degree},({references}),.UNSPECIFIED.,.F.,.F.,"
                    f'{_integers(multiplicities)},{_reals(knots)},.UNSPECIFIED.)')

def _vertex(step: StepFile, point) -> str:

    cartesian = step.add(f"CARTESIAN_POINT('',{_point(point)})")
    return step.add(f"VERTEX_POINT('',{cartesian})")

def _edge(step: StepFile, startVertex: str, endVertex: str, curve: str) -> str:

    return step.add(f"EDGE_CURVE('',{startVertex},{endVertex},{curve},.T.)")

def _face(step: StepFile, surface: str, loop: list) -> str:

    '''

    A face with the same sense as its surface, bounded by one loop.

    Parameters:
    -----------
    surface : str
        The surface entity
    loop : list
        (edge, forward) pairs, in counterclockwise order in the surface's (u, v) parameters

    '''

    oriented = [step.add(f"ORIENTED_EDGE('',*,*,{edge},{'.T.' if forward else '.F.'})")
                for edge, forward in loop]
    edgeLoop = step.add(f"EDGE_LOOP('',({','.join(oriented)}))")
    bound = step.add(f"FACE_OUTER_BOUND('',{edgeLoop},.T.)")
    return step.add(f"ADVANCED_FACE('',({bound}),{surface},.T.)")

def _tubeFace(step: StepFile, surface: str, seamCurve: str, startCurve: str, endCurve: str,
              startVertex: str, endVertex: str) -> str:

    '''

    Close a surface that closes in u and is open in v into a face.

    The boundary is the seam at u = 0, walked twice in opposite directions, and a closed curve at
    each end of it. Counterclockwise in (u, v): the start curve along v = 0, up the seam at u = 1,
    back along the end curve at v = 1 and down the seam at u = 0. A full revolution and a swept
    tube share this topology.

    Parameters:
    -----------
    seamCurve : str
        The boundary curve at u = 0, running from v = 0 to v = 1
    startCurve, endCurve : str
        The closed boundary curves at v = 0 and v = 1, running with u
    startVertex, endVertex : str
        The seam's two ends, which are also the one vertex on each end curve

    '''

    seam = _edge(step, startVertex, endVertex, seamCurve)
    start = _edge(step, startVertex, startVertex, startCurve)
    end = _edge(step, endVertex, endVertex, endCurve)

    return _face(step, surface, [(start, True), (seam, True), (end, False), (seam, False)])

def _ringFace(step: StepFile, surface: str, aroundCurve: str, alongCurve: str, vertex: str) -> str:

    '''

    Close a surface that closes in both u and v into a face.

    The boundary is the two seams, each a closed curve walked twice in opposite directions, and
    they meet at one vertex. Counterclockwise in (u, v): along v = 0, up u = 1, back along v = 1 and
    down u = 0, the topology OpenCASCADE gives a torus.

    '''

    around = _edge(step, vertex, vertex, aroundCurve)
    along = _edge(step, vertex, vertex, alongCurve)

    return _face(step, surface, [(around, True), (along, True), (around, False), (along, False)])

def _surfaceModel(step: StepFile, faces: list, closed: bool) -> str:

    shell = step.add(f"{'CLOSED_SHELL' if closed else 'OPEN_SHELL'}('',({','.join(faces)}))")
    return step.add(f"SHELL_BASED_SURFACE_MODEL('',({shell}))")

#----------------------------------------------------------------------#
# -- Revolved geometry -- #
#----------------------------------------------------------------------#

def _revolutionAxis(step: StepFile) -> str:

    origin = step.add(f"CARTESIAN_POINT('',{_point((0.0, 0.0, 0.0))})")
    direction = step.add(f"DIRECTION('',{_point((1.0, 0.0, 0.0))})")
    return step.add(f"AXIS1_PLACEMENT('',{origin},{direction})")

def _axialCircle(step: StepFile, axial: float, radius: float) -> str:

    '''

    A circle about the X axis that starts at its point in the XZ plane and runs as the revolution's
    angle does, so it can bound a revolved face along a line of constant profile parameter.

    '''

    center = step.add(f"CARTESIAN_POINT('',{_point((axial, 0.0, 0.0))})")
    normal = step.add(f"DIRECTION('',{_point((1.0, 0.0, 0.0))})")
    reference = step.add(f"DIRECTION('',{_point((0.0, 0.0, 1.0))})")
    placement = step.add(f"AXIS2_PLACEMENT_3D('',{center},{normal},{reference})")
    return step.add(f"CIRCLE('',{placement},{_real(radius)})")

def _profileCurve(step: StepFile, fit: dict) -> str:

    points = [(a, 0.0, r) for a, r in zip(fit['controlAxial'], fit['controlRadial'])]
    return _bsplineCurve(step, points, fit['degree'], fit['knots'], fit['multiplicities'])

def _checkProfile(axial: np.ndarray, radial: np.ndarray) -> None:

    if axial.size != radial.size:
        raise ValueError('axial and radial profiles must be the same length')
    if axial.size < 2:
        raise ValueError(f'a profile needs at least two points, and this one has {axial.size}')
    if np.any(radial <= 0.0):
        raise ValueError('the profile reaches or crosses the revolution axis, which closes the '
                         'surface to a point and needs a degenerate seam this writer does not emit')

def writeRevolvedContour(path: str, axial: np.ndarray, radial: np.ndarray,
                         name: str = 'nozzleWall', scale: float = 1e3, degree: int = 3) -> dict:

    '''

    Write one revolved profile as a STEP surface model.

    The profile lies in the XZ plane, radial along Z, and is revolved about the X axis.

    Parameters:
    -----------
    path : str
        Destination .step file
    axial, radial : np.ndarray
        The 2D profile [m], axial along the file's X axis
    name : str
        Product name carried in the file, which is what a CAD tree shows
    scale : float
        Factor onto the file's unit, 1e3 for a meter-based profile written in millimeters
    degree : int
        Spline degree

    Returns:
    --------
    dict : the fitted spline and the entity count

    Raises:
    -------
    ValueError : if the profile is too short to fit, or reaches the revolution axis

    '''

    axial = np.asarray(axial, dtype = float)
    radial = np.asarray(radial, dtype = float)
    _checkProfile(axial, radial)

    fit = fitProfileSpline(axial * scale, radial * scale, degree)

    step = StepFile(name)
    context, worldFrame = _writeUnitsAndFrame(step)

    profile = _profileCurve(step, fit)
    surface = step.add(f"SURFACE_OF_REVOLUTION('',{profile},{_revolutionAxis(step)})")

    # A clamped B-spline starts and ends on its first and last control points, so these are the
    # profile's own end points rather than a separate evaluation
    start = (float(fit['controlAxial'][0]), float(fit['controlRadial'][0]))
    end = (float(fit['controlAxial'][-1]), float(fit['controlRadial'][-1]))

    face = _tubeFace(step, surface, profile, _axialCircle(step, *start), _axialCircle(step, *end),
                     _vertex(step, (start[0], 0.0, start[1])),
                     _vertex(step, (end[0], 0.0, end[1])))

    _writeProduct(step, name, 'MANIFOLD_SURFACE_SHAPE_REPRESENTATION',
                  _surfaceModel(step, [face], closed = False), worldFrame, context)
    step.write(path)

    return {'entities': len(step.lines), 'controlPoints': len(fit['controlAxial']), **fit}

def signedArea(axial: np.ndarray, radial: np.ndarray) -> float:

    '''

    Signed area a closed polygon encloses in the (axial, radial) plane, positive counterclockwise.

    '''

    axial = np.asarray(axial, dtype = float)
    radial = np.asarray(radial, dtype = float)
    return 0.5 * float(np.sum(axial * np.roll(radial, -1) - np.roll(axial, -1) * radial))

def writeRevolvedSolid(path: str, pieces: list, name: str = 'revolvedSolid', scale: float = 1e3,
                       degree: int = 3, joinTolerance: float = 1e-9) -> dict:

    '''

    Write the solid a closed meridional outline sweeps about the axis.

    The outline is a chain of profiles, each running on from where the last one ends and the last
    ending where the first starts. A profile of two points is a straight edge, fitted at degree
    one; a longer one is an interpolating spline. Each sweeps into one face, a surface of
    revolution, and each corner sweeps into the circle two faces share, so the faces close into
    one shell with no healing. The outline is turned clockwise in the (axial, radial) plane if it
    is not already, which points every face out of the material.

    Parameters:
    -----------
    path : str
        Destination .step file
    pieces : list
        (axial, radial) pairs of arrays [m], axial along the file's X axis
    name : str
        Product name carried in the file
    scale : float
        Factor onto the file's unit
    degree : int
        Spline degree of the curved pieces
    joinTolerance : float
        How far apart two pieces may end and start [m]

    Returns:
    --------
    dict : the fitted pieces in the order written, and the entity count

    Raises:
    -------
    ValueError : if the pieces do not chain into a closed outline, or reach the axis

    '''

    pieces = [(np.asarray(a, dtype = float), np.asarray(r, dtype = float)) for a, r in pieces]
    if len(pieces) < 2:
        raise ValueError('a closed outline needs at least two pieces')

    for (axial, radial) in pieces:
        _checkProfile(axial, radial)

    for k, (axial, radial) in enumerate(pieces):
        nextAxial, nextRadial = pieces[(k + 1) % len(pieces)]
        gap = np.hypot(axial[-1] - nextAxial[0], radial[-1] - nextRadial[0])
        if gap > joinTolerance:
            raise ValueError(f'piece {k} ends {gap:.3e} m from where piece '
                             f'{(k + 1) % len(pieces)} starts, so the outline does not close')

    # The joins are shared exactly, so each corner is one point however the pieces were sampled
    pieces = [(axial.copy(), radial.copy()) for axial, radial in pieces]
    for k, (axial, radial) in enumerate(pieces):
        nextAxial, nextRadial = pieces[(k + 1) % len(pieces)]
        nextAxial[0], nextRadial[0] = axial[-1], radial[-1]

    outlineAxial = np.concatenate([axial[:-1] for axial, _ in pieces])
    outlineRadial = np.concatenate([radial[:-1] for _, radial in pieces])
    if signedArea(outlineAxial, outlineRadial) > 0.0:
        pieces = [(axial[::-1], radial[::-1]) for axial, radial in reversed(pieces)]

    fits = [fitProfileSpline(axial * scale, radial * scale, degree) for axial, radial in pieces]

    step = StepFile(name)
    context, worldFrame = _writeUnitsAndFrame(step)
    axis = _revolutionAxis(step)

    # -- Corners, each a vertex in the XZ plane on the circle it sweeps -- #
    corners = [(float(fit['controlAxial'][0]), float(fit['controlRadial'][0])) for fit in fits]
    vertices = [_vertex(step, (a, 0.0, r)) for a, r in corners]
    circles = [_edge(step, vertex, vertex, _axialCircle(step, a, r))
               for vertex, (a, r) in zip(vertices, corners)]

    # -- One face per piece: its start circle, its seam, its end circle and the seam back -- #
    faces = []
    for k, fit in enumerate(fits):
        following = (k + 1) % len(fits)
        profile = _profileCurve(step, fit)
        surface = step.add(f"SURFACE_OF_REVOLUTION('',{profile},{axis})")
        seam = _edge(step, vertices[k], vertices[following], profile)
        faces.append(_face(step, surface, [(circles[k], True), (seam, True),
                                           (circles[following], False), (seam, False)]))

    shell = step.add(f"CLOSED_SHELL('',({','.join(faces)}))")
    solid = step.add(f"MANIFOLD_SOLID_BREP('{name}',{shell})")

    _writeProduct(step, name, 'ADVANCED_BREP_SHAPE_REPRESENTATION', solid, worldFrame, context)
    step.write(path)

    return {'entities': len(step.lines), 'pieces': fits}

#----------------------------------------------------------------------#
# -- Swept geometry -- #
#----------------------------------------------------------------------#

def writeSweptSurface(path: str, grid: np.ndarray, name: str = 'component', scale: float = 1e3,
                      sectionDegree: int = 3, sweepDegree: int = 3) -> dict:

    '''

    Write one swept body as a STEP B-spline surface.

    The grid is taken in the frame the caller hands over. Axis 0 must run round the closed
    section; axis 1 runs along the sweep and closes too for a ring, which the grid itself shows.

    Parameters:
    -----------
    path : str
        Destination .step file
    grid : np.ndarray
        (m, n, 3) points [m], closed along axis 0
    name : str
        Product name carried in the file
    scale : float
        Factor onto the file's unit, 1e3 for meters written as millimeters
    sectionDegree, sweepDegree : int
        Spline degree round the section and along the sweep. A section drawn with corners is
        fitted at degree one, which reproduces it exactly.

    Returns:
    --------
    dict : the fit, plus the entity count

    Raises:
    -------
    ValueError : if the grid does not close along axis 0

    '''

    grid = np.asarray(grid, dtype = float)
    if not gridCloses(grid, axis = 0):
        raise ValueError('the grid does not close along axis 0, so it is not a swept section')
    closedSweep = gridCloses(grid, axis = 1)

    fit = fitSweptSurface(grid * scale, sectionDegree, sweepDegree, closedSweep)
    net = fit['net']

    step = StepFile(name)
    context, worldFrame = _writeUnitsAndFrame(step)

    # -- The control net, indexed [u][v] as the surface entity expects -- #
    rows = ','.join('(' + ','.join(step.add(f"CARTESIAN_POINT('',{_point(net[i, j])})")
                                   for j in range(net.shape[1])) + ')'
                    for i in range(net.shape[0]))
    surface = step.add(
        f"B_SPLINE_SURFACE_WITH_KNOTS('',{fit['aroundDegree']},{fit['alongDegree']},({rows}),"
        f".UNSPECIFIED.,.T.,{'.T.' if closedSweep else '.F.'},.F.,"
        f"{_integers(fit['aroundMultiplicities'])},{_integers(fit['alongMultiplicities'])},"
        f"{_reals(fit['aroundKnots'])},{_reals(fit['alongKnots'])},.UNSPECIFIED.)")

    # -- The boundary isocurves, whose control points are edges of the net -- #
    # A clamped tensor-product surface carries its boundary curves on its boundary control rows,
    # so these are read off the net rather than fitted again.
    def aroundCurve(column: int) -> str:
        return _bsplineCurve(step, net[:, column], fit['aroundDegree'], fit['aroundKnots'],
                             fit['aroundMultiplicities'])

    alongCurve = _bsplineCurve(step, net[0, :], fit['alongDegree'], fit['alongKnots'],
                               fit['alongMultiplicities'])

    if closedSweep:
        face = _ringFace(step, surface, aroundCurve(0), alongCurve, _vertex(step, net[0, 0]))
    else:
        face = _tubeFace(step, surface, alongCurve, aroundCurve(0), aroundCurve(-1),
                         _vertex(step, net[0, 0]), _vertex(step, net[0, -1]))

    _writeProduct(step, name, 'MANIFOLD_SURFACE_SHAPE_REPRESENTATION',
                  _surfaceModel(step, [face], closed = closedSweep), worldFrame, context)
    step.write(path)

    return {'entities': len(step.lines), 'controlPoints': net.shape[0] * net.shape[1], **fit}
