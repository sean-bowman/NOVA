
# -- NOVA: Geometry Route Trial, B-rep Against Mesh -- #

'''

The measurement that chooses the geometry route for one fused, CAD-ready nozzle part.

NOVA builds each body of a cooled nozzle as its own surface: the hot wall and shell as revolved
profiles, the channels and volutes as swept grids. Joining them into one part needs booleans,
and two libraries are credible for them:

    brep    OpenCASCADE through OCP (cadquery-ocp-novtk). Exact surfaces in, exact surfaces
            out: the fused part writes as STEP, and STL or 3MF come from tessellating it.
    mesh    manifold3d. Every body is tessellated first, and the booleans run on closed
            triangle meshes. The output is a mesh only.

Both routes build the same bodies from the same cached run and are held to the same checks.
The bodies, in millimeters, with the nozzle axis on Z:

    jacket      The region between the hot wall and the shell, revolved, with a land at each
                volute end that carries the channels' climb into the volute. The lands are this
                trial's stand-in for the interface bodies S1 and S3 design; each is the
                revolved rectangle from the hot wall up to 2 mm inside the volute passage.
    channels    Each channel grid as a capped tube, patterned around the axis.
    volutes     Each scroll ring and its shell as closed rings, from NOVA's section grids.
    turnaround  The ring of a multi-pass jacket as a torus, with its wall.

The fused part is the union of the material bodies (jacket, volute shells, turnaround wall)
less the union of the passages (channels, volute bores, turnaround bore).

Checks, the same for both routes:

    bodies          Each body is closed, and its volume matches an independent reference: Pappus
                    for the revolved jacket, the integral of section area along the swept path
                    for a channel, and of section area times centroid radius about the axis for
                    a volute ring, whose sections lie in meridional planes. The torus is closed
                    form.
    validity        BRepCheck_Analyzer on the B-rep result; Manifold's status on the mesh.
    passages        The passages, united on their own, fall into connected networks. A complete
                    coolant circuit is one network.
    containment     The volume of passage lying outside every material body, which is zero
                    when every passage runs inside metal.
    print mesh      The STL each route writes, read back: the volume it encloses against the
                    solid's, and every edge shared by exactly two facets.
    cost            Kernel import time, body build time, boolean time, peak memory, output size.

A closed surface enters the B-rep kernel as few faces as sewing allows: a tube as one face that
closes on its own seam, a ring as two halves round the axis. `--split-seams` splits every closed
direction instead, the variant in which the boolean misses the shipped engine's channel
breakthroughs, and writes to `routeTrial/splitSeams/`.

The B-rep route takes the channel and volute surfaces from `stepExport.fitLoftSurface`, the fit
NOVA's STEP writer uses, so the trial exercises the surfaces S1 would feed a kernel. The mesh
route tessellates the same fitted surfaces to a chord tolerance, so both routes describe the
same geometry to within that tolerance.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**A measurement of two libraries, not a physical model.** The body volumes are checked against
closed-form references computed from NOVA's grids without either kernel; the fused volumes of
the two routes agree with each other, which is a cross-check between two tools rather than a
validation, since no closed form exists for the fused part. Results are recorded in
`docs/reports/geometryRouteTrial_2026-12-13.md`.

The B-rep route meshes its STL from the part read back through the STEP reader, because the
part as the boolean leaves it meshes wrong; `--tessellation-study` meshes each part five ways
to show it.

Run with an interpreter that has both kernels and NOVA:

    python experimental/geometryRouteTrial.py                     # both engines and routes, the study
    python experimental/geometryRouteTrial.py --split-seams
    python experimental/geometryRouteTrial.py --tessellation-study --engine novaSinglePass --deflection 0.01

It reads the cached runs `featureShowcase/buildCoolingShowcase.py` writes to
`featureShowcase/coolingRuns/` and writes its outputs to `experimental/routeTrial/`.

Author: Sean Bowman

'''

import argparse
import json
import math
import os
import pickle
import subprocess
import sys
import time
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import BSpline, CubicSpline, make_interp_spline, splev, splprep
from scipy.optimize import brentq

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
sys.path.insert(0, here)
sys.path.insert(0, os.path.join(root, 'src'))

from stepExport import fitLoftSurface  # noqa: E402

outputFolder = os.path.join(here, 'routeTrial')
runFolder = os.path.join(root, 'featureShowcase', 'coolingRuns')
trialEngines = ('novaSinglePass', 'NOVANozzle')
trialRoutes = ('mesh', 'brep')
chordTolerance = 0.01       # [mm], mesh route tessellation and B-rep STL deflection
landReach = 2.0             # [mm], how far a land reaches into its volute's bore
landMargin = 2.0            # [mm], axial clearance past the last channel point
trialCpus = list(range(10)) # logical processors the kernels may use
splitSeams = False          # B-rep surfaces enter as halves round every closed direction

#----------------------------------------------------------------------#
# -- Bodies -- #
#----------------------------------------------------------------------#

@dataclass
class Profile:

    '''

    A closed meridional outline revolved about the axis.

    Each piece is ('spline', tck, u0, u1), part of a planar spline in (r, z) [mm], or
    ('line', start, end). Consecutive pieces share their end points exactly.

    '''

    name: str
    role: str
    pieces: list

@dataclass
class Tube:

    '''A swept tube with planar end sections, closed on grid axis 0, patterned about the axis.'''

    name: str
    role: str
    grid: np.ndarray            # (m, n, 3) [mm]
    copies: int

@dataclass
class Ring:

    '''A swept ring, closed on both grid axes: axis 0 round the section, axis 1 round the axis.'''

    name: str
    role: str
    grid: np.ndarray            # (m, n, 3) [mm]

@dataclass
class Torus:

    '''A torus of circular section about the nozzle axis.'''

    name: str
    role: str
    axial: float                # [mm]
    ringRadius: float           # [mm]
    sectionRadius: float        # [mm]

def toFrame(x, y, z) -> np.ndarray:

    '''NOVA's (axial, y, z) [m] to the trial frame (y, z, axial) [mm], a cyclic, handed swap.'''

    return np.stack([np.asarray(y), np.asarray(z), np.asarray(x)], axis = -1) * 1e3

def fitPlanarSpline(r: np.ndarray, z: np.ndarray) -> tuple:

    '''Interpolating cubic through a meridional curve, the fit `stepExport` writes.'''

    tck, _ = splprep([np.asarray(r, dtype = float), np.asarray(z, dtype = float)], s = 0, k = 3)
    return tck

def splinePoint(tck: tuple, u: float) -> np.ndarray:

    r, z = splev(u, tck)
    return np.array([float(r), float(z)])

def parameterAtAxial(tck: tuple, axial: float) -> float:

    '''The parameter where a spline running along the axis reaches an axial station.'''

    return brentq(lambda u: float(splev(u, tck)[1]) - axial, 0.0, 1.0, xtol = 1e-14)

def jacketProfile(nozzle, volutes: list) -> Profile:

    '''

    The jacket outline: the hot wall, the shell and a land under each volute.

    A land is the revolved rectangle from the hot wall to a radius inside its volute's bore,
    spanning axially from the shell's end forward to the hot wall's start at the injector, or
    aft to just past the channels' last point. It carries the channels' climb from the jacket
    into the volute, which no NOVA body encloses, so that every passage runs inside metal.

    '''

    wallTck = fitPlanarSpline(nozzle.rNozzleWall * 1e3, nozzle.xNozzleWall * 1e3)
    shellTck = fitPlanarSpline(nozzle.rNozzleShell * 1e3, nozzle.xNozzleShell * 1e3)

    shellStart, shellEnd = splinePoint(shellTck, 0.0), splinePoint(shellTck, 1.0)
    channelAxial = np.asarray(nozzle.xChannel) * 1e3
    wallFront, wallBack = float(nozzle.xNozzleWall[0] * 1e3), float(nozzle.xNozzleWall[-1] * 1e3)

    forwardLand = aftLand = None
    for volute in volutes:
        bore = volute.voluteScrollRadius * 1e3 + landReach
        centroid = float(np.mean(getattr(nozzle, volute.gridName)[0])) * 1e3
        if centroid < shellStart[1]:
            forwardLand = (wallFront, bore)
        else:
            aftLand = (min(channelAxial.max() + landMargin, wallBack), bore)

    # Forward end of the hot wall: the land's front face, else the shell's start
    frontAxial = forwardLand[0] if forwardLand else float(splinePoint(
        wallTck, parameterAtAxial(wallTck, shellStart[1]))[1])
    backAxial = aftLand[0] if aftLand else wallBack
    uFront = 0.0 if frontAxial <= wallFront else parameterAtAxial(wallTck, frontAxial)
    uBack = 1.0 if backAxial >= wallBack else parameterAtAxial(wallTck, backAxial)
    wallStart, wallStop = splinePoint(wallTck, uFront), splinePoint(wallTck, uBack)

    pieces = [('spline', wallTck, uFront, uBack)]

    if aftLand:
        top = aftLand[1]
        pieces += [('line', wallStop, np.array([top, wallStop[1]])),
                   ('line', np.array([top, wallStop[1]]), np.array([top, shellEnd[1]])),
                   ('line', np.array([top, shellEnd[1]]), shellEnd)]
    else:
        pieces.append(('line', wallStop, shellEnd))

    pieces.append(('spline', shellTck, 1.0, 0.0))

    if forwardLand:
        top = forwardLand[1]
        pieces += [('line', shellStart, np.array([top, shellStart[1]])),
                   ('line', np.array([top, shellStart[1]]), np.array([top, wallStart[1]])),
                   ('line', np.array([top, wallStart[1]]), wallStart)]
    else:
        pieces.append(('line', shellStart, wallStart))

    return Profile('jacket', 'material', pieces)

class _VoluteRef:

    '''Which grid arrays and scroll radius belong to one volute.'''

    def __init__(self, nozzle, side: str):

        self.side = side
        self.gridName = f'x{side}Volute'
        self.voluteScrollRadius = getattr(nozzle, f'{side.lower()}Volute').voluteScrollRadius

def extractBodies(nozzle) -> list:

    '''Every body of a finished nozzle, in the trial frame, kernel-neutral.'''

    volutes = [_VoluteRef(nozzle, side) for side in ('Inlet', 'Outlet')
               if getattr(nozzle, f'{side.lower()}Volute', None) is not None]

    bodies = [jacketProfile(nozzle, volutes)]

    # Channels: NOVA holds one channel of each family; the rest are the same body turned
    circuit = getattr(nozzle, 'coolantCircuitSolution', None)
    upCount = circuit.up.channelCount if circuit is not None else int(nozzle.nChannel)
    bodies.append(Tube('channel', 'passage',
                       toFrame(nozzle.xChannel, nozzle.yChannel, nozzle.zChannel), upCount))
    if getattr(nozzle, 'xChannelDown', None) is not None:
        bodies.append(Tube('channelDown', 'passage',
                           toFrame(nozzle.xChannelDown, nozzle.yChannelDown, nozzle.zChannelDown),
                           circuit.down.channelCount))

    # Volutes: NOVA's grids run (section, point); the ring fit wants (point, section)
    for volute in volutes:
        side = volute.side
        bore = toFrame(*(getattr(nozzle, f'{c}{side}Volute') for c in 'xyz')).transpose(1, 0, 2)
        shell = toFrame(*(getattr(nozzle, f'{c}{side}VoluteShell') for c in 'xyz')).transpose(1, 0, 2)
        bodies.append(Ring(f'{side.lower()}VoluteBore', 'passage', bore))
        bodies.append(Ring(f'{side.lower()}VoluteShell', 'material', shell))

    turnaround = getattr(circuit, 'turnaround', None) if circuit is not None else None
    if turnaround is not None:
        axial, ring = turnaround.axialPosition * 1e3, turnaround.ringRadius * 1e3
        bore = turnaround.sectionRadius * 1e3
        bodies.append(Torus('turnaroundBore', 'passage', axial, ring, bore))
        bodies.append(Torus('turnaroundWall', 'material', axial, ring,
                            bore + turnaround.wallThickness * 1e3))

    return bodies

#----------------------------------------------------------------------#
# -- Surface fits -- #
#----------------------------------------------------------------------#

def fitRingSurface(grid: np.ndarray, degree: int = 3) -> dict:

    '''

    Tensor-product B-spline interpolating a grid closed in both directions.

    `stepExport.fitLoftSurface` pins the seam tangent of the closed direction from a periodic fit
    and fits the open direction clamped. A ring closes both ways, so this applies the same pin to
    the second pass as well: clamped knot vectors throughout, tangent-continuous at both seams.
    The output has the keys `fitLoftSurface` returns.

    '''

    grid = np.asarray(grid, dtype = float).copy()
    grid[-1] = grid[0]
    grid[:, -1] = grid[:, 0]

    def chordParameters(points: np.ndarray, axis: int) -> np.ndarray:

        ordered = np.moveaxis(points, axis, 0)
        steps = np.linalg.norm(np.diff(ordered, axis = 0), axis = -1).reshape(ordered.shape[0] - 1, -1)
        cumulative = np.vstack([np.zeros((1, steps.shape[1])), np.cumsum(steps, axis = 0)])
        return (cumulative / cumulative[-1]).mean(axis = 1)

    def pinnedFit(parameters: np.ndarray, values: np.ndarray):

        periodic = make_interp_spline(parameters, values, k = degree, bc_type = 'periodic')
        tangent = periodic(parameters[0], nu = 1)
        return make_interp_spline(parameters, values, k = degree,
                                  bc_type = ([(1, tangent)], [(1, tangent)]))

    aroundParameters = chordParameters(grid, 0)
    alongParameters = chordParameters(grid, 1)

    intermediate = np.stack([pinnedFit(aroundParameters, grid[:, j]).c
                             for j in range(grid.shape[1])], axis = 1)
    aroundKnots = pinnedFit(aroundParameters, grid[:, 0]).t

    rows = [pinnedFit(alongParameters, intermediate[i]) for i in range(intermediate.shape[0])]
    net = np.stack([row.c for row in rows], axis = 0)
    alongKnots = rows[0].t

    aroundDistinct, aroundMultiplicities = np.unique(np.round(aroundKnots, 12), return_counts = True)
    alongDistinct, alongMultiplicities = np.unique(np.round(alongKnots, 12), return_counts = True)

    return {'degree': degree, 'net': net,
            'aroundKnots': aroundDistinct, 'aroundMultiplicities': aroundMultiplicities,
            'alongKnots': alongDistinct, 'alongMultiplicities': alongMultiplicities,
            'aroundKnotVector': aroundKnots, 'alongKnotVector': alongKnots}

def fitBody(body) -> dict:

    '''The fitted surface of a swept body.'''

    if isinstance(body, Ring):
        return fitRingSurface(body.grid)
    return fitLoftSurface(body.grid)

def evaluateSurface(fit: dict, aroundParameters: np.ndarray, alongParameters: np.ndarray) -> np.ndarray:

    '''Points of a fitted tensor-product surface on a parameter grid, (len(u), len(v), 3).'''

    degree = fit['degree']
    aroundBasis = BSpline.design_matrix(aroundParameters, fit['aroundKnotVector'], degree).toarray()
    alongBasis = BSpline.design_matrix(alongParameters, fit['alongKnotVector'], degree).toarray()
    return np.stack([aroundBasis @ fit['net'][..., d] @ alongBasis.T for d in range(3)], axis = -1)

#----------------------------------------------------------------------#
# -- Independent references -- #
#----------------------------------------------------------------------#

def sampleProfile(profile: Profile, perSpline: int = 20001) -> np.ndarray:

    '''The closed outline as dense (r, z) points, each piece's end point dropped.'''

    points = []
    for piece in profile.pieces:
        if piece[0] == 'spline':
            _, tck, u0, u1 = piece
            r, z = splev(np.linspace(u0, u1, perSpline), tck)
            points.append(np.column_stack([r, z])[:-1])
        else:
            points.append(np.asarray(piece[1])[None, :])
    return np.vstack(points)

def revolvedVolume(outline: np.ndarray) -> float:

    '''Pappus: V = 2 pi times the first moment of the outline's area about the axis [mm^3].'''

    r, z = outline[:, 0], outline[:, 1]
    rNext, zNext = np.roll(r, -1), np.roll(z, -1)
    cross = r * zNext - rNext * z
    return float(abs(2.0 * np.pi * np.sum((r + rNext) * cross) / 6.0))

def sectionCurves(grid: np.ndarray, numDense: int = 4001) -> tuple:

    '''

    Each section on grid axis 1 as a dense closed curve, with its plane's normal and its radius.

    The section is the periodic cubic through its points, the same curve the surface fits use
    round a section, sampled densely enough that polygon integrals on it converge.

    '''

    sections = np.moveaxis(np.asarray(grid, dtype = float), 1, 0)     # (station, point, 3)
    dense, normals, radii = [], [], []
    for section in sections:
        closed = section.copy()
        closed[-1] = closed[0]
        steps = np.linalg.norm(np.diff(closed, axis = 0), axis = 1)
        parameters = np.concatenate([[0.0], np.cumsum(steps)]) / steps.sum()
        curve = make_interp_spline(parameters, closed, k = 3, bc_type = 'periodic')
        points = curve(np.linspace(0.0, 1.0, numDense)[:-1])
        center = points.mean(axis = 0)
        dense.append(points)
        normals.append(np.linalg.svd(points - center, full_matrices = False)[2][-1])
        radii.append(float(np.linalg.norm(points - center, axis = 1).max()))
    return np.array(dense), np.array(normals), np.array(radii)

def planarAreaAndCentroid(points: np.ndarray, normal: np.ndarray) -> tuple:

    '''Area and centroid of a closed planar curve, by the shoelace formula in its own plane.'''

    first = np.cross(normal, [1.0, 0.0, 0.0] if abs(normal[0]) < 0.9 else [0.0, 1.0, 0.0])
    first /= np.linalg.norm(first)
    second = np.cross(normal, first)
    origin = points.mean(axis = 0)
    u, v = (points - origin) @ first, (points - origin) @ second
    uNext, vNext = np.roll(u, -1), np.roll(v, -1)
    cross = u * vNext - uNext * v
    area = 0.5 * cross.sum()
    centroid = origin + (np.sum((u + uNext) * cross) * first + np.sum((v + vNext) * cross) * second) / (6.0 * area)
    return abs(area), centroid

def tubeVolume(grid: np.ndarray) -> float:

    '''

    Volume of a tube of planar sections: V = integral of A (n . dc/ds) ds.

    A section of area A whose centroid moves by dc sweeps A (n . dc), with n the section's
    normal, which is exact for planar sections that do not overlap their neighbors. The
    integrand is interpolated as a cubic in the centroid's arc length.

    '''

    dense, normals, _ = sectionCurves(grid)
    properties = [planarAreaAndCentroid(points, normal) for points, normal in zip(dense, normals)]
    areas = np.array([area for area, _ in properties])
    centroids = np.array([centroid for _, centroid in properties])

    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(centroids, axis = 0), axis = 1))])
    tangent = CubicSpline(arc, centroids)(arc, 1)
    tangent /= np.linalg.norm(tangent, axis = 1)[:, None]
    normals = normals * np.sign(np.sum(normals * tangent, axis = 1))[:, None]

    integrand = areas * np.sum(normals * tangent, axis = 1)
    return float(CubicSpline(arc, integrand).integrate(arc[0], arc[-1]))

def ringVolume(grid: np.ndarray) -> float:

    '''

    Volume of a ring whose sections lie in meridional planes: V = integral of M dtheta.

    In cylindrical coordinates a meridional section contributes the first moment of its area
    about the axis, M = integral of r dA, per unit angle. The integrand is periodic in the
    angle, so a periodic cubic integrates it.

    '''

    dense, normals, _ = sectionCurves(grid[:, :-1])
    centers = dense.mean(axis = 1)
    azimuthal = np.column_stack([-centers[:, 1], centers[:, 0], np.zeros(len(centers))])
    azimuthal /= np.linalg.norm(azimuthal, axis = 1)[:, None]
    if np.abs(np.sum(normals * azimuthal, axis = 1)).min() < 1.0 - 1e-9:
        raise ValueError('ring sections do not lie in meridional planes')

    moments = np.array([revolvedVolume(np.column_stack([np.hypot(p[:, 0], p[:, 1]), p[:, 2]])) / (2.0 * np.pi)
                        for p in dense])

    angle = np.unwrap(np.arctan2(centers[:, 1], centers[:, 0]))
    angle = np.append(angle, angle[0] + np.sign(angle[-1] - angle[0]) * 2.0 * np.pi)
    moments = np.append(moments, moments[0])
    order = np.argsort(angle)
    spline = CubicSpline(angle[order], moments[order], bc_type = 'periodic')
    return float(abs(spline.integrate(angle[order][0], angle[order][-1])))

def referenceVolume(body) -> float:

    '''Volume of one copy of a body, computed without either kernel [mm^3].'''

    if isinstance(body, Profile):
        return revolvedVolume(sampleProfile(body))
    if isinstance(body, Tube):
        return tubeVolume(body.grid)
    if isinstance(body, Ring):
        return ringVolume(body.grid)
    return 2.0 * np.pi**2 * body.ringRadius * body.sectionRadius**2

#----------------------------------------------------------------------#
# -- Mesh route -- #
#----------------------------------------------------------------------#

def peakMemory() -> float:

    '''This process's peak working set so far [MB].'''

    import psutil

    return psutil.Process().memory_info().peak_wset / 2**20

def segmentsForRadius(radius: float, tolerance: float = chordTolerance) -> int:

    '''Polygon sides that hold a circle of this radius to the chord tolerance.'''

    return max(8, int(math.ceil(np.pi / math.acos(1.0 - tolerance / radius))))

def adaptiveParameters(rows: np.ndarray, parameters: np.ndarray, minimum: int,
                       tolerance: float = chordTolerance) -> np.ndarray:

    '''

    Parameters along a curve family spaced so no chord strays more than the tolerance.

    A chord of length ds on a curve of curvature k sags k ds^2 / 8, so the local spacing is
    sqrt(8 tol / k). Samples are placed uniformly in the count that spacing implies, taking the
    worst of the rows at each parameter.

    '''

    first = np.gradient(rows, parameters, axis = 1)
    second = np.gradient(first, parameters, axis = 1)
    speed = np.linalg.norm(first, axis = -1)
    curvature = np.linalg.norm(np.cross(first, second), axis = -1) / np.maximum(speed, 1e-30)**3
    density = (np.sqrt(curvature / (8.0 * tolerance)) * speed).max(axis = 0)
    count = np.concatenate([[0.0], np.cumsum(0.5 * (density[1:] + density[:-1]) * np.diff(parameters))])
    samples = max(minimum, int(math.ceil(count[-1])) + 1)
    return np.interp(np.linspace(0.0, count[-1], samples), count, parameters)

def gridTriangles(numAround: int, numAlong: int, wrapAlong: bool) -> np.ndarray:

    '''Triangles of a structured grid closed round axis 0, and round axis 1 when wrapped.'''

    i, j = np.meshgrid(np.arange(numAround), np.arange(numAlong if wrapAlong else numAlong - 1),
                       indexing = 'ij')
    i, j = i.ravel(), j.ravel()
    a = i * numAlong + j
    b = ((i + 1) % numAround) * numAlong + j
    c = ((i + 1) % numAround) * numAlong + (j + 1) % numAlong
    d = i * numAlong + (j + 1) % numAlong
    return np.vstack([np.column_stack([a, b, c]), np.column_stack([a, c, d])])

def sweptMesh(body, fit: dict) -> tuple:

    '''Vertices and triangles of a fitted tube or ring, tessellated to the chord tolerance.'''

    ring = isinstance(body, Ring)
    numAround = segmentsForRadius(sectionCurves(body.grid, 401)[2].max())
    around = np.linspace(0.0, 1.0, numAround + 1)[:-1]

    fine = np.linspace(0.0, 1.0, 4001)
    probeRows = evaluateSurface(fit, np.linspace(0.0, 1.0, 9)[:-1], fine)
    along = adaptiveParameters(probeRows, fine, 2 * body.grid.shape[1])
    if ring:
        along = along[:-1]

    points = evaluateSurface(fit, around, along)
    vertices = points.reshape(-1, 3)
    triangles = gridTriangles(numAround, len(along), wrapAlong = ring)

    if not ring:
        # Caps as fans about each end section's centroid; the winding runs each boundary edge
        # opposite to the side triangle that holds it
        numAlong = len(along)
        startCenter, endCenter = len(vertices), len(vertices) + 1
        vertices = np.vstack([vertices, points[:, 0].mean(axis = 0), points[:, -1].mean(axis = 0)])
        i = np.arange(numAround)
        nextI = (i + 1) % numAround
        startCap = np.column_stack([np.full(numAround, startCenter), nextI * numAlong, i * numAlong])
        endCap = np.column_stack([np.full(numAround, endCenter), i * numAlong + numAlong - 1,
                                  nextI * numAlong + numAlong - 1])
        triangles = np.vstack([triangles, startCap, endCap])

    return vertices, triangles

def runMesh(bodies: list, references: dict, folder: str, engine: str) -> dict:

    '''Build every body with manifold3d, fuse, check, and report costs.'''

    start = time.perf_counter()
    import manifold3d
    importTime = time.perf_counter() - start

    def toManifold(vertices: np.ndarray, triangles: np.ndarray):

        # Outward winding is what Manifold expects; a negative signed volume means inward
        corners = vertices[triangles]
        signedVolume = np.einsum('ij,ij->i', corners[:, 0], np.cross(corners[:, 1], corners[:, 2])).sum() / 6.0
        if signedVolume < 0.0:
            triangles = triangles[:, ::-1]
        mesh = manifold3d.Mesh64(vert_properties = np.ascontiguousarray(vertices, dtype = np.float64),
                                 tri_verts = np.ascontiguousarray(triangles, dtype = np.uint32))
        solid = manifold3d.Manifold(mesh)
        if solid.status() != manifold3d.Error.NoError:
            raise RuntimeError(f'mesh rejected: {solid.status()}')
        return solid

    start = time.perf_counter()
    built, bodyReport = {'material': [], 'passage': []}, []
    for body in bodies:

        bodyStart = time.perf_counter()
        if isinstance(body, Profile):
            outline = sampleProfileForMesh(body)
            section = manifold3d.CrossSection([outline])
            solid = manifold3d.Manifold.revolve(section, segmentsForRadius(outline[:, 0].max()))
            copies = [solid]
        elif isinstance(body, Torus):
            vertices, triangles = torusMesh(body)
            copies = [toManifold(vertices, triangles)]
        else:
            vertices, triangles = sweptMesh(body, fitBody(body))
            solid = toManifold(vertices, triangles)
            count = getattr(body, 'copies', 1)
            copies = [solid.rotate((0.0, 0.0, 360.0 * k / count)) for k in range(count)]

        built[body.role].extend(copies)
        bodyReport.append({'name': body.name, 'copies': len(copies), 'triangles': copies[0].num_tri(),
                           'volume': copies[0].volume(), 'reference': references[body.name],
                           'time': time.perf_counter() - bodyStart})
    buildTime = time.perf_counter() - start
    peaks = {'build': peakMemory()}

    start = time.perf_counter()
    material = manifold3d.Manifold.batch_boolean(built['material'], manifold3d.OpType.Add)
    passages = manifold3d.Manifold.batch_boolean(built['passage'], manifold3d.OpType.Add)
    part = material - passages
    volume = part.volume()          # forces evaluation of the lazy boolean tree
    booleanTime = time.perf_counter() - start
    peaks['boolean'] = peakMemory()

    start = time.perf_counter()
    networks = len(passages.decompose())
    outside = (passages - material).volume()
    checkTime = time.perf_counter() - start

    start = time.perf_counter()
    stlPath = os.path.join(folder, f'{engine}Mesh.stl')
    numTriangles = writeBinaryStl(stlPath, part.to_mesh64())
    writeTime = time.perf_counter() - start
    peaks['write'] = peakMemory()

    return {'importTime': importTime, 'buildTime': buildTime, 'booleanTime': booleanTime,
            'checkTime': checkTime, 'writeTime': writeTime, 'bodies': bodyReport,
            'valid': part.status() == manifold3d.Error.NoError and not part.is_empty(),
            'status': str(part.status()), 'volume': volume, 'genus': part.genus(),
            'triangles': numTriangles, 'networks': networks, 'outsideVolume': outside,
            'stlBytes': os.path.getsize(stlPath), 'exactSurfaces': {}, 'stagePeakMB': peaks,
            **checkStl(stlPath)}

def sampleProfileForMesh(profile: Profile) -> np.ndarray:

    '''The outline sampled to the chord tolerance, counter-clockwise in (r, z).'''

    points = []
    for piece in profile.pieces:
        if piece[0] == 'spline':
            _, tck, u0, u1 = piece
            fine = np.linspace(min(u0, u1), max(u0, u1), 20001)
            r, z = splev(fine, tck)
            rows = np.column_stack([r, z, np.zeros_like(r)])[None]
            u = adaptiveParameters(rows, fine, 16)
            if u0 > u1:
                u = u[::-1]
            r, z = splev(u, tck)
            points.append(np.column_stack([r, z])[:-1])
        else:
            points.append(np.asarray(piece[1])[None, :])
    outline = np.vstack(points)

    r, z = outline[:, 0], outline[:, 1]
    signedArea = 0.5 * np.sum(r * np.roll(z, -1) - np.roll(r, -1) * z)
    return outline if signedArea > 0.0 else outline[::-1]

def torusMesh(body: Torus) -> tuple:

    '''A torus tessellated to the chord tolerance in both directions.'''

    numMajor = segmentsForRadius(body.ringRadius + body.sectionRadius)
    numMinor = segmentsForRadius(body.sectionRadius)
    minor = np.linspace(0.0, 2.0 * np.pi, numMinor + 1)[:-1][:, None]
    major = np.linspace(0.0, 2.0 * np.pi, numMajor + 1)[:-1][None, :]
    radial = body.ringRadius + body.sectionRadius * np.cos(minor)
    points = np.stack([radial * np.cos(major), radial * np.sin(major),
                       (body.axial + body.sectionRadius * np.sin(minor)) * np.ones_like(major)], axis = -1)
    return points.reshape(-1, 3), gridTriangles(numMinor, numMajor, wrapAlong = True)

def checkStl(path: str, edgeLimit: int = 20_000_000) -> dict:

    '''

    What a written binary STL encloses, read back from the file.

    The volume is the divergence-theorem sum over the facets, which equals the solid's volume
    only if the facets close it without overlap. Every edge of a closed manifold mesh is shared
    by exactly two facets; an edge used once is a hole and one used more than twice is a
    non-manifold junction. The edge count needs every vertex in memory, so it is skipped above
    `edgeLimit` facets.

    '''

    record = np.dtype([('normal', '<f4', 3), ('corners', '<f4', (3, 3)), ('attribute', '<u2')])
    with open(path, 'rb') as handle:
        handle.read(80)
        count = int(np.frombuffer(handle.read(4), dtype = np.uint32)[0])
        volume, corners = 0.0, []
        for offset in range(0, count, 2_000_000):
            chunk = np.frombuffer(handle.read(min(2_000_000, count - offset) * 50), dtype = record)
            points = chunk['corners'].astype(np.float64)
            volume += np.einsum('ij,ij->i', points[:, 0], np.cross(points[:, 1], points[:, 2])).sum() / 6.0
            if count <= edgeLimit:
                corners.append(chunk['corners'])

    result = {'stlTriangles': count, 'stlVolume': volume, 'stlOpenEdges': None, 'stlOverusedEdges': None}
    if count <= edgeLimit:
        _, vertexIndex = np.unique(np.vstack(corners).reshape(-1, 3), axis = 0, return_inverse = True)
        triangles = vertexIndex.reshape(-1, 3)
        edges = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis = 1)
        _, uses = np.unique(edges, axis = 0, return_counts = True)
        result['stlOpenEdges'] = int(np.sum(uses == 1))
        result['stlOverusedEdges'] = int(np.sum(uses > 2))
    return result

def writeBinaryStl(path: str, mesh) -> int:

    '''Binary STL of a manifold3d mesh; returns the triangle count.'''

    vertices = np.asarray(mesh.vert_properties)[:, :3].astype(np.float64)
    triangles = np.asarray(mesh.tri_verts)
    corners = vertices[triangles]
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normals /= np.maximum(np.linalg.norm(normals, axis = 1), 1e-30)[:, None]

    record = np.zeros(len(triangles), dtype = [('normal', '<f4', 3), ('corners', '<f4', (3, 3)),
                                               ('attribute', '<u2')])
    record['normal'], record['corners'] = normals, corners
    with open(path, 'wb') as handle:
        handle.write(b'NOVA route trial'.ljust(80, b' '))
        handle.write(np.uint32(len(triangles)).tobytes())
        handle.write(record.tobytes())
    return len(triangles)

#----------------------------------------------------------------------#
# -- B-rep route -- #
#----------------------------------------------------------------------#

def runBrep(bodies: list, references: dict, folder: str, engine: str) -> dict:

    '''Build every body with OpenCASCADE, fuse, check, and report costs.'''

    start = time.perf_counter()
    from OCP.BRep import BRep_Tool
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
    from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace,
                                    BRepBuilderAPI_MakeSolid, BRepBuilderAPI_MakeWire,
                                    BRepBuilderAPI_Sewing)
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepGProp import BRepGProp
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol, BRepPrimAPI_MakeTorus
    from OCP.BRepTools import BRepTools
    from OCP.Geom import Geom_BSplineCurve, Geom_BSplineSurface
    from OCP.GProp import GProp_GProps
    from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf
    from OCP.OCP.collections import Array1_double, Array1_gp_Pnt, Array1_int, Array2_gp_Pnt, List_TopoDS_Shape
    from OCP.STEPControl import STEPControl_StepModelType, STEPControl_Writer
    from OCP.StlAPI import StlAPI_Writer
    from OCP.TopAbs import TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopLoc import TopLoc_Location
    from OCP.TopoDS import TopoDS
    importTime = time.perf_counter() - start

    axis = gp_Ax1(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0))

    def realArray(values) -> Array1_double:
        array = Array1_double(1, len(values))
        for index, value in enumerate(values, start = 1):
            array.SetValue(index, float(value))
        return array

    def intArray(values) -> Array1_int:
        array = Array1_int(1, len(values))
        for index, value in enumerate(values, start = 1):
            array.SetValue(index, int(value))
        return array

    def volumeOf(shape) -> float:
        props = GProp_GProps()
        BRepGProp.VolumeProperties_s(shape, props, 1e-7)
        return props.Mass()

    def countOf(shape, kind) -> int:
        explorer, count = TopExp_Explorer(shape, kind), 0
        while explorer.More():
            count += 1
            explorer.Next()
        return count

    def planarCurve(tck) -> Geom_BSplineCurve:
        knots, coefficients, degree = tck
        numPoles = len(knots) - degree - 1
        poles = Array1_gp_Pnt(1, numPoles)
        for index in range(numPoles):
            poles.SetValue(index + 1, gp_Pnt(float(coefficients[0][index]), 0.0,
                                             float(coefficients[1][index])))
        distinct, multiplicities = np.unique(np.round(knots, 12), return_counts = True)
        return Geom_BSplineCurve(poles, realArray(distinct), intArray(multiplicities), degree, False)

    def revolvedSolid(profile: Profile):
        wire = BRepBuilderAPI_MakeWire()
        for piece in profile.pieces:
            if piece[0] == 'spline':
                _, tck, u0, u1 = piece
                curve = planarCurve(tck)
                edge = BRepBuilderAPI_MakeEdge(curve, min(u0, u1), max(u0, u1)).Edge()
            else:
                _, first, last = piece
                edge = BRepBuilderAPI_MakeEdge(gp_Pnt(float(first[0]), 0.0, float(first[1])),
                                               gp_Pnt(float(last[0]), 0.0, float(last[1]))).Edge()
            wire.Add(edge)
        if not wire.IsDone():
            raise RuntimeError(f'{profile.name}: outline does not close into a wire')
        face = BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()
        return BRepPrimAPI_MakeRevol(face, axis, 2.0 * np.pi).Shape()

    def surfaceOf(fit: dict) -> Geom_BSplineSurface:
        net = fit['net']
        poles = Array2_gp_Pnt(1, net.shape[0], 1, net.shape[1])
        for i in range(net.shape[0]):
            for j in range(net.shape[1]):
                poles.SetValue(i + 1, j + 1, gp_Pnt(*map(float, net[i, j])))
        return Geom_BSplineSurface(poles, realArray(fit['aroundKnots']), realArray(fit['alongKnots']),
                                   intArray(fit['aroundMultiplicities']),
                                   intArray(fit['alongMultiplicities']),
                                   fit['degree'], fit['degree'], False, False)

    def sweptSolid(body):
        fit = fitBody(body)
        surface = surfaceOf(fit)
        sewing = BRepBuilderAPI_Sewing(1e-4)

        # A ring kept whole round the axis leaves the sewer no edge pair to join, so it goes in
        # as two halves that meet along two sections. Splitting the section seams too is the
        # split-seam variant: it cures the mesher's bridging of a tube that closes on its own
        # seam, and costs the boolean the channel breakthroughs that cross the new edges
        def spans(knots, split: bool) -> list:
            first, last = float(knots[0]), float(knots[-1])
            middle = 0.5 * (first + last)
            return [(first, middle), (middle, last)] if split else [(first, last)]

        for aroundStart, aroundStop in spans(fit['aroundKnots'], splitSeams):
            for alongStart, alongStop in spans(fit['alongKnots'], isinstance(body, Ring)):
                sewing.Add(BRepBuilderAPI_MakeFace(surface, aroundStart, aroundStop,
                                                   alongStart, alongStop, 1e-7).Face())
        if isinstance(body, Tube):
            # A clamped surface's end isocurves are its end sections, which are planar
            for station in (fit['alongKnots'][0], fit['alongKnots'][-1]):
                edge = BRepBuilderAPI_MakeEdge(surface.VIso(float(station))).Edge()
                cap = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(edge).Wire(), True).Face()
                sewing.Add(cap)
        sewing.Perform()
        explorer = TopExp_Explorer(sewing.SewedShape(), TopAbs_SHELL)
        if not explorer.More():
            raise RuntimeError(f'{body.name}: sewing produced no shell')
        shell = TopoDS.Shell(explorer.Current())
        if not shell.Closed() and not BRep_Tool.IsClosed_s(shell):
            raise RuntimeError(f'{body.name}: sewn shell is open')
        solid = BRepBuilderAPI_MakeSolid(shell).Solid()
        return solid if volumeOf(solid) > 0.0 else solid.Reversed()

    def torusSolid(body: Torus):
        frame = gp_Ax2(gp_Pnt(0.0, 0.0, body.axial), gp_Dir(0.0, 0.0, 1.0))
        return BRepPrimAPI_MakeTorus(frame, body.ringRadius, body.sectionRadius).Shape()

    def turned(shape, angle: float):
        rotation = gp_Trsf()
        rotation.SetRotation(axis, angle)
        return shape.Moved(TopLoc_Location(rotation))

    def shapeList(shapes) -> List_TopoDS_Shape:
        listed = List_TopoDS_Shape()
        for shape in shapes:
            listed.Append(shape)
        return listed

    def boolean(operation, arguments, tools):
        operation.SetArguments(shapeList(arguments))
        operation.SetTools(shapeList(tools))
        operation.SetRunParallel(True)
        operation.Build()
        if not operation.IsDone():
            raise RuntimeError('boolean failed')
        return operation.Shape()

    start = time.perf_counter()
    built, bodyReport = {'material': [], 'passage': []}, []
    for body in bodies:
        bodyStart = time.perf_counter()
        if isinstance(body, Profile):
            solid = revolvedSolid(body)
        elif isinstance(body, Torus):
            solid = torusSolid(body)
        else:
            solid = sweptSolid(body)
        count = getattr(body, 'copies', 1)
        copies = [solid] + [turned(solid, 2.0 * np.pi * k / count) for k in range(1, count)]
        built[body.role].extend(copies)
        bodyReport.append({'name': body.name, 'copies': count,
                           'valid': BRepCheck_Analyzer(solid).IsValid(),
                           'volume': volumeOf(solid), 'reference': references[body.name],
                           'time': time.perf_counter() - bodyStart})
        print(f"  {body.name:<20} valid {bodyReport[-1]['valid']!s:<6} "
              f"volume {100 * (bodyReport[-1]['volume'] / references[body.name] - 1):+.5f} %  "
              f"{bodyReport[-1]['time']:.2f} s", flush = True)
    buildTime = time.perf_counter() - start
    peaks = {'build': peakMemory()}

    start = time.perf_counter()
    materialBodies = built['material']
    material = boolean(BRepAlgoAPI_Fuse(), materialBodies[:1], materialBodies[1:]) \
        if len(materialBodies) > 1 else materialBodies[0]
    print(f'  material fused at {time.perf_counter() - start:.1f} s', flush = True)
    part = boolean(BRepAlgoAPI_Cut(), [material], built['passage'])
    booleanTime = time.perf_counter() - start
    print(f'  passages cut at {booleanTime:.1f} s', flush = True)
    peaks['boolean'] = peakMemory()

    # The part exactly as the boolean left it, in OCCT's own format, before any healing a
    # STEP round trip applies
    brepPath = os.path.join(folder, f'{engine}Brep.brep')
    BRepTools.Write_s(part, brepPath)

    start = time.perf_counter()
    valid = BRepCheck_Analyzer(part).IsValid()
    volume = volumeOf(part)
    checkTime = time.perf_counter() - start

    start = time.perf_counter()
    passageBodies = built['passage']
    passages = boolean(BRepAlgoAPI_Fuse(), passageBodies[:1], passageBodies[1:])
    networks = countOf(passages, TopAbs_SOLID)
    outside = volumeOf(boolean(BRepAlgoAPI_Cut(), [passages], [material]))
    networkTime = time.perf_counter() - start

    surfaces, explorer = {}, TopExp_Explorer(part, TopAbs_FACE)
    while explorer.More():
        kind = BRep_Tool.Surface_s(TopoDS.Face(explorer.Current())).DynamicType().Name()
        surfaces[kind] = surfaces.get(kind, 0) + 1
        explorer.Next()

    topology = {'solids': countOf(part, TopAbs_SOLID), 'shells': countOf(part, TopAbs_SHELL),
                'faces': countOf(part, TopAbs_FACE)}

    start = time.perf_counter()
    stepPath = os.path.join(folder, f'{engine}Brep.step')
    writer = STEPControl_Writer()
    writer.Transfer(part, STEPControl_StepModelType.STEPControl_AsIs)
    writer.Write(stepPath)
    stepTime = time.perf_counter() - start
    peaks['step'] = peakMemory()

    # Nothing past here needs the bodies or the part, and meshing the read-back is the stage
    # that peaks
    del writer, part, material, passages, built, materialBodies, passageBodies

    # The print mesh comes from the part read back from its own STEP file. Meshed as the
    # boolean leaves it, the part tessellates wrong (see `tessellationStudy`); the reader's
    # shape healing is what puts it right, so the round trip is part of the print path
    start = time.perf_counter()
    readBack = readStep(stepPath)
    readTime = time.perf_counter() - start

    start = time.perf_counter()
    BRepMesh_IncrementalMesh(readBack, chordTolerance, False, 0.5, True)
    numTriangles, explorer = 0, TopExp_Explorer(readBack, TopAbs_FACE)
    while explorer.More():
        location = TopLoc_Location()
        triangulation = BRep_Tool.Triangulation_s(TopoDS.Face(explorer.Current()), location)
        numTriangles += triangulation.NbTriangles() if triangulation is not None else 0
        explorer.Next()
    stlPath = os.path.join(folder, f'{engine}Brep.stl')
    stlWriter = StlAPI_Writer()
    stlWriter.ASCIIMode = False
    stlWriter.Write(readBack, stlPath)
    tessellateTime = time.perf_counter() - start
    peaks['tessellate'] = peakMemory()

    return {'importTime': importTime, 'buildTime': buildTime, 'booleanTime': booleanTime,
            'checkTime': checkTime, 'networkTime': networkTime, 'stepTime': stepTime,
            'stepReadTime': readTime, 'tessellateTime': tessellateTime, 'bodies': bodyReport, 'valid': valid,
            'volume': volume, **topology,
            'networks': networks, 'outsideVolume': outside, 'exactSurfaces': surfaces,
            'triangles': numTriangles, 'stepBytes': os.path.getsize(stepPath),
            'stlBytes': os.path.getsize(stlPath), 'stagePeakMB': peaks, **checkStl(stlPath)}

def readStep(path: str):

    '''A STEP file read back through OCCT's reader, with the shape healing it applies.'''

    from OCP.IFSelect import IFSelect_ReturnStatus
    from OCP.STEPControl import STEPControl_Reader

    reader = STEPControl_Reader()
    if reader.ReadFile(path) != IFSelect_ReturnStatus.IFSelect_RetDone:
        raise RuntimeError(f'could not read {path}')
    reader.TransferRoots()
    return reader.OneShape()

def tessellationStudy(engine: str, deflection: float = 0.05) -> list:

    '''

    The fused part's print mesh five ways, each held to the exact volume and to manifold edges.

    The part is read from the native .brep the B-rep route writes straight after the boolean,
    which keeps its topology as the boolean left it, and from the route's STEP file. It is then
    meshed as the boolean left it, after `ShapeFix_Shape`, as read back from STEP, and with its
    closed faces divided at their seams by `ShapeUpgrade_ShapeDivideClosed`, directly and
    through a STEP round trip of its own.

    '''

    from OCP.BRep import BRep_Builder
    from OCP.BRepGProp import BRepGProp
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.BRepTools import BRepTools
    from OCP.GProp import GProp_GProps
    from OCP.ShapeFix import ShapeFix_Shape
    from OCP.ShapeUpgrade import ShapeUpgrade_ShapeDivideClosed
    from OCP.STEPControl import STEPControl_StepModelType, STEPControl_Writer
    from OCP.StlAPI import StlAPI_Writer
    from OCP.TopoDS import TopoDS_Shape

    def asBuilt():
        shape = TopoDS_Shape()
        BRepTools.Read_s(shape, os.path.join(outputFolder, f'{engine}Brep.brep'), BRep_Builder())
        return shape

    def healed():
        fixer = ShapeFix_Shape(asBuilt())
        fixer.Perform()
        return fixer.Shape()

    def stepped():
        return readStep(os.path.join(outputFolder, f'{engine}Brep.step'))

    def divided():
        divider = ShapeUpgrade_ShapeDivideClosed(asBuilt())
        divider.SetNbSplitPoints(1)
        divider.Perform()
        return divider.Result()

    def dividedStepped():
        path = os.path.join(outputFolder, f'{engine}Divided.step')
        writer = STEPControl_Writer()
        writer.Transfer(divided(), STEPControl_StepModelType.STEPControl_AsIs)
        writer.Write(path)
        shape = readStep(path)
        os.remove(path)
        return shape

    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(asBuilt(), props, 1e-7)
    exact = props.Mass()

    rows = []
    for label, make in (('as built', asBuilt), ('ShapeFix_Shape', healed), ('STEP read-back', stepped),
                        ('divided', divided), ('divided via STEP', dividedStepped)):
        shape = make()
        BRepMesh_IncrementalMesh(shape, deflection, False, 0.5, True)
        path = os.path.join(outputFolder, f'{engine}Study.stl')
        writer = StlAPI_Writer()
        writer.ASCIIMode = False
        writer.Write(shape, path)
        check = checkStl(path)
        os.remove(path)
        rows.append({'mesh': label, 'deflection': deflection, 'exactVolume': exact, **check})
        print(f"{engine:<16}{label:<16} {check['stlTriangles']:>11,} triangles  "
              f"volume {100 * (check['stlVolume'] / exact - 1):+8.4f} %  "
              f"open edges {check['stlOpenEdges']}  overused edges {check['stlOverusedEdges']}", flush = True)
    return rows

#----------------------------------------------------------------------#
# -- Driver -- #
#----------------------------------------------------------------------#

def loadNozzle(engine: str):

    path = os.path.join(runFolder, f'{engine}.pkl')
    if not os.path.exists(path):
        sys.exit(f'no cached run at {path}; run featureShowcase/buildCoolingShowcase.py first')
    with open(path, 'rb') as handle:
        return pickle.load(handle)

def runOne(engine: str, route: str) -> dict:

    '''One engine through one route, in this process, with its peak memory.'''

    import psutil

    process = psutil.Process()
    process.cpu_affinity(trialCpus)

    os.makedirs(outputFolder, exist_ok = True)
    bodies = extractBodies(loadNozzle(engine))
    references = {body.name: referenceVolume(body) for body in bodies}
    runner = runMesh if route == 'mesh' else runBrep
    result = runner(bodies, references, outputFolder, engine)
    result['peakMemoryMB'] = peakMemory()
    result['engine'], result['route'] = engine, route
    return result

def dependencyClosure(name: str) -> set:

    '''A distribution and everything it requires, recursively, as installed here.'''

    from importlib.metadata import PackageNotFoundError, distribution
    from packaging.requirements import Requirement
    from packaging.utils import canonicalize_name

    found, pending = set(), [name]
    while pending:
        current = canonicalize_name(pending.pop())
        if current in found:
            continue
        try:
            requirements = distribution(current).requires or []
        except PackageNotFoundError:
            continue
        found.add(current)
        for text in requirements:
            requirement = Requirement(text)
            if requirement.marker is None or requirement.marker.evaluate({'extra': ''}):
                pending.append(requirement.name)
    return found

def installedSize(names) -> dict:

    '''

    Bytes the named distributions occupy on disk and deflated, as a desktop bundle zips them.

    The installed size sums each distribution's RECORD; the deflated size compresses the same
    files at zlib level 6, which is what the bundle's zip does to them.

    '''

    import io
    import zipfile
    from importlib.metadata import distribution

    installed = deflated = 0
    for name in names:
        dist = distribution(name)
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, 'w', zipfile.ZIP_DEFLATED, compresslevel = 6) as archive:
            for entry in dist.files or []:
                path = dist.locate_file(entry)
                if os.path.isfile(path) and not str(entry).endswith('.pyc'):
                    installed += os.path.getsize(path)
                    archive.write(path, str(entry))
        deflated += len(buffer.getvalue())
    return {'installedMB': installed / 2**20, 'deflatedMB': deflated / 2**20,
            'distributions': sorted(names)}

def kernelSizes() -> dict:

    '''Each route's footprint beyond what NOVA already installs.'''

    nova = dependencyClosure('nova-nozzle')
    return {'OCP': installedSize(dependencyClosure('cadquery-ocp-novtk') - nova),
            'build123d': installedSize(dependencyClosure('build123d') - nova),
            'manifold3d': installedSize(dependencyClosure('manifold3d') - nova)}

def kernelImportTimes(repeats: int = 3) -> dict:

    '''Fresh-process import time of each kernel, the best of a few runs [s].'''

    statements = {
        'OCP': 'from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse; '
               'from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_Sewing; '
               'from OCP.BRepCheck import BRepCheck_Analyzer; '
               'from OCP.BRepMesh import BRepMesh_IncrementalMesh; '
               'from OCP.STEPControl import STEPControl_Writer',
        'build123d': 'import build123d',
        'manifold3d': 'import manifold3d'}
    times = {}
    for kernel, statement in statements.items():
        code = f'import time; start = time.perf_counter(); {statement}; print(time.perf_counter() - start)'
        runs = [float(subprocess.run([sys.executable, '-c', code], capture_output = True, text = True,
                                     check = True).stdout.split()[-1]) for _ in range(repeats)]
        times[kernel] = min(runs)
    return times

def main() -> None:

    parser = argparse.ArgumentParser(description = __doc__.split('\n\n')[1])
    parser.add_argument('--engine', choices = trialEngines)
    parser.add_argument('--route', choices = trialRoutes)
    parser.add_argument('--tessellation-study', action = 'store_true',
                        help = 'mesh the B-rep part three ways, after the B-rep route has run')
    parser.add_argument('--deflection', type = float, default = 0.05,
                        help = 'chord deflection the tessellation study meshes at [mm]')
    parser.add_argument('--split-seams', action = 'store_true',
                        help = 'split every closed B-rep surface at its seams before the boolean')
    arguments = parser.parse_args()

    global outputFolder, splitSeams
    variant = []
    if arguments.split_seams:
        splitSeams = True
        outputFolder = os.path.join(here, 'routeTrial', 'splitSeams')
        variant = ['--split-seams']
    os.makedirs(outputFolder, exist_ok = True)

    if arguments.tessellation_study:
        engines = [arguments.engine] if arguments.engine else list(trialEngines)
        rows = [row | {'engine': engine} for engine in engines
                for row in tessellationStudy(engine, arguments.deflection)]
        # The driver's own study is the default one; any other deflection or engine is named
        name = 'tessellationStudy.json' if arguments.deflection == 0.05 and not arguments.engine \
            else f"tessellationStudy_{'_'.join(engines)}_{arguments.deflection:g}.json"
        with open(os.path.join(outputFolder, name), 'w', encoding = 'utf-8', newline = '\n') as handle:
            json.dump(rows, handle, indent = 2, default = float)
        return

    if arguments.engine and arguments.route:
        result = runOne(arguments.engine, arguments.route)
        path = os.path.join(outputFolder, f'{arguments.engine}_{arguments.route}.json')
        with open(path, 'w', encoding = 'utf-8', newline = '\n') as handle:
            json.dump(result, handle, indent = 2, default = float)
        return

    # Each engine and route in a fresh process, so import time and peak memory are its own
    results, numSteps = [], len(trialEngines) * len(trialRoutes) + 2
    print(f'PROGRESS 0/{numSteps}', flush = True)
    for engine in trialEngines:
        for route in trialRoutes:
            print(f'-- {engine}, {route} --', flush = True)
            subprocess.run([sys.executable, os.path.abspath(__file__), '--engine', engine,
                            '--route', route] + variant, check = True)
            with open(os.path.join(outputFolder, f'{engine}_{route}.json'), encoding = 'utf-8') as handle:
                results.append(json.load(handle))
            print(f'PROGRESS {len(results)}/{numSteps}', flush = True)

    # The B-rep part meshed three ways, from the files the B-rep runs left
    subprocess.run([sys.executable, os.path.abspath(__file__), '--tessellation-study'] + variant, check = True)
    with open(os.path.join(outputFolder, 'tessellationStudy.json'), encoding = 'utf-8') as handle:
        study = json.load(handle)
    print(f'PROGRESS {numSteps - 1}/{numSteps}', flush = True)

    sizes, imports = kernelSizes(), kernelImportTimes()
    with open(os.path.join(outputFolder, 'summary.json'), 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump({'results': results, 'tessellationStudy': study, 'kernelSizes': sizes,
                   'kernelImportSeconds': imports}, handle, indent = 2, default = float)
    print(f'PROGRESS {numSteps}/{numSteps}', flush = True)

    for result in results:
        print(f"{result['engine']:<16}{result['route']:<6} valid {result['valid']!s:<6} "
              f"volume {result['volume']:.6e} mm^3  networks {result['networks']}  "
              f"outside {result['outsideVolume']:.3e} mm^3  boolean {result['booleanTime']:.1f} s  "
              f"peak {result['peakMemoryMB']:.0f} MB  STL {result['stlTriangles']:,} triangles, "
              f"{100 * (result['stlVolume'] / result['volume'] - 1):+.4f} % volume, "
              f"overused edges {result['stlOverusedEdges']}")
    for kernel, size in sizes.items():
        print(f"{kernel:<11} {size['installedMB']:6.1f} MB installed, {size['deflatedMB']:5.1f} MB deflated, "
              f"import {imports[kernel]:.2f} s")

if __name__ == '__main__':

    main()
