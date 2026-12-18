# -- NOVA: Print Preparation -- #

'''

How the fused part prints in a chosen build orientation.

A powder bed builds a part in layers on a plate. Each layer is laid on the one below, so a surface
that faces down at a shallow angle to the plate has little or nothing under it and needs a support
grown up to it, which is removed after the build. A support can only be removed from a surface it
can be reached at. The fused part's outside, its gas-side bore and its end faces can be reached; the
walls of its coolant passages cannot. An overhang on a passage wall has to print as drawn or the part
does not print.

This module reads the fused part's mesh (`fusedPart.MeshPart`) and says, for one build orientation:
- which surfaces face down past the overhang limit, gathered into regions;
- how wide each region is, against the widest a horizontal hole of the largest unsupported diameter
  leaves unsupported at its crown;
- which regions need an external support and which, on a passage wall, will not print;
- whether every coolant network has a way for unfused powder to leave;
- the narrowest passage, against the smallest hole the process holds open.

It changes nothing. The supports it calls for are S7's second part (docs/structuralGeometryRoadmap.md).

**Build orientation.** `printTilt` is the angle between the nozzle axis and the build direction (the
plate's normal, pointing away from it). At 0 the exit plane sits on the plate and the forward end is
up; at 180 the forward end is on the plate; at 90 the part lies on its side. `printClocking` says
which side of the part turns toward the plate as it tilts. In the export frame (`exports.exportFrame`,
the axis on X with the forward end toward +X), clocking 0 is the +Z side, where the contour files are
drawn, and a positive clocking turns right-handed about +X: the side at clocking c points along
(0, -sin c, cos c). The plate is the plane through the part's lowest point.

**Overhangs.** A facet faces down past the limit where its outward normal n and the build direction
b give -n.b > cos(limit): the facet is closer than the limit to lying flat and faces the plate. A
facet that lies on the plate is not an overhang. A facet within `angleTolerance` of the limit counts
as at it, which passes, so a 45 degree roof prints at a 45 degree limit. Flagged facets that share an
edge, and lie on the same kind of surface, are one region. A facet's kind comes from the body the
mesh kernel says it came from: the passages' surfaces are inside, every metal body's surface outside.

**Width.** A region's width is twice the greatest distance from a point of it to its edge, measured
in space. On the crown of a horizontal round hole of diameter D, the flagged arc runs `limit` either
side of the top, and its width is 2 D sin(limit / 2). A region no wider than that for the largest
unsupported hole prints without support; that is the limit every region is held to. The measure
reads a strip by its breadth and a patch by its span, wherever a region curves.

**Drains.** A coolant network drains where it reaches the outside through an open channel mouth, or
where it holds a volute bore, whose powder leaves through the feed or drain line joined at the
scroll throat (S2). A network with neither is a sealed cavity full of powder.

**Smallest passage.** Each passage's section is measured at every station along it: twice the least
distance from the section's centroid to its outline, which is the diameter of a round section and
the short side of a rectangular one. A passage below the smallest printable hole may close as it
prints.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**The check is unvalidated: no part it passed or flagged has been compared with a build.** Its
geometry is held to closed forms in tests/testPrintPreparation.py. The down-facing area of a sphere
past the limit matches its spherical cap, and the crown of a horizontal round hole matches its arc
in area and its width 2 D sin(limit / 2), each to 0.5 percent on the meshes drawn there. A flat
face at the limit passes and one a degree shallower is flagged. The build direction follows the
stated convention for each tilt and clocking, and a round and a rectangular section measure their
diameter and short side. On parts fused by the mesh kernel, a ring bore 12 mm across whose section
has a square corner prints with the corner up and fails turned over, its crown within 2 percent
of the closed-form width.

**The limits are inputs, not results.** The defaults are the basic L-PBF design rules in Gradl,
"Advanced and Additive Manufacturing Technologies for Liquid Rocket Engine Components", AIAA liquid
rocket engine training, NASA MSFC, 2020 (NTRS 20205004976), slide 18: features under 45 degrees to
the build plate normally require support; the largest unsupported hole is about 0.250 in
(6.35 mm); the smallest hole about 0.030 in (0.76 mm). They are general rules for the process, not
data for one alloy or machine. A coupon printed in the part's alloy on the machine that builds it
sets the values a part is held to, and is what would validate the check: overhangs and horizontal
holes either side of the limits, printed and read against what the check says of them.

What is not checked: residual stress and distortion, which depend on the scan strategy and the
support layout; the surface finish an overhang leaves; whether powder actually clears a long or
narrow passage, which a check of connectivity cannot say.

Lengths are millimeters in the export frame unless a name says otherwise.

Author: Sean Bowman

'''

# Standard library imports
import math
from dataclasses import dataclass

# Third-party imports
import numpy as np

__all__ = ['PrintSettings', 'announce', 'buildDirection', 'checkPrint', 'findings', 'holeCrownWidth', 'overhangRegions',
           'passageSizes', 'readOverhangs', 'regionWidth', 'uprightRotation']

angleTolerance = 0.1            # [deg] how near the overhang limit a facet counts as at it
plateTolerance = 1.0e-3         # [mm] how near the plate a facet's corners lie to rest on it
edgeSpacing = 0.05              # [mm] spacing of the points a region's edge is measured at
regionsListed = 20              # regions the report lists, the largest first, of those that need action
viewFacets = 150_000            # facets of the overhangs kept on the nozzle for its 3D view, at most

#----------------------------------------------------------------------#
# -- Settings -- #
#----------------------------------------------------------------------#

@dataclass
class PrintSettings:

    '''

    The build orientation and the process's limits a part is checked against.

    Attributes:
    -----------
    tilt : float
        Angle between the nozzle axis and the build direction [deg]; 0 puts the exit plane on the
        plate.
    clocking : float
        Which side turns toward the plate as the part tilts [deg], about the forward axis from +Z.
    overhangAngle : float
        The shallowest angle to the plate a down-facing surface prints at without support [deg].
    unsupportedHole : float
        Diameter of the largest horizontal round hole that prints without support [mm].
    smallestHole : float
        Diameter of the smallest hole the process holds open [mm].

    '''

    tilt:            float = 0.0
    clocking:        float = 0.0
    overhangAngle:   float = 45.0
    unsupportedHole: float = 6.35
    smallestHole:    float = 0.762

    def __post_init__(self):

        if not 0.0 <= self.tilt <= 180.0:
            raise ValueError(f'The print tilt runs from 0 to 180 degrees, not {self.tilt:g}.')
        if not 0.0 < self.overhangAngle < 90.0:
            raise ValueError(f'The overhang limit lies between 0 and 90 degrees, not {self.overhangAngle:g}.')
        if self.unsupportedHole <= 0.0 or self.smallestHole <= 0.0:
            raise ValueError('The largest unsupported hole and the smallest hole are positive diameters.')

def buildDirection(tilt: float, clocking: float = 0.0) -> np.ndarray:

    '''

    The build direction in the export frame, a unit vector pointing away from the plate.

    Parameters:
    -----------
    tilt : float
        Angle between the nozzle axis and the build direction [deg].
    clocking : float
        The side that turns toward the plate [deg], about +X from +Z.

    Examples:
    ---------
    >>> buildDirection(0.0)
    array([1., 0., 0.])

    '''

    t, c = math.radians(tilt), math.radians(clocking)
    side = np.array([0.0, -math.sin(c), math.cos(c)])
    return math.cos(t) * np.array([1.0, 0.0, 0.0]) - math.sin(t) * side

def holeCrownWidth(diameter: float, overhangAngle: float) -> float:

    '''

    The width, by `regionWidth`'s measure, of the overhang at the crown of a horizontal round hole.

    The crown's facets face down within `overhangAngle` of straight down, an arc of that half-angle
    about the top of the hole. Its centre lies 2 R sin(angle / 2) from either end in a straight line.

    Parameters:
    -----------
    diameter : float
        Of the hole [mm].
    overhangAngle : float
        The limit [deg].

    '''

    return 2.0 * diameter * math.sin(0.5 * math.radians(overhangAngle))

def uprightRotation(up: np.ndarray) -> np.ndarray:

    '''

    A rotation taking the export frame onto one standing on the plate: rows are two directions across
    the plate and the build direction, so `points @ R.T` puts the build height last.

    '''

    up = np.asarray(up, dtype = float) / np.linalg.norm(up)
    across = np.cross(up, [0.0, 0.0, 1.0] if abs(up[2]) < 0.9 else [0.0, 1.0, 0.0])
    across /= np.linalg.norm(across)
    return np.vstack([across, np.cross(up, across), up])

#----------------------------------------------------------------------#
# -- Overhangs -- #
#----------------------------------------------------------------------#

def _facets(vertices: np.ndarray, triangles: np.ndarray) -> tuple:

    '''Unit normals, areas and centroids of a mesh's facets.'''

    corners = vertices[triangles]
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    doubled = np.linalg.norm(normals, axis = 1)
    return normals / np.maximum(doubled, 1e-30)[:, None], 0.5 * doubled, corners.mean(axis = 1)

def _edgeFacets(triangles: np.ndarray) -> tuple:

    '''Each facet edge as a sorted vertex pair, and the facet it belongs to.'''

    edges = np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]])
    owner = np.tile(np.arange(len(triangles)), 3)
    return np.sort(edges, axis = 1), owner

def overhangRegions(vertices: np.ndarray, triangles: np.ndarray, inside: np.ndarray, up: np.ndarray,
                    overhangAngle: float) -> list:

    '''

    The down-facing regions of a closed mesh past the overhang limit.

    Parameters:
    -----------
    vertices, triangles : numpy.ndarray
        The mesh, facets facing out of the solid.
    inside : numpy.ndarray
        Per facet, True where it lies on a passage wall.
    up : numpy.ndarray
        The build direction, a unit vector.
    overhangAngle : float
        The limit [deg].

    Returns:
    --------
    list
        One array of facet indices per region, the largest area first.

    '''

    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    normals, areas, _ = _facets(vertices, triangles)
    heights = vertices @ up
    onPlate = np.all(heights[triangles] - heights.min() < plateTolerance, axis = 1)
    flagged = (-(normals @ up) > math.cos(math.radians(overhangAngle - angleTolerance))) & ~onPlate
    if not flagged.any():
        return []

    # Flagged facets joined where they share an edge and lie on the same kind of surface
    index = np.flatnonzero(flagged)
    local = np.full(len(triangles), -1)
    local[index] = np.arange(len(index))
    edges, owner = _edgeFacets(triangles[index])
    order = np.lexsort((edges[:, 1], edges[:, 0]))
    edges, owner = edges[order], owner[order]
    same = np.all(edges[1:] == edges[:-1], axis = 1)
    first, second = owner[:-1][same], owner[1:][same]
    kind = inside[index]
    keep = kind[first] == kind[second]
    graph = coo_matrix((np.ones(int(keep.sum()), dtype = np.int8), (first[keep], second[keep])),
                       shape = (len(index), len(index)))
    count, label = connected_components(graph, directed = False)
    regions = [index[label == k] for k in range(count)]
    return sorted(regions, key = lambda facets: -float(areas[facets].sum()))

def regionWidth(vertices: np.ndarray, triangles: np.ndarray, facets: np.ndarray) -> float:

    '''

    Twice the greatest distance from a point of a region to its edge [mm].

    The points tried are the region's facet centroids and the midpoints of its inner edges; its edge
    is the facet edges it holds once, sampled every `edgeSpacing`.

    '''

    from scipy.spatial import cKDTree

    edges, _ = _edgeFacets(triangles[facets])
    unique, uses = np.unique(edges, axis = 0, return_counts = True)
    boundary, inner = unique[uses == 1], unique[uses > 1]
    if len(boundary) == 0:
        return math.inf
    starts, ends = vertices[boundary[:, 0]], vertices[boundary[:, 1]]
    lengths = np.linalg.norm(ends - starts, axis = 1)
    counts = np.maximum(1, np.ceil(lengths / edgeSpacing).astype(int))
    step = np.repeat(1.0 / counts, counts)
    fraction = np.concatenate([np.arange(n) for n in counts]) * step
    samples = np.repeat(starts, counts, axis = 0) + fraction[:, None] * np.repeat(ends - starts, counts, axis = 0)
    samples = np.vstack([samples, ends])

    tried = vertices[triangles[facets]].mean(axis = 1)
    if len(inner):
        tried = np.vstack([tried, 0.5 * (vertices[inner[:, 0]] + vertices[inner[:, 1]])])
    distance, _ = cKDTree(samples).query(tried)
    return 2.0 * float(distance.max())

#----------------------------------------------------------------------#
# -- Passages -- #
#----------------------------------------------------------------------#

def _sectionSize(section: np.ndarray) -> float:

    '''Twice the least distance from a closed section's centroid to its outline [mm].'''

    points = section[:-1] if np.allclose(section[0], section[-1]) else section
    centre = points.mean(axis = 0)
    starts, ends = points, np.roll(points, -1, axis = 0)
    along = ends - starts
    reach = np.clip(np.einsum('ij,ij->i', centre - starts, along) / np.maximum(np.einsum('ij,ij->i', along, along),
                                                                                1e-30), 0.0, 1.0)
    nearest = starts + reach[:, None] * along
    return 2.0 * float(np.linalg.norm(nearest - centre, axis = 1).min())

def passageSizes(bodies) -> list:

    '''

    Each passage's narrowest section: (name, size [mm], station index), the narrowest first.

    Parameters:
    -----------
    bodies : fusedPart.PartBodies
        The part's bodies; their grids hold each section round axis 0.

    '''

    sizes = []
    for body in list(bodies.pitch) + list(bodies.bores):
        each = [_sectionSize(body.grid[:, j]) for j in range(body.grid.shape[1])]
        station = int(np.argmin(each))
        sizes.append((body.name, each[station], station))
    return sorted(sizes, key = lambda entry: entry[1])

def _drains(mesh) -> list:

    '''

    How each coolant network drains: its volume, the channel mouths it opens through and the volute
    bores it holds.

    '''

    kernel = mesh._kernel
    tiny = 1e-9 * max(float(mesh.part.volume()), 1.0)
    networks = mesh.coolant.decompose()
    mouths = [piece for piece in (mesh.passages - mesh.metal).decompose() if piece.volume() > tiny]

    def boxes(solids: list) -> np.ndarray:

        return np.array([np.asarray(solid.bounding_box(), dtype = float) for solid in solids]).reshape(-1, 6)

    def touches(a, b) -> bool:

        return float(kernel.Manifold.batch_boolean([a, b], kernel.OpType.Intersect).volume()) > tiny

    networkBoxes, mouthBoxes = boxes(networks), boxes(mouths)
    drains = []
    for k, network in enumerate(networks):
        box = networkBoxes[k]
        overlap = np.flatnonzero(np.all(mouthBoxes[:, :3] <= box[None, 3:], axis = 1)
                                 & np.all(mouthBoxes[:, 3:] >= box[None, :3], axis = 1)) if len(mouths) else []
        opens = sum(touches(network, mouths[m]) for m in overlap)
        volutes = [name for name, bore in mesh.boreSolids if touches(network, bore)]
        drains.append({'volume_mm3': float(network.volume()), 'mouths': int(opens), 'volutes': volutes,
                       'drains': bool(opens or volutes)})
    return sorted(drains, key = lambda entry: -entry['volume_mm3'])

#----------------------------------------------------------------------#
# -- The check -- #
#----------------------------------------------------------------------#

def _place(point: np.ndarray) -> dict:

    '''Where a point lies, in NOVA's own axial direction [mm], at a radius [mm] and a clocking [deg].'''

    clocking = float(np.round(np.degrees(np.arctan2(-point[1], point[2])), 6) % 360.0)
    return {'axial_mm': -float(point[0]), 'radius_mm': float(np.hypot(point[1], point[2])), 'clocking_deg': clocking}

def _pitchBodies(bodies) -> callable:

    '''

    Which body of a pitch a point of the part lies on. The pitch is joined into one mesh before it is
    turned round the axis, so the kernel knows its facets only as the pitch's: the body is the one
    nearest the point, over every turned copy.

    '''

    from scipy.spatial import cKDTree

    trees = [(body.name, cKDTree(body.grid.reshape(-1, 3))) for body in bodies.pitch]
    turns = np.radians(360.0 * np.arange(bodies.copies) / bodies.copies)

    def nearest(point: np.ndarray) -> str:

        # The point turned back by each copy's angle about X
        y = point[1] * np.cos(turns) + point[2] * np.sin(turns)
        z = -point[1] * np.sin(turns) + point[2] * np.cos(turns)
        turned = np.column_stack([np.full_like(y, point[0]), y, z])
        distances = [tree.query(turned)[0].min() for _, tree in trees]
        return trees[int(np.argmin(distances))][0]

    return nearest

def _groups(regions: list) -> list:

    '''The regions gathered by kind and body: how many, their area, the widest and where they lie.'''

    groups = {}
    for region in regions:
        key = (region['kind'], region['body'])
        group = groups.setdefault(key, {'kind': key[0], 'body': key[1], 'regions': 0, 'area_mm2': 0.0,
                                        'widest_mm': 0.0, 'axial_mm': [np.inf, -np.inf]})
        group['regions'] += 1
        group['area_mm2'] += region['area_mm2']
        group['widest_mm'] = max(group['widest_mm'], region['width_mm'])
        group['axial_mm'] = [min(group['axial_mm'][0], region['axial_mm']), max(group['axial_mm'][1], region['axial_mm'])]
    return sorted(groups.values(), key = lambda group: (group['kind'] != 'passage', -group['area_mm2']))

def checkPrint(mesh, settings: PrintSettings) -> tuple:

    '''

    How a fused part prints in one build orientation.

    Parameters:
    -----------
    mesh : fusedPart.MeshPart
        The fused mesh part, which knows which body each facet came from.
    settings : PrintSettings
        The orientation and the limits.

    Returns:
    --------
    tuple
        The report, a dict; the facets of every region wider than the limit as an (n, 3, 3) array
        of corners [mm], for a mesh of what needs action; and per facet, True on a passage wall.

    '''

    from .fusedPart import pitchName

    vertices, triangles, origins = mesh.facetOrigins()
    names = {key: name for key, (name, _) in mesh.origins.items()}
    passageIds = np.array([key for key, (_, passage) in mesh.origins.items() if passage])
    inside = np.isin(origins, passageIds)
    up = buildDirection(settings.tilt, settings.clocking)
    limit = holeCrownWidth(settings.unsupportedHole, settings.overhangAngle)
    pitchBody = _pitchBodies(mesh.bodies)

    _, areas, centroids = _facets(vertices, triangles)
    heights = vertices @ up
    plate = float(heights.min())

    regions, flaggedArea, actionFacets = [], {'outside': 0.0, 'passage': 0.0}, []
    for facets in overhangRegions(vertices, triangles, inside, up, settings.overhangAngle):
        passage = bool(inside[facets[0]])
        kind = 'passage' if passage else 'outside'
        area = float(areas[facets].sum())
        flaggedArea[kind] += area
        width = regionWidth(vertices, triangles, facets)
        if width <= limit:
            continue
        actionFacets.append(facets)
        # Placed at the facet nearest its centre of area, and named for the body most of its area
        # came from
        centre = (areas[facets, None] * centroids[facets]).sum(axis = 0) / area
        point = centroids[facets][int(np.argmin(np.linalg.norm(centroids[facets] - centre, axis = 1)))]
        ids, which = np.unique(origins[facets], return_inverse = True)
        body = names.get(int(ids[int(np.argmax(np.bincount(which, weights = areas[facets])))]), 'part')
        if body == pitchName:
            body = pitchBody(point)
        regions.append({'kind': kind, 'body': body, 'area_mm2': area, 'width_mm': width,
                        'lowest_mm': float(heights[triangles[facets]].min() - plate), **_place(point)})

    drains = _drains(mesh)
    sizes = passageSizes(mesh.bodies)
    narrowest = sizes[0] if sizes else None
    failing = [region for region in regions if region['kind'] == 'passage']
    sealed = [entry for entry in drains if not entry['drains']]
    report = {
        'tilt_deg':                settings.tilt,
        'clocking_deg':            settings.clocking,
        'buildDirection':          [float(value) for value in up],
        'overhangAngle_deg':       settings.overhangAngle,
        'unsupportedHole_mm':      settings.unsupportedHole,
        'smallestHole_mm':         settings.smallestHole,
        'widthLimit_mm':           limit,
        'buildHeight_mm':          float(heights.max() - plate),
        'plateHeight_mm':          plate,
        'overhangArea_mm2':        flaggedArea,
        'externalSupportArea_mm2': float(sum(r['area_mm2'] for r in regions if r['kind'] == 'outside')),
        'passageOverhangArea_mm2': float(sum(r['area_mm2'] for r in failing)),
        'regionsNeedingAction':    len(regions),
        'groups':                  _groups(regions),
        'regions':                 sorted(regions, key = lambda r: (r['kind'] != 'passage', -r['area_mm2']))[:regionsListed],
        'networks':                drains,
        'smallestPassage':         None if narrowest is None else {
            'body': narrowest[0], 'size_mm': narrowest[1], 'station': narrowest[2],
            'opens': bool(narrowest[1] >= settings.smallestHole)},
        'prints':                  not failing and not sealed
                                   and (narrowest is None or narrowest[1] >= settings.smallestHole),
    }
    action = np.concatenate(actionFacets) if actionFacets else np.zeros(0, dtype = np.int64)
    return report, vertices[triangles[action]], inside[action]

def readOverhangs(path: str, most: int = viewFacets) -> dict | None:

    '''

    The overhang mesh a fused part's check wrote, for a view of it.

    Parameters:
    -----------
    path : str
        `<part>Overhangs.stl`, its facets on a passage wall marked by an attribute of 1.
    most : int
        Facets kept at most, evenly through the file, so a view of a large mesh stays light.

    Returns:
    --------
    dict | None
        'corners' (n, 3, 3) [mm] in the export frame, float32; 'passage' per facet; 'facets', how
        many the file holds. None when there is no file.

    '''

    import os

    from .fusedPart import _stlRecord

    if not os.path.isfile(path):
        return None
    with open(path, 'rb') as handle:
        handle.seek(80)
        count = int(np.frombuffer(handle.read(4), dtype = np.uint32)[0])
        records = np.fromfile(handle, dtype = _stlRecord, count = count)
    keep = np.unique(np.linspace(0, count - 1, min(count, most)).astype(np.int64)) if count else np.zeros(0, np.int64)
    return {'corners': records['corners'][keep].astype(np.float32), 'passage': records['attribute'][keep] == 1,
            'facets': count}

def findings(report: dict) -> list:

    '''

    What a print report asks of the designer, one sentence each: the passage overhangs that will not
    print, a body at a time; the networks with no drain; a passage below the smallest hole.

    '''

    said = []
    for group in report['groups']:
        if group['kind'] != 'passage':
            continue
        first, last = group['axial_mm']
        where = f'x = {first:.0f} mm' if abs(last - first) < 1.0 else f'x = {first:.0f} to {last:.0f} mm'
        count = f"{group['regions']} places" if group['regions'] > 1 else 'one place'
        said.append(f"The {group['body']} faces the plate past {report['overhangAngle_deg']:g} degrees in {count} at "
                    f"{where}, {group['area_mm2']:.0f} mm^2 in all and up to {group['widest_mm']:.1f} mm wide, "
                    f"where {report['widthLimit_mm']:.1f} mm prints unsupported. A support inside a passage cannot "
                    f"be removed, so it will not print as drawn at a tilt of {report['tilt_deg']:g} degrees.")
    for entry in report['networks']:
        if not entry['drains']:
            said.append(f"A coolant network of {entry['volume_mm3']:.0f} mm^3 reaches neither a channel mouth nor a "
                        'volute, so the powder in it has no way out.')
    narrowest = report['smallestPassage']
    if narrowest is not None and not narrowest['opens']:
        said.append(f"The {narrowest['body']} narrows to {narrowest['size_mm']:.2f} mm, under the "
                    f"{report['smallestHole_mm']:.2f} mm smallest hole the process holds open.")
    return said

def announce(report: dict | None, overhangsPath: str) -> dict | None:

    '''

    Say how a run's fused part prints: a line for the run's output, and a warning for each finding
    (`findings`), since a part that will not print as drawn is still written.

    Parameters:
    -----------
    report : dict | None
        The fused part report's `print` entry; None where the part had no print check.
    overhangsPath : str
        Where the check wrote the facets that need action.

    Returns:
    --------
    dict | None
        Those facets for the run's 3D view (`readOverhangs`), or None.

    '''

    import warnings

    if report is None:
        return None
    print(f"  Printed at a tilt of {report['tilt_deg']:g} degrees: {report['externalSupportArea_mm2']:.0f} mm^2 "
          'to support from outside' + ('' if report['prints'] else ', and it will not print as drawn'))
    for finding in findings(report):
        warnings.warn(finding, stacklevel = 3)
    return readOverhangs(overhangsPath)
