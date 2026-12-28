# -- A Cut of the Fused Part at a Volute -- #

'''

The exact solid the finite elements of `solve.py` are laid in: the part round one of its volutes, with the line, the fillets, the
channels and the jacket under them. A wedge runs from the plane the line leaves in to a channel 60 degrees round. A slice runs from the
middle of a channel to the middle of the rib beside it, small enough to mesh the 1 mm walls at the channels' mouth finely.

The bodies are the fused part's own (`NOVA.fusedPart.partBodies`), cut and joined by the same exact kernel. Instruments' ports and the
mark are left out, and an interface flange is in where the run drew one. The line stops short of its fitting and the jacket 70 mm past
the volute. A channel that leans round the wall is straightened onto its slice's plane, so the plane is one of symmetry. An outlet with
no injector's flange gets a plain neck on the gas side to hold it by.

The kernel can lose a body from a join or miss a cut and say nothing. The volume, joined and cut, is held to the mesh kernel's within
half a percent, and the cuts are made again with the channels' seams elsewhere until it is right. A sliver that a cut opens between two
bodies is filled, as the part fills the hollow it is a piece of.

Run in NOVA's environment on a run whose blends are on and whose lines are drawn:

    python cut.py <run>.pkl <folder> [inlet] [slice] [sharp] [turned=120] [neck=3]

Writes <folder>/cut.step, in millimeters, and <folder>/cut.json with what the solution is loaded by and compared with. An inlet is
written end for end along the axis, so it is solved as an outlet is. With `sharp` the fillets are left out. `turned=` starts the cut
that many degrees round from the line, a whole number of channels. `neck=` is the plain neck's thickness [mm], thin enough to stand
clear of the scroll.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import pickle
import sys
import time

# Third-party imports
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', '..', 'src'))

# Local imports
from NOVA import fusedPart                                              # noqa: E402
from NOVA.structuralMargins import jacketStresses, ringLoads, strengths                 # noqa: E402

behind, reach = 70.0, 150.0     # [mm] of jacket aft of the volute, and of line from the scroll's axis

def wedge(start: float, corner: np.ndarray, along: np.ndarray, sweep: float, sense: float = 1.0, size: float = 900.0):

    '''

    The space the cut keeps: ahead of `start`, or behind it with a `sense` of -1, between two planes through the axis `sweep` [rad]
    apart, and short of a plane across the line.

    '''

    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeHalfSpace, BRepPrimAPI_MakePrism
    from OCP.gp import gp_Dir, gp_Pln, gp_Pnt, gp_Vec

    outline = BRepBuilderAPI_MakePolygon()
    for angle, radius in ((0.0, 0.0), (0.0, size), (0.5 * sweep, size / math.cos(0.5 * sweep)), (sweep, size)):
        outline.Add(gp_Pnt(min(start, start + sense * size), radius * math.sin(angle), radius * math.cos(angle)))
    outline.Close()
    solid = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(outline.Wire()).Face(), gp_Vec(size, 0.0, 0.0)).Shape()
    plane = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(*corner), gp_Dir(*along)), -2.0 * size, 2.0 * size, -2.0 * size, 2.0 * size).Face()
    inside = BRepPrimAPI_MakeHalfSpace(plane, gp_Pnt(*(corner - 10.0 * along))).Solid()
    common = BRepAlgoAPI_Common(solid, inside)
    return common.Shape()

def straightened(body):

    '''

    A passage turned round the axis onto y = 0, so its middle is a plane of symmetry.

    Each point turns by the angle of the passage's middle line at its own place along the wall, so the width the passage opens round
    the axis stays what it is at every place.

    '''

    from scipy.spatial import cKDTree

    x, y, z = np.moveaxis(body.grid, -1, 0)
    r, angle = np.hypot(y, z), np.arctan2(y, z)
    middle = np.unwrap(np.angle(np.exp(1j * angle).mean(axis = 0)))
    # The middle line runs on straight past both ends, whose sections lean over it
    along = np.stack([x.mean(axis = 0), r.mean(axis = 0), middle], axis = -1)
    along = np.vstack([along[0] + 3.0 * (along[0] - along[1]), along, along[-1] + 3.0 * (along[-1] - along[-2])])
    fine = np.linspace(0.0, len(along) - 1.0, 100 * len(along))
    line = np.stack([np.interp(fine, np.arange(len(along)), values) for values in along.T], axis = -1)
    _, nearest = cKDTree(line[:, :2]).query(np.stack([x, r], axis = -1).reshape(-1, 2))
    away = angle - line[nearest, 2].reshape(x.shape)
    body.grid = np.stack([x, r * np.sin(away), r * np.cos(away)], axis = -1)
    # The kernel caps each end with a plane
    for end in (0, -1):
        points = body.grid[:, end]
        middle = points.mean(axis = 0)
        normal = np.linalg.svd(points - middle, full_matrices = False)[2][-1]
        body.grid[:, end] = points - np.outer((points - middle) @ normal, normal)
    return body

def mirrored(shape):

    '''A solid end for end along the axis, so an inlet at the aft end is solved as an outlet at the forward one is.'''

    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf

    across = gp_Trsf()
    across.SetMirror(gp_Ax2(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(1.0, 0.0, 0.0)))
    return BRepBuilderAPI_Transform(shape, across, True).Shape()

def slivers(shape, planes: list, largest: float) -> tuple:

    '''The sets of faces that touch no others but at the planes and come to less than `largest` [mm^2], and the faces on the planes.'''

    from OCP.BRep import BRep_Tool
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_VERTEX
    from OCP.TopoDS import TopoDS

    flat, walls, found = [], [], []
    for face in fusedPart._shapesOf(shape, TopAbs_FACE):
        places = (BRep_Tool.Pnt_s(TopoDS.Vertex(vertex)) for vertex in fusedPart._shapesOf(face, TopAbs_VERTEX))
        corners = np.array([[place.X(), place.Y(), place.Z()] for place in places])
        onOne = any(np.all(np.abs((corners - point) @ inward) < 1e-3) for point, inward in planes)
        (flat if onOne else walls).append((face, fusedPart._shapesOf(face, TopAbs_EDGE)))
    while walls:
        group = [walls.pop()]
        for _, edges in group:
            beside = [wall for wall in walls if any(edge.IsSame(other) for edge in wall[1] for other in edges)]
            walls = [wall for wall in walls if not any(wall is other for other in beside)]
            group += beside
        if sum(fusedPart.sizesOf(face)[1] for face, _ in group) < largest:
            found.append(group)
    return found, flat

def withoutSlivers(shape, planes: list, largest: float = 0.5):

    '''

    A cut solid with every sliver filled whose walls come to less than `largest` [mm^2].

    The part fills the hollows that bodies crossing at a shallow angle shut in. A cut opens one to its plane, where it is a hole and
    no longer a hollow.

    '''

    from OCP.BRepTools import BRepTools_ReShape
    from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_WIRE

    if not slivers(shape, planes, largest)[0]:
        return shape
    # Each body leaves its own face on a plane. Joined into one, the sliver is a hole in it
    joined = ShapeUpgrade_UnifySameDomain(shape, False, True, False)
    joined.Build()
    (found, flat), mended = slivers(joined.Shape(), planes, largest), BRepTools_ReShape()
    for group in found:
        rims = [edge for _, edges in group for edge in edges]
        for face, _ in group:
            mended.Remove(face)
        for face, _ in flat:
            for wire in fusedPart._shapesOf(face, TopAbs_WIRE):
                if any(edge.IsSame(rim) for edge in fusedPart._shapesOf(wire, TopAbs_EDGE) for rim in rims):
                    mended.Remove(wire)
    filled = mended.Apply(joined.Shape())
    if not fusedPart._isValid(filled) or abs(fusedPart.sizesOf(filled)[0] / fusedPart.sizesOf(shape)[0] - 1.0) > 1e-4:
        raise RuntimeError('a sliver is more than a hole in the planes it is cut by')
    print(f'filled {len(found)} slivers of less than {largest} mm^2', flush = True)
    return filled

class WedgePart(fusedPart.ExactPart):

    '''

    The metal in the wedge. Each body is cut to it before they are joined: the kernel loses the whole of some joined parts in the cut.

    '''

    def __init__(self, bodies, report, keep, turned: float):

        self.keep, self.turned = keep, math.radians(turned)
        super().__init__(bodies, report)

    def moved(self, shape, angle: float):

        '''A shape turned about the axis [rad]. Angles are counted from z toward y, against the sense of a turn about x.'''

        from OCP.gp import gp_Trsf
        from OCP.TopLoc import TopLoc_Location

        turn = gp_Trsf()
        turn.SetRotation(self.axis, angle)
        return shape.Moved(TopLoc_Location(turn))

    def _fuse(self, metal: list, trims: list) -> None:

        from OCP.BRepAlgoAPI import BRepAlgoAPI_Common

        pieces = [self._boolean(BRepAlgoAPI_Common(), [self.moved(body, self.turned)], [self.keep]) for body in metal]
        super()._fuse([piece for piece in pieces if fusedPart.sizesOf(piece)[0] > 0.0], trims)

    def opened(self, turns: list, planes: list) -> None:

        '''

        The bores and the channels cut out. The kernel can drop a body from a join or miss a cut and say nothing, so the volume is held to
        the mesh kernel's, and the cuts are made again in the other order and with the channels' seams elsewhere until it is right.

        '''

        from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut

        mesh = fusedPart.MeshPart(self.bodies)
        metal, part = (solid.rotate([math.degrees(self.turned), 0.0, 0.0]) for solid in (mesh.metal, mesh.part))
        for point, inward in planes:
            metal, part = (solid.trim_by_plane(list(map(float, inward)), float(np.dot(point, inward))) for solid in (metal, part))

        def off(shape, solid, what: str) -> bool:

            exact, meshed = 1e-3 * fusedPart.sizesOf(shape)[0], 1e-3 * solid.volume()
            print(f'{what} {exact:.2f} cm^3, by the mesh kernel {meshed:.2f}', flush = True)
            return abs(exact / meshed - 1.0) > 0.005

        if off(self.shape, metal, 'joined'):
            raise RuntimeError('the exact kernel has lost a body')
        joined, bores = self.shape, [self.moved(bore, self.turned) for bore in self.bores]
        for attempt in range(fusedPart.pitchAttempts):
            channel = self.pitch[0] if attempt < 2 else self._swept(fusedPart.reseamed(self.bodies.pitch[0], attempt // 2, 0))
            channels = [self.moved(channel, -angle) for angle in turns]
            self.shape = joined
            for tools in (bores, channels)[::1 if attempt % 2 == 0 else -1]:
                self.shape = self._boolean(BRepAlgoAPI_Cut(), [self.shape], tools)
            self.shape = withoutSlivers(fusedPart._withoutSpecks(self.shape)[0], planes)
            if not off(self.shape, part, 'cut'):
                return
        raise RuntimeError('the exact kernel has missed a cut')

def main(run: str, folder: str, sharp: bool = False, side: str = 'outlet', sliced: bool = False, turned: float = 0.0,
         neck: float = 3.0) -> None:

    began = time.time()
    with open(run, 'rb') as handle:
        nozzle = pickle.load(handle)
    nozzle.placedPorts, nozzle.placedMark, nozzle.printDatums = None, None, 'off'
    bodies = fusedPart.partBodies(nozzle, 'cut')
    line, sense = getattr(nozzle, f'{side}Line'), 1.0 if side == 'outlet' else -1.0
    needed = {'jacket', f'{side} volute shell', f'{side} line'}
    fillets = set() if sharp else {f'{side} volute aft blend', f'{side} volute forward blend', f'{side} line blend'}
    # A fillet that stops where its corner jumps is a body to each run, numbered after its name
    bodies.metal = [body for body in bodies.metal if body.name.rstrip(' 0123456789') in needed | fillets]
    bodies.bores = [body for body in bodies.bores if body.name in (f'{side} volute bore', f'{side} line bore')]
    bodies.pitch = [body for body in bodies.pitch if body.name == 'channel']
    bodies.supports, bodies.trims, bodies.mark = [], [], None
    bodies.pitch = [straightened(body) for body in bodies.pitch]
    pitch = 2.0 * math.pi / bodies.copies
    # From one channel's middle to another's, or to the middle of the rib beside it
    sweep = 0.5 * pitch if sliced else pitch * round(math.radians(60.0) / pitch)
    shroud = next(body for body in bodies.metal if body.name == f'{side} volute shell').grid
    stations = -1e3 * sense * np.asarray(nozzle.xRegenNozzleTrimmed, dtype = float)
    necked = side == 'outlet' and 'injector' not in (nozzle.interfaceFlanges or {})
    if necked:
        # On the gas side's line, as a flange's own neck would stand. It starts inside the hot wall, and it stands off the foot of a
        # climb that leaves the line slowly, whose surface would graze it and leave Gmsh a sliver
        start, stop = stations.max() - 5.0, (sense * shroud[..., 0]).max() + 20.0
        inner = 1e3 * float(nozzle.rRegenNozzleTrimmed[int(np.argmax(stations))]) + 0.3
        corners = [(start, inner), (start, inner + 0.5), (start + 10.0, inner + neck), (stop, inner + neck), (stop, inner)]
        corners = np.array(corners)
        sides = np.stack([corners, np.roll(corners, -1, axis = 0)], axis = 1)
        bodies.metal.append(fusedPart.Revolved('neck', [tuple(pair.T) for pair in sides]))
    assert needed <= {body.name for body in bodies.metal} and len(bodies.bores) == 2 and len(bodies.pitch) == 1
    print('fillets:', sorted(body.name for body in bodies.metal if ' blend' in body.name), flush = True)

    start = float((sense * shroud[..., 0]).min()) - behind
    along = np.array([-line.direction[0], line.direction[1], line.direction[2]], dtype = float)
    scroll = 1e3 * np.array([-line.face[0], line.face[1], line.face[2]]) - 1e3 * line.length * along
    corner = scroll + reach * along
    part = WedgePart(bodies, lambda step: print(f'{time.time() - began:.0f} s', step, flush = True),
                     wedge(sense * start, corner, along, sweep, sense), turned)
    origin, last = np.zeros(3), np.array([0.0, math.sin(sweep), math.cos(sweep)])
    planes = [(np.array([sense * start, 0.0, 0.0]), np.array([sense, 0.0, 0.0])), (origin, np.array([0.0, 1.0, 0.0])),
              (origin, np.array([0.0, -last[2], last[1]])), (corner, -along)]
    # Angles run from z toward y
    turns = pitch * np.arange(-1.0, round(sweep / pitch) + 2.0)
    part.opened(turns, planes)
    channel = bodies.pitch[0].grid
    # Where the channel opens into the scroll, its last three diameters
    centers = np.stack([sense * channel[..., 0].mean(axis = 0), np.hypot(channel[..., 1], channel[..., 2]).mean(axis = 0)], axis = -1)
    order = slice(None) if centers[-1, 0] > centers[0, 0] else slice(None, None, -1)
    left = np.concatenate([np.cumsum(np.linalg.norm(np.diff(centers[order], axis = 0), axis = 1)[::-1])[::-1], [0.0]])
    bore = 2.0 * np.linalg.norm(channel[:, order][:, -1] - channel[:, order][:, -1].mean(axis = 0), axis = -1).mean()
    ending = centers[order][left < 3.0 * bore]
    mouth = np.stack([ending.min(axis = 0) - 0.6 * bore, ending.max(axis = 0) + 0.6 * bore], axis = -1)
    part.shape = part.shape if side == 'outlet' else mirrored(part.shape)
    corner, along = corner * [sense, 1.0, 1.0], along * [sense, 1.0, 1.0]
    os.makedirs(folder, exist_ok = True)
    part.write(os.path.join(folder, 'cut.step'))
    loads, metal = ringLoads(nozzle), nozzle.material
    # Each fillet's face, on a grid fine enough to tell a mesh's nodes on it
    drawn = {}
    for body in bodies.metal:
        if ' blend' in body.name and hasattr(body, 'grid'):
            rows = np.concatenate([body.grid, body.grid[:, :1]], axis = 1) if body.ring else body.grid
            fine = np.linspace(0.0, rows.shape[1] - 1.0, 8 * rows.shape[1])
            low = np.minimum(fine.astype(int), rows.shape[1] - 2)
            share = (fine - low)[None, :, None]
            rows = rows[:, low] * (1.0 - share) + rows[:, low + 1] * share
            x, y, z = np.moveaxis(0.5 * np.concatenate([2.0 * rows, rows + np.roll(rows, 1, axis = 0)]), -1, 0)
            c, s = math.cos(math.radians(turned)), math.sin(math.radians(turned))
            drawn[body.name] = np.stack([sense * x, c * y - s * z, c * z + s * y], axis = -1)
    np.savez_compressed(os.path.join(folder, 'fillets.npz'), **drawn)
    axial, shell = np.asarray(loads['axial']), np.asarray(nozzle.shellThicknessTrimmed, dtype = float)
    _, pull, _ = jacketStresses(axial, loads['gasRadius'], loads['gasPressure'], loads['channelDepth'], loads['hotWall'], shell,
                                loads['coolantPressure'], loads['beyond'])
    k = int(np.argmin(np.abs(stations - start)))
    ring = 2.0 * math.pi * (loads['gasRadius'][k] + loads['hotWall'] + 0.5 * loads['channelDepth'][k]) * (loads['hotWall'] + shell[k])
    results = nozzle.coolantCircuitSolution.up.results if nozzle.coolantCircuitSolution else nozzle.channelThermalResults
    # The solver reads the stations from the held end back
    order = np.argsort(-stations)
    pressure, coolant = ((nozzle.coolantExitPressure, nozzle.coolantExitTemperature) if side == 'outlet'
                         else (nozzle.coolantInitialPressure, nozzle.coolantInitialTemperature))
    given = {
        # Nothing joins a jacket's aft end without an extension, so there the part is held by its jacket
        'held': 'jacket' if side == 'inlet' and 'extension' not in (nozzle.interfaceFlanges or {}) else 'rim',
        'neck': neck if necked else None, 'start': start, 'turned': turned, 'sweep': sweep,
        'lineCorner': corner.tolist(), 'lineDirection': along.tolist(),
        'lineBore': 1e3 * line.bore, 'lineWall': 1e3 * line.wallThickness, 'jointWall': 1e3 * line.jointWall,
        'thickenedTo': 1e3 * line.thickenedTo, 'scrollBore': 1e3 * line.scrollBore, 'scrollWall': 1e3 * line.scrollWall,
        # Where the gas presses the two sides together, it is counted as nothing
        'axialForce': max(float(pull[k] * ring * sweep / (2.0 * math.pi)), 0.0),
        'mouth': mouth.tolist(), 'channelAngles': np.degrees(turns).tolist(), 'pressure': float(pressure),
        'coolant': float(coolant), 'yieldStrength': strengths(metal, 293.15)[0], 'material': metal,
        'hotWall': {name: (scale * np.asarray(values, dtype = float)[order]).tolist() for name, scale, values in (
            ('axial', 1.0, stations), ('radius', 1e3, loads['gasRadius']), ('gasPressure', 1.0, loads['gasPressure']),
            ('temperature', 1.0, loads['hotWallTemperature']), ('gasFilm', 1.0, results['exhaustConvectiveHeatTransferCoef']),
            ('gasDrives', 1.0, results['drivingTemperature']), ('coolantFilm', 1.0, results['coolantConvectiveHeatTransferCoef']),
            ('coolant', 1.0, results['temperature']))},
        'margins': [{'label': margin.label, 'stress': margin.stress, 'strength': margin.strength, 'factor': margin.factor,
                     'value': margin.value} for margin in nozzle.structuralMargins if side in margin.body and margin.quantity == 'stress'],
        'blends': [{'name': blend.name, 'radius': np.ravel(blend.radius).tolist()[:1], 'factor': float(np.max(blend.factor))}
                   for blend in nozzle.jointBlends if blend.name.startswith(side)]}
    with open(os.path.join(folder, 'cut.json'), 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(given, handle, indent = 1)
        handle.write('\n')
    print(f'{time.time() - began:.0f} s done', flush = True)

if __name__ == '__main__':
    asked = {name: float(value) for name, value in (entry.split('=') for entry in sys.argv[3:] if '=' in entry)}
    main(sys.argv[1], sys.argv[2], 'sharp' in sys.argv[3:], 'inlet' if 'inlet' in sys.argv[3:] else 'outlet', 'slice' in sys.argv[3:],
         **asked)
