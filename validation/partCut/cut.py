# -- A Cut of the Fused Part at a Volute -- #

'''

The exact solid the finite elements of `solve.py` are laid in: the part round its outlet volute, from the plane the line leaves in
to a channel 60 degrees round, with the line, the fillets, the channels and the jacket under them.

The bodies are the fused part's own (`NOVA.fusedPart.partBodies`), joined and cut by the same exact kernel. Instruments' ports,
interface flanges and the mark are left out. The line stops short of its fitting and the jacket 70 mm aft of the volute.

Run in NOVA's environment on a run whose blends are on:

    python cut.py <run>.pkl <folder> [sharp] [turned=120]

Writes <folder>/cut.step, in millimeters, and <folder>/cut.json with what the solution is loaded by and compared with. With
`sharp` the fillets are left out. `turned=` starts the wedge that many degrees round from the line, a whole number of channels, for
`halfPitch.py` to take a slice from.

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

sweep = math.radians(60.0)      # a channel's middle, as y = 0 is, with 60 channels
behind, reach = 70.0, 150.0     # [mm] of jacket aft of the volute, and of line from the scroll's axis

def wedge(start: float, corner: np.ndarray, along: np.ndarray, size: float = 900.0):

    '''The space the cut keeps: forward of `start`, between the two planes through the axis, short of a plane across the line.'''

    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeHalfSpace, BRepPrimAPI_MakePrism
    from OCP.gp import gp_Dir, gp_Pln, gp_Pnt, gp_Vec

    outline = BRepBuilderAPI_MakePolygon()
    for angle, radius in ((0.0, 0.0), (0.0, size), (0.5 * sweep, size / math.cos(0.5 * sweep)), (sweep, size)):
        outline.Add(gp_Pnt(start, radius * math.sin(angle), radius * math.cos(angle)))
    outline.Close()
    solid = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(outline.Wire()).Face(), gp_Vec(size, 0.0, 0.0)).Shape()
    plane = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(*corner), gp_Dir(*along)), -2.0 * size, 2.0 * size, -2.0 * size, 2.0 * size).Face()
    inside = BRepPrimAPI_MakeHalfSpace(plane, gp_Pnt(*(corner - 10.0 * along))).Solid()
    common = BRepAlgoAPI_Common(solid, inside)
    return common.Shape()

def main(run: str, folder: str, sharp: bool = False, turned: float = 0.0) -> None:

    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut
    from OCP.gp import gp_Trsf
    from OCP.TopLoc import TopLoc_Location

    began = time.time()
    with open(run, 'rb') as handle:
        nozzle = pickle.load(handle)
    nozzle.placedPorts, nozzle.interfaceFlanges, nozzle.placedMark, nozzle.printDatums = None, None, None, 'off'
    bodies = fusedPart.partBodies(nozzle, 'cut')
    line = nozzle.outletLine
    wanted = {'jacket', 'outlet volute shell', 'outlet line'} | (set() if sharp else {
        'outlet volute aft blend', 'outlet volute forward blend', 'outlet line blend'})
    bodies.metal = [body for body in bodies.metal if body.name in wanted]
    bodies.bores = [body for body in bodies.bores if body.name in ('outlet volute bore', 'outlet line bore')]
    bodies.pitch = [body for body in bodies.pitch if body.name == 'channel']
    bodies.supports, bodies.trims, bodies.mark = [], [], None
    assert {body.name for body in bodies.metal} == wanted and len(bodies.bores) == 2 and len(bodies.pitch) == 1

    part = fusedPart.ExactPart(bodies, report = lambda step: print(f'{time.time() - began:.0f} s', step, flush = True))
    shroud = next(body for body in bodies.metal if body.name == 'outlet volute shell').grid
    start = float(shroud[..., 0].min()) - behind
    along = np.array([-line.direction[0], line.direction[1], line.direction[2]], dtype = float)
    scroll = 1e3 * np.array([-line.face[0], line.face[1], line.face[2]]) - 1e3 * line.length * along
    corner = scroll + reach * along
    if turned:
        # Angles are counted from z toward y, against the sense of a turn about x
        back = gp_Trsf()
        back.SetRotation(part.axis, math.radians(turned))
        part.shape = part.shape.Moved(TopLoc_Location(back))
        part.bores = [bore.Moved(TopLoc_Location(back)) for bore in part.bores]
    shape = part._boolean(BRepAlgoAPI_Common(), [part.shape], [wedge(start, corner, along)])
    print(f'{time.time() - began:.0f} s cut to the wedge', flush = True)
    shape = part._boolean(BRepAlgoAPI_Cut(), [shape], part.bores)
    channel = bodies.pitch[0].grid
    middle = math.atan2(float(channel[..., 1].mean()), float(channel[..., 2].mean()))
    pitch = 2.0 * math.pi / bodies.copies
    turns = []
    for k in range(bodies.copies):
        # A turn about x by a takes the angle from z toward y down by a
        angle = math.remainder(middle - k * pitch, 2.0 * math.pi)
        if -1.5 * pitch < angle < sweep + 1.5 * pitch:
            rotation = gp_Trsf()
            rotation.SetRotation(part.axis, k * pitch)
            turns.append((angle, part.pitch[0].Moved(TopLoc_Location(rotation))))
    shape = part._boolean(BRepAlgoAPI_Cut(), [shape], [entry[1] for entry in turns])
    shape, filled = fusedPart._withoutSpecks(shape)
    print(f'{time.time() - began:.0f} s cut {len(turns)} channels, volume {1e-3 * fusedPart.sizesOf(shape)[0]:.1f} cm^3', flush = True)

    part.shape = shape
    os.makedirs(folder, exist_ok = True)
    part.write(os.path.join(folder, 'cut.step'))
    loads, metal = ringLoads(nozzle), nozzle.material
    # Each fillet's face, on a grid fine enough to tell a mesh's nodes on it
    drawn = {}
    for body in bodies.metal:
        if body.name.endswith('blend') and hasattr(body, 'grid'):
            rows = np.concatenate([body.grid, body.grid[:, :1]], axis = 1) if body.ring else body.grid
            fine = np.linspace(0.0, rows.shape[1] - 1.0, 8 * rows.shape[1])
            low = np.minimum(fine.astype(int), rows.shape[1] - 2)
            share = (fine - low)[None, :, None]
            rows = rows[:, low] * (1.0 - share) + rows[:, low + 1] * share
            x, y, z = np.moveaxis(0.5 * np.concatenate([2.0 * rows, rows + np.roll(rows, 1, axis = 0)]), -1, 0)
            c, s = math.cos(math.radians(turned)), math.sin(math.radians(turned))
            drawn[body.name] = np.stack([x, c * y - s * z, c * z + s * y], axis = -1)
    np.savez_compressed(os.path.join(folder, 'fillets.npz'), **drawn)
    axial, shell = np.asarray(loads['axial']), np.asarray(nozzle.shellThicknessTrimmed, dtype = float)
    _, pull, _ = jacketStresses(axial, loads['gasRadius'], loads['gasPressure'], loads['channelDepth'], loads['hotWall'], shell,
                                loads['coolantPressure'], loads['beyond'])
    k = int(np.argmin(np.abs(-1e3 * axial - start)))
    ring = 2.0 * math.pi * (loads['gasRadius'][k] + loads['hotWall'] + 0.5 * loads['channelDepth'][k]) * (loads['hotWall'] + shell[k])
    results = nozzle.coolantCircuitSolution.up.results if nozzle.coolantCircuitSolution else nozzle.channelThermalResults
    given = {
        'start': start, 'turned': turned, 'sweep': sweep, 'lineCorner': corner.tolist(), 'lineDirection': along.tolist(),
        'lineBore': 1e3 * line.bore, 'lineWall': 1e3 * line.wallThickness, 'jointWall': 1e3 * line.jointWall,
        'thickenedTo': 1e3 * line.thickenedTo, 'scrollBore': 1e3 * line.scrollBore, 'scrollWall': 1e3 * line.scrollWall,
        'axialForce': float(pull[k] * ring * sweep / (2.0 * math.pi)),
        'channelAngles': [math.degrees(angle) for angle, _ in turns], 'pressure': float(nozzle.coolantExitPressure),
        'coolant': float(nozzle.coolantExitTemperature), 'yieldStrength': strengths(metal, 293.15)[0], 'material': metal,
        'hotWall': {'axial': (-1e3 * np.asarray(loads['axial'])).tolist(), 'radius': (1e3 * np.asarray(loads['gasRadius'])).tolist(),
                    'gasPressure': np.asarray(loads['gasPressure']).tolist(), 'temperature': np.asarray(loads['hotWallTemperature']).tolist(),
                    'gasFilm': np.asarray(results['exhaustConvectiveHeatTransferCoef']).tolist(),
                    'gasDrives': np.asarray(results['drivingTemperature']).tolist(),
                    'coolantFilm': np.asarray(results['coolantConvectiveHeatTransferCoef']).tolist(),
                    'coolant': np.asarray(results['temperature']).tolist()},
        'margins': [{'label': margin.label, 'stress': margin.stress, 'strength': margin.strength, 'factor': margin.factor,
                     'value': margin.value} for margin in nozzle.structuralMargins if 'outlet' in margin.body and margin.quantity == 'stress'],
        'blends': [{'name': blend.name, 'radius': np.ravel(blend.radius).tolist()[:1], 'factor': float(np.max(blend.factor))}
                   for blend in nozzle.jointBlends if blend.name.startswith('outlet')]}
    with open(os.path.join(folder, 'cut.json'), 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(given, handle, indent = 1)
        handle.write('\n')
    print(f'{time.time() - began:.0f} s done', flush = True)

if __name__ == '__main__':
    turns = [float(value.split('=')[1]) for value in sys.argv[3:] if value.startswith('turned=')]
    main(sys.argv[1], sys.argv[2], 'sharp' in sys.argv[3:], *turns)
