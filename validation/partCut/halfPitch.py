# -- Half a Channel of the Cut -- #

'''

One slice of the cut `cut.py` makes, from the middle of a channel to the middle of the rib beside it, clear of the line. It is small
enough to mesh the 1 mm walls at the channels' mouth finely, which the whole cut is not. Both its planes are planes of symmetry as
far as the scroll's taper is slow.

Turned to stand on y = 0, so `solve.py` takes it as it takes the cut:

    python halfPitch.py <cut's folder> <slice's folder> [angle, degrees]
    python solve.py <slice's folder> 4 5 mouth=0.4

The angle is a channel's middle, 30 degrees round from the line unless given.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import sys

# Third-party imports
import gmsh
import numpy as np

def main(source: str, folder: str, angle: float = 30.0, size: float = 900.0) -> None:

    with open(os.path.join(source, 'cut.json'), encoding = 'utf-8') as handle:
        given = json.load(handle)
    turns = np.sort(np.array(given['channelAngles']))
    middle, half = turns[np.argmin(np.abs(turns - angle))], 0.5 * math.radians(np.diff(turns).min())
    os.makedirs(folder, exist_ok = True)
    gmsh.initialize()
    try:
        gmsh.option.setNumber('General.Terminal', 0)
        occ = gmsh.model.occ
        part = occ.importShapes(os.path.join(source, 'cut.step'))
        # An angle round x is counted from z toward y, against the turn's own sense
        occ.rotate(part, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, math.radians(middle))
        ahead, corners = given['start'] - 1.0, [(0.0, 0.0), (0.0, size), (size * math.sin(half), size * math.cos(half))]
        points = [occ.addPoint(ahead, y, z) for y, z in corners]
        edges = [occ.addLine(points[k], points[(k + 1) % 3]) for k in range(3)]
        wedge = occ.extrude([(2, occ.addPlaneSurface([occ.addCurveLoop(edges)]))], size, 0.0, 0.0)
        kept, _ = occ.intersect(part, [entry for entry in wedge if entry[0] == 3])
        occ.synchronize()
        volumes = [occ.getMass(*entry) for entry in kept]
        print(len(kept), 'solids of', np.round(volumes, 1), 'mm^3')
        gmsh.write(os.path.join(folder, 'cut.step'))
    finally:
        gmsh.finalize()
    given.update(sweep = half, axialForce = half / given['sweep'] * given['axialForce'], clocked = given.get('turned', 0.0) + float(middle))
    with open(os.path.join(folder, 'cut.json'), 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(given, handle, indent = 1)
        handle.write('\n')
    turned, c, s = {}, math.cos(math.radians(middle)), math.sin(math.radians(middle))
    with np.load(os.path.join(source, 'fillets.npz')) as grids:
        for name in grids.files:
            x, y, z = np.moveaxis(grids[name], -1, 0)
            turned[name] = np.stack([x, c * y - s * z, c * z + s * y], axis = -1)
    np.savez_compressed(os.path.join(folder, 'fillets.npz'), **turned)

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], *(float(value) for value in sys.argv[3:4]))
