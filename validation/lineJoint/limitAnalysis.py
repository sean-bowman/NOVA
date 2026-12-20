# -- Limit Analysis of a Line's Joint to a Ring Scroll -- #

'''

The pressure, or the moment at a fitting, at which the joint between a feed line and its scroll
collapses, from a three-dimensional finite-element limit analysis in Gmsh and CalculiX. A cross-check
of the closed forms NOVA sizes the joint with (`NOVA.structuralMargins`).

The model is the joint in its own frame: the scroll's bore along y, straight, and the line's along z,
with the ball the line starts in, the thicker wall round it and the taper back to the line's own wall,
as `NOVA.feedLines` draws them. A plain tee, the line running on both ways, stands in for the published
cases. The metal is elastic and perfectly plastic by von Mises, displacements are small, and the
pressure acts on every bore with the ends closed, so the load the solution stops converging at is the
limit load. Every stress is over the yield strength and every length is in millimeters.

Under pressure alone both planes through the two bores' axes are planes of symmetry and a quarter is
solved. A moment at the line's end leaves one of them, so a half is, with the scroll's ends held and the
pressure kept at its design value while the moment grows.

    python limitAnalysis.py cases.json results/limitLoads.json [name ...]

runs the cases named, or all of them, and writes what each gave. It needs the `gmsh` module and
CalculiX's `ccx`, whose path the CCX environment variable gives.

What the model leaves out: the scroll's own curvature, the taper of its section away from the throat, the
jacket and any skirt it stands on, and the small offset of the line's axis from the scroll's where the line
leans. The first two change the geometry by a few percent over the length that matters; the jacket and the
skirt stiffen it.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import shutil
import subprocess
import sys
import time

# Third-party imports
import gmsh
import numpy as np

ccx = os.environ.get('CCX') or shutil.which('ccx') or 'ccx'
modulus, poisson = 600.0, 0.33      # [-] over the yield strength, about GRCop-42's
ballOpening = math.radians(35.0)    # [rad] as NOVA.feedLines cuts the ball's far side
ballLift = 0.06                     # [-] of the scroll's radius, as NOVA.feedLines stands the ball off its inner line
arcPoints = 24                      # chords the ball's profile is drawn with
stalled = 300.0                     # [s] without a word from CalculiX, after which a collapsed solution is let go

#----------------------------------------------------------------------#
# -- The mesh -- #
#----------------------------------------------------------------------#

def _turned(corners: list, sweep: float) -> list:

    '''The solid a polygon of (radius, z) corners sweeps about z, from the plane y = 0 through an angle [rad].'''

    occ = gmsh.model.occ
    points = [occ.addPoint(radius, 0.0, z) for radius, z in corners]
    edges = [occ.addLine(points[k], points[(k + 1) % len(points)]) for k in range(len(points))]
    face = occ.addPlaneSurface([occ.addCurveLoop(edges)])
    if sweep < 0.0:
        # From the plane x = 0 round, for the half the plane y = 0 cuts through the middle of
        occ.rotate([(2, face)], 0, 0, 0, 0, 0, 1, 0.5 * sweep)
        sweep = -sweep
    return [entity for entity in occ.revolve([(2, face)], 0, 0, 0, 0, 0, 1, sweep) if entity[0] == 3]

def dimensions(case: dict) -> dict:

    '''A case with everything it leaves out filled in: the ball's place, the thickened stretch and the model's ends [mm].'''

    r, s, R, t = (case[key] for key in ('scrollRadius', 'scrollWall', 'lineRadius', 'lineWall'))
    joint = case.get('jointWall', t)
    full = {'kind': 'joint', 'jointWall': joint, 'load': 'pressure', **case}
    full['offset'] = case.get('offset', R - (1.0 - ballLift) * r if R > r else 0.0)
    full['hold'] = r + s + math.sqrt((2.0 * R + joint) * joint) if joint > t else r + s
    full['taper'] = 3.0 * (joint - t)
    full['lineEnd'] = case.get('lineEnd', full['hold'] + full['taper'] + 5.0 * math.sqrt(R * t))
    full['scrollEnd'] = case.get('scrollEnd', R + joint + 7.0 * math.sqrt(r * s))
    return full

def mesh(case: dict) -> tuple:

    '''

    A second-order tetrahedral mesh of a case.

    Returns:
    --------
    tuple
        Nodes (n, 3) [mm] and elements (m, 10) of node indices in CalculiX's order.

    '''

    occ = gmsh.model.occ
    r, s, R, t, joint = (case[key] for key in ('scrollRadius', 'scrollWall', 'lineRadius', 'lineWall', 'jointWall'))
    zc, top, end = case['offset'], case['lineEnd'], case['scrollEnd']
    half = case['load'] != 'pressure'
    sweep = 0.5 * math.pi if not half else (-math.pi if case['load'] == 'momentAlongScroll' else math.pi)

    def scroll(radius: float) -> list:

        # Along y one way, or both ways where the moment bends the line toward the scroll's ends
        start = -end if case['load'] == 'momentAlongScroll' else 0.0
        return [(3, occ.addCylinder(0, start, 0, 0, end - start, 0, radius))]

    if case['kind'] == 'joint':
        far, along, across = R * math.cos(ballOpening) + t, R + t, R + joint
        depth = np.linspace(-far, 0.0, arcPoints + 1)
        outside = [(0.0, zc - far)] + [(across * math.sqrt(max(1.0 - (z / along)**2, 0.0)), zc + z) for z in depth]
        outside += [(across, case['hold'])]
        outside += [(R + t, case['hold'] + case['taper'])] if joint > t else []
        outside += [(R + t, top), (0.0, top)]
        depth = np.linspace(-R * math.cos(ballOpening), 0.0, arcPoints + 1)
        inside = [(0.0, zc + depth[0])] + [(math.sqrt(max(R**2 - z**2, 0.0)), zc + z) for z in depth] + [(R, top), (0.0, top)]
    else:
        outside = [(0.0, -top), (R + t, -top), (R + t, top), (0.0, top)]
        inside = [(0.0, -top), (R, -top), (R, top), (0.0, top)]
    metal, bore = _turned(outside, sweep), _turned(inside, sweep)
    if case['kind'] != 'cylinder':
        reach = 4.0 * (R + r)
        box = {'pressure': (0, 0, -reach, reach, 2 * end, 2 * reach), 'momentAlongScroll': (0, -2 * end, -reach, reach, 4 * end, 2 * reach),
               'momentAcrossScroll': (-reach, 0, -reach, 2 * reach, 2 * end, 2 * reach)}[case['load']]
        tubes = []
        for radius in (r + s, r):
            tubes.append(occ.intersect(scroll(radius), [(3, occ.addBox(*box))])[0])
        metal, bore = occ.fuse(tubes[0], metal)[0], occ.fuse(tubes[1], bore)[0]
    occ.cut(metal, bore)
    occ.synchronize()
    solids = gmsh.model.getEntities(3)
    if len(solids) > 1:
        # A sliver the ball's flat end can leave inside the scroll is no part of the joint
        keep = max(solids, key = lambda entity: occ.getMass(*entity))
        occ.remove([entity for entity in solids if entity != keep], recursive = True)
        occ.synchronize()

    # Fine round the crotch, where the two bores' walls meet, and coarser away from it
    near = case['nearSize']
    crotch = f'sqrt((abs(y)-{R})*(abs(y)-{R}) + (z-{r})*(z-{r}) + 0.6*x*x)' if case['kind'] != 'cylinder' else '0'
    field = gmsh.model.mesh.field
    field.add('MathEval', 1)
    field.setString(1, 'F', f'min({case["farSize"]}, {near} + 0.35*max(0, {crotch} - {2.0*max(joint, s, 0.3*r)}))')
    field.setAsBackgroundMesh(1)
    for option in ('MeshSizeExtendFromBoundary', 'MeshSizeFromPoints', 'MeshSizeFromCurvature'):
        gmsh.option.setNumber(f'Mesh.{option}', 0)
    gmsh.option.setNumber('Mesh.Algorithm3D', 10)
    gmsh.model.mesh.generate(3)
    gmsh.model.mesh.optimize('Netgen')
    gmsh.model.mesh.setOrder(2)
    tags, places, _ = gmsh.model.mesh.getNodes()
    _, _, connected = gmsh.model.mesh.getElements(3)
    connected = connected[0].astype(int).reshape(-1, 10)
    used, flat = np.unique(connected, return_inverse = True)
    order = np.argsort(tags)
    nodes = places.reshape(-1, 3)[order[np.searchsorted(tags[order], used)]]
    # Gmsh numbers the last two mid-edge nodes the other way round from CalculiX
    return nodes, flat.reshape(-1, 10)[:, [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]]

#----------------------------------------------------------------------#
# -- The deck -- #
#----------------------------------------------------------------------#

# The corners of each face of a tetrahedron, as CalculiX numbers the faces
faceCorners = {1: (0, 1, 2), 2: (0, 3, 1), 3: (1, 3, 2), 4: (2, 3, 0)}

def skin(elements: np.ndarray) -> np.ndarray:

    '''The faces on the outside of a mesh, (element, face number, three corner nodes) a row.'''

    rows = np.vstack([np.column_stack([np.arange(len(elements)), np.full(len(elements), number), elements[:, corners]])
                      for number, corners in faceCorners.items()])
    key = np.sort(rows[:, 2:], axis = 1)
    _, first, count = np.unique(key, axis = 0, return_index = True, return_counts = True)
    return rows[first[count == 1]]

def writeDeck(case: dict, nodes: np.ndarray, elements: np.ndarray, path: str) -> dict:

    '''

    CalculiX's input for a case.

    Returns:
    --------
    dict
        'areaError', how far the wet faces' area, seen along the line, is from its open end's [-]: the
        check that every face of the bores carries the pressure. None for a tee and a cylinder, whose
        two ends cancel.

    '''

    r, s, R, t = (case[key] for key in ('scrollRadius', 'scrollWall', 'lineRadius', 'lineWall'))
    top, end, zc, pressure = case['lineEnd'], case['scrollEnd'], case['offset'], case['pressure']
    faces = skin(elements)
    corners = nodes[faces[:, 2:]]
    close = 1e-6 * (R + r)

    def on(axis: int, value: float) -> np.ndarray:

        return np.all(np.abs(corners[:, :, axis] - value) < close, axis = 1)

    flats = {'x0': on(0, 0.0), 'y0': on(1, 0.0), 'top': on(2, top), 'bottom': on(2, -top), 'end': on(1, end), 'start': on(1, -end)}
    cut = np.zeros(len(faces), dtype = bool)
    for name, flag in flats.items():
        if (name == 'x0' and case['load'] == 'momentAcrossScroll') or (name == 'y0' and case['load'] == 'momentAlongScroll'):
            continue
        cut |= flag
    # A face is wet where all its corners lie in a bore, a little slack allowing for a chord's sag
    rho, depth = np.hypot(corners[..., 0], corners[..., 1]), corners[..., 2] - zc
    inLine = rho < R + 0.05 * t
    if case['kind'] == 'joint':
        ball = np.sqrt(np.maximum(R**2 - np.minimum(depth, 0.0)**2, 0.0))
        inLine = (rho < ball + 0.05 * t) & (depth > -R * math.cos(ballOpening) - 0.05 * t)
    inScroll = np.hypot(corners[..., 0], corners[..., 2]) < r + 0.05 * s
    wet = ~cut & np.all(inLine | inScroll if case['kind'] != 'cylinder' else inLine, axis = 1)

    span = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    centers = nodes[elements[faces[:, 0]][:, :4]].mean(axis = 1)
    outward = np.where(np.einsum('ij,ij->i', span, corners.mean(axis = 1) - centers) > 0.0, 1.0, -1.0)[:, None] * 0.5 * span
    opened = (0.25 if case['load'] == 'pressure' else 0.5) * math.pi * R**2
    areaError = float(outward[wet, 2].sum() / opened - 1.0) if case['kind'] == 'joint' else None

    lineMetal, scrollMetal = math.pi * ((R + t)**2 - R**2), math.pi * ((r + s)**2 - r**2)
    closed = {'top': -pressure * math.pi * R**2 / lineMetal, 'bottom': -pressure * math.pi * R**2 / lineMetal,
              'end': -pressure * math.pi * r**2 / scrollMetal, 'start': -pressure * math.pi * r**2 / scrollMetal}
    held = {'pressure': ('top',), 'momentAlongScroll': ('end', 'start'), 'momentAcrossScroll': ('end',)}[case['load']]

    def nodesOf(name: str, axis: int, value: float, handle) -> None:

        handle.write(f'*NSET, NSET={name}\n')
        handle.writelines(f'{k + 1},\n' for k in np.nonzero(np.abs(nodes[:, axis] - value) < close)[0])

    def pressures(flag: np.ndarray, values, handle) -> None:

        values = np.broadcast_to(values, len(faces))
        handle.writelines(f'{faces[k, 0] + 1},P{faces[k, 1]},{values[k]:.8g}\n' for k in np.nonzero(flag)[0])

    with open(path + '.inp', 'w', newline = '\n') as handle:
        handle.write('*NODE, NSET=ALL\n')
        handle.writelines(f'{k + 1},{x:.9g},{y:.9g},{z:.9g}\n' for k, (x, y, z) in enumerate(nodes))
        handle.write('*ELEMENT, TYPE=C3D10, ELSET=METAL\n')
        handle.writelines(f'{k + 1},' + ','.join(str(node + 1) for node in row) + '\n' for k, row in enumerate(elements))
        nodesOf('X0', 0, 0.0, handle)
        nodesOf('Y0', 1, 0.0, handle)
        nodesOf('TOP', 2, top, handle)
        nodesOf('SCROLLEND', 1, end, handle)
        nodesOf('SCROLLSTART', 1, -end, handle)
        handle.write(f'*MATERIAL, NAME=METAL\n*ELASTIC\n{modulus},{poisson}\n*PLASTIC\n1.,0.\n1.,10.\n'
                     '*SOLID SECTION, ELSET=METAL, MATERIAL=METAL\n*BOUNDARY\n')
        handle.write({'pressure': 'X0,1,1\nY0,2,2\nTOP,3,3\n', 'momentAlongScroll': 'X0,1,1\nSCROLLEND,1,3\nSCROLLSTART,1,3\n',
                      'momentAcrossScroll': 'Y0,2,2\nSCROLLEND,1,3\n'}[case['load']])
        step = case.get('step', 0.05)

        def begin() -> None:

            # Near collapse Newton needs more tries than CalculiX allows by itself
            handle.write(f'*STEP, INC=500\n*STATIC\n{step},1.,1e-4,{step}\n'
                         '*CONTROLS, PARAMETERS=TIME INCREMENTATION\n4,8,9,24,14,4,,8\n')

        begin()
        handle.write('*DLOAD\n')
        pressures(wet, pressure, handle)
        for name, value in closed.items():
            # An end a case does not have has no faces
            if name not in held:
                pressures(flats[name], value, handle)
        handle.write('*NODE FILE\nU\n*EL FILE\nS,PEEQ\n*END STEP\n')
        if case['load'] != 'pressure':
            # The moment as a traction along the line that grows with the distance from its middle
            axis = 1 if case['load'] == 'momentAlongScroll' else 0
            inertia = 0.25 * math.pi * ((R + t)**4 - R**4)
            bending = -case['moment'] * corners.mean(axis = 1)[:, axis] / inertia
            begin()
            handle.write('*DLOAD\n')
            pressures(flats['top'], closed['top'] + bending, handle)
            handle.write('*NODE FILE\nU\n*EL FILE\nS,PEEQ\n*END STEP\n')
    return {'areaError': areaError}

#----------------------------------------------------------------------#
# -- A case -- #
#----------------------------------------------------------------------#

def reached(path: str, steps: int) -> float:

    '''The share of the last step's load CalculiX converged at, 0 where it did not get that far [-].'''

    share = 0.0
    try:
        with open(path + '.sta') as handle:
            for line in handle:
                cells = line.split()
                # An attempt that failed is marked with a U beside its number
                if len(cells) == 7 and cells[0] == str(steps) and cells[2].isdigit():
                    share = float(cells[5])
    except OSError:
        pass
    return share

def _run(path: str, environment: dict) -> None:

    '''

    CalculiX on a deck, until it ends or falls silent.

    Past the limit load the solution runs away, and a step the solver cannot finish can hold it for
    as long as it is left. The loads it converged at by then are written.

    '''

    with open(path + '.log', 'w') as log:
        process = subprocess.Popen([ccx, '-i', os.path.basename(path)], cwd = os.path.dirname(path), stdout = log, stderr = log,
                                   env = environment)
        while process.poll() is None:
            time.sleep(2.0)
            if time.time() - os.path.getmtime(path + '.log') > stalled:
                process.kill()
                process.wait()

def solve(name: str, case: dict, folder: str, threads: int = 8) -> dict:

    '''Mesh, solve and read one case; what it gave, for the results file.'''

    began = time.time()
    case = dimensions(case)
    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    try:
        nodes, elements = mesh(case)
    finally:
        gmsh.finalize()
    path = os.path.join(folder, name)
    deck = writeDeck(case, nodes, elements, path)
    library = os.path.dirname(os.path.dirname(os.path.abspath(ccx)))
    environment = dict(os.environ, OMP_NUM_THREADS = str(threads))
    # conda-forge's Windows build keeps ARPACK apart from CalculiX's own folder
    environment['PATH'] = os.pathsep.join([os.path.join(library, 'bin'), os.path.join(library, 'mingw-w64', 'bin'), environment['PATH']])
    _run(path, environment)
    moment = case['load'] != 'pressure'
    share = reached(path, 2 if moment else 1)
    found = {'elements': len(elements), 'nodes': len(nodes), 'nearSize': case['nearSize'], 'reached': share,
             'pressureAreaError': deck['areaError'], 'seconds': round(time.time() - began)}
    if moment:
        found.update(limitMoment = share * case['moment'], pressure = case['pressure'])
    else:
        found['limitPressure'] = share * case['pressure']
    return found

def main(arguments: list) -> int:

    '''Run the cases a file names and write what each gave beside its inputs.'''

    with open(arguments[0], encoding = 'utf-8') as handle:
        cases = json.load(handle)
    wanted = arguments[2:] or list(cases)
    folder = os.path.abspath(os.environ.get('LIMITFOLDER', 'limitRuns'))
    os.makedirs(folder, exist_ok = True)
    results = {}
    if os.path.exists(arguments[1]):
        with open(arguments[1], encoding = 'utf-8') as handle:
            results = json.load(handle)
    print(f'PROGRESS 0/{len(wanted)}', flush = True)
    for count, name in enumerate(wanted):
        results[name] = {'case': cases[name], **solve(name, cases[name], folder)}
        with open(arguments[1], 'w', encoding = 'utf-8', newline = '\n') as handle:
            json.dump(results, handle, indent = 2)
            handle.write('\n')
        print(name, {key: value for key, value in results[name].items() if key != 'case'}, flush = True)
        print(f'PROGRESS {count + 1}/{len(wanted)}', flush = True)
    print('RUN-END', flush = True)
    return 0

if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
