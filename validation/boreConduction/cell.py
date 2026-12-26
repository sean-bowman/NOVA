
# -- Heat Conduction From a Hot Wall Into a Row of Round Channels -- #

'''

Steady conduction in half a pitch of round cooling channels, and the table NOVA reads from it.

The cell is a plane section across the channels, from the middle of a bore to the middle of the web between two. One
film stands on the flat hot face and one on the whole of the bore, and the closeout's outer face passes no heat.
Lengths are in bore radii. Four groups fix the answer: the wall over the bore, half the web, and the Biot numbers
h r / k of the two films. Temperatures come out over the coolant's, times the conductivity, for one watt per meter
through the half pitch. As the gas's film goes to zero the flux on the hot face becomes uniform.

The solution is Galerkin's on bilinear quadrilaterals along rays from the bore's middle to the box round it.

**Checks**, run by `main` and stored in results/boreConduction.json:
    - An exact solution. A row of line sinks under an insulated plane with a uniform flux through it is a sum of two
      logarithms, and round each sink its isotherms close on circles.
    - The film alone. Metal that conducts freely sits at one temperature, 1 / (pi Bi) over the coolant.
    - The slab. With the bores far under the face, metal and gas carry the heat straight in.
    - The grid halved.
    - Reading between the table's points, at 400 places drawn over its range.
    - validation/pitchSection's CalculiX sections of the shipped engine's jacket, by way of `boreConduction.boreWall`.

Run from the NOVA root, in NOVA's environment, in about a minute on eight workers:

    python validation/boreConduction/cell.py [workers]

Author: Sean Bowman

'''

import json
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(os.path.dirname(here))
sys.path.insert(0, os.path.join(root, 'src'))
sections = os.path.join(root, 'validation', 'pitchSection', 'results')

# The table's axes. Between and past them the logarithms are read, which are straight at every end.
wallRatios = np.geomspace(0.04, 10.0, 12)        # wall over the bore, in bore radii
webRatios  = np.geomspace(0.02, 10.0, 12)        # half the web, in bore radii
coolants   = np.geomspace(0.001, 100.0, 14)      # coolant film's Biot number on the bore's radius
gases      = np.geomspace(0.01, 30.0, 7)         # gas film's
axes       = {'wallRatio': wallRatios, 'webRatio': webRatios, 'coolantBiot': coolants, 'gasBiot': gases}
closeout   = 0.5                                 # closeout behind the bore, in bore radii
quantities = ('middle', 'mean', 'web', 'bore')

def grid(wall: float, web: float, along: int, across: int, behind: float) -> tuple:

    '''

    Points on rays from the bore to the box round it. A ray stands on each of the box's corners.

    Returns:
    --------
    tuple
        Angle of each ray from the hot side, and x and y of the points, ray by ray from the bore outward.

    '''

    half, low, high = 1.0 + web, 1.0 + wall, 1.0 + behind
    turns = [0.0, np.arctan2(half, low), 0.5*np.pi, np.pi - np.arctan2(half, high), np.pi]
    angle = [np.linspace(a, b, max(8, round(along*(b - a)/np.pi)), endpoint = False) for a, b in zip(turns[:-1], turns[1:])]

    # Rays under the hot face stand midway between even angles and even steps along the face
    fine = np.linspace(0.0, turns[1], 4001)
    angle[0] = np.interp(np.linspace(0.0, 1.0, max(16, along//3), endpoint = False),
                         0.5*fine/turns[1] + 0.5*np.tan(fine)/np.tan(turns[1]), fine)
    angle = np.append(np.concatenate(angle), np.pi)
    x, y = np.sin(angle), -np.cos(angle)
    side = half/np.maximum(x, 1e-300)
    ends = np.where(y < 0.0, low/np.maximum(-y, 1e-300), high/np.maximum(y, 1e-300))
    reach = np.minimum(side, ends)

    # Points crowd toward the bore where the box is far from it
    share = np.linspace(0.0, 1.0, across + 1)[None, :]
    radius = np.where(reach[:, None] < 1.5, 1.0 + (reach[:, None] - 1.0)*share, reach[:, None]**share)

    return angle, radius*x[:, None], radius*y[:, None], turns[1]

def solve(wall: float, web: float, coolant: float, gas: float, along: int = 160, across: int = 16, behind: float = closeout,
          whole: bool = False) -> dict:

    '''

    The cell's temperatures over the coolant's, times the conductivity, for one watt per meter through the half pitch.

    Parameters:
    -----------
    wall, web : float
        Wall over the bore and half the web, in bore radii [-].
    coolant, gas : float
        The films' Biot numbers on the bore's radius [-]. A gas film of zero is a uniform flux.
    along, across : int
        Elements round the half bore and from it to the box.
    behind : float
        Closeout behind the bore, in bore radii.
    whole : bool
        Return the 'field' too: x and y of the points, their temperatures and the quadrilaterals' corners.

    Returns:
    --------
    dict
        'middle', 'mean' and 'web', the hot face over the bore's middle, its mean and over the web's middle; and
        'bore', the bore's face at its hottest point, under its middle.

    '''

    angle, gridX, gridY, corner = grid(wall, web, along, across, behind)
    rays, rings = gridX.shape
    node = np.arange(rays*rings).reshape(rays, rings)
    x, y = gridX.ravel(), gridY.ravel()
    corners = np.stack([node[:-1, :-1], node[1:, :-1], node[1:, 1:], node[:-1, 1:]], -1).reshape(-1, 4)

    stiffness = np.zeros((len(corners), 4, 4))
    for u in (-3**-0.5, 3**-0.5):
        for v in (-3**-0.5, 3**-0.5):
            slope = 0.25*np.array([[-(1 - v), 1 - v, 1 + v, -(1 + v)], [-(1 - u), -(1 + u), 1 + u, 1 - u]])
            xu, xv = x[corners]@slope[0], x[corners]@slope[1]
            yu, yv = y[corners]@slope[0], y[corners]@slope[1]
            area = xu*yv - xv*yu
            gradX = (yv[:, None]*slope[0] - yu[:, None]*slope[1])/area[:, None]
            gradY = (xu[:, None]*slope[1] - xv[:, None]*slope[0])/area[:, None]
            stiffness += (gradX[:, :, None]*gradX[:, None, :] + gradY[:, :, None]*gradY[:, None, :])*np.abs(area)[:, None, None]
    rows, columns, values = [np.repeat(corners, 4, 1).ravel()], [np.tile(corners, (1, 4)).ravel()], [stiffness.ravel()]

    # The film on the bore. Chords are shorter than the arc they stand for, so each carries its arc's length.
    a, b = node[:-1, 0], node[1:, 0]
    film = coolant*np.diff(angle)
    for i, j, share in ((a, a, 2), (b, b, 2), (a, b, 1), (b, a, 1)):
        rows.append(i); columns.append(j); values.append(film*share/6.0)

    # The gas's film, from a gas one degree over the coolant; or a watt per meter spread evenly
    hot = angle[1:] <= corner + 1e-12
    a, b = node[:-1, -1][hot], node[1:, -1][hot]
    width = x[b] - x[a]
    for i, j, share in ((a, a, 2), (b, b, 2), (a, b, 1), (b, a, 1)):
        rows.append(i); columns.append(j); values.append(gas*width*share/6.0)
    load = np.zeros(rays*rings)
    np.add.at(load, a, 0.5*width*(gas or 1.0/(1.0 + web)))
    np.add.at(load, b, 0.5*width*(gas or 1.0/(1.0 + web)))

    matrix = coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns)))).tocsc()
    found = spsolve(matrix, load)
    heat = (gas*(1.0 - 0.5*(found[a] + found[b]))*width).sum() if gas else 1.0
    found /= heat

    return {'middle': float(found[a[0]]), 'mean': float((0.5*(found[a] + found[b])*width).sum()/(1.0 + web)), 'web': float(found[b[-1]]),
            'bore': float(found[0]), 'boreMean': float(np.trapezoid(found[node[:, 0]], angle)/np.pi),
            **({'field': (x, y, found, corners)} if whole else {})}

def exact(wall: float, web: float) -> dict:

    '''

    A row of line sinks in the half space under a uniformly heated plane, exactly, less the mean round a small circle.

    The sinks stand 1 + wall under the plane and 2 (1 + web) apart, each drawing two watts per meter, one from each half
    pitch. Their images over the plane make it carry no flux, and a uniform gradient puts the heat through it.

    '''

    pitch, depth = 2.0*(1.0 + web), 1.0 + wall

    def temperature(x, y):

        '''Over an unset level, y measured from the plane.'''

        rows = [np.log(2.0*(np.cosh(2.0*np.pi*(y - at)/pitch) - np.cos(2.0*np.pi*x/pitch))) for at in (depth, -depth)]
        return 2.0/(4.0*np.pi)*(rows[0] + rows[1]) - 2.0*y/pitch

    round_ = np.linspace(0.0, 2.0*np.pi, 721)[:-1]
    level = temperature(np.sin(round_), depth + np.cos(round_)).mean()
    face = np.linspace(0.0, 0.5*pitch, 2001)
    hot = temperature(face, 0.0) - level

    return {'middle': float(hot[0]), 'mean': float(np.trapezoid(hot, face)/face[-1]), 'web': float(hot[-1])}

def row(place: tuple) -> list:

    '''The four quantities under every pair of films, for one wall and one web.'''

    return [[solveAt((*place, coolant, gas)) for gas in gases] for coolant in coolants]

def solveAt(place: tuple) -> list:

    '''The four quantities at one place.'''

    found = solve(*place)

    return [found[name] for name in quantities]

def jacketSections(folder: str = sections) -> list:

    '''

    Every CalculiX section of validation/pitchSection beside `boreConduction.boreWall` on the same films, metal and shape.

    Returns:
    --------
    list
        For each section, its pass and station and the three temperatures as pairs, the finite elements' first [K].

    '''

    from NOVA.boreConduction import boreWall
    from NOVA.materials import ConductivityCurve

    with open(os.path.join(folder, 'engineCases.json'), encoding = 'utf-8') as file:
        given = json.load(file)
    with open(os.path.join(folder, 'jacket.json'), encoding = 'utf-8') as file:
        solved = {(entry['pass'], entry['station']): entry for entry in json.load(file)['sections']}
    curve = ConductivityCurve(given['metal']['temperature'], given['metal']['conductivity'])

    rows = []
    for case in given['cases']:
        entry = solved.get((case['pass'], case['station']))
        if entry is None:
            continue
        pitch, hot, cold = 2.0*math.pi*case['radius']/case['count'], case['gasDrives'], case['coolant']
        for _ in range(50):
            metal = boreWall(0.5*case['width'], case['wall'], case['radius'], pitch, case['coolantFilm'], case['gasFilm'], curve.mean(hot, cold))
            heat = (case['gasDrives'] - case['coolant'])/(metal.mean + 1.0/(case['gasFilm']*pitch))
            hot, cold = case['coolant'] + heat*metal.hottest, case['coolant'] + heat*metal.coolantSide
        rows.append({'pass': case['pass'], 'station': case['station'],
                     'hottest': [max(entry['gasSide'], entry['gasSideRib']), hot],
                     'mean': [entry['gasSideMean'], case['coolant'] + heat*metal.mean], 'bore': [entry['coolantSide'], cold]})

    return rows

def main(workers: int = 8) -> None:

    '''Write the table and what its checks found.'''

    places = [(wall, web) for wall in wallRatios for web in webRatios]
    with ProcessPoolExecutor(workers) as pool:
        table = np.array(list(pool.map(row, places, chunksize = 2)))
        table = table.reshape(*[len(axis) for axis in axes.values()], len(quantities))
        np.savez_compressed(os.path.join(root, 'src', 'NOVA', 'assets', 'boreConduction.npz'), **axes,
                            quantities = np.array(quantities), logarithms = np.log(table).astype(np.float32))

        from NOVA import boreConduction

        draws = np.random.default_rng(14).random((400, len(axes)))
        drawn = [tuple(float(axis[0]*(axis[-1]/axis[0])**share) for share, axis in zip(draw, axes.values())) for draw in draws]
        direct = np.array(list(pool.map(solveAt, drawn, chunksize = 16)))

    read = np.array([boreConduction.shapes(*place) for place in drawn])
    between = np.abs(read/direct - 1.0)
    corners = ((0.04, 0.02, 0.001, 0.01), (0.04, 0.02, 100.0, 1.0), (0.2354, 0.111, 0.5, 0.15), (0.04, 10.0, 1.0, 0.1),
               (10.0, 0.02, 1.0, 1.0), (10.0, 10.0, 100.0, 30.0))
    halved = [max(abs(solve(*place)[name]/solve(*place, along = 320, across = 32)[name] - 1.0) for name in quantities)
              for place in corners]
    sinks = []
    for wall, web in ((3.0, 3.0), (9.0, 9.0), (19.0, 19.0)):
        # A bore of one temperature, so the film's drop comes off what the solve finds
        found, sink = solve(wall, web, 1e4, 0.0, along = 320, across = 64, behind = 4.0*(1.0 + web)), exact(wall, web)
        sinks.append({'wall': wall, 'web': web, **{name: [found[name] - found['boreMean'], sink[name]] for name in sink}})
    free = [solve(wall, web, 1e-5, 0.0)['bore']*np.pi*1e-5 for wall, web in ((0.2, 0.1), (5.0, 5.0))]
    deep = [solve(wall, 1.0, 1.0, gas)['mean'] - solve(5.0, 1.0, 1.0, gas)['mean'] for wall, gas in ((10.0, 0.0), (10.0, 3.0))]

    checks = {'between': {'worst': dict(zip(quantities, between.max(0).round(6).tolist())),
                          'mean': dict(zip(quantities, between.mean(0).round(6).tolist()))},
              'gridHalved': {str(place): change for place, change in zip(corners, halved)}, 'lineSinks': sinks, 'filmAlone': free,
              'slab': {'found': deep, 'exact': 2.5}, 'jacketSections': jacketSections()}
    print(json.dumps(checks, indent = 1))
    with open(os.path.join(here, 'results', 'boreConduction.json'), 'w', newline = '\n') as file:
        json.dump(checks, file, indent = 1)
        file.write('\n')

if __name__ == '__main__':
    main(*[int(argument) for argument in sys.argv[1:2]])
