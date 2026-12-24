# -- Stress at the Rounded Apex of a Roofed Bore, by Finite Elements -- #

'''

How much rounding the apex of a roofed scroll's bore leaves of the stress concentration there.

A roofed bore's two flats meet in an inner corner (`NOVA.roofCrown`), and the wall behind it is sized on its net
section, which leaves the corner's own stress out. Here the corner is an arc of radius rho tangent to both flats, and
the greatest stress on it is read over the stress the wall is sized to. `NOVA.blends.apexFactor` interpolates the
result.

The section is half a roofed ring under inside pressure, in plane strain, on the elements of jointFactors.py. The same
half ring with no roof is held to Lame's thick cylinder first.

Run from the NOVA root in an environment with Gmsh, NumPy and SciPy, a minute and a half on four processes:

    python validation/blends/apexFactors.py

Writes validation/blends/results/apexFactors.json, and the tables into src/NOVA/assets/blendFactors.json.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import sys
import types
from concurrent.futures import ProcessPoolExecutor

# Third-party imports
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)

# The two modules alone: the package imports the whole suite, which the mesher's environment does not carry
if 'NOVA' not in sys.modules:
    sys.modules['NOVA'] = types.ModuleType('NOVA')
    sys.modules['NOVA'].__path__ = [os.path.join(here, '..', '..', 'src', 'NOVA')]

from jointFactors import onLine, stressAtNodes, triangulated, writeTable         # noqa: E402
from NOVA.roofCrown import crownStressRatio, sizeCrown               # noqa: E402
from NOVA.structuralMargins import roofStressRatio                   # noqa: E402

resultPath = os.path.join(here, 'results', 'apexFactors.json')
roundings = (0.04, 0.07, 0.1, 0.15, 0.2, 0.3, 0.4)      # [-] the apex's radius over the bore's
sideWalls = (0.1, 0.15, 0.25, 0.4)                      # [-] a uniform wall over the bore's radius
loads = (0.05, 0.1, 0.2)                                # [-] the pressure over the allowable stress, for a tapered wall
limits = (35.0, 45.0, 55.0)                             # [deg]

def halfPath(radius: float, angle: float | None, rounding: float = 0.0, step: float = 0.05) -> tuple:

    '''

    Half a roofed circle from its foot to its apex, (up, across), and where the apex's arc starts on it.

    Parameters:
    -----------
    radius : float
        Of the circle.
    angle : float | None
        Of a flat's normal from the way up [rad]; None for a plain circle.
    rounding : float
        Radius at the apex.
    step : float
        Between points on the circle.

    '''

    last = 0.0 if angle is None else angle
    turn = np.linspace(math.pi, last, max(9, int((math.pi - last) * radius / step)))
    points = radius * np.column_stack([np.cos(turn), np.sin(turn)])
    points[0, 1] = 0.0
    if angle is None:
        points[-1, 1] = 0.0
        return points, len(points)
    if rounding <= 0.0:
        return np.vstack([points, [radius / math.cos(angle), 0.0]]), len(points)
    center = (radius - rounding) / math.cos(angle)
    turn = np.linspace(angle, 0.0, 15)
    arc = np.column_stack([center + rounding * np.cos(turn), rounding * np.sin(turn)])
    arc[-1, 1] = 0.0
    return np.vstack([points, arc]), len(points)

def apexStress(side: float, limit: float | None, shellAngle: float | None, rounding: float) -> float:

    '''The greatest stress at the bore's apex over the pressure; round a plain ring where there is no roof.'''

    step = min(0.03, 0.12 * side)
    bore, start = halfPath(1.0, None if limit is None else math.radians(limit), rounding, step)
    shell, _ = halfPath(1.0 + side, None if shellAngle is None else math.radians(shellAngle), 0.0, step)
    points = np.vstack([bore, shell[::-1]])
    sizes = np.r_[np.full(len(bore), min(0.05, side / 5.0)), np.full(len(shell), min(0.08, side / 4.0))]
    if rounding > 0.0:
        sizes[start:len(bore)] = rounding * math.radians(limit) / 14.0
    nodes, elements = triangulated(points, sizes)

    # The pressure on the bore's edges, and the plane of symmetry's own displacement held
    forces = np.zeros((2 * len(nodes), 1))
    away = np.min(np.linalg.norm(nodes[:, None] - bore[None], axis = -1), axis = 1) < 0.2
    lengths = np.diff(bore, axis = 0)
    onBore = np.zeros(len(nodes), dtype = bool)
    for k in np.nonzero(away)[0]:
        share = np.clip(np.sum((nodes[k] - bore[:-1]) * lengths, axis = 1) / np.sum(lengths**2, axis = 1), 0.0, 1.0)
        onBore[k] = np.min(np.linalg.norm(bore[:-1] + share[:, None] * lengths - nodes[k], axis = 1)) < 1e-9
    for edges in (elements[:, [0, 1, 3]], elements[:, [1, 2, 4]], elements[:, [2, 0, 5]]):
        for a, b, middle in edges[np.all(onBore[edges], axis = 1)]:
            along = nodes[b] - nodes[a]
            # Counterclockwise elements have the metal on the left of each edge
            push = np.array([-along[1], along[0]])
            for node, weight in ((a, 1/6), (b, 1/6), (middle, 2/3)):
                forces[2 * node:2 * node + 2, 0] += weight * push
    flat = np.nonzero(np.abs(nodes[:, 1]) < 1e-9)[0]
    foot = int(np.argmin(np.abs(nodes[:, 0] + 1.0) + np.abs(nodes[:, 1])))
    kept, stress = stressAtNodes(nodes, elements, forces, np.unique(np.r_[2 * flat + 1, 2 * foot]))
    return float(stress[onLine(kept, bore[start:] if rounding > 0.0 else bore)].max())

def runCase(case: tuple) -> dict:

    '''One solution: (kind, side wall or load, limit [deg], rounding).'''

    kind, value, limit, rounding = case
    if kind == 'plain':
        outer = 1.0 + value
        return {'kind': kind, 'side': value, 'stress': apexStress(value, None, None, 0.0),
                'lame': (outer**2 + 1.0) / (outer**2 - 1.0)}
    if kind == 'uniform':
        side, shellAngle, sized = value, limit, roofStressRatio(value, limit)
    else:
        side, shellAngle = sizeCrown(value, 1.0, limit)
        sized = crownStressRatio(side, shellAngle, limit)
    stress = apexStress(side, limit, shellAngle, rounding)
    return {'kind': kind, 'side': side, 'shellAngle': shellAngle, 'limit': limit, 'rounding': rounding,
            'stress': stress, 'sized': sized, 'factor': stress / sized}

def main(workers: int = 4) -> None:

    cases = [('plain', side, None, 0.0) for side in (0.15, 0.4)]
    cases += [('uniform', side, limit, rounding) for limit in limits for side in sideWalls for rounding in roundings]
    cases += [('tapered', load, limit, rounding) for limit in limits for load in loads for rounding in roundings]
    with ProcessPoolExecutor(workers) as pool:
        rows = list(pool.map(runCase, cases, chunksize = 4))
    with open(resultPath, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump({'rows': rows}, handle, indent = 1)
        handle.write('\n')
    count = len(roundings)
    for kind, across, first in (('uniform', sideWalls, 2), ('tapered', loads, 2 + len(limits) * len(sideWalls) * count)):
        factors = np.array([row['factor'] for row in rows[first:first + len(limits) * len(across) * count]])
        writeTable(f'apex{kind.capitalize()}', {
            'overhangAngle_deg': list(limits), 'sideWallOverRadius' if kind == 'uniform' else 'pressureOverAllowable': list(across),
            'rounding': list(roundings), 'factor': np.round(factors, 4).reshape(len(limits), len(across), count).tolist()})
    for row in rows[:2]:
        print(f'plain ring, wall {row["side"]:.2f}: {row["stress"]:.4f} against {row["lame"]:.4f}')
    for start in range(2, len(rows), count):
        group = rows[start:start + count]
        print(f'{group[0]["kind"]} {group[0]["limit"]:.0f} deg, side {group[0]["side"]:.3f}, shell {group[0]["shellAngle"]:.1f}, '
              f'sized to {group[0]["sized"]:.2f} p: ' + ' '.join(f'{row["factor"]:.2f}' for row in group))

if __name__ == '__main__':
    main(*(int(value) for value in sys.argv[1:]))
