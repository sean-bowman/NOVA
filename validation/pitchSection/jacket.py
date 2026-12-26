# -- An Engine's Jacket in Finite Elements -- #

'''

The pitch section (`section.py`) at stations along an engine, beside NOVA's closed forms for the same stations.

Four things are asked at each, of the sections `engineCases.py` took off a run:
- **Temperature.** The steady conduction on the station's own films, against the wall temperatures of NOVA's one-dimensional
  solution.
- **Collapse.** How many times its pressures the section carries before it collapses, each point yielding at its own
  temperature, against the least of the ring's, the hot wall's and the ribs' checks (`NOVA.structuralMargins`), all on yield
  with no factor of safety. The solution has the three in one, where the checks take them apart.
- **Strain a firing.** The largest strain range on the hot wall through a firing, and the life the alloy's fatigue curve
  gives at it, against `NOVA.wallLife`'s.
- **Thinning a firing.** What the wall over the channel's middle loses in the last firing solved.

A firing's times are NASA's for its cylinders (`cylinders.py`), 0.05 s up and 0.3 s down, held 10 s so that the shell warms
through. NOVA solves no transient, so the films rise and fall with those ramps.

The solver's limit load is held to a plain ring's in plane strain first, 2 / sqrt(3) of the yield times ln(outer / inner).

    python jacket.py [workers]

Reads results/engineCases.json. Writes results/jacket.json, and the barrel's section with its temperatures and strains in
results/barrel.npz, in about 25 minutes on five workers.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor

# Third-party imports
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)

# Local imports
import section                                                      # noqa: E402

grid = [28.0, 50.0, 77.0, 100.0, 150.0, 200.0, 255.0, 293.15, 373.15, 473.15, 573.15, 673.15, 773.15, 873.15, 973.15, 1073.15]  # [K]
copperHeat = [22, 99, 195, 254, 322, 356, 377, 385, 395, 405, 415, 424, 432, 440, 449, 459]                             # [J/kg/K]
# Copper's thermal strain below 573 K, NIST's fit, from 293 K [%]
copperStrain = [-0.324, -0.317, -0.304, -0.286, -0.231, -0.163, -0.063, 0.0, 0.136, 0.306, 0.476]
hardening = [(28.0, 3.0), (294.0, 3.9), (533.0, 3.0), (755.0, 2.0), (811.0, 1.7), (1073.0, 0.5)]    # [K], [GPa]
hot, cold, rise, fall = 10.0, 5.0, 0.05, 0.3                        # [s]
marks = [0.05, 0.1, 0.2, 0.35, 0.6, 1.0, 2.0, 5.0, 10.05, 10.15, 10.25, 10.35, 10.5, 10.8, 11.5, 15.35]                 # [s] into a firing
firings = 3
every = 4                   # stations apart, beside those where a check is least
weakerFilm = 0.7            # of the coolant's film, for the hotter wall of one study

def alloy(data: dict, hardens: float = 1.0) -> section.Metal:

    '''

    The engine's alloy. Its yield, conductivity, modulus and expansion are the store's, held at their nearest value outside
    what was measured. The store's expansion is not sound under 573 K, so there it is copper's shape scaled to meet it. The
    hardening is NARloy-Z's (`cylinders.py`), a copper alloy of like strength, because none of GRCop's is on record.

    '''

    there, at = data['temperature'], lambda name: np.interp(grid, data['temperature'], data[name])
    strain = at('expansion') * (np.array(grid) - 293.15)
    join = grid.index(573.15)
    strain[:join + 1] = strain[join] * np.array(copperStrain) / copperStrain[-1]
    assert there[0] < 573.0
    return section.Metal(grid, [data['modulus']] * len(grid), list(at('yieldStrength')),
                         list(1e9 * hardens * np.interp(grid, *zip(*hardening))), list(strain), list(at('conductivity')), copperHeat,
                         data['density'], 293.15)

def life(data: dict, strain: float, hottest: float) -> float:

    '''The alloy's firings to failure at a strain range [-] and a hot face [K], between the table's lines in log and log.'''

    table = data['fatigue']
    rows = [np.interp(math.log(strain), np.log(table['strain']), np.log(np.maximum(row, 1e-3))) for row in table['cycles']]
    return float(np.exp(np.interp(hottest, table['hot'], rows)))

def solve(job: tuple, keep: str | None = None) -> dict:

    '''One section: its temperatures, its limit and its firings. `keep` names a file for its face's temperature and strain range.'''

    case, data, perWall, hardens = job
    began = time.time()
    metal = alloy(data, hardens)
    shape = section.Shape(case['radius'], case['wall'], case['width'], case['depth'], case['shell'], case['count'], case['round'])
    r, t, half, inlet = shape.radius, shape.wall, shape.half, case['inlet']
    gas, coolant = (case['gasFilm'], case['gasDrives']), (case['coolantFilm'], case['coolant'])
    coldGas, coldCoolant = (0.0, 278.0), (case['coolantFilm'], inlet)
    with tempfile.TemporaryDirectory() as folder:
        mesh = section.Mesh(shape, t / perWall, max(0.25 * shape.shell, 0.06 * shape.depth))
        _, field = section.heat(mesh, (metal, metal), folder, 'steady', inlet, [(None, 1.0, (gas, gas), (coolant, coolant))])
        steady = field[-1]
        at = {'middle': mesh.nearest(r, 0.0), 'rib': mesh.nearest(r * math.cos(half), r * math.sin(half)), 'bore': mesh.nearest(r + t, 0.0)}
        radius = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
        face = np.array([n for n in mesh.near if abs(radius[n] - r) < 1e-7])
        around = np.argsort(np.arctan2(mesh.nodes[face, 1], mesh.nodes[face, 0]))
        faceMean = float(np.trapezoid(steady[face][around], np.arctan2(mesh.nodes[face, 1], mesh.nodes[face, 0])[around]) / half)

        closed = min(case['nova'][name] for name in ('ringLimit', 'wallLimit', 'ribLimit'))
        # The same checks with the hot wall at this solution's temperature, which leaves the mechanics alone to compare
        hotYield, net = float(np.interp(steady[at['middle']], data['temperature'], data['yieldStrength'])), t + shape.shell
        ringAtThis = (hotYield * t + case['nova']['shellYield'] * shape.shell) / net / case['nova']['ringStress']
        rootYield = float(np.interp(steady[at['bore']], data['temperature'], data['yieldStrength']))
        closedAtThis = min(ringAtThis, hotYield / case['nova']['wallStress'], rootYield / case['nova']['ribStress'])
        carries = section.limit(mesh, (metal, metal), folder, 'limit', steady, case['gasPressure'], case['coolantPressure'], case['force'],
                                2.0 * closed)

        times, fields = section.heat(mesh, (metal, metal), folder, 'firing', inlet, [
            (rise, 0.01, (coldGas, gas), (coldCoolant, coolant)), (0.55, 0.025, (gas, gas), (coolant, coolant)),
            (hot - 0.55, 0.35, (gas, gas), (coolant, coolant)), (fall, 0.025, (gas, coldGas), (coolant, coldCoolant)),
            (0.45, 0.05, (coldGas, coldGas), (coldCoolant, coldCoolant)),
            (cold - 0.45, 0.35, (coldGas, coldGas), (coldCoolant, coldCoolant))])
        # Cold is the coolant's pressure over an empty chamber, as in the cylinders
        states = [section.State(np.full(len(mesh.nodes), inlet), 0.0, case['coolantPressure'])]
        one = []
        for mark in marks:
            on = float(np.interp(mark, [0.0, rise, rise + hot, rise + hot + fall], [0.0, 1.0, 1.0, 0.0]))
            one.append(section.State(np.array([np.interp(mark, times, column) for column in fields.T]), on * case['gasPressure'],
                                     case['coolantPressure'], force = on * case['force']))
        found = section.cycle(mesh, (metal, metal), folder, 'firings', 293.15, states + firings * one)
        step = len(marks)
        ranges = section.strainRange(found['MESTRAIN'][-step - 1:])
        if keep is not None:
            faces = np.concatenate([mesh.elements[:, list(corners)] for corners in ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5),
                                                                                   (2, 3, 7, 6), (3, 0, 4, 7))])
            faces = faces[np.isin(faces, mesh.near).all(axis = 1)]
            np.savez_compressed(keep, nodes = mesh.nodes[:, :2].astype(np.float32), faces = faces.astype(np.int32),
                                temperature = steady.astype(np.float32), strain = ranges.astype(np.float32))
        wall = np.array([n for n in mesh.near if radius[n] < r + t + 1e-7])
        over = np.array([n for n in wall if mesh.nodes[n, 1] < 1e-7])
        x = found['DISP'][:, :, 0]
        thickness = [t + x[k, at['bore']] - x[k, at['middle']] for k in range(0, len(x), step)]
        worst = wall[int(np.argmax(ranges[wall]))]
        return {'pass': case['pass'], 'station': case['station'], 'axial': case['axial'], 'elements': len(mesh.elements),
                'gasSide': float(steady[at['middle']]), 'gasSideMean': faceMean, 'gasSideRib': float(steady[at['rib']]),
                'coolantSide': float(steady[at['bore']]), 'heatFlux': case['gasFilm'] * (case['gasDrives'] - faceMean),
                'limit': carries, 'closedAtThisTemperature': closedAtThis, 'strain': float(ranges[over].mean()),
                'strainLargest': float(ranges[worst]),
                'largestAt_mm': [round(1e3 * float(radius[worst] - r), 2), round(1e3 * float(mesh.nodes[worst, 1]), 2)],
                'greatestDrop': float((fields[:, at['middle']] - fields[:, mesh.nearest(r + t + shape.depth + shape.shell, 0.0)]).max()),
                'thinning_um': [round(1e6 * float(a - b), 3) for a, b in zip(thickness[:-1], thickness[1:])],
                'cycles': life(data, float(ranges[over].mean()), float(steady[at['middle']])),
                'cyclesLargest': life(data, float(ranges[worst]), float(steady[at['middle']])),
                'nova': case['nova'] | {'heatFlux': case['heatFlux']}, 'widthOverWall': case['width'] / case['wall'],
                'seconds': round(time.time() - began)}

def ringLimit(perWall: int = 8) -> dict:

    '''The solver's limit pressure on a plain ring that cannot strain along its axis, beside the exact one.'''

    inner, outer, strength = 0.05, 0.06, 200e6
    plain = section.Metal([200.0, 400.0], [120e9] * 2, [strength] * 2, [0.0] * 2, [0.0, 0.0])
    mesh = section.Mesh(section.Shape(inner, 0.004, 0.0, 0.0, 0.006, 60), 0.01 / perWall)
    exact = 2.0 / math.sqrt(3.0) * strength * math.log(outer / inner)
    with tempfile.TemporaryDirectory() as folder:
        found = 1e6 * section.limit(mesh, (plain, plain), folder, 'ring', np.full(len(mesh.nodes), 293.0), 1e6, 0.0, None, 2e-6 * exact)
    return {'exact_MPa': 1e-6 * exact, 'found_MPa': 1e-6 * found, 'error_percent': 100.0 * (found / exact - 1.0)}

def main(workers: int = 3) -> None:

    with open(os.path.join(here, 'results', 'engineCases.json'), encoding = 'utf-8') as handle:
        given = json.load(handle)
    ring = ringLimit()
    print(ring, flush = True)
    jobs = []
    for number in sorted({case['pass'] for case in given['cases']}):
        here_ = [case for case in given['cases'] if case['pass'] == number]
        least = {min(range(len(here_)), key = lambda k: here_[k]['nova'][name])
                 for name in ('ringLimit', 'wallLimit', 'ribLimit', 'cycles')}
        chosen = sorted(least | set(range(0, len(here_), every)) | {len(here_) - 1})
        jobs += [(here_[k], given['metal'], 4, 1.0) for k in chosen]
    # The barrel's section where the closed forms give the shortest life: on two more meshes, with twice the hardening and a
    # tenth of it, and with a weaker coolant film, whose hotter wall gathers more strain
    worst = min((case for case in given['cases']), key = lambda case: case['nova']['cycles'])
    variants = ((3, 1.0, 1.0), (6, 1.0, 1.0), (4, 2.0, 1.0), (4, 0.1, 1.0), (4, 1.0, weakerFilm))
    studies = [(worst | {'coolantFilm': film * worst['coolantFilm']}, given['metal'], perWall, hardens) for perWall, hardens, film in variants]
    with ProcessPoolExecutor(workers) as pool:
        sections, others = pool.map(solve, jobs), pool.map(solve, studies)
        drawn = pool.submit(solve, (worst, given['metal'], 6, 1.0), os.path.join(here, 'results', 'barrel.npz'))
        found = {'ringLimit': ring, 'sections': [], 'studies': []}
        for entry in sections:
            found['sections'].append(entry)
            nova = entry['nova']
            print(entry['pass'], entry['station'], round(1e3 * entry['axial']), f"T {entry['gasSide']:.0f}/{nova['gasSide']:.0f}",
                  f"limit {entry['limit']:.2f}", *(f'{nova[name]:.2f}' for name in ('ringLimit', 'wallLimit', 'ribLimit')),
                  f"{entry['closedAtThisTemperature']:.2f}",
                  f"strain {100*entry['strain']:.2f}",
                  f"{100*entry['strainLargest']:.2f}", f"free {100*nova['freeStrain']:.2f}",
                  f"cycles {entry['cycles']:.0f}/{nova['cycles']:.0f}",
                  'thinning', entry['thinning_um'], entry['elements'], entry['seconds'], flush = True)
        for (perWall, hardens, film), entry in zip(variants, others):
            found['studies'].append({'elementsThroughWall': perWall, 'hardening': hardens, 'coolantFilm': film, **entry})
            print(perWall, hardens, film, round(entry['gasSide']), round(entry['limit'], 3), round(100 * entry['strain'], 3), entry['thinning_um'],
                  entry['seconds'], flush = True)
        drawn.result()
    with open(os.path.join(here, 'results', 'jacket.json'), 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(found, handle, indent = 1)
        handle.write('\n')

if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
