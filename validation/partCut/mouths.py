# -- NOVA's Check of the Channels' Mouths Against the Slices -- #

'''

What `NOVA.voluteMouths` gives at each slice `solve.py` has taken to collapse, beside what the solution gives.

    python mouths.py <runs> <slices>

`runs` holds the pickled runs the slices are cut from, <name>.nozzle.pkl in a folder for each way the scroll is held, and `slices` each
slice's folder as `solve.py` leaves it. Writes results/mouths.json, and results/mouths.npz with what
featureShowcase/buildVoluteMouths.py draws. Both take one strength for all the metal, GRCop-42's yield at room
temperature, so what is compared is how the part comes apart and not what the alloy is worth where it is hot.

Author: Sean Bowman

'''

# Standard library imports
import contextlib
import io
import json
import os
import pickle
import sys
from concurrent.futures import ProcessPoolExecutor

# Third-party imports
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', '..', 'src'))

# Local imports
from NOVA import voluteMouths                                           # noqa: E402

# Each stretch of slices: its folders' prefix, the engine, how the scroll is held, the run, what it is drawn with, the side and the
# clockings [deg]. 'thin' has ribs and climbs of 1 mm, 'thicker' ribs of 1.5 mm, 3 mm under the climb and a scroll wall at 2.5 times its
# pressure, and 'example' what the engine ships with
stretches = (('ti', 'novaSinglePass', 'jacket', 'lined', 'thin', 'inlet', (30, 90, 156)),
             ('tg', 'novaSinglePass', 'flange', 'flanged', 'thin', 'outlet', (30, 90, 150, 180)),
             ('tm', 'methaloxBooster', 'flange', 'flanged', 'thin', 'outlet', (30, 90, 150)),
             ('tq', 'methaloxBooster', 'neck', 'plain', 'thin', 'outlet', (30, 90, 150)),
             ('tf', 'NOVANozzle', 'flange', 'flanged', 'example', 'outlet', (30, 90, 150, 162)),
             ('tp', 'NOVANozzle', 'neck', 'plain', 'example', 'outlet', (30, 90, 150)),
             ('ci', 'novaSinglePass', 'jacket', 'cured', 'example', 'inlet', (30,)),
             ('co', 'novaSinglePass', 'neck', 'cured', 'example', 'outlet', (30,)),
             ('mt', 'methaloxBooster', 'neck', 'thicker', 'thicker', 'outlet', (30, 90, 150)),
             ('me', 'methaloxBooster', 'neck', 'cured', 'example', 'outlet', (30, 90, 150)))
# What raises a margin. For each engine, its runs' folders with their ribs, the input that is varied and its values, and what is held
levers = (('novaSinglePass', (('lined', '1 mm ribs'), ('rib15', '1.5 mm ribs'), ('cured', '2 mm ribs')),
           'climbWallThickness', (1.0e-3, 1.5e-3, 2.0e-3, 2.5e-3, 3.0e-3, 4.0e-3), {'voluteFOS': 1.75}),
          ('methaloxBooster', (('plain', '1 mm ribs'), ('rib15', '1.5 mm ribs'), ('cured', 'sized ribs, 1.3 margin')),
           'voluteFOS', (1.5, 2.0, 2.5, 3.0), {'climbWallThickness': 3.0e-3, 'outletLineFitting': 'off'}))
pictured = ('ti30', 'tf30', 'me30')
strength = 177.61e6                                                     # [Pa]
sizes = (('novaSinglePass inlet 30', 'ti30', ('0.7', '0.5')), ('methaloxBooster outlet 30', 'tm30', ('0.7',)),
         ('methaloxBooster outlet 30, thicker', 'mt30', ('0.7',)))
atOnce = 3

def raised(runs: str, engine: str, folder: str, ribs: str, key: str, values: tuple, held: dict) -> list:

    '''One run's margins with its volutes drawn again for each value of an input, and the pressure its jacket spends.'''

    with open(os.path.join(runs, folder, f'{engine}.nozzle.pkl'), 'rb') as handle:
        nozzle = pickle.load(handle)
    vars(nozzle).update(held)
    found = []
    for value in values:
        setattr(nozzle, key, value)
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            nozzle.generateRegenVolutes()
        entries = {side: voluteMouths.mouthMargins(nozzle, side) for side in ('inlet', 'outlet')}
        found.append({'engine': engine, 'ribs': ribs, key: value,
                      'margins': {side: {margin.mode: margin.value for margin in entry[0]} for side, entry in entries.items() if entry},
                      'ways': {side: entry[1][0][0].way for side, entry in entries.items() if entry},
                      'spent_Pa': float(nozzle.coolantInitialPressure - nozzle.coolantExitPressure)})
    return found

def solved(slices: str, name: str) -> dict:

    with open(os.path.join(slices, name, 'found.json'), encoding = 'utf-8') as handle:
        return json.load(handle)

def compared(runs: str, slices: str, prefix: str, engine: str, hold: str, folder: str, inputs: str, side: str, places: tuple) -> tuple:

    '''One stretch's slices, solved and checked, and what the figure draws of them.'''

    found, drawn, planes = [], {}, ('Nodes', 'Triangles', 'Plastic')
    with open(os.path.join(runs, folder, f'{engine}.nozzle.pkl'), 'rb') as handle:
        nozzle = pickle.load(handle)
    sections = voluteMouths.mouthSections(nozzle, side, 60)
    for place in places:
        section = min(sections, key = lambda one: abs(np.angle(np.exp(1j * np.radians(one.clocking - place)))))
        _, ((least, _), *_) = voluteMouths.mouthMargins(nozzle, side, [section], strength)
        solution = solved(slices, f'{prefix}{place}')
        limit = solution['collapse']
        # The metal runs away at a limit. A solver that stops where it has strained little has found none
        assert limit['plasticStrain'][-1] > 0.5, f'{prefix}{place} stopped short of collapse'
        found.append({'engine': engine, 'side': side, 'heldBy': hold, 'inputs': inputs, 'clocking_deg': place,
                      'mouth_mm': solution['mouth_mm'], 'elements': solution['elements'], 'solved': limit['times'],
                      'timesSolved': limit['timesSolved'], 'plasticStrain': limit['plasticStrain'],
                      'checked': least.times, 'way': least.way})
        if f'{prefix}{place}' in pictured:
            # The strain in the rib's middle plane. An inlet is solved end for end
            held = np.load(os.path.join(slices, f'{prefix}{place}', 'section.npz'))
            nodes = held['far'] * np.array([1.0 if side == 'outlet' else -1.0, 1.0], dtype = np.float32)
            drawn.update({prefix + name: values for name, values in zip(planes, (nodes, held['farTriangles'], held['farPlastic']))})
            drawn.update({f'{prefix}Path': least.path.astype(np.float32), f'{prefix}Bore': section.bore.astype(np.float32),
                          f'{prefix}Shell': section.shell.astype(np.float32)})
            if least.folds is not None:
                drawn[f'{prefix}Folds'] = least.folds.astype(np.float32)
    return found, drawn

def main(runs: str, slices: str) -> None:

    with ProcessPoolExecutor(atOnce) as pool:
        waiting = [pool.submit(compared, runs, slices, *stretch) for stretch in stretches]
        varied = [pool.submit(raised, runs, engine, folder, ribs, key, values, held)
                  for engine, folders, key, values, held in levers for folder, ribs in folders]
        found, drawn = [], {}
        for one in waiting:
            entries, arrays = one.result()
            found += entries
            drawn.update(arrays)
            for entry in entries:
                print(f"{entry['engine']} {entry['side']}, held by its {entry['heldBy']}, {entry['inputs']}, {entry['clocking_deg']} deg: "
                      f"{entry['solved']:.3f} solved, {entry['checked']:.3f} checked, "
                      f"{100.0 * (entry['checked'] / entry['solved'] - 1.0):+.0f} percent, {entry['way']}", flush = True)
        cures = [entry for one in varied for entry in one.result()]
    for entry in cures:
        print({name: value for name, value in entry.items() if name != 'margins'},
              {side: round(of['yield'], 3) for side, of in entry['margins'].items()}, flush = True)
    finer = {name: {size: solved(slices, f'{prefix}m{size}')['collapse']['times'] for size in tried} for name, prefix, tried in sizes}
    ratios = [entry['checked'] / entry['solved'] for entry in found]
    print(f'{len(found)} slices, {min(ratios):.3f} to {max(ratios):.3f}; on finer meshes {finer}')
    with open(os.path.join(here, 'results', 'mouths.json'), 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump({'strength_Pa': strength, 'slices': found, 'finer': finer, 'cures': cures}, handle, indent = 1)
        handle.write('\n')
    np.savez_compressed(os.path.join(here, 'results', 'mouths.npz'), **drawn)

if __name__ == '__main__':
    main(*sys.argv[1:3])
