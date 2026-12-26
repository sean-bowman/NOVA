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

# Third-party imports
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', '..', 'src'))

# Local imports
from NOVA import voluteMouths                                           # noqa: E402

# Each stretch of slices: its folders' prefix, the engine, how the scroll is held, the run, the side and the clockings [deg]. The last
# two are the single pass with ribs of 2 mm and a wall of 3 mm under its climbs
stretches = (('ti', 'novaSinglePass', 'jacket', 'lined', 'inlet', (30, 90, 156)),
             ('tg', 'novaSinglePass', 'flange', 'flanged', 'outlet', (30, 90, 150, 180)),
             ('tm', 'methaloxBooster', 'flange', 'flanged', 'outlet', (30, 90, 150)),
             ('tq', 'methaloxBooster', 'neck', 'plain', 'outlet', (30, 90, 150)),
             ('tf', 'NOVANozzle', 'flange', 'flanged', 'outlet', (30, 90, 150, 162)),
             ('tp', 'NOVANozzle', 'neck', 'plain', 'outlet', (30, 90, 150)),
             ('ci', 'novaSinglePass', 'jacket', 'cured', 'inlet', (30,)),
             ('co', 'novaSinglePass', 'neck', 'cured', 'outlet', (30,)))
# The single pass with thicker ribs: the runs' folders and the ribs [mm]
ribs, climbs = (('lined', 1.0), ('rib15', 1.5), ('cured', 2.0)), (1.0, 1.5, 2.0, 2.5, 3.0, 4.0)
pictured = ('ti30', 'tf30')
strength = 177.61e6                                                     # [Pa]
sizes = (('novaSinglePass inlet 30', 'ti30', ('0.7', '0.5')), ('methaloxBooster outlet 30', 'tm30', ('0.7',)))

def cures(runs: str) -> list:

    '''The single pass's margins with each rib and each wall under its climbs [mm], and the pressure its jacket spends.'''

    found = []
    for folder, rib in ribs:
        with open(os.path.join(runs, folder, 'novaSinglePass.nozzle.pkl'), 'rb') as handle:
            nozzle = pickle.load(handle)
        assert 1e3 * nozzle.infillThickness == rib
        for climb in climbs:
            nozzle.climbWallThickness = 1e-3 * climb
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                nozzle.generateRegenVolutes()
            margins = {side: {margin.mode: margin.value for margin in voluteMouths.mouthMargins(nozzle, side)[0]}
                       for side in ('inlet', 'outlet')}
            found.append({'rib_mm': rib, 'climbWall_mm': climb, 'margins': margins,
                          'spent_Pa': float(nozzle.coolantInitialPressure - nozzle.coolantExitPressure)})
            print(f'ribs {rib} mm, climb wall {climb} mm:', {side: round(of['yield'], 3) for side, of in margins.items()}, flush = True)
    return found

def main(runs: str, slices: str) -> None:

    def solved(name: str) -> dict:

        with open(os.path.join(slices, name, 'found.json'), encoding = 'utf-8') as handle:
            return json.load(handle)

    found, drawn, planes = [], {}, ('Nodes', 'Triangles', 'Plastic')
    for prefix, engine, hold, folder, side, places in stretches:
        with open(os.path.join(runs, folder, f'{engine}.nozzle.pkl'), 'rb') as handle:
            nozzle = pickle.load(handle)
        sections = voluteMouths.mouthSections(nozzle, side, 60)
        for place in places:
            section = min(sections, key = lambda one: abs(np.angle(np.exp(1j * np.radians(one.clocking - place)))))
            _, ((least, _), *_) = voluteMouths.mouthMargins(nozzle, side, [section], strength)
            solution, way = solved(f'{prefix}{place}'), 'tear' if len(least.path) == 5 else 'parting'
            limit = solution['collapse']
            # The metal runs away at a limit. A solver that stops where it has strained little has found none
            assert limit['plasticStrain'][-1] > 0.5, f'{prefix}{place} stopped short of collapse'
            found.append({'engine': engine, 'side': side, 'heldBy': hold, 'cured': folder == 'cured', 'clocking_deg': place,
                          'mouth_mm': solution['mouth_mm'], 'elements': solution['elements'], 'solved': limit['times'],
                          'timesSolved': limit['timesSolved'], 'plasticStrain': limit['plasticStrain'],
                          'checked': least.times, 'way': way})
            print(f"{engine} {side}, held by its {hold}, {place} deg: {limit['times']:.3f} solved, {least.times:.3f} checked, "
                  f"{100.0 * (least.times / limit['times'] - 1.0):+.0f} percent, {way}", flush = True)
            if f'{prefix}{place}' in pictured:
                # The strain in the rib's middle plane. An inlet is solved end for end
                held = np.load(os.path.join(slices, f'{prefix}{place}', 'section.npz'))
                nodes = held['far'] * np.array([1.0 if side == 'outlet' else -1.0, 1.0], dtype = np.float32)
                drawn.update({prefix + name: values for name, values in zip(planes, (nodes, held['farTriangles'], held['farPlastic']))})
                drawn.update({f'{prefix}Path': least.path.astype(np.float32), f'{prefix}Bore': section.bore.astype(np.float32),
                              f'{prefix}Shell': section.shell.astype(np.float32)})
    finer = {name: {size: solved(f'{prefix}m{size}')['collapse']['times'] for size in tried} for name, prefix, tried in sizes}
    ratios = [entry['checked'] / entry['solved'] for entry in found]
    print(f'{len(found)} slices, {min(ratios):.3f} to {max(ratios):.3f}; on finer meshes {finer}')
    with open(os.path.join(here, 'results', 'mouths.json'), 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump({'strength_Pa': strength, 'slices': found, 'finer': finer, 'cures': cures(runs)}, handle, indent = 1)
        handle.write('\n')
    np.savez_compressed(os.path.join(here, 'results', 'mouths.npz'), **drawn)

if __name__ == '__main__':
    main(*sys.argv[1:3])
