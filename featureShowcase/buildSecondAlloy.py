# -- A Jacket of a Second Alloy -- #

'''

What a nickel-alloy jacket on the copper liner does for five engines (src/NOVA/bimetalJacket.py): how thick the shell stands along
the Vulcain-like example's jacket in each alloy, and what every engine's shell weighs. Beside them, the checks against finite
elements of the shipped engine's jacket in two metals (validation/pitchSection/bimetal.py): the pressure a section carries and the
pull square to its bond.

Each shell is sized to the ring check at the margin its own configuration asks for, over the channels and hot wall its solved run
has. All are held to 1.5 mm at the least, whatever the configuration's own floor is, so that the alloy is all that differs. A shell
of two alloys keeps 0.5 mm of it in the liner's closeout. The masses are the shell's alone, with nothing for the volutes, lines and
flanges.

Run from the NOVA root. It reads the solved engines buildCoolingShowcase.py keeps in coolingRuns/:

    python featureShowcase/buildSecondAlloy.py

Writes featureShowcase/secondAlloyJacket.png and prints the masses, the thicknesses and the bond's margins.

Author: Sean Bowman

'''

# Standard library imports
import copy
import json
import math
import os
import pickle
import sys

# Third-party imports
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
sys.path.insert(0, os.path.join(root, 'src'))
sys.path.insert(0, here)

# Local imports
from NOVA.bimetalJacket import checkBond
from NOVA.geometryTools import parallelOffset
from NOVA.jacketShell import shellAlongJacket
from NOVA.materials import wallMaterialCurves
import showcasePalette as style

engines = {'hydroloxVulcain': 'Vulcain-like', 'ssmeNozzle': 'SSME-like', 'keroloxF1': 'F-1-like', 'methaloxBooster': 'Methalox booster',
           'NOVANozzle': 'Shipped engine'}
floor, closeout = 0.0015, 0.0005                                                    # [m]
# Two steels far enough apart to tell from each other and from the copper
alloys = {'Inconel 625 deposited': style.blue, 'Inconel 718 deposited': style.mix(style.blue, style.ink, 0.8)}

def ringVolume(axial: np.ndarray, radius: np.ndarray, inner, outer) -> float:

    '''The volume between two offsets of the wall [m^3]: its section turned about the axis.'''

    (xIn, rIn), (xOut, rOut) = parallelOffset(axial, radius, inner), parallelOffset(axial, radius, outer)
    x, r = np.concatenate([xIn, xOut[::-1]]), np.concatenate([rIn, rOut[::-1]])
    xNext, rNext = np.roll(x, -1), np.roll(r, -1)
    return abs(math.pi / 3.0 * float(np.sum((r**2 + r * rNext + rNext**2) * (xNext - x))))

def shell(nozzle, alloy: str | None) -> dict:

    '''One engine's shell in its liner's alloy (None) or in another: its thickness by station [m], its mass [kg] and the bond's margins.'''

    trial = copy.copy(nozzle)
    trial.shellSizing, trial.shellThickness, trial.shellMaterial = 'sized', floor, alloy
    trial.closeoutThickness = closeout if alloy else None
    thickness = np.asarray(shellAlongJacket(trial), dtype = float)
    wall = [np.asarray(getattr(nozzle, name), dtype = float) for name in ('xRegenNozzleTrimmed', 'rRegenNozzleTrimmed')]
    under = nozzle.hotWallThickness + np.asarray(nozzle.channelDepthTrimmed, dtype = float)
    density = lambda name: float(wallMaterialCurves(name)['density'])
    left = closeout if alloy else 0.0
    mass = density(alloy or nozzle.material) * ringVolume(*wall, under + left, under + thickness)
    if alloy:
        mass += density(nozzle.material) * ringVolume(*wall, under, under + left)
    return {'thickness': thickness, 'mass': mass, 'bond': checkBond(trial)[0] if alloy else []}

def study() -> dict:

    '''Every engine's shell in every alloy, printed as it goes.'''

    found = {}
    for name, label in engines.items():
        with open(os.path.join(here, 'coolingRuns', f'{name}.pkl'), 'rb') as handle:
            nozzle = pickle.load(handle)
        found[name] = {'axial': 1e3 * np.asarray(nozzle.xRegenNozzleTrimmed, dtype = float),
                       'shells': {alloy: shell(nozzle, alloy) for alloy in (None, *alloys)}}
        for alloy, one in found[name]['shells'].items():
            thick, held = 1e3 * one['thickness'], ' '.join(f'{margin.value:+.2f}' for margin in one['bond'])
            print(f'{label:18s} {alloy or nozzle.material:22s} {thick.min():5.2f} to {thick.max():5.2f} mm {one["mass"]:7.1f} kg',
                  f' bond {held or "--"}')
    return found

def draw(found: dict, record: dict, path: str) -> None:

    '''Four panels: the shell along one engine, every engine's shell mass, and the two checks against the solver.'''

    style.applyStyle()
    fig, ((along, masses), (carries, bond)) = plt.subplots(2, 2, figsize = (13.0, 9.0), width_ratios = (1.25, 1.0))

    axial, shells = found['hydroloxVulcain']['axial'], found['hydroloxVulcain']['shells']
    lines = [(None, style.copper, 'GRCop-42'), *((alloy, color, alloy.removesuffix(' deposited')) for alloy, color in alloys.items())]
    for alloy, color, name in lines:
        thickness = 1e3 * shells[alloy]['thickness']
        along.plot(axial, thickness, color = color, lw = 2.0, label = name)
        along.annotate(name, (axial[0], thickness[0]), xytext = (4, 5), textcoords = 'offset points', color = style.ink)
    along.axhline(1e3 * closeout, color = style.muted, lw = 1.0, ls = '--')
    along.annotate('closeout', (axial[-1], 1e3 * closeout), xytext = (0, 4), textcoords = 'offset points', ha = 'right', color = style.muted)
    along.set(title = 'Shell of the Vulcain-like example', xlabel = 'Axial station from the throat [mm]', ylabel = 'Shell thickness [mm]',
              ylim = (0.0, 18.0))

    ticks = []
    for row, (name, label) in enumerate(engines.items()):
        shells = found[name]['shells']
        whole = shells[None]['mass']
        ticks.append(f'{label}\n{whole:,.0f} kg in one alloy')
        for k, (alloy, color) in enumerate(alloys.items()):
            share = 100.0 * shells[alloy]['mass'] / whole
            at = row + 0.19 * (2 * k - 1)
            named = alloy.removesuffix(' deposited') if row == 0 else None
            masses.barh(at, share, height = 0.34, color = color, label = named)
            masses.annotate(f'{shells[alloy]["mass"]:,.0f} kg', (share, at), xytext = (4, 0), textcoords = 'offset points', va = 'center',
                            color = style.ink)
    masses.set_yticks(range(len(ticks)), ticks)
    masses.invert_yaxis()
    masses.grid(axis = 'y', visible = False)
    masses.set(title = 'Shell mass over one of the liner\'s alloy', xlabel = 'Percent', xlim = (0.0, 100.0))
    masses.legend(loc = 'center right', frameon = False)

    for number, line, marker in ((0, '-', 'o'), (1, '--', 's')):
        there = [entry for entry in record['sections'] if entry['pass'] == number]
        at = [1e3 * entry['axial'] for entry in there]
        least = [min(entry['nova'][name] for name in ('ringLimit', 'wallLimit', 'ribLimit')) for entry in there]
        pulls = [[1e-6 * value for value in values] for values in ([entry['pull'] for entry in there],
                                                                   [entry['bond'][1]['stress'] for entry in there])]
        for ax, pair in ((carries, ([entry['limit'] for entry in there], least)), (bond, pulls)):
            for values, color, name in zip(pair, (style.copper, style.blue), ('finite elements', 'the check')):
                ax.plot(at, values, line, marker = marker, ms = 5, color = color, lw = 1.6, label = name if number == 0 else None)
    held = 1e-6 * record['sections'][0]['bond'][1]['strength']
    bond.axhline(held, color = style.ink, lw = 1.0)
    bond.annotate('the joint\'s measured strength', (800.0, held), xytext = (0, 5), textcoords = 'offset points', ha = 'right',
                  color = style.ink)
    carries.set(title = 'What a section carries, shipped engine in Inconel 718', ylabel = 'Collapse over its pressures', ylim = (0.0, None),
                xlabel = 'Axial station from the throat [mm]')
    bond.set(title = 'Pull square to the bond', ylabel = 'Stress [MPa]', ylim = (0.0, 360.0), xlabel = 'Axial station from the throat [mm]')
    for ax in (carries, bond):
        ax.plot([], [], '--', marker = 's', ms = 5, color = style.muted, label = 'down pass')
        ax.legend(loc = 'upper right' if ax is carries else (0.02, 0.6), frameon = False)
    for ax in (along, masses, carries, bond):
        ax.set_title(ax.get_title(), loc = 'left', color = style.ink)
        ax.set_title('')
    fig.tight_layout()
    fig.savefig(path, dpi = 150)
    plt.close(fig)

if __name__ == '__main__':
    with open(os.path.join(root, 'validation', 'pitchSection', 'results', 'bimetal.json'), encoding = 'utf-8') as handle:
        draw(study(), json.load(handle), os.path.join(here, 'secondAlloyJacket.png'))
