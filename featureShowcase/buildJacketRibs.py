# -- The Ribs Between the Channels Along the Jacket -- #

'''

The ribs of the shipped engine's jacket at each station, one thickness from end to end and sized to their check
(src/NOVA/jacketRibs.py): how thick they stand and the margin each leaves on yield, over the contour they run along.

The check is the coolant's pressure over a channel's width carried by the rib beside it (src/NOVA/structuralMargins.py).
Finite-element sections of the same jacket cross-check it (validation/pitchSection).

Run from the NOVA root; it solves the engine twice, about three minutes. Two paths to pickled solved engines, the sized one
first, skip the solves:

    python featureShowcase/buildJacketRibs.py

Writes featureShowcase/jacketRibs.png.

Author: Sean Bowman

'''

import contextlib
import io
import json
import os
import pickle
import sys
import warnings

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
sys.path.insert(0, os.path.join(root, 'src'))
sys.path.insert(0, here)

from NOVA import Nozzle
from NOVA.structuralMargins import channelRibs, safetyFactorsOf, strengths
import showcasePalette as style

def solve(sizing: str) -> Nozzle:

    '''The shipped engine with its jacket solved on ribs set one way.'''

    with open(os.path.join(root, 'src', 'NOVA', 'assets', 'NOVANozzle.json'), encoding = 'utf-8') as handle:
        config = json.load(handle)
    config.update(plotsEnabled = False, export = False, fusedPart = 'off', makePlume = False, makeInletVolute = False,
                  makeOutletVolute = False, ribSizing = sizing)
    nozzle = Nozzle()
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter('ignore')
        nozzle.generateNozzle(configPath = config)
    return nozzle

def yieldMargins(nozzle, entry: dict) -> np.ndarray:

    '''A pass's ribs' margins on yield, station by station [-].'''

    stress = float(nozzle.coolantInitialPressure) * entry['opened'] / entry['rib']
    onYield = np.array([strengths(nozzle.material, float(value))[0] for value in entry['temperature']])
    return onYield / (safetyFactorsOf(nozzle).onYield * stress) - 1.0

def draw(sized, uniform, path: str) -> None:

    '''Three panels on one axis: the contour, the ribs' thickness and their margins.'''

    axial = 1e3 * np.asarray(sized.xRegenNozzleTrimmed, dtype = float)
    style.applyStyle()
    fig, axes = plt.subplots(3, 1, figsize = (11.5, 9.0), sharex = True, height_ratios = (1.0, 1.5, 1.5))
    axes[0].plot(axial, 1e3 * np.asarray(sized.rRegenNozzleTrimmed), color = style.ink, lw = 1.5)
    axes[0].set(ylabel = 'Wall radius [mm]', ylim = (0, None))
    axes[2].axhline(0.0, color = style.ink, lw = 0.8)
    for engine, color, name, rise in ((uniform, style.blue, 'one thickness', -10), (sized, style.copper, 'sized to\nthe check', 10)):
        for entry, line in zip(channelRibs(engine), ('-', '--')):
            stations = entry['stations']
            axes[1].plot(axial[stations], 1e3 * entry['rib'], line, color = color, lw = 2.0)
            axes[2].plot(axial[stations], yieldMargins(engine, entry), line, color = color, lw = 2.0)
            if line == '-':
                for ax, value in ((axes[1], 1e3 * entry['rib'][-1]), (axes[2], yieldMargins(engine, entry)[-1])):
                    ax.annotate(name, (axial[stations][-1], value), xytext = (6, rise), textcoords = 'offset points', va = 'center',
                                color = style.ink)
    axes[1].set(ylabel = 'Rib [mm]', ylim = (0.0, None))
    axes[2].set(ylabel = 'Margin on yield', ylim = (-0.4, 3.0), xlabel = 'Axial station from the throat [mm]')
    axes[1].plot([], [], '-', color = style.ink, label = 'up pass')
    axes[1].plot([], [], '--', color = style.ink, label = 'down pass')
    axes[1].legend(loc = 'lower left', frameon = False)
    axes[0].set_title('Ribs between the channels, shipped engine', loc = 'left', color = style.ink)
    axes[2].set_xlim(axial[0] - 15, axial[-1] + 130)
    fig.align_ylabels()
    fig.tight_layout()
    fig.savefig(path, dpi = 150)
    plt.close(fig)

if __name__ == '__main__':
    if len(sys.argv) > 2:
        engines = []
        for given in sys.argv[1:3]:
            with open(given, 'rb') as handle:
                engines.append(pickle.load(handle))
    else:
        engines = [solve('sized'), solve('uniform')]
    draw(*engines, os.path.join(here, 'jacketRibs.png'))
