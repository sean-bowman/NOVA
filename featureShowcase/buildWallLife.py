# -- The Hot Wall's Life Along the Jacket -- #

'''

How many firings the hot wall over a channel lasts at each station of the shipped engine's jacket
(src/NOVA/wallLife.py), over the wall's two face temperatures and the contour it runs along.

The life is Porowski's ligament method, a bound: on NASA's cycled copper cylinders it gives 0.04 to 1.4 times
the measured firings (validation/hotWallLife). Where the wall is cool enough that it stops thinning before it
necks, it is held at the longest life the fatigue tests reached.

Run from the NOVA root; it solves the engine, about a minute. A path to a pickled solved engine skips the solve:

    python featureShowcase/buildWallLife.py

Writes featureShowcase/hotWallLife.png.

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
from NOVA.wallLife import hotWallLife
import showcasePalette as style

def solve() -> Nozzle:

    '''The shipped engine with its jacket solved.'''

    with open(os.path.join(root, 'src', 'NOVA', 'assets', 'NOVANozzle.json'), encoding = 'utf-8') as handle:
        config = json.load(handle)
    config.update(plotsEnabled = False, export = False, fusedPart = 'off', makePlume = False, makeInletVolute = False,
                  makeOutletVolute = False)
    nozzle = Nozzle()
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter('ignore')
        nozzle.generateNozzle(configPath = config)
    return nozzle

def draw(nozzle, path: str) -> None:

    '''Three panels on one axis: the contour, the wall's faces, and the firings.'''

    life = hotWallLife(nozzle)
    results = nozzle.channelThermalResults
    axial = 1e3 * life.axial
    style.applyStyle()
    fig, axes = plt.subplots(3, 1, figsize = (11.5, 9.0), sharex = True, height_ratios = (1.0, 1.2, 1.8))
    axes[0].plot(axial, 1e3 * np.asarray(nozzle.rRegenNozzleTrimmed), color = style.copper, lw = 2.0)
    axes[0].set(ylabel = 'Wall radius [mm]', ylim = (0, None))
    barrel = int(np.argmin(np.abs(axial + 194.0)))
    for key, color, name, rise in (('metalWallTemperature', style.copper, 'gas side', 10),
                                   ('coldWallTemperature', style.blue, 'coolant side', -16)):
        values = np.asarray(results[key], dtype = float)
        axes[1].plot(axial, values, color = color, lw = 2.0)
        axes[1].annotate(name, (axial[barrel], values[barrel]), xytext = (0, rise), textcoords = 'offset points', ha = 'center',
                         color = style.ink)
    axes[1].set(ylabel = 'Hot wall [K]', ylim = (0, 950))
    for values, color, name in ((life.stationCycles, style.copper, 'to failure'),
                                (life.stationDesignCycles, style.blue, 'within the\nstandard\'s factors')):
        axes[2].plot(axial, values, color = color, lw = 2.0)
        axes[2].annotate(name, (axial[-1], values[-1]), xytext = (6, 0), textcoords = 'offset points', va = 'center', color = style.ink)
    axes[2].plot(1e3 * life.place, life.cycles, 'o', ms = 8, color = style.copper, mec = style.background, mew = 2)
    axes[2].annotate(f'{life.cycles:.0f} firings, by {life.mode}', (1e3 * life.place, life.cycles), xytext = (0, 14),
                     textcoords = 'offset points', ha = 'center', color = style.ink)
    axes[2].set(yscale = 'log', ylabel = 'Firings', xlabel = 'Axial station from the throat [mm]')
    axes[0].set_title('Hot wall life under repeated firings, shipped engine', loc = 'left', color = style.ink)
    axes[2].set_xlim(axial[0] - 15, axial[-1] + 170)
    fig.align_ylabels()
    fig.tight_layout()
    fig.savefig(path, dpi = 150)
    plt.close(fig)

if __name__ == '__main__':
    if len(sys.argv) > 1:
        with open(sys.argv[1], 'rb') as handle:
            engine = pickle.load(handle)
    else:
        engine = solve()
    draw(engine, os.path.join(here, 'hotWallLife.png'))
