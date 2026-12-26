# -- The Jacket Where Its Channels Open Into a Volute -- #

'''

How a jacket comes apart where its channels open into a scroll, by finite elements and by NOVA's check (`NOVA.voluteMouths`).

`voluteMouths.png` has the strain in a rib as two mouths collapse, with the way the check says each goes drawn over it: the ribs of the
single-pass example's inlet torn from the bore down, and the shipped engine's outlet parted between the scroll and its flange. Beside
them are the loads every slice solved collapses at, solved and checked, and what thicker ribs and a thicker wall under the climb do for
the single pass.

Run from the NOVA root, in seconds. It reads validation/partCut/results, which `mouths.py` there writes:

    python featureShowcase/buildVoluteMouths.py

Author: Sean Bowman

'''

import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg', force = True)
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)

import showcasePalette as style

results = os.path.join(here, '..', 'validation', 'partCut', 'results')

def drawMouth(axis, held, prefix: str, title: str):

    '''A rib's middle plane as its slice collapses, with the check's way drawn over it.'''

    nodes, path, shell = held[f'{prefix}Nodes'], held[f'{prefix}Path'], held[f'{prefix}Shell']
    plane = Triangulation(nodes[:, 0], nodes[:, 1], held[f'{prefix}Triangles'])
    drawn = axis.tripcolor(plane, 100.0 * held[f'{prefix}Plastic'], shading = 'gouraud', cmap = style.pressureMap, vmin = 0.0, vmax = 20.0)
    line = dict(color = style.ink, lw = 1.8, solid_capstyle = 'round')
    if len(path) == 5:
        # A tear: the hinge, its foot, its top, and the scroll's far fold and near one
        hinge, foot, top, far, near = path
        axis.plot(*np.stack([top, foot, hinge], axis = -1), **line)
        folds = np.stack([hinge, near, far], axis = -1)
        axis.plot(*folds, color = style.ink, lw = 1.0, ls = '--')
        axis.plot(*folds, ls = 'none', marker = 'o', ms = 7, mfc = style.panel, mec = style.ink, mew = 1.6)
    else:
        # As far as it last leaves the metal
        inside = np.nonzero(plane.get_trifinder()(path[:, 0], path[:, 1]) >= 0)[0]
        axis.plot(*path[:inside[-1] + 2].T, **line)
    # Round the scroll, down to the gas side
    middle, half = 0.5 * (shell[:, 0].min() + shell[:, 0].max()), 0.5 * (shell[:, 1].max() - path[:, 1].min()) + 6.0
    axis.set_xlim(middle - 1.15 * half, middle + 1.15 * half)
    axis.set_ylim(path[:, 1].min() - 8.0, path[:, 1].min() - 8.0 + 2.0 * half)
    axis.set_aspect('equal')
    axis.set_xlabel('Axial position forward of the throat [mm]')
    axis.set_ylabel('Radius [mm]')
    axis.set_title(title, color = style.ink, fontsize = 9.5)
    return drawn

def drawSlices(axis, slices: list) -> None:

    '''Each slice's load at collapse, the check's against the solution's.'''

    kinds = (('novaSinglePass', 'Single pass, 1 mm ribs', False, style.blue, 'o'),
             ('novaSinglePass', 'Single pass, 2 mm ribs, 3 mm under the climb', True, style.blue, '*'),
             ('methaloxBooster', 'Methalox booster', False, style.green, 's'),
             ('NOVANozzle', 'Shipped engine', False, style.copper, '^'))
    for engine, label, cured, color, marker in kinds:
        chosen = [entry for entry in slices if entry['engine'] == engine and entry['cured'] == cured]
        axis.plot([entry['solved'] for entry in chosen], [entry['checked'] for entry in chosen], ls = 'none', marker = marker,
                  ms = 13 if marker == '*' else 8, color = color, mec = style.panel, mew = 0.8, label = label)
    along = np.array([0.0, 2.5])
    axis.plot(along, along, color = style.ink, lw = 1.0)
    axis.fill_between(along, 0.8 * along, along, color = style.ink, alpha = 0.08, lw = 0.0)
    axis.text(2.22, 1.62, 'band: up to\na fifth under', color = style.ink, fontsize = 8, ha = 'center', va = 'center')
    axis.axhline(1.1, color = style.ink, lw = 0.8, ls = ':')
    axis.text(2.46, 1.08, 'yield factor of safety, 1.10', color = style.ink, fontsize = 8, ha = 'right', va = 'top')
    axis.set_xlim(0.4, 2.5)
    axis.set_ylim(0.4, 2.5)
    axis.set_aspect('equal')
    axis.set_xlabel('Times its pressure at collapse, finite elements [-]')
    axis.set_ylabel('Times its pressure, NOVA [-]')
    axis.set_title('Slices half a channel wide, at one strength', color = style.ink, fontsize = 9.5)
    axis.legend(fontsize = 8, loc = 'upper left')

def drawCure(axis, cures: list) -> None:

    '''The single pass's lesser margin on yield against the wall under its climbs, a line for each rib.'''

    for rib, color in ((1.0, style.blue), (1.5, style.green), (2.0, style.copper)):
        rows = [entry for entry in cures if entry['rib_mm'] == rib]
        x = [entry['climbWall_mm'] for entry in rows]
        y = [min(of['yield'] for of in entry['margins'].values()) for entry in rows]
        axis.plot(x, y, color = color, lw = 1.8, marker = 'o', ms = 5, mec = style.panel, mew = 0.6)
        axis.text(4.08, y[-1], f"{rib:g} mm ribs\n{1e-6 * rows[0]['spent_Pa']:.2f} MPa spent", color = style.ink, fontsize = 8,
                  va = 'center')
    axis.axhline(0.0, color = style.ink, lw = 0.9)
    axis.set_xlim(0.9, 5.0)
    axis.set_xticks([1.0, 2.0, 3.0, 4.0])
    axis.set_xlabel('Wall under the climb [mm]')
    axis.set_ylabel('Lesser of the two mouths\' margins on yield [-]')
    axis.set_title('What holds the single pass\'s mouths', color = style.ink, fontsize = 9.5)

def main() -> None:

    style.applyStyle()
    held = np.load(os.path.join(results, 'mouths.npz'))
    with open(os.path.join(results, 'mouths.json'), encoding = 'utf-8') as handle:
        found = json.load(handle)
    figure, axes = plt.subplots(2, 2, figsize = (14.0, 11.0), layout = 'constrained')
    shown = {('novaSinglePass', 'jacket'), ('NOVANozzle', 'flange')}
    times = {entry['engine']: entry['solved'] for entry in found['slices'] if entry['clocking_deg'] == 30 and not entry['cured']
             and (entry['engine'], entry['heldBy']) in shown}
    drawMouth(axes[0, 0], held, 'ti', f"The single pass's inlet, torn open at {times['novaSinglePass']:.2f} times its pressure")
    drawn = drawMouth(axes[0, 1], held, 'tf', f"The shipped engine's outlet and its flange, parted at {times['NOVANozzle']:.2f} times")
    figure.colorbar(drawn, ax = axes[0], label = 'Plastic strain in the rib\'s middle at collapse [%]', pad = 0.015, fraction = 0.03,
                    extend = 'max')
    drawSlices(axes[1, 0], found['slices'])
    drawCure(axes[1, 1], found['cures'])
    figure.suptitle('The jacket where its channels open into a volute', color = style.ink, fontsize = 11)
    figure.savefig(os.path.join(here, 'voluteMouths.png'), dpi = 160, facecolor = figure.get_facecolor())

if __name__ == '__main__':
    main()
