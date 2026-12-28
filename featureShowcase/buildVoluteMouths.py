# -- The Jacket Where Its Channels Open Into a Volute -- #

'''

How a jacket comes apart where its channels open into a scroll, by finite elements and by NOVA's check (`NOVA.voluteMouths`).

`voluteMouths.png` has the strain in a rib as three mouths collapse, with the way the check says each goes drawn over it: the ribs of
the single-pass example's inlet, at 1 mm, torn from the bore down; the shipped engine's outlet parted between the scroll and its flange;
and the methalox example's outlet, whose ribs part while its thick scroll folds open round them. Under them are the loads every slice
solved collapses at, solved and checked, and what the ribs, the wall under the climb and the scroll's own wall do for the two examples.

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

def drawMouth(axis, held, prefix: str, way: str, title: str):

    '''A rib's middle plane as its slice collapses, with the check's way drawn over it.'''

    nodes, path, shell = held[f'{prefix}Nodes'], held[f'{prefix}Path'], held[f'{prefix}Shell']
    plane = Triangulation(nodes[:, 0], nodes[:, 1], held[f'{prefix}Triangles'])
    drawn = axis.tripcolor(plane, 100.0 * held[f'{prefix}Plastic'], shading = 'gouraud', cmap = style.pressureMap, vmin = 0.0, vmax = 20.0)
    line = dict(color = style.ink, lw = 1.8, solid_capstyle = 'round')

    def drawFolds(folds: np.ndarray) -> None:

        axis.plot(*folds, color = style.ink, lw = 1.0, ls = '--')
        axis.plot(*folds, ls = 'none', marker = 'o', ms = 7, mfc = style.panel, mec = style.ink, mew = 1.6)

    if way == 'tearing':
        # Down the tear to its foot and across to the hinge, from which the wall folds round to the other side
        hinge, foot, top = path
        axis.plot(*np.stack([top, foot, hinge], axis = -1), **line)
        drawFolds(np.vstack([hinge, held[f'{prefix}Folds']]).T)
    elif way == 'spreading':
        # From where it last comes into the metal, up to the bore
        along = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(path, axis = 0), axis = 1))])
        fine = np.linspace(0.0, along[-1] - 0.5, 2000)
        x, y = (np.interp(fine, along, values) for values in path.T)
        outside = np.nonzero(plane.get_trifinder()(x, y) < 0)[0]
        first = outside[-1] + 1 if len(outside) else 0
        axis.plot(x[first:], y[first:], **line)
        drawFolds(held[f'{prefix}Folds'].T)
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

    kinds = (('novaSinglePass', 'thin', 'Single pass, 1 mm ribs', style.blue, 'o'),
             ('novaSinglePass', 'example', 'Single pass as it ships', style.blue, '*'),
             ('methaloxBooster', 'thin', 'Methalox, 1 mm ribs', style.green, 'o'),
             ('methaloxBooster', 'thicker', 'Methalox, 1.5 mm ribs and a thick scroll', style.green, 's'),
             ('methaloxBooster', 'example', 'Methalox as it ships', style.green, '*'),
             ('NOVANozzle', 'example', 'Shipped engine', style.copper, '*'))
    for engine, inputs, label, color, marker in kinds:
        chosen = [entry for entry in slices if (entry['engine'], entry['inputs']) == (engine, inputs)]
        axis.plot([entry['solved'] for entry in chosen], [entry['checked'] for entry in chosen], ls = 'none', marker = marker,
                  ms = 13 if marker == '*' else 8, color = color, mec = style.panel, mew = 0.8, label = label)
    along = np.array([0.0, 2.5])
    axis.plot(along, along, color = style.ink, lw = 1.0)
    axis.fill_between(along, 0.7 * along, along, color = style.ink, alpha = 0.08, lw = 0.0)
    axis.text(2.22, 1.62, 'band: up to 30\npercent under', color = style.ink, fontsize = 8, ha = 'center', va = 'center')
    axis.axhline(1.1, color = style.ink, lw = 0.8, ls = ':')
    axis.text(2.46, 1.08, 'yield factor of safety, 1.10', color = style.ink, fontsize = 8, ha = 'right', va = 'top')
    axis.set_xlim(0.4, 2.5)
    axis.set_ylim(0.4, 2.5)
    axis.set_aspect('equal')
    axis.set_xlabel('Times its pressure at collapse, finite elements [-]')
    axis.set_ylabel('Times its pressure, NOVA [-]')
    axis.set_title('Slices half a channel wide, at one strength', color = style.ink, fontsize = 9.5)
    axis.legend(fontsize = 8, loc = 'upper left')

def drawLever(axis, cures: list, engine: str, key: str, scale: float, ships: tuple, words: tuple) -> None:

    '''An example's least margin on yield against one of its inputs, a line for each way of making the ribs. A ring is on what ships.'''

    rows = [entry for entry in cures if entry['engine'] == engine]
    ribs = list(dict.fromkeys(entry['ribs'] for entry in rows))
    last = scale * max(entry[key] for entry in rows)
    first = scale * min(entry[key] for entry in rows)
    for name, color in zip(ribs, (style.blue, style.green, style.copper)):
        line = [entry for entry in rows if entry['ribs'] == name]
        x = [scale * entry[key] for entry in line]
        y = [min(of['yield'] for of in entry['margins'].values()) for entry in line]
        axis.plot(x, y, color = color, lw = 1.8, marker = 'o', ms = 5, mec = style.panel, mew = 0.6)
        axis.text(last + 0.03 * (last - first), y[-1], f"{name.replace(', ', chr(10))}\n{1e-6 * line[0]['spent_Pa']:.2f} MPa spent",
                  color = style.ink, fontsize = 8, va = 'center')
        if name == ships[0]:
            at = int(np.argmin(np.abs(np.array(x) - ships[1])))
            axis.plot(x[at], y[at], ls = 'none', marker = 'o', ms = 13, mfc = 'none', mec = style.ink, mew = 1.4)
    axis.axhline(0.0, color = style.ink, lw = 0.9)
    axis.set_xlim(first - 0.05 * (last - first), last + 0.42 * (last - first))
    axis.set_xticks(np.arange(first, last + 1e-9, 0.5 if last - first < 2.0 else 1.0))
    axis.set_xlabel(words[0])
    axis.set_ylabel('Least margin at a mouth on yield [-]')
    axis.set_title(words[1], color = style.ink, fontsize = 9.5)

def main() -> None:

    style.applyStyle()
    held = np.load(os.path.join(results, 'mouths.npz'))
    with open(os.path.join(results, 'mouths.json'), encoding = 'utf-8') as handle:
        found = json.load(handle)
    figure, axes = plt.subplots(2, 3, figsize = (20.0, 11.6), layout = 'constrained')
    slices = {(entry['engine'], entry['heldBy'], entry['inputs']): entry for entry in found['slices'] if entry['clocking_deg'] == 30}
    for axis, prefix, key, title in zip(axes[0], ('ti', 'tf', 'me'), (
            ('novaSinglePass', 'jacket', 'thin'), ('NOVANozzle', 'flange', 'example'), ('methaloxBooster', 'neck', 'example')), (
            'The single pass\'s inlet with 1 mm ribs, torn open at {:.2f} times its pressure',
            'The shipped engine\'s outlet and its flange, parted at {:.2f} times',
            'The methalox booster\'s outlet, spread at {:.2f} times')):
        drawn = drawMouth(axis, held, prefix, slices[key]['way'], title.format(slices[key]['solved']))
    figure.colorbar(drawn, ax = axes[0], label = 'Plastic strain in the rib\'s middle at collapse [%]', pad = 0.01, fraction = 0.02,
                    extend = 'max')
    drawSlices(axes[1, 0], found['slices'])
    drawLever(axes[1, 1], found['cures'], 'novaSinglePass', 'climbWallThickness', 1e3, ('2 mm ribs', 3.0),
              ('Wall under the climb [mm]', 'What holds the single pass\'s mouths'))
    drawLever(axes[1, 2], found['cures'], 'methaloxBooster', 'voluteFOS', 1.0, ('sized ribs, 1.3 margin', 2.5),
              ('Factor the scroll\'s wall is sized to [-]', 'What holds the methalox booster\'s outlet, 3 mm under its climb'))
    figure.suptitle('The jacket where its channels open into a volute', color = style.ink, fontsize = 11)
    figure.savefig(os.path.join(here, 'voluteMouths.png'), dpi = 160, facecolor = figure.get_facecolor())

if __name__ == '__main__':
    main()
