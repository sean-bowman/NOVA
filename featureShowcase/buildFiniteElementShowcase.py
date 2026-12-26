# -- The Jacket and a Volute in Finite Elements -- #

'''

What finite elements make of the shipped engine beside NOVA's closed forms.

`jacketSections.png` is the jacket (validation/pitchSection): half a pitch of the barrel by its temperature and by the strain a
firing puts it through, then three readings at stations along the engine. They are the hot face at its highest, how many times
its pressures a section carries before it collapses, and the strain a firing puts in the hot wall.

`voluteCut.png` is the outlet volute, its line and the jacket under them, cut out of the fused part (validation/partCut): the
stress under pressure on the outside and on the plane the line leaves in, and the strain in a rib's middle as a slice collapses.

Run from the NOVA root, in seconds. It reads those folders' results:

    python featureShowcase/buildFiniteElementShowcase.py

Author: Sean Bowman

'''

import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg', force = True)
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.tri import Triangulation

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)

import showcasePalette as style

sectionResults = os.path.join(here, '..', 'validation', 'pitchSection', 'results')
cutResults = os.path.join(here, '..', 'validation', 'partCut', 'results')

def drawBarrel(figure, axes) -> None:

    '''Half a pitch of the barrel, mirrored to a whole channel: temperature, and the strain range of a firing.'''

    held = np.load(os.path.join(sectionResults, 'barrel.npz'))
    points, faces = 1e3 * held['nodes'], held['faces']
    fields = ((held['temperature'], 'Temperature [K]', style.temperatureMap, None),
              (100.0 * held['strain'], 'Strain range [%]', style.pressureMap, 4.0))
    for axis, (values, label, colors, most) in zip(axes, fields):
        triangles = np.vstack([faces[:, [0, 1, 2]], faces[:, [0, 2, 3]]])
        for side in (1.0, -1.0):
            drawn = axis.tripcolor(Triangulation(side * points[:, 1], points[:, 0], triangles), values, shading = 'gouraud', cmap = colors,
                                   vmin = float(values[np.unique(faces)].min()), vmax = most)
        bar = figure.colorbar(drawn, ax = axis, pad = 0.02, fraction = 0.05, extend = 'neither' if most is None else 'max')
        bar.set_label(label)
        axis.set_aspect('equal')
        axis.set_xlabel('Round the wall [mm]')
        axis.set_ylabel('Radius [mm]')

def drawAlong(axes) -> None:

    '''Temperature, collapse and strain at the up channels' stations.'''

    with open(os.path.join(sectionResults, 'jacket.json'), encoding = 'utf-8') as handle:
        rows = [row for row in json.load(handle)['sections'] if row['pass'] == 0]
    x = 1e3 * np.array([row['axial'] for row in rows])

    def of(name: str, scale: float = 1.0, closed: bool = True) -> np.ndarray:

        return scale * np.array([(row['nova'] if closed else row)[name] for row in rows])

    solved = dict(color = style.copper, lw = 1.8, marker = 'o', ms = 4, mec = style.panel, mew = 0.5)
    heat, limit, strain = axes
    highest = np.maximum(of('gasSide', closed = False), of('gasSideRib', closed = False))
    heat.plot(x, highest, label = 'finite elements', **solved)
    heat.plot(x, of('gasSide'), color = style.blue, lw = 1.8, label = 'NOVA')
    heat.set_ylabel('Hot face at its highest [K]')

    limit.plot(x, of('limit', closed = False), label = 'finite elements', **solved)
    for name, label, color, dashes in (('ringLimit', 'ring', style.blue, '-'), ('wallLimit', 'hot wall in bending', style.green, '--'),
                                       ('ribLimit', 'ribs in tension', style.yellow, '-.')):
        limit.plot(x, of(name), color = color, lw = 1.6, ls = dashes, label = f'NOVA, {label}')
    limit.axhline(1.1, color = style.ink, lw = 0.9)
    limit.text(x[0], 1.03, 'yield factor of safety, 1.10', color = style.ink, fontsize = 8, ha = 'left', va = 'top')
    limit.set_ylim(0.6, 6.5)
    limit.set_ylabel('Pressure at collapse over its own [-]')

    strain.plot(x, of('strainLargest', 100.0, False), label = 'finite elements, largest', **solved)
    strain.plot(x, of('strain', 100.0, False), color = style.copper, lw = 1.4, ls = '--', label = 'finite elements, mean across the wall')
    strain.plot(x, of('freeStrain', 200.0), color = style.blue, lw = 1.8, label = 'NOVA, at a point')
    strain.plot(x, of('freeStrain', 100.0), color = style.blue, lw = 1.4, ls = '--', label = 'NOVA, free mismatch')
    strain.set_ylim(0.0, 8.0)
    strain.set_ylabel('Strain in a firing [%]')
    for axis in axes:
        axis.set_xlabel('Axial position from the throat [mm]')
        axis.legend(fontsize = 8, loc = 'upper right')

def jacketFigure() -> None:

    figure = plt.figure(figsize = (13.0, 9.0))
    layout = figure.add_gridspec(2, 6, height_ratios = (1.15, 1.0))
    drawBarrel(figure, [figure.add_subplot(layout[0, :3]), figure.add_subplot(layout[0, 3:])])
    drawAlong([figure.add_subplot(layout[1, 2 * k:2 * k + 2]) for k in range(3)])
    with open(os.path.join(sectionResults, 'jacket.json'), encoding = 'utf-8') as handle:
        forward = -1e3 * json.load(handle)['studies'][0]['axial']
    figure.suptitle(f'The shipped engine\'s jacket in finite elements: a channel {forward:.0f} mm forward of the throat, and stations along '
                    'the wall', color = style.ink, fontsize = 11)
    figure.tight_layout(rect = (0.0, 0.0, 1.0, 0.98))
    figure.savefig(os.path.join(here, 'jacketSections.png'), dpi = 160, facecolor = figure.get_facecolor())

def cutFigure() -> None:

    held = np.load(os.path.join(cutResults, 'section.npz'))
    figure, axes = plt.subplots(2, 2, figsize = (14.0, 9.0), layout = 'constrained')
    axes, neck = axes.ravel(), ((322.0, 350.0), (88.0, 104.0))
    most = 250.0
    # The outside, seen from beside the line
    corners, stress = held['outside'].astype(float), held['outsideStress'].astype(float)
    eye = np.array([0.45, 0.75, 0.5])
    eye /= np.linalg.norm(eye)
    right = np.cross([0.0, 0.0, 1.0], eye)
    right /= np.linalg.norm(right)
    up = np.cross(eye, right)
    facing = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    facing /= np.maximum(np.linalg.norm(facing, axis = 1, keepdims = True), 1e-12)
    order = np.argsort(corners.mean(axis = 1) @ eye)
    shade = 0.55 + 0.45 * np.abs(facing @ np.array([0.2, 0.55, 0.81]))
    colors = style.pressureMap(np.clip(stress / most, 0.0, 1.0))
    colors[:, :3] *= shade[:, None]
    seen = np.stack([corners @ right, corners @ up], axis = -1)
    axes[0].add_collection(PolyCollection(seen[order], facecolors = colors[order], edgecolors = colors[order], linewidths = 0.3))
    axes[0].set_xlim(seen[..., 0].min(), seen[..., 0].max())
    axes[0].set_ylim(seen[..., 1].min(), seen[..., 1].max())
    axes[0].axis('off')
    # The plane the line leaves in, whole and at the neck
    plane = Triangulation(held['plane'][:, 0], held['plane'][:, 1], held['planeTriangles'])
    for axis, limits in zip(axes[1:3], (None, neck)):
        drawn = axis.tripcolor(plane, held['planeStress'], shading = 'gouraud', cmap = style.pressureMap, vmin = 0.0, vmax = most)
        if limits is not None:
            axis.set_xlim(*limits[0])
            axis.set_ylim(*limits[1])
            axis.triplot(plane, color = style.ink, lw = 0.2, alpha = 0.4)
    figure.colorbar(drawn, ax = axes[:3], label = 'Von Mises stress under pressure [MPa]', pad = 0.015, fraction = 0.03, extend = 'max',
                    location = 'left')
    # The rib's middle in the slice, as it collapses
    rib = np.load(os.path.join(cutResults, 'slice.npz'))
    plane = Triangulation(rib['far'][:, 0], rib['far'][:, 1], rib['farTriangles'])
    drawn = axes[3].tripcolor(plane, 100.0 * rib['farPlastic'], shading = 'gouraud', cmap = style.pressureMap, vmin = 0.0, vmax = 20.0)
    axes[3].set_xlim(*neck[0])
    axes[3].set_ylim(*neck[1])
    figure.colorbar(drawn, ax = axes[3], label = 'Plastic strain [%]', pad = 0.015, fraction = 0.04, extend = 'max')
    titles = ('The cut, from the side of the line', 'The plane the line leaves in', 'The climb under the scroll',
              'The end of a rib as the slice collapses')
    for axis, title in zip(axes, titles):
        axis.set_title(title, color = style.ink, fontsize = 9.5)
        axis.set_aspect('equal')
    for axis in axes[1:]:
        axis.set_xlabel('Axial position forward of the throat [mm]')
        axis.set_ylabel('Radius [mm]')
    figure.suptitle('The shipped engine\'s outlet volute and line, cut out of the fused part', color = style.ink, fontsize = 11)
    figure.savefig(os.path.join(here, 'voluteCut.png'), dpi = 160, facecolor = figure.get_facecolor())

def main() -> None:

    style.applyStyle()
    jacketFigure()
    if os.path.exists(os.path.join(cutResults, 'section.npz')):
        cutFigure()

if __name__ == '__main__':
    main()
