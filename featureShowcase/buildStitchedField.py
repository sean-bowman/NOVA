'''
Chamber to exit in one frame: the converging section and the diverging section on one color scale.

The two halves are not the same kind of result and the figure says so. Upstream of the throat there
is no characteristics mesh and nothing solves the flow; what is drawn is the quasi one-dimensional
answer, one Mach number per station held across the cross section. Downstream of the throat the
field is the solved characteristics mesh, with a state at every node.

Putting them on one color scale is what makes the figure useful and also what makes it easy to
misread, so the seam is marked and captioned rather than blended away.

Run after runBaseCase.py:

    python featureShowcase/buildStitchedField.py
'''
import os
import pickle

import matplotlib
matplotlib.use('Agg', force = True)
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from mpl_toolkits.axes_grid1 import make_axes_locatable
import numpy as np

import showcasePalette

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
from NOVA.figures import stitchedFieldFigure

background = showcasePalette.background
panel      = showcasePalette.panel
copper     = showcasePalette.copper
green      = showcasePalette.green
ink        = showcasePalette.ink
muted      = showcasePalette.muted

plt.rcParams.update({
    'figure.facecolor': background, 'axes.facecolor': panel,
    'savefig.facecolor': background, 'text.color': ink,
    'axes.labelcolor': ink, 'axes.edgecolor': muted,
    'xtick.color': muted, 'ytick.color': muted, 'grid.color': showcasePalette.gridColor,
    'axes.grid': False, 'font.size': 9,
    'axes.titlesize': 11, 'axes.titleweight': 'bold', 'legend.framealpha': 0.0,
})

# Label, unit, scale factor, color map, and whether the scale is logarithmic. Pressure falls by three
# orders of magnitude between the chamber and the exit, so a linear scale renders the entire diverging
# section as one flat black and says nothing about it.
quantities = {
    'mach':        ('Mach number',        '[-]',   1.0,  showcasePalette.machMap,        False),
    'pressure':    ('Static pressure',    '[MPa]', 1e-6, showcasePalette.pressureMap,    True),
    'temperature': ('Static temperature', '[K]',   1.0,  showcasePalette.temperatureMap, False),
}

def mirrored(x, r, values):
    '''
    Mirror a half field about the axis, keeping the radial coordinate monotone.

    Concatenating the half onto its own negative leaves the grid doubling back on itself, and
    contourf then fills only one side of it.
    '''
    return (np.concatenate([x[:, ::-1], x], axis = 1),
            np.concatenate([-r[:, ::-1], r], axis = 1),
            np.concatenate([values[:, ::-1], values], axis = 1))

def drawStitched(nozzle, quantity):
    '''One quantity from the chamber to the exit, on a single color scale.'''
    label, unit, scale, colorMap, logarithmic = quantities[quantity]

    # The description the product's field view draws: the quasi one-dimensional answer to the
    # throat plane, nothing solved, and the characteristics mesh from that plane, clipped to the
    # wall that is actually built. The wall carries a station on the throat plane.
    field = stitchedFieldFigure(nozzle, quantity)
    wallX, wallR, throatX = field.wallX, field.wallR, field.throatX
    upstreamX, upstreamR, upstreamValues = mirrored(field.upstreamX, field.upstreamR,
                                                    np.asarray(field.upstreamValues) * scale)
    meshX, meshR, meshValues = field.meshX, field.meshR, np.asarray(field.meshValues) * scale

    lowest = min(float(np.nanmin(upstreamValues)), float(np.nanmin(meshValues)))
    highest = max(float(np.nanmax(upstreamValues)), float(np.nanmax(meshValues)))
    if logarithmic:
        levels = np.geomspace(max(lowest, highest * 1e-4), highest, 80)
        normalization = LogNorm(vmin = levels[0], vmax = levels[-1])
    else:
        levels = np.linspace(lowest, highest, 80)
        normalization = None

    figure, axes = plt.subplots(figsize = (13.5, 5.4))

    axes.contourf(upstreamX * 1e3, upstreamR * 1e3, upstreamValues,
                  levels = levels, cmap = colorMap, extend = 'both', norm = normalization)
    mesh = axes.tricontourf(np.concatenate([meshX, meshX]) * 1e3,
                            np.concatenate([meshR, -meshR]) * 1e3,
                            np.concatenate([meshValues, meshValues]),
                            levels = levels, cmap = colorMap, extend = 'both',
                            norm = normalization)

    axes.plot(wallX * 1e3, wallR * 1e3, color = copper, lw = 1.7)
    axes.plot(wallX * 1e3, -wallR * 1e3, color = copper, lw = 1.7)

    # The seam. Marked rather than blended, because the two sides are different kinds of answer.
    axes.axvline(throatX * 1e3, color = ink, lw = 1.1, ls = '--', alpha = 0.75)
    span = abs(wallR).max() * 1e3
    axes.text(throatX * 1e3 - 0.012 * (wallX[-1] - wallX[0]) * 1e3, 0.86 * span,
              'one dimensional', color = ink, fontsize = 8, ha = 'right', style = 'italic')
    axes.text(throatX * 1e3 + 0.012 * (wallX[-1] - wallX[0]) * 1e3, 0.86 * span,
              'solved', color = ink, fontsize = 8, ha = 'left', style = 'italic')

    axes.set_xlim(wallX.min() * 1e3, wallX.max() * 1e3)
    axes.set_ylim(-1.1 * span, 1.1 * span)
    axes.set_xlabel('Axial station [mm]')
    axes.set_ylabel('Radius [mm]')
    axes.set_title(f'{label} from the chamber to the exit')
    axes.set_aspect('equal', adjustable = 'box')
    axes.grid(False)

    # A colorbar axis matched to the nozzle axes' own rendered width, which the equal aspect
    # ratio shrinks well below the figure width. A colorbar spanning the full figure instead
    # would leave the nozzle sitting in dead space on both sides once the figure is saved tight.
    cax = make_axes_locatable(axes).append_axes('bottom', size = '4%', pad = 0.5)
    bar = figure.colorbar(mesh, cax = cax, orientation = 'horizontal',
                          label = f'{label} {unit}' + (', logarithmic' if logarithmic else ''))
    if logarithmic:
        # Decade ticks. The default picks the level values themselves, which on a geometric
        # sequence come out as unreadable six-figure mantissas.
        decades = 10.0 ** np.arange(np.floor(np.log10(levels[0])), np.ceil(np.log10(levels[-1])) + 1)
        decades = decades[(decades >= levels[0]) & (decades <= levels[-1])]
        bar.set_ticks(decades)
        bar.set_ticklabels([f'{value:g}' for value in decades])

    path = os.path.join(here, f'stitchedField{quantity.capitalize()}.png')
    figure.savefig(path, dpi = 150, bbox_inches = 'tight')
    plt.close(figure)
    print(f'  wrote {os.path.basename(path)}')
    return path

def main():
    with open(os.path.join(here, 'showcaseBase.pkl'), 'rb') as handle:
        nozzle = pickle.load(handle)

    print('Rendering stitched chamber-to-exit fields')
    for quantity in quantities:
        drawStitched(nozzle, quantity)

if __name__ == '__main__':
    main()
