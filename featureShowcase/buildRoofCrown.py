# -- A Roofed Volute's Wall, Uniform and Tapered -- #

'''

The two walls NOVA can put round a roofed volute section, sized to one pressure and one allowable stress: a
uniform one by the ring's frame analysis (`structuralMargins.roofWallRatio`), and one that thickens toward the
roof's apex (src/NOVA/roofCrown.py). Below them, the stress each carries on its cuts from the apex round to the
bottom.

Both curves are read off the plane-strain solution in validation/roofBending. The uniform wall is sized by the
frame, which reads over the solution at the apex, so its curve stays under the allowable.

Run from the NOVA root, in a few seconds:

    python featureShowcase/buildRoofCrown.py

Writes featureShowcase/roofCrown.png.

Author: Sean Bowman

'''

import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(here), 'src'))
sys.path.insert(0, here)

from NOVA import roofCrown
import showcasePalette as style

limit = 45.0                # [deg] the shipped engine's overhang limit
allowable = 10.3            # [-] the shipped outlet volute's allowable stress over its pressure

def teardrop(radius: float, angle: float) -> np.ndarray:

    '''A circle under two flats whose normals stand at an angle from straight up, closed, (n, 2).'''

    turns = np.linspace(math.radians(angle), 2.0 * math.pi - math.radians(angle), 400)
    arc = radius * np.column_stack([np.sin(turns), np.cos(turns)])
    apex = [[0.0, radius / math.cos(math.radians(angle))]]
    return np.vstack([apex, arc, apex])

def draw(path: str) -> None:

    style.applyStyle()
    fig, axes = plt.subplot_mosaic([['uniform', 'tapered'], ['stress', 'stress']], figsize = (10.5, 9.6), height_ratios = (1.7, 1.0))
    for name, color, title in (('uniform', style.blue, 'Uniform wall'), ('tapered', style.copper, 'Tapered toward the apex')):
        side, angle = roofCrown.roofShape(name, 1.0, allowable, limit)
        ax = axes[name]
        shell, bore = teardrop(1.0 + side, angle), teardrop(1.0, limit)
        ax.fill(*shell.T, color = color, alpha = 0.85, lw = 0)
        ax.fill(*bore.T, color = style.background, lw = 0)
        area = roofCrown.metalArea(side, angle, limit)
        ax.text(0.0, 0.0, f'side wall {side:.2f} R\nmetal {area:.2f} R$^2$', ha = 'center', va = 'center', color = style.ink)
        ax.set_title(title, loc = 'left', color = style.ink)
        ax.set(aspect = 'equal', xlim = (-1.75, 1.75), ylim = (-1.7, 2.75))
        ax.axis('off')

        thickness, membrane, moment = roofCrown.cutForces(side, angle, limit)
        stress = (np.abs(membrane) / thickness + 6.0 * np.abs(moment) / thickness**2 / roofCrown.bendingCredit)[1:] + 0.5
        flat = len(stress) - 199
        along = np.concatenate([np.linspace(0.0, math.tan(math.radians(limit)), flat),
                                math.tan(math.radians(limit)) + np.linspace(math.radians(limit), math.pi, 200)[1:] - math.radians(limit)])
        axes['stress'].plot(along, stress, color = color, lw = 2.0, label = title)
    ax = axes['stress']
    ax.axhline(allowable, color = style.muted, lw = 1.2, ls = '--')
    ax.annotate('allowable', (0.985, allowable), xycoords = ('axes fraction', 'data'), xytext = (0, 4), textcoords = 'offset points',
                ha = 'right', color = style.ink)
    ax.axvline(math.tan(math.radians(limit)), color = style.border, lw = 1.2)
    ax.annotate('end of the flat', (math.tan(math.radians(limit)), 0.5), xytext = (5, 0), textcoords = 'offset points', color = style.muted)
    ax.set(xlabel = 'Distance round the bore from the apex, over its radius R', ylabel = 'Stress over the pressure',
           xlim = (0.0, float(along[-1])), ylim = (0.0, 12.5))
    ax.legend(loc = 'lower right', frameon = False)
    fig.tight_layout()
    fig.savefig(path, dpi = 150)
    plt.close(fig)

if __name__ == '__main__':
    draw(os.path.join(here, 'roofCrown.png'))
