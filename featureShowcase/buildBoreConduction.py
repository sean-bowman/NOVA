# -- The Wall Behind a Round Channel -- #

'''

How a round channel's wall carries heat, in a metal that conducts and one that does not.

Above, half a pitch solved and mirrored to a whole one, at a station of the shipped engine's barrel in its own GRCop-42 and
in Inconel 718. Below, the hottest place on the same wall as the channel's radius changes and its share of the coolant does
not, over the channel's middle and over the web between two channels. A smaller channel cools harder and leaves a wider web.
In copper that pays down to about a third of the radius drawn. In Inconel the web is hotter at every smaller size.

The films, the gas and the coolant are the station's in validation/pitchSection. The coolant's film goes with the radius as
Dittus and Boelter's does at one mass flow, to the power of -1.8. The wall is taken as a flat strip, which reads about 10 K
over NOVA's own wedge here.

Run from the NOVA root, in a few seconds:

    python featureShowcase/buildBoreConduction.py

Writes featureShowcase/boreConduction.png.

Author: Sean Bowman

'''

import json
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
for folder in (here, os.path.join(root, 'src'), os.path.join(root, 'validation', 'boreConduction')):
    sys.path.insert(0, folder)

import cell
import showcasePalette as style
from NOVA.boreConduction import shapes
from NOVA.materials import wallConductivityCurve

station = 8                 # of the up pass, over the barrel
metals = (('GRCop-42', style.copper), ('Inconel 718', style.blue))

def solved(case: dict, metal: str, radius: float) -> dict:

    '''The wall's temperatures at one channel radius [K], the groups they were read at and the scale from the cell's to them.'''

    pitch = 2.0*math.pi*case['radius']/case['count']
    film = case['coolantFilm']*(0.5*case['width']/radius)**1.8
    curve, hot, cold = wallConductivityCurve(metal), case['gasDrives'], case['coolant']
    for _ in range(60):
        k = float(curve.mean(hot, cold))
        groups = (case['wall']/radius, 0.5*pitch/radius - 1.0, film*radius/k, case['gasFilm']*radius/k)
        middle, mean, web, bore = shapes(*groups)
        heat = (case['gasDrives'] - case['coolant'])/(0.5*mean/k + 1.0/(case['gasFilm']*pitch))
        scale = 0.5*heat/k
        hot, cold = case['coolant'] + scale*max(middle, web), case['coolant'] + scale*bore

    return {'middle': case['coolant'] + scale*middle, 'web': case['coolant'] + scale*web, 'groups': groups, 'scale': scale}

def draw(path: str) -> None:

    with open(os.path.join(root, 'validation', 'pitchSection', 'results', 'engineCases.json'), encoding = 'utf-8') as file:
        case = next(entry for entry in json.load(file)['cases'] if entry['pass'] == 0 and entry['station'] == station)
    pitch, bore = 2.0*math.pi*case['radius']/case['count'], 0.5*case['width']

    style.applyStyle()
    figure, axes = plt.subplot_mosaic([['copper', 'inconel'], ['along', 'along']], figsize = (10.5, 9.0), height_ratios = (1.15, 1.0))
    for (metal, _), name in zip(metals, ('copper', 'inconel')):
        found = solved(case, metal, bore)
        x, y, field, corners = cell.solve(*found['groups'], whole = True)['field']
        temperature = case['coolant'] + found['scale']*field
        triangles = np.vstack([corners[:, [0, 1, 2]], corners[:, [0, 2, 3]]])
        for side in (1.0, -1.0):
            drawn = axes[name].tripcolor(Triangulation(1e3*bore*side*x, 1e3*bore*y, triangles), temperature, shading = 'gouraud',
                                         cmap = style.temperatureMap, vmin = float(temperature.min()), vmax = float(temperature.max()))
        bar = figure.colorbar(drawn, ax = axes[name], pad = 0.02, fraction = 0.05)
        bar.set_label('Temperature [K]')
        axes[name].set_title(f'{metal}: channel {found["middle"]:.0f} K, web {found["web"]:.0f} K', loc = 'left', color = style.ink)
        axes[name].set(aspect = 'equal', xlabel = 'Round the wall [mm]', ylabel = 'From the channel\'s middle [mm]')

    radii = np.linspace(0.12*pitch, 0.5*pitch*0.97, 120)
    for metal, color in metals:
        rows = [solved(case, metal, radius) for radius in radii]
        for place, dash, label in (('middle', '-', 'over the channel\'s middle'), ('web', '--', 'over the web')):
            axes['along'].plot(1e3*radii, [row[place] for row in rows], color = color, ls = dash, lw = 2.0, label = f'{metal}, {label}')
    axes['along'].axvline(1e3*bore, color = style.border, lw = 1.2)
    axes['along'].annotate('drawn above', (1e3*bore, 0.03), xycoords = ('data', 'axes fraction'), xytext = (-5, 0), textcoords = 'offset points',
                           ha = 'right', color = style.muted)
    axes['along'].set(xlabel = 'Channel radius [mm]', ylabel = 'Hot face [K]', xlim = (1e3*radii[0], 1e3*radii[-1]))
    axes['along'].legend(frameon = False, loc = 'center left', bbox_to_anchor = (0.0, 0.37))
    figure.tight_layout()
    figure.savefig(path, dpi = 150)
    plt.close(figure)

if __name__ == '__main__':
    draw(os.path.join(here, 'boreConduction.png'))
