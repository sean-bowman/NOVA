# -- Stiffening Rings on the Methalox Booster's Extension -- #

'''

The rings that hold a radiation-cooled extension round (src/NOVA/extensionRings.py), on the methalox booster
example with a 1.5 mm shell of C103 started and stopped at sea level.

The top drawing is the half section of the extension with its rings, colored by the temperature of the metal: the
shell's from its own solution, each ring's as a fin that radiates from both faces. Under it, on the same axis, are
what the air outside pushes with over the exhaust, and the side load while the separation stands at each station.

The lower drawings are the two sets of collapse tests the sizes stand on (validation/extensionRings): 36 cylinders
against a bay's formula, and what share of its strength each bay and ring here uses.

Run from the NOVA root, about two minutes:

    python featureShowcase/buildExtensionRingShowcase.py

Writes featureShowcase/extensionRings.png, and prints the rings.

Author: Sean Bowman

'''

import json
import os
import sys
import tempfile

import numpy as np
import matplotlib
matplotlib.use('Agg', force = True)
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)

import showcasePalette as style
from buildPrintShowcase import assets, solve
from NOVA import extensionRings
from NOVA.extensionCircuit import radiativeRemainder

figurePath = os.path.join(here, 'extensionRings.png')
recordPath = os.path.join(here, '..', 'validation', 'extensionRings', 'results', 'collapseTests.json')

def drawSection(axis, figure, nozzle) -> None:

    '''The shell and its rings in half section by temperature. The shell is drawn at five times its thickness.'''

    ringed = nozzle.extensionRingSolution
    part = radiativeRemainder(nozzle.extensionCircuitSolution, len(nozzle.xExtension))
    wall = np.interp(ringed.axial, np.asarray(nozzle.xExtension)[part], nozzle.radiativeExtensionSolution.extensionWallTemperature)
    shapes, heat = [], []
    x, r, thick = 1e3 * ringed.axial, 1e3 * ringed.radius, 5e3 * ringed.thickness
    marks = [*range(0, len(x) - 10, 10), len(x) - 1]
    for i, j in zip(marks[:-1], marks[1:]):
        shapes.append([(x[i], r[i]), (x[j], r[j]), (x[j], r[j] + thick), (x[i], r[i] + thick)])
        heat.append(0.5 * (wall[i] + wall[j]))
    for ring in ringed.rings:
        z, fin = extensionRings.finProfile(ring.temperature, ring.height, ring.width, nozzle.extensionThermalConductivity,
                                           nozzle.extensionOuterEmissivity * nozzle.extensionOuterViewFactor, nozzle.extensionSinkTemperature)
        foot = 1e3 * ring.radius + thick
        low, high = 1e3 * (ring.axial - 0.5 * ring.width), 1e3 * (ring.axial + 0.5 * ring.width)
        for a, b, t in zip(z[:-1], z[1:], 0.5 * (fin[1:] + fin[:-1])):
            shapes.append([(low, foot + 1e3*a), (high, foot + 1e3*a), (high, foot + 1e3*b), (low, foot + 1e3*b)])
            heat.append(t)
        axis.annotate(f'{1e3*ring.width:.1f} x {1e3*ring.height:.1f}', (1e3 * ring.axial, foot + 1e3 * ring.height), xytext = (0, 5),
                      textcoords = 'offset points', ha = 'center', color = style.ink, fontsize = 8.5)
    drawn = PolyCollection(shapes, array = np.array(heat), cmap = style.temperatureMap, norm = Normalize(min(heat), max(heat)), lw = 0)
    axis.add_collection(drawn)
    figure.colorbar(drawn, ax = axis, label = 'Metal temperature [K]', pad = 0.01, fraction = 0.03)
    axis.set_xlim(x[0] - 10.0, x[-1] + 32.0)
    axis.set_ylim(r[0] - 12.0, r[-1] + 62.0)
    axis.set_aspect('equal')
    axis.set_ylabel('Radius [mm]')
    axis.set_title(f'{len(ringed.rings)} rings, {ringed.ringMass:.1f} kg on a shell of {ringed.shellMass:.1f} kg '
                   '(width x height in mm; the shell drawn five times as thick)', color = style.ink, fontsize = 9.5)

def drawLoad(axis, force, nozzle) -> None:

    '''The pressure over the exhaust's at each station, and the side load while the separation stands there.'''

    ringed = nozzle.extensionRingSolution
    part = radiativeRemainder(nozzle.extensionCircuitSolution, len(nozzle.xExtension))
    x = np.asarray(nozzle.xExtension)[part]
    pressure, mach = np.asarray(nozzle.extensionNearWallPressure)[part], np.asarray(nozzle.extensionNearWallMachNumber)[part]
    axis.plot(1e3 * ringed.axial, 1e-3 * ringed.pressure, color = style.blue, lw = 1.8)
    axis.plot(1e3 * x, 1e-3 * extensionRings.separationRatio(mach) * ringed.ambient, color = style.muted, lw = 1.2, ls = '--')
    axis.set_ylim(0.0, 80.0)
    axis.set_ylabel('Pressure [kPa]')
    axis.set_xlabel('Axial position from the throat [mm]')
    axis.text(1e3 * x[2], 69.0, 'the most the air pushes over the exhaust', color = style.blue, fontsize = 8.5)
    axis.text(1e3 * x[2], 27.0, 'the exhaust\'s pressure where it separates', color = style.muted, fontsize = 8.5)
    load, *_ = extensionRings.sideLoad(x, np.asarray(nozzle.rExtension)[part], pressure, mach, ringed.ambient)
    force.plot(1e3 * x, 1e-3 * load, color = style.copper, lw = 1.8)
    force.set_ylim(0.0, None)
    force.set_ylabel('Side load, peak [kN]')
    force.set_xlabel('Axial position of the separation [mm]')
    for ring in ringed.rings:
        for each in (axis, force):
            each.axvline(1e3 * ring.axial, color = style.border, lw = 0.8, zorder = 0)

def drawTests(axis) -> None:

    '''The 1934 cylinders against a bay's formula with its knockdown.'''

    with open(recordPath, encoding = 'utf-8') as handle:
        rows = json.load(handle)['shells']['rows']
    given, tested = (np.array([6.894757 * row[key] for row in rows]) for key in ('design', 'test'))
    line = np.array([40.0, 3000.0])
    axis.loglog(line, line, color = style.ink, lw = 1.2)
    axis.loglog(given, tested, 'o', ms = 5, color = style.copper, mec = style.panel, mew = 0.6)
    axis.set_xlim(*line)
    axis.set_ylim(*line)
    axis.set_xlabel('Bay formula with its knockdown [kPa]')
    axis.set_ylabel('Collapse in the test [kPa]')
    axis.set_title('36 steel cylinders, Windenburg and Trilling 1934', color = style.ink, fontsize = 9.5)

def drawShares(axis, nozzle) -> None:

    '''The margins of the run, as the share of each strength in use with its factor of safety.'''

    margins = [margin for margin in nozzle.structuralMargins if margin.model == 'extensionRings']
    names = {'shell under outside pressure and side load': 'shell between rings', 'its plane under outside pressure': 'ring, buckling',
             'side load and outside pressure': 'ring, stress', 'shell beside it under thermal strain': 'shell at a cold ring, strain'}
    shares = [1.0 / (1.0 + margin.value) for margin in margins]
    axis.barh(range(len(margins)), shares, color = style.copper, height = 0.55)
    for k, share in enumerate(shares):
        axis.text(1.03, k, f'{share:.2f}', va = 'center', color = style.ink, fontsize = 8.5)
    axis.axvline(1.0, color = style.ink, lw = 1.2)
    axis.set_yticks(range(len(margins)), [names[margin.check] + (f', {margin.mode}' if margin.check == 'side load and outside pressure' else '')
                                          for margin in margins])
    axis.invert_yaxis()
    axis.set_xlim(0.0, 1.15)
    axis.set_xlabel('Load times its factor, over strength [-]')
    axis.set_title('The hardest used of each kind', color = style.ink, fontsize = 9.5)

def main() -> None:

    style.applyStyle()
    with tempfile.TemporaryDirectory() as folder:
        nozzle = solve(os.path.join(assets, 'examples', 'methaloxBooster.json'),
                       {'extensionRings': True, 'extensionThickness': 1.5e-3}, folder)
    print(json.dumps(nozzle.extensionRingSolution.summary(), indent = 1))

    figure = plt.figure(figsize = (11.0, 9.6))
    layout = figure.add_gridspec(3, 2, height_ratios = (1.35, 0.8, 1.0))
    drawSection(figure.add_subplot(layout[0, :]), figure, nozzle)
    drawLoad(figure.add_subplot(layout[1, 0]), figure.add_subplot(layout[1, 1]), nozzle)
    drawTests(figure.add_subplot(layout[2, 0]))
    drawShares(figure.add_subplot(layout[2, 1]), nozzle)
    figure.suptitle('The methalox booster\'s extension with rings that hold it round at sea level', color = style.ink, fontsize = 11)
    figure.tight_layout(rect = (0.0, 0.0, 1.0, 0.98))
    figure.savefig(figurePath, dpi = 160, facecolor = figure.get_facecolor())

if __name__ == '__main__':
    main()
