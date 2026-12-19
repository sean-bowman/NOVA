# -- The Print Check in Two Build Orientations -- #

'''

The fused part's print check (src/NOVA/printPreparation.py) on the shipped and example engines,
a figure of one part checked standing each way up, and one of the shapes that part is given to
print and to be measured from.

Each engine is solved once and its part fused by the mesh kernel alone, which is what the check
reads; the exact kernel's part is the same solid and takes minutes more. The check then runs with
the exit plane on the plate (tilt 0) and with the forward end on it (tilt 180), at the default
limits: 45 degrees, a 6.35 mm largest unsupported hole and a 0.76 mm smallest hole.

The figure is the shipped nozzle, drawn to print standing on its exit plane, as a half section with
the build direction up: once standing that way and once turned over. The half section cuts through
the outlet volute's throat, and what is drawn is what lies within one channel pitch of it: copper
where an outside surface needs a support, with the support's column in gray down to the part below
or the plate; red where a passage wall overhangs, where no support can be removed.

The second figure is the same part up close, in four drawings: the outlet volute at its throat with
its roof and skirt, the jacket's end face on the plate (datum A), the band on the shell (datum B)
and its flat seen along the axis (datum C), the datums as finished and with their machining stock.

Run from the NOVA root; it solves seven engines, about twenty-five minutes. `--figure` solves only
the figures' engine and draws both again:

    python featureShowcase/buildPrintShowcase.py
    python featureShowcase/buildPrintShowcase.py --figure

Writes featureShowcase/printCheckTilts.png, featureShowcase/printShapes.png and
featureShowcase/printCheckStudy.json, and prints the study as a table.

Author: Sean Bowman

'''

import contextlib
import io
import json
import os
import sys
import tempfile

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
sys.path.insert(0, os.path.join(root, 'src'))
sys.path.insert(0, here)

from NOVA import Nozzle, fusedPart, printPreparation
from NOVA.printPreparation import PrintSettings, uprightRotation
import showcasePalette as style

assets = os.path.join(root, 'src', 'NOVA', 'assets')
squircles = {'inletVoluteCrossSection': 'squarc', 'outletVoluteCrossSection': 'squarc',
             'inletVoluteTilt': -45.0, 'outletVoluteTilt': -45.0}
engines = [
    ('NOVANozzle', os.path.join(assets, 'NOVANozzle.json'), {}),
    ('novaSinglePass', os.path.join(assets, 'examples', 'novaSinglePass.json'), {}),
    ('novaSinglePass, squircle volutes', os.path.join(assets, 'examples', 'novaSinglePass.json'), squircles),
    ('keroloxF1', os.path.join(assets, 'examples', 'keroloxF1.json'), {}),
    ('hydroloxVulcain', os.path.join(assets, 'examples', 'hydroloxVulcain.json'), {}),
    ('methaloxBooster', os.path.join(assets, 'examples', 'methaloxBooster.json'), {}),
    ('ssmeNozzle', os.path.join(assets, 'examples', 'ssmeNozzle.json'), {}),
]
figureEngine = 'NOVANozzle'
tilts = (0.0, 180.0)
figurePath = os.path.join(here, 'printCheckTilts.png')
shapesPath = os.path.join(here, 'printShapes.png')
studyPath = os.path.join(here, 'printCheckStudy.json')

def solve(path: str, changes: dict, folder: str) -> Nozzle:

    '''An engine solved with its jacket and volutes, figures and files off.'''

    with open(path, encoding = 'utf-8') as handle:
        config = json.load(handle)
    config.pop('_comment', None)
    config.update(plotsEnabled = False, export = False, fusedPart = False, plumeFieldReach = None,
                  filename = 'printCheck', **changes)
    configPath = os.path.join(folder, 'config.json')
    with open(configPath, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(config, handle)
    nozzle = Nozzle()
    with contextlib.redirect_stdout(io.StringIO()):
        nozzle.generateNozzle(configPath = configPath)
    return nozzle

def summary(report: dict) -> dict:

    '''What the study keeps of one check.'''

    return {
        'prints':                  report['prints'],
        'buildHeight_mm':          round(report['buildHeight_mm'], 1),
        'externalSupportArea_cm2': round(1e-2 * report['externalSupportArea_mm2'], 1),
        'passage':                 {group['body']: {'regions': group['regions'], 'widest_mm': round(group['widest_mm'], 2)}
                                    for group in report['groups'] if group['kind'] == 'passage'},
        'drains':                  all(entry['drains'] for entry in report['networks']),
        'smallestPassage_mm':      round(report['smallestPassage']['size_mm'], 2),
        'supportEnvelope_cm3':     round(1e-3 * report['supports']['volume_mm3'], 1),
        'supportOnPlate_cm2':      round(1e-2 * report['supports']['onPlate_mm2'], 1),
        'tallestSupport_mm':       round(report['supports']['tallest_mm'], 1),
    }

def _wrapped(angle: np.ndarray) -> np.ndarray:

    return (np.asarray(angle) + np.pi) % (2.0 * np.pi) - np.pi

def drawPanel(axis, nozzle, report: dict, corners: np.ndarray, passage: np.ndarray, columns: np.ndarray,
              title: str) -> None:

    '''

    One half section through the outlet volute's throat, the build direction up. The facets that
    need action are those within one channel pitch of the section, drawn where they lie.

    '''

    rotation = uprightRotation(np.asarray(report['buildDirection']))
    flip = 1.0 if report['buildDirection'][0] > 0 else -1.0
    plate = report['plateHeight_mm']

    def height(axialMm: np.ndarray) -> np.ndarray:

        # The export frame's X is minus NOVA's axial station, and the build direction is +X or -X here
        return flip * -np.asarray(axialMm) - plate

    # The section's clocking, in NOVA's own frame: the outlet volute's throat, its last section
    throat = np.asarray(nozzle.yOutletVolute, dtype = float)[-1], np.asarray(nozzle.zOutletVolute, dtype = float)[-1]
    clocking = float(np.arctan2(throat[1].mean(), throat[0].mean()))
    halfPitch = np.pi / float(nozzle.nChannel)

    for axial, radial, color in ((nozzle.xRegenNozzleTrimmed, nozzle.rRegenNozzleTrimmed, style.copperDim),
                                 (nozzle.xNozzleShell, nozzle.rNozzleShell, style.muted)):
        axis.plot(1e3 * np.asarray(radial), height(1e3 * np.asarray(axial)), color = color, lw = 1.2)
    for side in ('Inlet', 'Outlet'):
        for body, color in (('Volute', style.dim), ('VoluteShell', style.muted)):
            x, y, z = (getattr(nozzle, f'{c}{side}{body}', None) for c in 'xyz')
            if x is None:
                continue
            x, y, z = (np.asarray(v, dtype = float) for v in (x, y, z))
            # The section nearest the cut, each row of the grid being one section round the scroll
            k = int(np.argmin(np.abs(_wrapped(np.arctan2(z.mean(axis = 1), y.mean(axis = 1)) - clocking))))
            axis.plot(1e3 * np.hypot(y[k], z[k]), height(1e3 * x[k]), color = color, lw = 0.9)

    # The facets, export frame onto NOVA's (-X, -Y, Z), within half a pitch of the cut
    centroids = corners.mean(axis = 1)
    near = np.abs(_wrapped(np.arctan2(centroids[:, 2], -centroids[:, 1]) - clocking)) < halfPitch
    radius = np.hypot(centroids[:, 1], centroids[:, 2])

    # Each support column as a line from its foot to the facet it holds up
    if len(columns):
        tops, feet = (columns.reshape(-1, 8, 3, 3)[:, k].mean(axis = 1) for k in (0, 1))
        inWedge = np.abs(_wrapped(np.arctan2(tops[:, 2], -tops[:, 1]) - clocking)) < halfPitch
        for top, foot in zip(tops[inWedge], feet[inWedge]):
            axis.plot([np.hypot(top[1], top[2])] * 2, [top @ rotation[2] - plate, foot @ rotation[2] - plate],
                      color = style.dim, lw = 0.4, alpha = 0.5, rasterized = True)
        axis.plot([], [], color = style.dim, lw = 1.0, label = 'Support column, to the part below or the plate')

    for chosen, color, label in ((~passage & near, style.copper, 'Outside: supported from outside, removed after the build'),
                                 (passage & near, style.red, 'Passage wall: no support can be removed, will not print')):
        if chosen.any():
            axis.scatter(radius[chosen], (centroids[chosen] @ rotation[2]) - plate, s = 2.0, color = color,
                         label = label, rasterized = True, linewidths = 0)
    axis.axhline(0.0, color = style.ink, lw = 1.6)
    axis.text(0.98, 0.012, 'build plate', transform = axis.transAxes, ha = 'right', va = 'bottom', color = style.muted,
              fontsize = 8)
    verdict = 'prints as drawn' if report['prints'] else 'will not print as drawn'
    axis.set_title(f'{title}\n{verdict}', color = style.ink, fontsize = 10)
    axis.set_xlabel('Radius [mm]')
    axis.set_aspect('equal')
    axis.set_xlim(left = 0.0)

def drawShapes(bodies) -> None:

    '''

    The shapes a part is given to print and the datums it is measured from, four drawings of the
    bodies it is fused from, each in the meridional plane or along the axis [mm].

    Parameters:
    -----------
    bodies : fusedPart.PartBodies
        Of a nozzle standing on its exit plane, with a skirted outlet volute and datums.

    '''

    datums = bodies.datums
    plane, band, flat, stock = datums['A'], datums['B'], datums['C'], datums['stock_mm']
    plate = -plane['axial_mm']                          # the finished end face, in the export frame
    named = {body.name: body for body in bodies.metal + bodies.bores}
    jacket = np.vstack([np.column_stack(piece) for piece in named['jacket'].pieces])
    bandLoop = np.vstack([np.column_stack(piece) for piece in named['datum band'].pieces])
    side = np.array([-np.sin(np.radians(flat['clocking_deg'])), np.cos(np.radians(flat['clocking_deg']))])

    figure, axes = plt.subplots(2, 2, figsize = (10.0, 8.8))

    def metal(axis, loop: np.ndarray, color: str = style.copperDim) -> None:

        axis.fill(loop[:, 1], loop[:, 0] - plate, color = color, alpha = 0.55, lw = 0)
        axis.plot(loop[:, 1], loop[:, 0] - plate, color = style.muted, lw = 0.9)

    # -- The outlet volute at the section the flat faces, its throat -- #
    axis = axes[0, 0]
    metal(axis, jacket)
    for name, color in (('outlet volute shell', style.copper), ('outlet volute bore', style.panel)):
        grid = named[name].grid
        turn = np.arctan2(grid[..., 2].mean(axis = 0), grid[..., 1].mean(axis = 0)) - np.arctan2(side[1], side[0])
        section = grid[:, int(np.argmin(np.abs(_wrapped(turn))))]
        loop = np.column_stack([section[:, 0], np.hypot(section[:, 1], section[:, 2])])
        axis.fill(loop[:, 1], loop[:, 0] - plate, color = color, alpha = 0.55 if 'shell' in name else 1.0, lw = 0)
        axis.plot(loop[:, 1], loop[:, 0] - plate, color = style.ink, lw = 1.0)
        if 'shell' in name:
            low, high, right = loop[:, 0].min(), loop[:, 0].max(), loop[:, 1].max()
            foot, top = loop[int(np.argmin(loop[:, 0]))], loop[int(np.argmax(loop[:, 0]))]
            limit = np.radians(bodies.printing.overhangAngle)
            axis.annotate('roof', (top[1], top[0] - plate), xytext = (12, 4), textcoords = 'offset points',
                          color = style.ink, fontsize = 9)
            reach = 0.5 * (right - foot[1])
            axis.annotate(f'skirt, {bodies.printing.overhangAngle:g} degrees',
                          (foot[1] + reach, foot[0] + reach * np.tan(limit) - plate), xytext = (10, -14),
                          textcoords = 'offset points', color = style.ink, fontsize = 9)
    axis.set_xlim(foot[1] - 18.0, right + 45.0)
    axis.set_ylim(low - plate - 8.0, high - plate + 8.0)
    axis.set_title('Outlet volute at its throat', color = style.ink, fontsize = 10)

    # -- The end face on the plate -- #
    axis = axes[0, 1]
    metal(axis, jacket)
    inner, outer = plane['innerRadius_mm'], plane['outerRadius_mm']
    axis.plot([inner - 2.0, outer + 2.0], [0.0, 0.0], color = style.green, lw = 1.4, label = 'Finished datum')
    axis.axhline(-stock, color = style.ink, lw = 1.6)
    axis.annotate('A', (0.5 * (inner + outer), 0.0), xytext = (0, 6), textcoords = 'offset points', color = style.ink,
                  fontsize = 11, fontweight = 'bold', ha = 'center')
    axis.set_xlim(inner - 4.0, outer + 4.0)
    axis.set_ylim(-stock - 2.5, 0.75 * (outer - inner + 8.0) - stock - 2.5)
    axis.set_title(f'End face on the plate, {stock:g} mm of stock', color = style.ink, fontsize = 10)

    # -- The band in the meridional plane, its flat's side -- #
    axis = axes[1, 0]
    metal(axis, jacket)
    metal(axis, bandLoop, style.copper)
    fromA, middle = band['fromA_mm'], 0.5 * sum(band['fromA_mm'])
    axis.plot([band['radius_mm']] * 2, fromA, color = style.green, lw = 1.6)
    axis.plot([flat['distance_mm']] * 2, fromA, color = style.green, lw = 1.6, ls = '--')
    for key, x in (('B', band['radius_mm']), ('C', flat['distance_mm'])):
        axis.annotate(key, (x, fromA[1]), xytext = (0, 5), textcoords = 'offset points', color = style.ink, fontsize = 11,
                      fontweight = 'bold', ha = 'center')
    reach = 0.6 * (fromA[1] - fromA[0]) + 5.0
    axis.set_xlim(band['radius_mm'] - 14.0, band['radius_mm'] + 10.0)
    axis.set_ylim(middle - reach - 3.0, middle + reach)
    axis.set_title(f'Band on the shell, {middle:.0f} mm from A', color = style.ink, fontsize = 10)

    # -- The flat along the axis, its normal up -- #
    axis = axes[1, 1]
    shellRadius = band['radius_mm'] - band['height_mm']
    turn = np.radians(np.linspace(-20.0, 20.0, 401))
    printed = np.minimum(band['printedRadius_mm'], flat['printedDistance_mm'] / np.cos(turn))
    finished = np.minimum(band['radius_mm'], flat['distance_mm'] / np.cos(turn))
    axis.fill(np.concatenate([printed * np.sin(turn), (shellRadius * np.sin(turn))[::-1]]),
              np.concatenate([printed * np.cos(turn), (shellRadius * np.cos(turn))[::-1]]), color = style.copper,
              alpha = 0.55, lw = 0, label = 'As printed')
    axis.plot(finished * np.sin(turn), finished * np.cos(turn), color = style.green, lw = 1.4)
    axis.annotate('C', (0.0, flat['distance_mm']), xytext = (0, -14), textcoords = 'offset points', color = style.ink,
                  fontsize = 11, fontweight = 'bold', ha = 'center')
    axis.annotate('B', (band['radius_mm'] * np.sin(0.27), band['radius_mm'] * np.cos(0.27)), xytext = (0, -16),
                  textcoords = 'offset points', color = style.ink, fontsize = 11, fontweight = 'bold', ha = 'center')
    axis.set_title(f"Flat along the axis, {flat['width_mm']:.0f} mm across", color = style.ink, fontsize = 10)
    axis.set_xlabel('Across the flat [mm]')
    axis.set_ylabel("Along the flat's normal [mm]")
    axis.set_xlim(-38.0, 38.0)
    axis.set_ylim(flat['distance_mm'] - 32.0, flat['distance_mm'] + 24.0)

    for axis in axes.ravel():
        axis.set_aspect('equal')
    for axis in axes.ravel()[:3]:
        axis.set_xlabel('Radius [mm]')
        axis.set_ylabel('Height above datum A [mm]')
    handles, labels = [sum(pair, []) for pair in zip(*(axis.get_legend_handles_labels() for axis in axes.ravel()))]
    figure.legend(handles, labels, loc = 'lower center', ncol = 2, frameon = False, fontsize = 9)
    figure.suptitle('The shapes and datums the shipped nozzle is printed with, standing on its exit plane',
                    color = style.ink, fontsize = 11)
    figure.tight_layout(rect = (0.0, 0.04, 1.0, 0.97))
    figure.savefig(shapesPath, dpi = 160, facecolor = figure.get_facecolor())

def main() -> None:

    # --figure draws both figures again from their one engine and leaves the study as it was written
    figureOnly = '--figure' in sys.argv[1:]
    style.applyStyle()
    study, panels = {}, {}
    with tempfile.TemporaryDirectory() as folder:
        for name, path, changes in engines:
            if figureOnly and name != figureEngine:
                continue
            nozzle = solve(path, changes, folder)
            bodies = fusedPart.partBodies(nozzle, 'printCheck')
            mesh = fusedPart.checkedMesh(bodies)
            study[name] = {}
            for tilt in tilts:
                report, corners, passage, columns = printPreparation.checkPrint(mesh, PrintSettings(tilt = tilt))
                study[name][f'tilt {tilt:g}'] = summary(report)
                if name == figureEngine:
                    panels[tilt] = (report, corners, passage, columns)
            print(f'{name}: ' + '; '.join(f'{key} {"prints" if value["prints"] else "fails"}'
                                          for key, value in study[name].items()), flush = True)
            if name == figureEngine:
                figureNozzle = nozzle
                drawShapes(bodies)

    if not figureOnly:
        with open(studyPath, 'w', encoding = 'utf-8', newline = '\n') as handle:
            json.dump(study, handle, indent = 2)

    figure, axes = plt.subplots(1, 2, figsize = (10.0, 7.6), sharey = True)
    for axis, tilt, title in zip(axes, tilts, ('Exit plane on the plate (printTilt 0)',
                                               'Forward end on the plate (printTilt 180)')):
        drawPanel(axis, figureNozzle, *panels[tilt], title)
    axes[0].set_ylabel('Build height [mm]')
    handles, labels = [sum(pair, []) for pair in zip(axes[0].get_legend_handles_labels(), axes[1].get_legend_handles_labels())]
    unique = dict(zip(labels, handles))
    figure.legend(list(unique.values()), list(unique.keys()), loc = 'lower center', ncol = 1, frameon = False,
                  markerscale = 8, fontsize = 9)
    figure.suptitle('Print check: the shipped nozzle, drawn to print standing on its exit plane, each way up',
                    color = style.ink, fontsize = 11)
    figure.tight_layout(rect = (0.0, 0.13, 1.0, 0.95))
    figure.savefig(figurePath, dpi = 160, facecolor = figure.get_facecolor())

    print('\n| Engine | Tilt | Prints | Passage overhangs past the limit (widest, mm) | Outside to support [cm^2] | '
          'Support envelope [cm^3] | Tallest support [mm] | Narrowest passage [mm] |')
    print('| --- | --- | --- | --- | --- | --- | --- | --- |')
    for name, checks in study.items():
        for key, value in checks.items():
            passages = ', '.join(f'{body} ({entry["widest_mm"]:.1f})' for body, entry in value['passage'].items()) or 'none'
            print(f'| {name} | {key[5:]} | {"yes" if value["prints"] else "no"} | {passages} | '
                  f'{value["externalSupportArea_cm2"]:.0f} | {value["supportEnvelope_cm3"]:.0f} | '
                  f'{value["tallestSupport_mm"]:.0f} | {value["smallestPassage_mm"]:.2f} |')

if __name__ == '__main__':
    main()
