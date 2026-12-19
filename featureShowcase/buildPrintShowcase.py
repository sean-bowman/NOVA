# -- The Print Check in Two Build Orientations -- #

'''

The fused part's print check (src/NOVA/printPreparation.py) on the shipped and example engines,
and a figure of one part checked standing each way up.

Each engine is solved once and its part fused by the mesh kernel alone, which is what the check
reads; the exact kernel's part is the same solid and takes minutes more. The check then runs with
the exit plane on the plate (tilt 0) and with the forward end on it (tilt 180), at the default
limits: 45 degrees, a 6.35 mm largest unsupported hole and a 0.76 mm smallest hole.

The figure is the shipped nozzle, drawn to print standing on its exit plane, as a half section with
the build direction up: once standing that way and once turned over. The half section cuts through
the outlet volute's throat, and what is drawn is what lies within one channel pitch of it: copper
where an outside surface needs a support, with the support's column in gray down to the part below
or the plate; red where a passage wall overhangs, where no support can be removed.

Run from the NOVA root; it solves seven engines, about twenty-five minutes. `--figure` solves only
the figure's engine and draws it again:

    python featureShowcase/buildPrintShowcase.py
    python featureShowcase/buildPrintShowcase.py --figure

Writes featureShowcase/printCheckTilts.png and featureShowcase/printCheckStudy.json, and prints
the study as a table.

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

def main() -> None:

    # --figure draws the figure again from its one engine and leaves the study as it was written
    figureOnly = '--figure' in sys.argv[1:]
    style.applyStyle()
    study, panels = {}, {}
    with tempfile.TemporaryDirectory() as folder:
        for name, path, changes in engines:
            if figureOnly and name != figureEngine:
                continue
            nozzle = solve(path, changes, folder)
            mesh = fusedPart.checkedMesh(fusedPart.partBodies(nozzle, 'printCheck'))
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
