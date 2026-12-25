# -- The Feed and Drain Lines on the Shipped Nozzle -- #

'''

The line from each volute to its fitting (src/NOVA/feedLines.py), on the shipped engine with both
lines switched on.

The top drawing is a half section of the fused part through the two volutes' throats: the metal, and
the coolant's passages in it. Each line leaves its scroll leaned 45 degrees toward the forward end,
which prints with nothing inside it, turns parallel to the nozzle's axis and ends in a Grayloc hub.

The lower drawings are the three fittings on the inlet line, each in half section as its source
dimensions it, with the stock on the surfaces that are machined after the build.

The part is fused by the mesh kernel alone, which is what its section is cut from.

Run from the NOVA root, about three minutes:

    python featureShowcase/buildLineShowcase.py

Writes featureShowcase/feedLines.png, and prints each line's numbers and how the part prints.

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
from matplotlib.patches import PathPatch
from matplotlib.path import Path

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)

import showcasePalette as style
from buildPrintShowcase import assets, solve
from NOVA import feedLines, fusedPart, printPreparation

lines = {'inletLineFitting': 'grayloc', 'inletLineTurn': 45.0, 'inletLineLength': 0.03,
         'outletLineFitting': 'grayloc', 'outletLineTurn': 45.0, 'outletLineLength': 0.03}
figurePath = os.path.join(here, 'feedLines.png')

def sectioned(solid) -> list:

    '''The closed loops a solid is cut into by the half plane through its axis and +Z, as (axial, radius) points [mm].'''

    loops = solid.rotate((-90.0, 0.0, 0.0)).slice(0.0).to_polygons()
    return [np.column_stack([-np.asarray(loop)[:, 0], np.asarray(loop)[:, 1]]) for loop in loops]

def fill(axis, loops: list, color: str, alpha: float, edge: str | None = None) -> None:

    '''Loops filled by the even-odd rule, so a loop inside another is a hole.'''

    vertices, codes = [], []
    for loop in loops:
        vertices.append(np.vstack([loop, loop[:1]]))
        codes += [Path.MOVETO] + [Path.LINETO] * (len(loop) - 1) + [Path.CLOSEPOLY]
    axis.add_patch(PathPatch(Path(np.vstack(vertices), codes), facecolor = color, alpha = alpha, lw = 0))
    if edge is not None:
        axis.add_patch(PathPatch(Path(np.vstack(vertices), codes), facecolor = 'none', edgecolor = edge, lw = 0.6))

def drawPart(axis, nozzle, mesh) -> None:

    '''The half section through both throats, with what each line carries and costs.'''

    fill(axis, sectioned(mesh.coolant), style.blue, 0.45)
    # Each line's passage is drawn on past the face it opens through, which is not the part's
    for line in (nozzle.inletLine, nozzle.outletLine):
        face = line.face + (line.body['printedLength'] - line.body['length']) * line.direction
        low, reach = 1e3 * (np.hypot(*face[1:]) - 0.5 * line.bore) - 1.0, 1e3 * line.bore + 2.0
        axis.add_patch(plt.Rectangle((1e3 * face[0] - reach, low), reach, reach, color = axis.get_facecolor(), lw = 0))
    fill(axis, sectioned(mesh.part), style.copper, 0.75, style.muted)
    for line in (nozzle.inletLine, nozzle.outletLine):
        axial, radius = 1e3 * line.face[0], 1e3 * np.hypot(*line.face[1:])
        text = (f'{line.side.capitalize()}: Grayloc {line.size}\n{1e3*line.bore:.0f} mm bore, {line.loss["velocity"]:.0f} m/s\n'
                f'{1e-3*line.loss["drop"]:.0f} kPa lost, {1e-6*line.pressure:.2f} MPa at the hub')
        axis.annotate(text, (axial, radius + 0.5e3 * line.bore + 30.0), xytext = (0, 22), textcoords = 'offset points',
                      color = style.ink, fontsize = 8.5, ha = 'left')
    axis.set_aspect('equal')
    axis.set_xlim(-600.0, 320.0)
    axis.set_ylim(0.0, 400.0)
    axis.set_xlabel('Axial position from the throat [mm]')
    axis.set_ylabel('Radius [mm]')

def drawFitting(axis, kind: str, line, stock: float) -> None:

    '''One fitting on a line of the bore it takes, in half section, its face up.'''

    wall = line.wallThickness / line.bore
    chosen = feedLines.chooseFitting(kind, None, feedLines.lineBore(line.fitting['throatArea']), line.pressure,
                                     lambda bore: wall * bore)
    bore, outer = chosen['bore_m'], chosen['bore_m'] * (0.5 + wall)
    finished, printed = (feedLines.fittingOutline(chosen, bore, outer, value) for value in (0.0, stock))
    back = -0.016
    for body, color, alpha in ((printed, style.yellow, 0.9), (finished, style.copperDim, 1.0)):
        outline = body['outline'][1:-2]
        face = body['printedLength']
        # The line's own wall up to the cone, the body's profile, and the bore back down
        loop = np.vstack([[back, outer], [0.0, outer], outline, [face, outline[-1, 1]], [face, 0.5 * bore], [back, 0.5 * bore]])
        axis.fill(1e3 * loop[:, 1], 1e3 * loop[:, 0], color = color, alpha = alpha, lw = 0)
        axis.plot(1e3 * loop[:, 1], 1e3 * loop[:, 0], color = style.muted, lw = 0.7)
    if finished['holes']:
        holes = finished['holes']
        for edge in (-1.0, 1.0):
            axis.plot([1e3 * (holes['circle'] + edge * holes['radius'])] * 2, [1e3 * holes['start'], 1e3 * holes['stop']],
                      color = style.ink, lw = 0.8, ls = '--')
    title = {'grayloc': 'Grayloc hub', 'flared': 'MS33656 flared end, size', 'flange': 'ASME B16.5 flange,'}[kind]
    axis.set_title(f'{title} {chosen["size"]}', color = style.ink, fontsize = 9.5)
    axis.set_aspect('equal')
    axis.set_xlabel('Radius [mm]')

def main() -> None:

    style.applyStyle()
    with tempfile.TemporaryDirectory() as folder:
        nozzle = solve(os.path.join(assets, 'NOVANozzle.json'), lines, folder)
    mesh = fusedPart.checkedMesh(fusedPart.partBodies(nozzle, 'feedLines'))
    for side in ('inlet', 'outlet'):
        line = getattr(nozzle, f'{side}Line')
        line.fitting['throatArea'] = float(getattr(nozzle, f'{side}VoluteThroatArea'))
        print(side, json.dumps({key: value if not isinstance(value, float) else round(value, 3)
                                for key, value in line.summary().items()}))

    figure = plt.figure(figsize = (11.0, 9.2))
    layout = figure.add_gridspec(2, 3, height_ratios = (1.0, 1.15))
    drawPart(figure.add_subplot(layout[0, :]), nozzle, mesh)
    axes = [figure.add_subplot(layout[1, k]) for k in range(3)]
    for axis, kind in zip(axes, ('grayloc', 'flared', 'flange')):
        drawFitting(axis, kind, nozzle.inletLine, float(nozzle.printMachiningStock))
    axes[0].set_ylabel('Along the line, from the fitting\'s back [mm]')
    top = max(axis.get_ylim()[1] for axis in axes)
    for axis in axes:
        axis.set_xlim(0.0, 118.0)
        axis.set_ylim(-17.0, top)
    handles = [plt.Rectangle((0, 0), 1, 1, color = color, alpha = alpha) for color, alpha in
               ((style.copper, 0.8), (style.yellow, 0.9), (style.blue, 0.45))] + [plt.Line2D([], [], color = style.ink, lw = 0.8, ls = '--')]
    figure.legend(handles, ['Metal', f'Machining stock, {1e3*nozzle.printMachiningStock:g} mm', 'Coolant', 'Bolt hole'],
                  loc = 'lower center', ncol = 4, frameon = False, fontsize = 9)
    figure.suptitle('The shipped nozzle with its feed and drain lines, and the three fittings on its inlet line',
                    color = style.ink, fontsize = 11)
    figure.tight_layout(rect = (0.0, 0.035, 1.0, 0.975), h_pad = 2.4)
    figure.savefig(figurePath, dpi = 160, facecolor = figure.get_facecolor())

    report, *_ = printPreparation.checkPrint(mesh, mesh.bodies.printing)
    print(f"prints {report['prints']}, {1e-2*report['externalSupportArea_mm2']:.0f} cm^2 outside to support, "
          f"{1e-3*report['supports']['volume_mm3']:.0f} cm^3 of envelope, {1e-9*mesh.volume*mesh.bodies.density:.1f} kg")
    for group in report['groups']:
        print(f"  {group['kind']}: {group['body']}, {1e-2*group['area_mm2']:.1f} cm^2, {group['widest_mm']:.1f} mm wide")

if __name__ == '__main__':
    main()
