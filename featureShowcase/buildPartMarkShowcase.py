# -- The Mark on the NOVA Nozzle's Part -- #

'''

The mark a printed part carries (src/NOVA/partMark.py), on the shipped engine with a line on each volute.

The top picture is the surface of the fused part's own mesh round the mark, lit from the upper left, with the text the code
holds under it. Lower left is the jacket's shell unrolled: what stands on it or hangs close over it, where the middle of
a mark this size can go, and the place it takes. Lower right cuts the part square to the axis across the code. Copper is
the mark, gray the shell with the channels under it, both at one scale.

Run from the NOVA root, about three minutes:

    python featureShowcase/buildPartMarkShowcase.py

Writes featureShowcase/partMark.png, and prints what the mark says.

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
from matplotlib.colors import LightSource, ListedColormap
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
sys.path.insert(0, os.path.join(here, '..', 'validation', 'partMark'))

import showcasePalette as style
from buildPrintShowcase import assets, solve
from NOVA import fusedPart, partMark
from readBack import picture, pixel

figurePath = os.path.join(here, 'partMark.png')
engine = {'inletLineFitting': 'grayloc', 'outletLineFitting': 'flange', 'partMark': 'raised', 'markSerial': '001', 'markDate': '2027-03-15'}

def drawRelief(axis, part, mark) -> None:

    '''The part's surface round its mark, as heights off the face lit from the upper left.'''

    mesh = part.to_mesh64()
    corners = np.asarray(mesh.vert_properties)[:, :3][np.asarray(mesh.tri_verts)]
    heights = picture(corners, mark.body, mark.size)
    lit = LightSource(azdeg = 315.0, altdeg = 40.0).hillshade(heights, vert_exag = 1.0, dx = pixel, dy = pixel)
    shades = plt.matplotlib.colors.LinearSegmentedColormap.from_list('metal', [style.background, style.copper, '#ffe9d6'])
    extent = 0.5 * pixel * np.array([-heights.shape[1], heights.shape[1], -heights.shape[0], heights.shape[0]])
    axis.imshow(np.clip(lit, 0.0, 1.0), cmap = shades, extent = extent, vmin = 0.0, vmax = 1.05, interpolation = 'bilinear')
    axis.set_xlabel('Round the shell [mm]')
    axis.set_ylabel('Toward the forward end [mm]')
    axis.grid(False)
    axis.set_title(f'The fused part\'s mesh at the mark, {mark.depth:.1f} mm high with {mark.stroke:.1f} mm lines. Its code reads: {mark.code}',
                   color = style.ink, fontsize = 9.5)

def drawShell(axis, nozzle) -> None:

    '''The shell unrolled, with what stands on it and where the mark can go.'''

    mark = nozzle.placedMark
    nozzle.placedMark = None
    face, bodies = partMark._faceOf(nozzle, mark.faceName)
    nozzle.placedMark = mark
    blocked = partMark._standing(face, bodies)
    clear = partMark._clearFor(face, blocked, mark.size, partMark.margin * mark.stroke)
    station = -np.interp(partMark.rowStep * np.arange(len(blocked)), face.along, face.points[:, 0])
    colors = ListedColormap([style.dim, style.background, style.copper])
    axis.pcolormesh(np.linspace(0.0, 360.0, partMark.turnSteps + 1)[:-1], station, np.where(blocked, 2, np.where(clear, 1, 0)), cmap = colors,
                    vmin = 0, vmax = 2, shading = 'nearest', rasterized = True, alpha = 0.55)
    turn = np.degrees(mark.size[0] / mark.radius)
    axis.add_patch(Rectangle((np.degrees(mark.clocking) - 0.5 * turn, -mark.axial - 0.5 * mark.size[1]), turn, mark.size[1],
                             facecolor = style.ink, edgecolor = 'none'))
    axis.annotate('the mark', (np.degrees(mark.clocking), -mark.axial), (0, 14), textcoords = 'offset points', ha = 'center', fontsize = 8.5,
                  color = style.ink)
    axis.plot([], [], 's', color = style.copper, alpha = 0.55, label = 'something stands there')
    axis.plot([], [], 's', color = style.dim, alpha = 0.55, label = 'too near it for the mark\'s middle')
    axis.legend(fontsize = 8, loc = 'lower left')
    axis.set_ylim(station.max(), station.min())
    axis.set_xlabel('Clocking [deg]')
    axis.set_ylabel('Axial position from the throat [mm]')
    axis.grid(False)
    axis.set_title('The shell unrolled, forward end up', color = style.ink, fontsize = 9.5)

def drawCut(axis, whole, bare, mark) -> None:

    '''The part cut square to the axis across the middle of the code, seen from the forward end.'''

    middle = 0.5 * (np.vstack(mark.body.cells).min(axis = 0) + np.vstack(mark.body.cells).max(axis = 0))
    # Between two rows of cells there is nothing to cut, so the plane passes through the middle of one
    middle[1] += 0.5 * mark.cell
    axial = mark.body.place(middle[:1], middle[1:], np.zeros(1))[0, 0]
    angle = mark.clocking + middle[0] / mark.radius
    level, up = np.array([0.0, -np.sin(angle), np.cos(angle)]), np.array([0.0, np.cos(angle), np.sin(angle)])
    frame = np.vstack([level, up, [1.0, 0.0, 0.0]])
    origin = np.array([axial, 0.0, 0.0]) + mark.radius * up
    sections = [part.transform(np.column_stack([frame, -frame @ origin])).slice(0.0) for part in (whole, bare)]
    for flat, color in ((sections[0], style.copper), (sections[0] ^ sections[1], style.dim)):
        loops = [np.vstack([loop, loop[:1]]) for loop in flat.to_polygons()]
        codes = [np.r_[Path.MOVETO, np.full(len(loop) - 2, Path.LINETO), Path.CLOSEPOLY] for loop in loops]
        axis.add_patch(PathPatch(Path(np.vstack(loops), np.concatenate(codes)), facecolor = color, edgecolor = 'none'))
    axis.set_xlim(-11.5, 11.5)
    axis.set_ylim(-9.0, 3.0)
    axis.set_aspect('equal')
    axis.grid(False)
    axis.set_xlabel('Round the shell [mm]')
    axis.set_ylabel('Off the shell [mm]')
    axis.set_title(f'Cut across the code, cells {mark.cell:.2f} mm wide', color = style.ink, fontsize = 9.5)

def main() -> None:

    style.applyStyle()
    with tempfile.TemporaryDirectory() as folder:
        nozzle = solve(os.path.join(assets, 'NOVANozzle.json'), engine, folder)
    mark = nozzle.placedMark
    print(json.dumps(mark.summary(), indent = 2))
    whole = fusedPart.MeshPart(fusedPart.partBodies(nozzle)).part
    nozzle.placedMark = None
    bare = fusedPart.MeshPart(fusedPart.partBodies(nozzle)).part
    nozzle.placedMark = mark

    figure = plt.figure(figsize = (12.6, 8.0))
    layout = figure.add_gridspec(2, 2, height_ratios = (1.0, 1.35), width_ratios = (1.0, 1.0))
    drawRelief(figure.add_subplot(layout[0, :]), whole, mark)
    drawShell(figure.add_subplot(layout[1, 0]), nozzle)
    drawCut(figure.add_subplot(layout[1, 1]), whole, bare, mark)
    figure.suptitle('The mark on the NOVA nozzle\'s part', color = style.ink, fontsize = 11)
    figure.tight_layout(rect = (0.0, 0.0, 1.0, 0.98))
    figure.savefig(figurePath, dpi = 160, facecolor = figure.get_facecolor())

if __name__ == '__main__':
    main()
