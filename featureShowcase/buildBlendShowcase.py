# -- Fillets Between the Bodies of the NOVA Nozzle -- #

'''

The fillets that join the bodies of a fused part (src/NOVA/blends.py), on the shipped engine with a Grayloc inlet, a
flanged outlet and both interface flanges.

The top drawings cut the part through each volute, and at the clocking of the outlet line. Gray is the engine without
fillets, copper what they add: the fillets either side of each scroll, the one round the line's foot, and the rounded
apex of each roofed bore. Beside the extension flange the outlet volute's fillet bridges a gap the ball cannot enter.

Lower left is the stress each corner keeps against its fillet's radius, from the finite-element solution in
validation/blends, with every fillet of this engine on it. Lower right is the radius of the volutes' four fillets round
the axis, each sized to a factor of 2 from the corner it stands in.

Run from the NOVA root, about four minutes:

    python featureShowcase/buildBlendShowcase.py

Writes featureShowcase/blends.png, and prints each fillet.

Author: Sean Bowman

'''

import json
import os
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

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
from NOVA import blends, fusedPart

figurePath = os.path.join(here, 'blends.png')
engine = {'inletLineFitting': 'grayloc', 'outletLineFitting': 'flange', 'injectorFlange': True, 'extensionFlange': True}
scrolls = {'inlet volute aft blend':     (style.blue, 'inlet volute, aft'),
           'inlet volute forward blend': (style.cyan, 'inlet volute, forward'),
           'outlet volute aft blend':    (style.copper, 'outlet volute, aft'),
           'outlet volute forward blend': (style.yellow, 'outlet volute, forward')}
cutAngle = 200.0            # [deg] round the axis, of the section through each volute

def solved(blended: bool) -> tuple:

    '''The engine with or without its fillets: the nozzle and the facets of its part.'''

    with tempfile.TemporaryDirectory() as folder:
        nozzle = solve(os.path.join(assets, 'NOVANozzle.json'), {**engine, 'blends': blended}, folder)
    mesh = fusedPart.MeshPart(fusedPart.partBodies(nozzle, finished = blended)).part.to_mesh64()
    return nozzle.jointBlends if blended else [], np.asarray(mesh.vert_properties)[:, :3], np.asarray(mesh.tri_verts)

def section(vertices: np.ndarray, triangles: np.ndarray, angle: float) -> Path:

    '''The part cut by the half plane at an angle [deg] round the axis, in axial and radial position [mm].'''

    import manifold3d

    turn = np.radians(angle)
    frame = np.array([[1.0, 0.0, 0.0], [0.0, np.cos(turn), np.sin(turn)], [0.0, -np.sin(turn), np.cos(turn)]])
    solid = manifold3d.Manifold(manifold3d.Mesh64(vert_properties = np.ascontiguousarray(vertices @ frame.T),
                                                  tri_verts = np.ascontiguousarray(triangles)))
    loops = [np.vstack([loop, loop[:1]]) for loop in solid.slice(0.0).to_polygons()]
    codes = [np.r_[Path.MOVETO, np.full(len(loop) - 2, Path.LINETO), Path.CLOSEPOLY] for loop in loops]
    return Path(np.vstack(loops), np.concatenate(codes))

def drawCut(axis, sharp: tuple, blended: tuple, angle: float, middle: tuple, half: float, title: str) -> None:

    '''One cut, the part with fillets under the part without, `half` [mm] either side of a point along the axis.'''

    for part, color in ((blended, style.copper), (sharp, style.dim)):
        axis.add_patch(PathPatch(section(*part, angle), facecolor = color, edgecolor = 'none'))
    axis.set_xlim(middle[0] - half, middle[0] + half)
    axis.set_ylim(middle[1] - 0.8 * half, middle[1] + 0.8 * half)
    axis.set_aspect('equal')
    axis.grid(False)
    axis.set_xlabel('Axial position from the throat [mm]')
    axis.set_title(title, color = style.ink, fontsize = 9.5)

def stationAt(blend, angle: float) -> np.ndarray:

    '''Where a fillet stands in the half plane at an angle [deg] round the axis, its farthest aft: (axial, radial) [mm].'''

    middle = blend.grid.mean(axis = 0)
    off = np.abs((np.degrees(np.arctan2(middle[:, 2], middle[:, 1])) - angle + 180.0) % 360.0 - 180.0)
    near = middle[off < off.min() + 2.0]
    axial, *across = near[np.argmax(near[:, 0])]
    return np.array([axial, np.hypot(*across)])

def drawFactors(axis, joined: list) -> None:

    '''The stress factor against radius over wall for four corners, and where each fillet of the engine stands.'''

    ratio = np.geomspace(0.05, 1.0, 80)
    for angle, color in ((60.0, style.cyan), (90.0, style.blue), (120.0, style.copper), (135.0, style.yellow)):
        factor = [blends.stressFactor(value, angle) for value in ratio]
        axis.plot(ratio, factor, color = color, lw = 1.8, label = f'open {angle:.0f} deg')
    kinds = {'stress': ('o', 'sized to 2'), 'printing': ('s', 'stopped by the printer'), 'least': ('^', 'the smallest drawn'),
             'room': ('D', 'stopped by the nuts')}
    for limit, (marker, words) in kinds.items():
        found = [blend for blend in joined if blend.limit == limit and (blend.grid is not None or blend.pieces is not None)]
        if found:
            axis.plot([float(np.min(blend.radius / blend.wall)) for blend in found], [blend.factor for blend in found], marker, ms = 6.5,
                      ls = 'none', color = style.ink, mec = style.panel, mew = 0.8, label = words)
    axis.set_xscale('log')
    axis.set_xticks([0.05, 0.1, 0.2, 0.5, 1.0], ['0.05', '0.1', '0.2', '0.5', '1'])
    axis.minorticks_off()
    axis.set_ylim(1.0, 4.5)
    axis.set_xlabel('Fillet radius over the wall\'s thickness [-]')
    axis.set_ylabel('Stress at the fillet over the wall\'s [-]')
    axis.legend(fontsize = 8, ncol = 2, loc = 'upper right')
    axis.set_title('What a fillet leaves of its corner\'s stress concentration', color = style.ink, fontsize = 9.5)

def drawRadii(axis, joined: list) -> None:

    '''The radius of each fillet beside a scroll, round the axis.'''

    for blend in joined:
        if blend.name in scrolls:
            color, words = scrolls[blend.name]
            middle = blend.grid.mean(axis = 0)
            angle = np.degrees(np.arctan2(middle[:, 2], middle[:, 1])) % 360.0
            order = np.argsort(angle[:-1])
            axis.plot(angle[order], np.asarray(blend.radius)[:len(angle) - 1][order], color = color, lw = 1.8, label = words)
    axis.set_xlim(0.0, 360.0)
    axis.set_xticks(range(0, 361, 60))
    axis.set_ylim(0.0, 3.6)
    axis.set_xlabel('Round the nozzle\'s axis [deg]')
    axis.set_ylabel('Fillet radius [mm]')
    axis.legend(fontsize = 8, ncol = 2, loc = 'upper right')
    axis.set_title('The volutes\' fillets, sized station by station', color = style.ink, fontsize = 9.5)

def main() -> None:

    style.applyStyle()
    with ProcessPoolExecutor(2) as pool:
        (joined, *blended), (_, *sharp) = pool.map(solved, (True, False))
    for blend in joined:
        print(json.dumps(blend.summary()))

    named = {blend.name: blend for blend in joined}
    figure = plt.figure(figsize = (12.6, 8.4))
    layout = figure.add_gridspec(2, 6, height_ratios = (1.15, 1.0))
    for place, volute in enumerate(('inlet', 'outlet')):
        beside = np.array([stationAt(named[f'{volute} volute {side} blend'], cutAngle) for side in ('aft', 'forward')])
        half = 0.5 * np.ptp(beside[:, 0]) + 6.0
        axis = figure.add_subplot(layout[0, 2 * place:2 * place + 2])
        drawCut(axis, sharp, blended, cutAngle, beside.mean(axis = 0) + (0.0, 0.15 * half), half,
                f'{volute.capitalize()} volute, {cutAngle:.0f} deg round the axis')
        if not place:
            axis.set_ylabel('Radius [mm]')
    foot = named['outlet line blend'].grid.mean(axis = (0, 1))
    angle = float(np.degrees(np.arctan2(foot[2], foot[1])))
    axis = figure.add_subplot(layout[0, 4:])
    corner = stationAt(named['outlet line blend'], angle)
    drawCut(axis, sharp, blended, angle, corner, 20.0, f'Foot of the outlet line, {angle:.0f} deg round the axis')
    for along, up, words in ((3.0, 11.0, 'line'), (-10.0, -5.0, 'volute'), (8.0, -12.5, 'extension flange')):
        axis.text(corner[0] + along, corner[1] + up, words, color = style.ink, fontsize = 8.5, ha = 'center')

    drawFactors(figure.add_subplot(layout[1, :3]), joined)
    drawRadii(figure.add_subplot(layout[1, 3:]), joined)
    figure.suptitle('Fillets between the bodies of the NOVA nozzle, copper on the part without them', color = style.ink, fontsize = 11)
    figure.tight_layout(rect = (0.0, 0.0, 1.0, 0.98))
    figure.savefig(figurePath, dpi = 160, facecolor = figure.get_facecolor())

if __name__ == '__main__':
    main()
