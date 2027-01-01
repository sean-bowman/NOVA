# -- Instrument Ports on the NOVA Nozzle -- #

'''

The bosses pressure taps and thermocouples screw into (src/NOVA/instrumentPorts.py), on the shipped engine with a line on
each volute and its joints blended.

The top drawings cut the fused part through the axis of three ports: one on the outlet volute, one on the outlet's line
and one over a channel in the chamber's barrel. Copper is the boss with its fillet, gray the engine it stands on. The part
is as printed, with machining stock on the face and the hole at its tap drill.

Lower left is how far a wall tap reads high against its hole's Reynolds number, from the measurements McKeon and Smits
collect and their own, with every pressure port of this engine on it. NOVA takes the largest measured. Lower right is the
coolant's static pressure along both passes of the jacket, with what each port on it should read.

Run from the NOVA root, about two minutes:

    python featureShowcase/buildInstrumentPortShowcase.py

Writes featureShowcase/instrumentPorts.png, and prints each port.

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
from NOVA import fusedPart, instrumentPorts
from NOVA.exports import exportFrame

figurePath = os.path.join(here, 'instrumentPorts.png')
asked = [{'on': 'inletVolute', 'clocking': 200, 'name': 'inlet volute'},
         {'on': 'outletVolute', 'clocking': 200, 'name': 'outlet volute'},
         {'on': 'inletLine', 'name': 'inlet line'},
         {'on': 'outletLine', 'name': 'outlet line'},
         {'on': 'channel', 'clocking': 3, 'station': 0.6, 'name': 'bell, on the way down', 'standard': 'MS33649', 'size': 3},
         {'on': 'channel', 'clocking': 180, 'station': 0.45, 'name': 'bell'},
         {'on': 'channel', 'clocking': 0, 'station': 0.0, 'name': 'throat', 'size': 2},
         {'on': 'channel', 'clocking': 180, 'station': -0.15, 'name': 'chamber'}]
engine = {'inletLineFitting': 'grayloc', 'outletLineFitting': 'flange', 'blends': True, 'instrumentPorts': asked}
# Wall shears a tap reads high by at its hole's Reynolds number: Shaw, Franklin and Wallace, McKeon and Smits
measured = [(750.0, 3.0, 'Shaw'), (2000.0, 3.7, 'Franklin and Wallace'), (8000.0, 7.4, 'McKeon and Smits')]

def cut(part, origin: np.ndarray, level: np.ndarray, up: np.ndarray):

    '''A part cut by the plane through a point and two directions, in distances along them.'''

    frame = np.vstack([level, up, np.cross(level, up)])
    return part.transform(np.column_stack([frame, -frame @ origin])).slice(0.0)

def patch(flat, color: str) -> PathPatch:

    loops = [np.vstack([loop, loop[:1]]) for loop in flat.to_polygons()]
    codes = [np.r_[Path.MOVETO, np.full(len(loop) - 2, Path.LINETO), Path.CLOSEPOLY] for loop in loops]
    return PathPatch(Path(np.vstack(loops), np.concatenate(codes)), facecolor = color, edgecolor = 'none')

def drawCut(axis, port, whole, bare, level: np.ndarray, title: str) -> None:

    '''

    The part cut by the plane that holds a port's axis and a direction, what the bosses and fillets add in copper. Both
    scales start where the port's axis crosses the middle of the passage it reads.

    '''

    level = level / np.linalg.norm(level)
    up = port.along - (port.along @ level) * level
    up /= np.linalg.norm(up)
    whole, bare = (cut(part, port.origin, level, up) for part in (whole, bare))
    axis.add_patch(patch(whole, style.copper))
    axis.add_patch(patch(whole ^ bare, style.dim))

    way = np.array([port.along @ level, port.along @ up])
    axis.plot(*np.column_stack([-8.0 * way, (port.printedFace + 6.0) * way]), color = style.ink, lw = 0.7, ls = (0, (8, 3, 1.5, 3)))
    middle = 0.6 * port.face * way
    axis.set_xlim(middle[0] - 32.0, middle[0] + 32.0)
    axis.set_ylim(middle[1] - 26.0, middle[1] + 26.0)
    axis.set_aspect('equal')
    axis.grid(False)
    axis.set_title(title, color = style.ink, fontsize = 9.5)

def drawError(axis, ports: list) -> None:

    '''How far a tap reads high, in wall shears, as measured and as the engine's ports are given it.'''

    plus, error, _ = zip(*measured)
    axis.plot(plus, error, 'o', ms = 7, color = style.blue, label = 'measured in air')
    for reynolds, shears, words in measured:
        axis.annotate(words, (reynolds, shears), (0, 9), textcoords = 'offset points', fontsize = 8, color = style.dim, ha = 'center')
    found = [port for port in ports if 'holeReynolds' in port.state]
    axis.plot([port.state['holeReynolds'] for port in found], [instrumentPorts.mostTapError] * len(found), 'D', ms = 6,
              color = style.copper, label = 'the engine\'s taps')
    axis.set_xscale('log')
    axis.set_xlim(400.0, 2.0e5)
    axis.set_ylim(0.0, 10.0)
    axis.set_xlabel('Hole\'s Reynolds number, d+ [-]')
    axis.set_ylabel('Reads high by [wall shears]')
    axis.legend(fontsize = 8, loc = 'lower right')
    axis.set_title('How far a wall tap reads high', color = style.ink, fontsize = 9.5)

def drawPressure(axis, nozzle) -> None:

    '''The coolant's pressure along each pass, and what each port over a channel should read.'''

    circuit = nozzle.coolantCircuitSolution
    for solved, color, words in ((circuit.down.state, style.blue, 'on the way down'), (circuit.up.state, style.yellow, 'on the way back up')):
        results = solved.channelThermalResults
        axial, pressure = (np.asarray(results[key], dtype = float) for key in ('xHotWall3D', 'pressure'))
        order = np.argsort(axial)
        axis.plot(axial[order], 1e-6 * pressure[order], color = color, lw = 1.8, label = words)
    # Where each label stands from its point, clear of the lines
    places = {'throat': (9, 6), 'chamber': (4, -15), 'bell': (0, -15), 'bell, on the way down': (-6, 9)}
    for port in nozzle.placedPorts:
        if port.asked['on'] == 'channel':
            station, reads = port.asked['station'], 1e-6 * port.state['pressure']
            axis.plot(station, reads, 'D', ms = 6, color = style.copper)
            axis.annotate(f'{port.name}, {reads:.2f} MPa', (station, reads), places[port.name], textcoords = 'offset points', fontsize = 8,
                          color = style.ink, ha = 'right' if places[port.name][0] < 0 else ('center' if places[port.name][0] == 0 else 'left'))
    axis.set_xlabel('Axial position from the throat [m]')
    axis.set_ylabel('Coolant static pressure [MPa]')
    axis.margins(y = 0.12)
    axis.legend(fontsize = 8, loc = 'lower right')
    axis.set_title('What the ports over the channels should read', color = style.ink, fontsize = 9.5)

def main() -> None:

    style.applyStyle()
    with tempfile.TemporaryDirectory() as folder:
        nozzle = solve(os.path.join(assets, 'NOVANozzle.json'), engine, folder)
    for port in nozzle.placedPorts:
        print(json.dumps(port.summary()))
    whole, bare = (fusedPart.MeshPart(fusedPart.partBodies(nozzle, finished = finished)).part for finished in (True, False))

    named = {port.name: port for port in nozzle.placedPorts}
    figure = plt.figure(figsize = (12.6, 8.0))
    axial, line = np.array([1.0, 0.0, 0.0]), np.array(exportFrame(*nozzle.outletLine.direction, scale = 1.0))
    layout = figure.add_gridspec(2, 6, height_ratios = (1.1, 1.0))
    for place, (name, title, level, along) in enumerate((('outlet volute', 'On the outlet volute', axial, 'Along the nozzle [mm]'),
                                                         ('outlet line', 'On the outlet\'s line', line, 'Along the line [mm]'),
                                                         ('chamber', 'Over a channel in the barrel', axial, 'Along the nozzle [mm]'))):
        axis = figure.add_subplot(layout[0, 2 * place:2 * place + 2])
        drawCut(axis, named[name], whole, bare, level, title)
        axis.set_xlabel(along)
        if not place:
            axis.set_ylabel('Off the passage\'s middle [mm]')
    drawError(figure.add_subplot(layout[1, :3]), nozzle.placedPorts)
    drawPressure(figure.add_subplot(layout[1, 3:]), nozzle)
    figure.suptitle('Instrument ports on the NOVA nozzle, cut through their axes as printed', color = style.ink, fontsize = 11)
    figure.tight_layout(rect = (0.0, 0.0, 1.0, 0.98))
    figure.savefig(figurePath, dpi = 160, facecolor = figure.get_facecolor())

if __name__ == '__main__':
    main()
