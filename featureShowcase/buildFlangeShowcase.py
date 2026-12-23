# -- The Interface Flanges on the Shipped Nozzle -- #

'''

The flanges the jacket bolts to its injector and to an extension by (src/NOVA/interfaceFlanges.py), on the
shipped engine with both switched on.

The top drawing is a half section of the fused part through the outlet volute's throat. The channels climb out
of the jacket into that volute at the forward end, so the gas side runs on inside it as a neck to a face past
it. The aft end is plain, and a collar stands round the shell there.

The lower drawings are the two joints in half section through a bolt hole: the metal as printed with the stock
on its face, and what is cut after the build, the gland and the raised land. The ring's own back is a 45 degree
cone; the injector's is moved up its foot to the volute's shroud, so no hollow is shut in between the two.

The part is fused by the mesh kernel alone, which is what its section is cut from.

Run from the NOVA root, about three minutes:

    python featureShowcase/buildFlangeShowcase.py

Writes featureShowcase/interfaceFlanges.png, and prints each joint's numbers and how the part prints.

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

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)

import showcasePalette as style
from buildLineShowcase import fill, sectioned
from buildPrintShowcase import assets, solve
from NOVA import fusedPart, interfaceFlanges, printPreparation
from NOVA.structuralMargins import worst

figurePath = os.path.join(here, 'interfaceFlanges.png')

def drawPart(axis, mesh) -> None:

    '''The half section through the outlet volute's throat.'''

    fill(axis, sectioned(mesh.coolant), style.blue, 0.45)
    fill(axis, sectioned(mesh.part), style.copper, 0.75, style.muted)
    axis.set_aspect('equal')
    axis.set_xlim(-470.0, 830.0)
    axis.set_ylim(0.0, 385.0)
    axis.set_xlabel('Axial position from the throat [mm]')
    axis.set_ylabel('Radius [mm]')

def drawJoint(axis, mesh, flange, room: float) -> None:

    '''One joint in half section, with the gland, the raised land and a bolt hole drawn on it.'''

    joint, ring, seal, bolts = flange.joint, flange.joint.ring, flange.joint.seal, flange.joint.bolts
    fill(axis, sectioned(mesh.coolant), style.blue, 0.45)
    fill(axis, sectioned(mesh.part), style.copper, 0.75, style.muted)
    outward, face = flange.outward, 1e3 * flange.face
    across = 1e3 * flange.stock
    inner = 1e3 * float(min(radial.min() for _, radial in flange.path))

    def slab(low: float, high: float, start: float, stop: float, **look) -> None:

        '''A rectangle between two depths under the finished face, outward negative.'''

        ends = sorted((face - outward * start, face - outward * stop))
        axis.add_patch(plt.Rectangle((ends[0], low), ends[1] - ends[0], high - low, **look))

    outside = 0.5e3 * ring.outside
    slab(inner, outside, -across, 0.0, color = style.yellow, alpha = 0.9, lw = 0)
    # Outside the seal's land the face is cut back, so the two parts meet at the seal
    raised = 0.5e3 * seal.outside + 1e3 * interfaceFlanges.land
    slab(raised, outside, 0.0, 1e3 * interfaceFlanges.raisedFace, color = style.yellow, alpha = 0.9, lw = 0)
    slab(0.5e3 * seal.outside - 1e3 * seal.width, 0.5e3 * seal.outside, 0.0, 1e3 * seal.depth, color = style.ink, lw = 0)
    # The hole's bore and cone, and the length its thread holds over
    circle, radius = 0.5e3 * ring.boltCircle, 1e3 * flange.holeRadius
    bottom, tip = 1e3 * flange.holeDepth, 1e3 * flange.holeDepth + interfaceFlanges.tipDepth * radius
    end = (1.0 - interfaceFlanges.tipDepth) * radius
    depths = np.array([-across, bottom, tip, tip, bottom, -across])
    axis.plot(face - outward * depths, circle + np.array([radius, radius, end, -end, -radius, -radius]), color = style.ink,
              lw = 0.9, ls = '--')
    for side in (-1.0, 1.0):
        axis.plot(face - outward * np.array([0.0, 1e3 * joint.engagement]), [circle + side * 0.5e3 * bolts.diameter] * 2,
                  color = style.ink, lw = 0.8)
    least = worst(flange.margins)
    axis.set_title(f'{flange.end.capitalize()}: {bolts.count} x {bolts.size} on {1e3*ring.boltCircle:.0f} mm, ring {1e3*ring.thickness:.1f} mm thick\n'
                   f'{1e-3*joint.loads["hydrostatic"]:.1f} kN to part it, least margin {least.value:+.2f}', color = style.ink, fontsize = 9.5)
    axis.set_aspect('equal')
    ends = sorted((face + outward * 0.08 * room, face - outward * 1.2 * room))
    axis.set_xlim(*ends)
    axis.set_ylim(inner - 0.12 * room, inner - 0.12 * room + 0.85 * room)
    axis.set_xlabel('Axial position from the throat [mm]')

def main() -> None:

    style.applyStyle()
    with tempfile.TemporaryDirectory() as folder:
        nozzle = solve(os.path.join(assets, 'NOVANozzle.json'), {'injectorFlange': True, 'extensionFlange': True}, folder)
    mesh = fusedPart.checkedMesh(fusedPart.partBodies(nozzle, 'interfaceFlanges'))
    for flange in nozzle.interfaceFlanges.values():
        print(json.dumps({key: round(float(value), 3) if isinstance(value, float) else value for key, value in flange.summary().items()}))

    figure = plt.figure(figsize = (11.0, 8.6))
    layout = figure.add_gridspec(2, 2, height_ratios = (0.75, 1.2))
    drawPart(figure.add_subplot(layout[0, :]), mesh)
    for k, (end, room) in enumerate((('injector', 100.0), ('extension', 60.0))):
        axis = figure.add_subplot(layout[1, k])
        drawJoint(axis, mesh, nozzle.interfaceFlanges[end], room)
        if k == 0:
            axis.set_ylabel('Radius [mm]')
    handles = [plt.Rectangle((0, 0), 1, 1, color = color, alpha = alpha) for color, alpha in
               ((style.copper, 0.8), (style.yellow, 0.9), (style.ink, 1.0), (style.blue, 0.45))]
    handles += [plt.Line2D([], [], color = style.ink, lw = 0.9, ls = '--'), plt.Line2D([], [], color = style.ink, lw = 0.8)]
    figure.legend(handles, ['Metal as printed', 'Machined off the face', 'Seal gland', 'Coolant', 'Blind hole as printed', 'Thread'],
                  loc = 'lower center', ncol = 6, frameon = False, fontsize = 9)
    figure.suptitle('The shipped nozzle with its flanges to the injector and to an extension', color = style.ink, fontsize = 11)
    figure.tight_layout(rect = (0.0, 0.035, 1.0, 0.975))
    figure.savefig(figurePath, dpi = 160, facecolor = figure.get_facecolor())

    report, *_ = printPreparation.checkPrint(mesh, mesh.bodies.printing)
    print(f"prints {report['prints']}, {1e-2*report['externalSupportArea_mm2']:.0f} cm^2 outside to support, "
          f"{1e-9*mesh.volume*mesh.bodies.density:.1f} kg")

if __name__ == '__main__':
    main()
