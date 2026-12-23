# -- Validation: Extension Rings Against Collapse Tests and Measured Side Loads -- #

'''

The formulas of `NOVA.extensionRings` against published tests.

    python collapseTests.py [results.json]

    shells    36 plain steel cylinders collapsed under outside pressure on their sides and ends: Windenburg and
              Trilling, Collapse by Instability of Thin Cylindrical Shells Under External Pressure, Trans. ASME
              APM-56-20, 1934, Table 3. `bayPressure`, with the knockdown a design uses and without it.
    frames    20 of the same steel cylinders with a pair of light frames: Trilling, The Influence of Stiffening
              Rings on the Strength of Thin Cylindrical Shells Under External Pressure, U.S. Experimental Model
              Basin Report 396, 1935, Table I and Fig. 3. The lesser of a bay's collapse and a frame's.
    sideLoad  the J-2S at sea level: Schmucker, Flow Processes in Overexpanded Chemical Rocket Nozzles, Part 2,
              NASA TM-77395, 1984, Table 1 and Fig. 21 and 23. The wall pressure is read off Fig. 21 and the
              contour taken as a parabola from 32 to 7.5 deg between the throat arc and the exit, which the report
              does not give; the loads of Fig. 23 are mean values. The displacement of the separation line in
              `sideLoad` is calibrated on this engine, so this is a check of the shape of the curve and of
              the arithmetic, not a validation.

Runs in NOVA's environment in a few seconds.

'''

import json
import math
import os
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', '..', 'src'))
from NOVA import extensionRings as rings    # noqa: E402

INCH, PSI, KSI = 0.0254, 6894.757, 6894757.0

# Model, length [in], wall [in], yield [ksi], modulus [Msi], collapse [psi]; every one 16 in across
SHELLS = [
    (63, 32, .0310, 26, 31, 10), (53, 16, .0315, 29, 28, 14), (57, 16, .0308, 27, 30, 15), (54, 8, .0305, 25, 30, 23),
    (56, 7.75, .0320, 29, 28, 31), (55, 4, .0320, 29, 28, 48), (40, 32, .0500, 36, 32, 25), (41, 24, .0530, 43, 31, 39),
    (49, 24, .0510, 43, 31, 36), (42, 16, .0530, 43, 30, 58), (51, 15, .0500, 39, 29, 54), (47, 12, .0505, 39, 28, 65),
    (31, 8.75, .0476, 30, 29, 66), (43, 8, .0520, 44, 28, 94), (45, 8, .0510, 40, 31, 96), (52, 8, .0490, 39, 29, 84),
    (32, 6, .0510, 31, 28, 107), (33, 4, .0516, 31, 28, 139), (44, 4, .0518, 44, 28, 139), (46, 4, .0512, 40, 31, 163),
    (48, 3, .0493, 39, 28, 168), (50, 2, .0450, 39, 28, 195), (61, 32, .0635, 39, 30, 48), (59, 16, .0640, 40, 30, 89),
    (62, 16, .0647, 38, 30, 89), (58, 8, .0635, 40, 30, 159), (60, 4, .0620, 39, 32, 199), (65, 32, .0756, 37, 30, 67),
    (64, 16, .0783, 41, 32, 129), (66, 8, .0776, 40, 31, 235), (68, 32, .0951, 37, 30, 112), (67, 16, .0933, 35, 29, 209),
    (73, 8, .0901, 35, 29, 281), (70, 32, .1092, 39, 30, 149), (69, 16, .1080, 41, 30, 288), (71, 8, .1045, 44, 30, 327)]

# Model, frame depth [in], wall [in], yield [ksi], collapse [psi], whether it could have held a little more, whether the
# frame went with the shell. Frames 0.20 in wide, bays of 1.5, 2.25 and 1.5 in, 16.05 in across, 30 Msi
FRAMES = [
    (79, .50, .0483, 27, 150, True, False), (82, .50, .0486, 28, 152, True, False), (76, .50, .0493, 42, 170, True, False),
    (88, .30, .0471, 27, 135, False, False), (75, .30, .0472, 39, 210, False, False), (81, .30, .0474, 28, 154, False, False),
    (84, .30, .0481, 29, 141, False, False), (87, .30, .0482, 29, 141, False, False), (86, .30, .0483, 29, 141, False, False),
    (80, .30, .0498, 28, 152, False, False), (85, .30, .0499, 29, 150, True, False), (92, .20, .0463, 32, 156, False, True),
    (91, .20, .0466, 32, 156, False, True), (83, .20, .0495, 29, 157, False, False), (96, .15, .0478, 28, 142, False, True),
    (94, .15, .0479, 28, 140, False, True), (89, .15, .0481, 27, 136, True, False), (90, .15, .0482, 27, 133, False, True),
    (93, .10, .0471, 28, 120, False, True), (95, .10, .0490, 34, 120, False, True)]

# Distance from the throat over its radius, wall pressure over chamber pressure, read off Fig. 21
J2S = [(0.9, .10), (2, .05), (3, .027), (4, .019), (5, .0125), (6, .0098), (7, .0080), (8, .0070), (9, .0062), (10, .0057),
       (11, .0054), (12, .0051), (13, .0049), (14.4, .0047)]
# Chamber over ambient pressure, mean side load [kN], the curve through the tests of Fig. 23
MEASURED = [(29.5, 1.5), (35.5, 2.4), (41.5, 4.0), (43.5, 5.9), (45.5, 7.0), (48.5, 7.1), (51, 6.9), (55, 4.8), (59, 3.0),
            (62.5, 1.2)]

def shells() -> dict:

    '''Each cylinder's collapse over what `bayPressure` gives, with the design's knockdown and with none.'''

    rows = []
    for number, length, wall, strength, modulus, collapse in SHELLS:
        given = [float(rings.bayPressure(length * INCH, 8.0 * INCH, wall * INCH, modulus * 1e3 * KSI, strength * KSI, knockdown)) / PSI
                 for knockdown in (rings.pressureKnockdown, 1.0)]
        rows.append({'model': number, 'test': collapse, 'design': given[0], 'theory': given[1]})
    design, theory = (np.array([row['test'] / row[kind] for row in rows]) for kind in ('design', 'theory'))
    return {'rows': rows, 'designMean': float(design.mean()), 'designLeast': float(design.min()), 'designMost': float(design.max()),
            'theoryMean': float(theory.mean()), 'theorySpread': float(theory.std(ddof = 1))}

def frames() -> dict:

    '''Each framed cylinder's collapse over the lesser of its longest bay's and its frames'.'''

    rows = []
    for number, depth, wall, strength, collapse, more, together in FRAMES:
        radius, thickness = 8.0 * INCH + 0.5 * wall * INCH, wall * INCH
        carried = 0.5 * (1.5 + 2.25) * INCH + 0.2 * INCH
        strip = min(rings.stripWidth * math.sqrt(radius * thickness), carried)
        _, centroid, second = rings.ringSection(0.2 * INCH, depth * INCH, thickness, strip)
        frame = 3.0 * 30e3 * KSI * second / (radius + centroid) ** 3 / carried / PSI
        bay = float(rings.bayPressure(2.25 * INCH, radius, thickness, 30e3 * KSI, strength * KSI)) / PSI
        rows.append({'model': number, 'depth': depth, 'test': collapse, 'bay': bay, 'frame': frame, 'given': min(bay, frame),
                     'couldHoldMore': more, 'frameWent': together, 'frameGoverns': frame < bay})
    ratio = np.array([row['test'] / row['given'] for row in rows])
    held = np.array([row['test'] / row['bay'] for row in rows if row['frame'] >= rings.SafetyFactors().onUltimate * row['bay']])
    return {'rows': rows, 'least': float(ratio.min()), 'most': float(ratio.max()), 'mean': float(ratio.mean()),
            'leastWhereTheFrameHolds': float(held.min()) if len(held) else None, 'framesThatHold': len(held)}

def sideLoad() -> dict:

    '''The J-2S's side load against its pressure ratio, at the shapes the report draws and the peak a design takes.'''

    thrust, chamber, ambient, gamma = 1200e3, 82e5, 101325.0, 1.2
    throat = math.sqrt(thrust / (1.9 * chamber) / math.pi)
    axial = np.linspace(0.9, 14.4, 400)
    ratio = np.exp(np.interp(axial, *np.array([(a, math.log(p)) for a, p in J2S]).T))
    # A parabola that leaves the throat's arc at 32 deg and the exit at 7.5 deg
    start, end = (0.38 * math.sin(math.radians(32)), 1.0 + 0.38 * (1 - math.cos(math.radians(32)))), (14.4, math.sqrt(40.0))
    a, b = math.tan(math.radians(32)), math.tan(math.radians(7.5))
    corner = (end[1] - start[1] + a * start[0] - b * end[0]) / (a - b)
    middle = (corner, start[1] + a * (corner - start[0]))
    t = np.linspace(0.0, 1.0, 2000)
    curve = [(1 - t)**2 * start[i] + 2 * t * (1 - t) * middle[i] + t**2 * end[i] for i in (0, 1)]
    radius = np.interp(axial, *curve)
    mach = np.sqrt((ratio ** (-(gamma - 1) / gamma) - 1) * 2 / (gamma - 1))
    shapes = {}
    for shape in (0.3, 0.4, 1.0):
        force, _, _ = rings.sideLoad(axial * throat, radius * throat, ratio * chamber, mach, ambient, shape)
        # The separation stands where the wall's pressure is the ratio's share of the ambient, at this chamber pressure
        at = rings.separationRatio(mach) / ratio
        shapes[str(shape)] = {str(value): 1e-3 * float(np.interp(value, at, force)) for value, _ in MEASURED}
        shapes[str(shape)] |= {'peak': 1e-3 * float(force.max()), 'peakAt': float(at[np.argmax(force)])}
    return {'throatRadius': throat, 'fullFlowAt': float(np.max(rings.separationRatio(mach) / ratio)),
            'measured': {str(value): load for value, load in MEASURED}, 'computed': shapes}

def main() -> None:

    found = {'shells': shells(), 'frames': frames(), 'sideLoad': sideLoad()}
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, 'results', 'collapseTests.json')
    with open(path, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(found, handle, indent = 2)
        handle.write('\n')
    for name in ('shells', 'frames'):
        print(name, {key: value for key, value in found[name].items() if key != 'rows'})
    for row in found['frames']['rows']:
        print({key: round(value, 1) if isinstance(value, float) else value for key, value in row.items()})
    print('sideLoad', json.dumps(found['sideLoad'], indent = 1))

if __name__ == '__main__':
    main()
