# -- A Jacket of a Second Alloy in Finite Elements -- #

'''

The pitch section (`section.py`) of an engine whose liner is one alloy and whose jacket is another, beside NOVA's checks for it
(`NOVA.bimetalJacket`, `NOVA.structuralMargins.jacketMargins` on three ligaments).

The solver is held to two closed forms first, on a plain ring of two metals:
- **Stress.** Two bonded cylinders under pressure and a change of temperature, elastic, with no force along the axis (`bonded`).
  That closed form is itself held to Lame's cylinder and to the press fit of two cylinders (Shigley, Mechanical Engineering
  Design, eq. 3-56).
- **Collapse.** The two rings' limit pressures together, 2 / sqrt(3) of each one's yield times ln(outer / inner), held from
  straining along the axis.

Two things are then asked at stations along the engine:
- **Collapse.** How many times its pressures the section carries, against the least of the ring's, the hot wall's and the ribs'
  checks, on yield with no factor of safety.
- **The bond.** What crosses it through two firings: the greatest pull square to it and the greatest shear along it round the axis,
  against the stress the bond's check counts.

    python bimetal.py [workers]

Reads results/bimetalCases.json, which `engineCases.py <run>.pkl bimetalCases` writes. Writes results/bimetal.json.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor

# Third-party imports
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)

# Local imports
import section                                                      # noqa: E402
from jacket import cold, copperHeat, fall, grid as heatAt, hardening, hot, rise          # noqa: E402

marks = [0.05, 0.2, 0.6, 2.0, 10.05, 10.2, 10.35, 11.5, 15.35]      # [s] into a firing
firings, every = 2, 5
nickelHeat, nickelHardens = 435.0, 0.02                             # [J/kg/K]; [-] of its modulus

#----------------------------------------------------------------------#
# -- Two bonded cylinders -- #
#----------------------------------------------------------------------#

def bonded(radii: tuple, moduli: tuple, ratios: tuple, strains: tuple, inside: float = 0.0, outside: float = 0.0,
           force: float = 0.0) -> callable:

    '''

    Two elastic cylinders joined where they meet, strained along the axis as one.

    In each layer the radial movement is A r + B / r and the axial strain is common to both. Five conditions fix the five
    unknowns: the pressures on the two faces, one movement and one radial stress where the layers meet, and the force along
    the axis.

    Parameters:
    -----------
    radii : tuple
        Inner, where they meet, outer [m].
    moduli, ratios, strains : tuple
        Young's modulus [Pa], Poisson's ratio and free thermal strain of the inner and the outer layer.
    inside, outside : float
        Pressures [Pa].
    force : float
        Along the axis on the whole ring [N].

    Returns:
    --------
    callable
        (layer, radius) to the radial, hoop and axial stress [Pa].

    '''

    a, b, c = radii
    shear = [E / (2.0 * (1.0 + v)) for E, v in zip(moduli, ratios)]
    lame = [E * v / ((1.0 + v) * (1.0 - 2.0 * v)) for E, v in zip(moduli, ratios)]
    free = [(3.0 * l + 2.0 * g) * e for l, g, e in zip(lame, shear, strains)]

    def radial(k: int, r: float) -> np.ndarray:

        '''The radial stress as a row over A1, B1, A2, B2 and the axial strain.'''

        row = np.zeros(5)
        row[2 * k], row[2 * k + 1], row[4] = 2.0 * (lame[k] + shear[k]), -2.0 * shear[k] / r**2, lame[k]
        return row

    along = np.zeros(5)
    for k, (low, high) in enumerate(((a, b), (b, c))):
        area = math.pi * (high**2 - low**2)
        along[2 * k] += 2.0 * lame[k] * area
        along[4] += (lame[k] + 2.0 * shear[k]) * area
        force += free[k] * area
    rows = np.array([radial(0, a), radial(1, c), radial(0, b) - radial(1, b), [b, 1.0 / b, -b, -1.0 / b, 0.0], along])
    given = np.array([free[0] - inside, free[1] - outside, free[0] - free[1], 0.0, force])
    # The unknowns are put on one scale, a strain
    size = np.array([1.0, b**2, 1.0, b**2, 1.0])
    found = np.linalg.solve(rows * size, given) * size

    def stress(k: int, r: float) -> tuple:

        A, B, axial = found[2 * k], found[2 * k + 1], found[4]
        common = lame[k] * (2.0 * A + axial) - free[k]
        return common + 2.0 * shear[k] * (A - B / r**2), common + 2.0 * shear[k] * (A + B / r**2), common + 2.0 * shear[k] * axial

    return stress

def closedForms() -> dict:

    '''The closed form against Lame's cylinder and the press fit of two, worst relative errors [-].'''

    a, b, c = 0.05, 0.053, 0.06
    one = bonded((a, b, c), (120e9, 120e9), (0.34, 0.34), (0.0, 0.0), 10e6, 2e6)
    errors = []
    for k, r in ((0, a), (0, b), (1, b), (1, 0.057), (1, c)):
        mean, swing = (10e6 * a**2 - 2e6 * c**2) / (c**2 - a**2), 8e6 * a**2 * c**2 / (c**2 - a**2) / r**2
        radial, hoop, _ = one(k, r)
        errors += [abs(radial - mean + swing) / 10e6, abs(hoop - mean - swing) / 10e6]
    # With no Poisson effect the press fit's plane stress and one common axial strain are the same
    apart = 1e-3
    fit = bonded((a, b, c), (120e9, 200e9), (0.0, 0.0), (apart, 0.0))
    pressure = apart * b / (b * ((c**2 + b**2) / (c**2 - b**2) / 200e9 + (b**2 + a**2) / (b**2 - a**2) / 120e9))
    return {'lame': max(errors), 'pressFit': abs(-fit(0, b)[0] / pressure - 1.0)}

def ringChecks(perWall: int = 8) -> dict:

    '''The solver on a plain ring of two metals, against `bonded` and the two rings' limit pressure.'''

    a, b, c = 0.05, 0.053, 0.056
    liner = section.Metal([200.0, 400.0], [124e9] * 2, [180e6] * 2, [0.0] * 2, [-1.5e-3, 1.7e-3], reference = 293.75, poisson = 0.34)
    jacket = section.Metal([200.0, 400.0], [200e9] * 2, [1000e6] * 2, [0.0] * 2, [-1.1e-3, 1.3e-3], reference = 293.75, poisson = 0.29)
    mesh = section.Mesh(section.Shape(a, b - a, 0.0, 0.0, c - b, 60), (c - a) / perWall)
    with tempfile.TemporaryDirectory() as folder:
        state = section.State(np.full(len(mesh.nodes), 200.0), 6e6, 0.0)
        # Unstrained at the reference and not hot enough anywhere to yield
        field = section.cycle(mesh, (liner, jacket), folder, 'rings', 293.75, [state], plastic = False, large = False)['STRESS'][-1]
        exact = 2.0 / math.sqrt(3.0) * (180e6 * math.log(b / a) + 1000e6 * math.log(c / b))
        found = 1e6 * section.limit(mesh, (liner, jacket), folder, 'collapse', np.full(len(mesh.nodes), 293.0), 1e6, 0.0, None, 2e-6 * exact)
    closed = bonded((a, b, c), (124e9, 200e9), (0.34, 0.29), (liner.strain(200.0), jacket.strain(200.0)), 6e6)
    on = lambda x: mesh.nearest(x, 0.0)
    pairs = {'inner hoop': (field[on(a), 1], closed(0, a)[1]), 'outer hoop': (field[on(c), 1], closed(1, c)[1]),
             'across the bond': (field[on(b), 0], closed(0, b)[0])}
    return {'stress': {name: {'found_MPa': 1e-6 * float(got), 'exact_MPa': 1e-6 * float(want),
                              'error_percent': 100.0 * float(got / want - 1.0)}
                       for name, (got, want) in pairs.items()},
            'collapse': {'found_MPa': 1e-6 * found, 'exact_MPa': 1e-6 * exact, 'error_percent': 100.0 * (found / exact - 1.0)}}

#----------------------------------------------------------------------#
# -- The engine -- #
#----------------------------------------------------------------------#

def metals(data: dict) -> tuple:

    '''

    The liner and the jacket on the store's curves. The liner hardens as `jacket.py` has it and the nickel alloy by a fiftieth of
    its modulus.

    '''

    second = data['second']
    there = second['temperature']
    at = lambda name: list(np.interp(there, data['temperature'], data[name]))
    liner = section.Metal(there, [data['modulus']] * len(there), at('yieldStrength'), list(1e9 * np.interp(there, *zip(*hardening))),
                          second['linerStrain'], at('conductivity'), list(np.interp(there, heatAt, copperHeat)), data['density'], 293.15)
    jacket = section.Metal(there, [second['modulus']] * len(there), second['yieldStrength'], [nickelHardens * second['modulus']] * len(there),
                           second['strain'], second['conductivity'], [nickelHeat] * len(there), second['density'], 293.15, 0.29)
    return liner, jacket

def across(mesh: section.Mesh, stress: np.ndarray) -> tuple:

    '''The stress square to the bond and the shear along it, round the axis, at its nodes from the channel to the rib [Pa].'''

    nodes = mesh.bonded
    angle = np.arctan2(mesh.nodes[nodes, 1], mesh.nodes[nodes, 0])
    xx, yy, xy = stress[nodes, 0], stress[nodes, 1], stress[nodes, 3]
    c, s = np.cos(angle), np.sin(angle)
    return xx * c**2 + yy * s**2 + 2.0 * xy * s * c, (yy - xx) * s * c + xy * (c**2 - s**2)

def solve(job: tuple) -> dict:

    '''One section: its limit and what crosses the bond through its firings.'''

    case, data, perWall = job
    began = time.time()
    both = metals(data)
    shape = section.Shape(case['radius'], case['wall'], case['width'], case['depth'], case['shell'], case['count'], case['round'],
                          case['closeout'])
    inlet = case['inlet']
    gas, coolant = (case['gasFilm'], case['gasDrives']), (case['coolantFilm'], case['coolant'])
    coldGas, coldCoolant = (0.0, 278.0), (case['coolantFilm'], inlet)
    with tempfile.TemporaryDirectory() as folder:
        mesh = section.Mesh(shape, shape.wall / perWall, max(0.25 * shape.shell, 0.06 * shape.depth))
        steady = section.heat(mesh, both, folder, 'steady', inlet, [(None, 1.0, (gas, gas), (coolant, coolant))])[1][-1]
        closed = min(case['nova'][name] for name in ('ringLimit', 'wallLimit', 'ribLimit'))
        carries = section.limit(mesh, both, folder, 'limit', steady, case['gasPressure'], case['coolantPressure'], case['force'], 3.0 * closed)
        times, fields = section.heat(mesh, both, folder, 'firing', inlet, [
            (rise, 0.01, (coldGas, gas), (coldCoolant, coolant)), (0.55, 0.05, (gas, gas), (coolant, coolant)),
            (hot - 0.55, 0.7, (gas, gas), (coolant, coolant)), (fall, 0.05, (gas, coldGas), (coolant, coldCoolant)),
            (cold, 0.35, (coldGas, coldGas), (coldCoolant, coldCoolant))])
        one = []
        for mark in marks:
            on = float(np.interp(mark, [0.0, rise, rise + hot, rise + hot + fall], [0.0, 1.0, 1.0, 0.0]))
            one.append(section.State(np.array([np.interp(mark, times, column) for column in fields.T]), on * case['gasPressure'],
                                     case['coolantPressure'], force = on * case['force']))
        # Chilled with the coolant's pressure over an empty chamber, before the first firing and after each
        states = [section.State(np.full(len(mesh.nodes), inlet), 0.0, case['coolantPressure'])] + firings * one
        found = section.cycle(mesh, both, folder, 'firings', 293.15, states)
        pulls, shears = zip(*(across(mesh, stress) for stress in found['STRESS']))
        angle = np.arctan2(mesh.nodes[mesh.bonded, 1], mesh.nodes[mesh.bonded, 0])
        overRib = angle * shape.bond >= 0.5 * case['width']
        meanOverRib = [float(np.trapezoid(pull[overRib], angle[overRib]) / np.ptp(angle[overRib])) for pull in pulls]
        greatest = [float(pull.max()) for pull in pulls]
        when = int(np.argmax(greatest))
        ranges = section.strainRange(found['MESTRAIN'][-len(marks) - 1:])
        radius = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
        over = np.array([n for n in mesh.near if radius[n] < shape.radius + shape.wall + 1e-7 and mesh.nodes[n, 1] < 1e-7])
        return {'pass': case['pass'], 'station': case['station'], 'axial': case['axial'], 'elements': len(mesh.elements), 'limit': carries,
                'nova': case['nova'], 'bond': case['bond'], 'pullChilled': greatest[0], 'pull': greatest[when],
                'pullAt': 'chilled' if when == 0 else f'{marks[(when - 1) % len(marks)]:g} s into firing {1 + (when - 1) // len(marks)}',
                'pullOverRib': max(meanOverRib), 'pullFiring': max(greatest[1 + marks.index(10.05)::len(marks)]),
                'shear': float(max(np.abs(shear).max() for shear in shears)), 'strain': float(ranges[over].mean()),
                'seconds': round(time.time() - began)}

def main(workers: int = 3) -> None:

    with open(os.path.join(here, 'results', 'bimetalCases.json'), encoding = 'utf-8') as handle:
        given = json.load(handle)
    found = {'closedForms': closedForms(), 'rings': ringChecks(), 'sections': [], 'studies': []}
    print(found, flush = True)
    jobs = []
    for number in sorted({case['pass'] for case in given['cases']}):
        cases = [case for case in given['cases'] if case['pass'] == number]
        least = {min(range(len(cases)), key = lambda k: cases[k]['nova'][name]) for name in ('ringLimit', 'wallLimit', 'ribLimit')}
        most = max(range(len(cases)), key = lambda k: cases[k]['bond'][1]['stress'])
        chosen = sorted(least | {most} | set(range(0, len(cases), every)) | {len(cases) - 1})
        jobs += [(cases[k], given['metal'], 4) for k in chosen]
    worst = max(given['cases'], key = lambda case: case['bond'][1]['stress'])
    studies = [(worst, given['metal'], perWall) for perWall in (3, 6)]
    with ProcessPoolExecutor(workers) as pool:
        sections, others = pool.map(solve, jobs), pool.map(solve, studies)
        for name, entries in (('sections', sections), ('studies', others)):
            for entry in entries:
                found[name].append(entry)
                nova = entry['nova']
                print(entry['pass'], entry['station'], round(1e3 * entry['axial']), f"limit {entry['limit']:.2f}",
                      *(f'{nova[key]:.2f}' for key in ('ringLimit', 'wallLimit', 'ribLimit')),
                      f"pull {1e-6*entry['pull']:.0f} ({entry['pullAt']}), over the rib {1e-6*entry['pullOverRib']:.0f}, check",
                      *(f"{1e-6*margin['stress']:.0f}" for margin in entry['bond']), f"shear {1e-6*entry['shear']:.0f}",
                      f"strain {100*entry['strain']:.2f}", entry['elements'], entry['seconds'], flush = True)
    with open(os.path.join(here, 'results', 'bimetal.json'), 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(found, handle, indent = 1)
        handle.write('\n')

if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
