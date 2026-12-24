# -- NASA's Cycled Cylinders in Finite Elements -- #

'''

The pitch section (`section.py`) on the copper cylinders NASA fired until they failed.

**The benchmark** is Armstrong's analysis of the same cylinders with BOPACE, NASA CR-159522 (1979) and CR-165241 (1981). The
reports give the geometry, the metals' curves, the films, pressures and times of one cycle, and what the program found:
the temperatures, the displacements after the first chilldown, the wall's thickness cycle by cycle and the strain range.

**The tests** are Quentmeyer's, NASA TM X-73665 (1977): 17 cylinders with the hot face's temperature and the greatest
drop from it to the cylinder's back on record, and the firings each took to fail. Each is run on the two films, one a
side, that give it those two temperatures. The pressures and times are the benchmark's. The strain range on the wall is
then read against the alloy's own fatigue curve. Nothing is fitted to a life.

The cylinders' list and the fatigue curves are `../hotWallLife/cylinders.py`'s, so that the two methods are held to the same
numbers. The metals' curves are read off CR-159522, Figs. 2 to 10, and CR-165241, Figs. 2 to 5: a line of stress on
plastic strain through each curve at strains of 0.2 to 0.4 and 1.2 percent.

    python cylinders.py [workers]

Writes results/cylinders.json, in about ten minutes on four workers.

Author: Sean Bowman

'''

# Standard library imports
import ast
import json
import math
import os
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor

# Third-party imports
import numpy as np
from scipy.optimize import least_squares

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)

# Local imports
import section                                                      # noqa: E402

shape = section.Shape(33.02e-3, 0.889e-3, 1.69e-3, 1.27e-3, 4.953e-3, 72)

#----------------------------------------------------------------------#
# -- The metals -- #
#----------------------------------------------------------------------#

grid = [28.0, 50.0, 77.0, 100.0, 150.0, 200.0, 255.0, 294.0, 400.0, 533.0, 650.0, 755.0, 811.0, 1000.0, 1150.0]     # [K]
# Copper's heat capacity [J/kg/K] and its conductivity at a residual resistance ratio of 50 [W/m/K] (NIST, Touloukian)
copperHeat = [22, 99, 195, 254, 322, 356, 377, 385, 397, 411, 422, 430, 434, 451, 466]
copperConductivity = [1280, 1000, 513, 445, 408, 399, 394, 391, 384, 379, 373, 367, 364, 352, 341]

def metal(modulus: list, yields: list, hardening: list, expansion: list, conducts: float = 1.0) -> section.Metal:

    '''

    A metal from its reports' figures: the modulus [GPa] at 33, 255, 533 and 811 K, the yield [MPa] and the hardening [GPa] at
    28, 294, 533, 755 and 811 K, and the expansion [%] at 33, 255, 294, 533 and 811 K. Each runs on past 811 K along its last
    slope, the yield to no less than 5 MPa.

    '''

    def along(places: list, values: list) -> np.ndarray:

        slope = (values[-1] - values[-2]) / (places[-1] - places[-2])
        return np.where(np.array(grid) > places[-1], values[-1] + slope * (np.array(grid) - places[-1]), np.interp(grid, places, values))

    places = [28.0, 294.0, 533.0, 755.0, 811.0]
    return section.Metal(grid, list(1e9 * along([33.0, 255.0, 533.0, 811.0], modulus)),
                         list(1e6 * np.maximum(along(places, yields), 5.0)), list(1e9 * np.maximum(along(places, hardening), 0.2)),
                         list(0.01 * along([33.0, 255.0, 294.0, 533.0, 811.0], expansion)),
                         [conducts * k for k in copperConductivity], copperHeat, 8940.0)

metals = {
    'OFHC copper': metal([122, 117, 110, 103], [61, 51.5, 46.5, 32.5, 29], [1.55, 1.65, 0.96, 1.1, 1.1], [-0.40, -0.065, 0, 0.41, 0.96]),
    'Half-hard Amzirc': metal([130, 117, 102, 78], [334, 304, 239, 184, 165], [7.9, 4.2, 3.5, 2.0, 1.6], [-0.40, -0.06, 0, 0.42, 0.97],
                              0.93),
    'NARloy-Z': metal([144, 130, 112, 86], [215, 181, 155, 121, 113], [3.0, 3.9, 3.0, 2.0, 1.7], [-0.40, -0.06, 0, 0.42, 0.97], 0.80),
}
closeout = metal([120, 115, 110, 103], [142, 105, 75, 37, 28], [3.75, 3.4, 2.75, 2.4, 2.3], [-0.40, -0.06, 0, 0.40, 0.96])

#----------------------------------------------------------------------#
# -- One cycle -- #
#----------------------------------------------------------------------#

fabricated, chilled = 294.0, 28.0                                   # [K]
rise, hot, fall, cold = 0.05, 1.5, 0.3, 1.65                        # [s]
gasPressure, coolantPressure = (96.5e3, 2.78e6), (5.10e6, 6.55e6)   # [Pa] cold and hot
gasFilm, coolantFilm = (20200.0, 3364.0), (48300.0, 50.0)           # [W/m^2/K], [K] hot
coldGas, coldCoolant = (0.0, 278.0), (102000.0, 28.0)
# The states a cycle is solved at [s], the reports' count of 24
marks = [0.02, 0.05, 0.08, 0.12, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.3, 1.55, 1.6, 1.65, 1.7, 1.75, 1.8, 1.85, 1.9, 2.0, 2.1, 2.3, 2.6, 3.5]

def temperatures(mesh: section.Mesh, metal: section.Metal, folder: str, gas: float = 1.0, coolant: float = 1.0,
                 fine: bool = False) -> tuple:

    '''The section's temperatures through a cycle, on the benchmark's hot films times two factors.'''

    warm = (gas * gasFilm[0], gasFilm[1]), (coolant * coolantFilm[0], coolantFilm[1])
    step = (0.005, 0.01, 0.01, 0.05) if fine else (0.01, 0.05, 0.025, 0.11)
    return section.heat(mesh, (metal, closeout), folder, 'heat', chilled,
                        [(rise, step[0], (coldGas, warm[0]), (coldCoolant, warm[1])),
                         (hot, step[1], (warm[0], warm[0]), (warm[1], warm[1])),
                         (fall, step[2], (warm[0], coldGas), (warm[1], coldCoolant)),
                         (cold, step[3], (coldGas, coldGas), (coldCoolant, coldCoolant))])

def points(mesh: section.Mesh) -> dict:

    '''The nodes the reports name, by their numbers there.'''

    r, t, half = shape.radius, shape.wall, shape.half
    return {'9': mesh.nearest(r, 0.0), '1': mesh.nearest(r * math.cos(half), r * math.sin(half)), '65': mesh.nearest(r + t, 0.0),
            '61': mesh.nearest(r + t, 0.5 * shape.width), '78': mesh.nearest(r + t + shape.depth, 0.0),
            '88': mesh.nearest(r + t + shape.depth + shape.shell, 0.0)}

def history(mesh: section.Mesh, times: np.ndarray, field: np.ndarray, cycles: int) -> list:

    '''The chilldown and so many cycles after it, the axial strain the closeout's mean free one as the reports take it.'''

    outer = np.unique(mesh.elements[mesh.closeout])
    states = [section.State(np.full(len(mesh.nodes), chilled), gasPressure[0], coolantPressure[0], float(closeout.strain(chilled)))]
    one = []
    for mark in marks:
        there = np.array([np.interp(mark, times, column) for column in field.T])
        on = float(np.interp(mark, [0.0, rise, rise + hot, rise + hot + fall], [0.0, 1.0, 1.0, 0.0]))
        one.append(section.State(there, gasPressure[0] + on * (gasPressure[1] - gasPressure[0]),
                                 coolantPressure[0] + on * (coolantPressure[1] - coolantPressure[0]),
                                 float(closeout.strain(there[outer]).mean())))
    return states + cycles * one

def results(mesh: section.Mesh, found: dict) -> dict:

    '''What a run gives: the thickness at the channel's middle after each cycle and the strain range over the last.'''

    at, count = points(mesh), len(marks)
    x = found['DISP'][:, :, 0]
    ends = range(0, len(x), count)
    thickness = [shape.wall + x[k, at['65']] - x[k, at['9']] for k in ends]
    ranges = section.strainRange(found['MESTRAIN'][-count - 1:])
    radius = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
    wall = np.array([n for n in mesh.near if radius[n] < shape.radius + shape.wall + 1e-7])
    over = np.array([n for n in wall if mesh.nodes[n, 1] < 1e-7])
    return {'chillGas_mm': 1e3 * float(x[0, at['9']]), 'chillCoolant_mm': 1e3 * float(x[0, at['65']]),
            'thickness_mm': [round(1e3 * float(value), 5) for value in thickness],
            'strainRangeMiddle_percent': 100.0 * float(ranges[over].mean()), 'strainRangeHotFace_percent': 100.0 * float(ranges[at['9']]),
            'strainRangeLargest_percent': 100.0 * float(ranges[wall].max())}

#----------------------------------------------------------------------#
# -- The benchmark -- #
#----------------------------------------------------------------------#

# CR-159522: Fig. 12 at the end of the hot phase [K], Fig. 29 [mm], Figs. 18 and 28 [mm], and the text's strain ranges [%]
reported = {
    'temperature_K': {'9': 805, '1': 785, '65': 698, '61': 655, '78': 437, '88': 462},
    'chillGas_mm': -0.13227, 'chillCoolant_mm': -0.13584,
    'OFHC copper': {'strainRange_percent': 1.6, 'thickness_mm': {'0': 0.8855, '1': 0.8828, '5': 0.8712, '10': 0.8649}},
    'Half-hard Amzirc': {'strainRange_percent': 1.6, 'thickness_mm': {'0': 0.8854, '1': 0.8853, '5': 0.8848, '10': 0.8839}},
    'NARloy-Z': {'strainRange_percent': 1.8},
}

def benchmark(case: tuple) -> dict:

    '''One of the reports' runs: an alloy, a mesh, the cycles and whether the metal hardens.'''

    name, alloy, perWall, cycles, hardens = case
    began = time.time()
    with tempfile.TemporaryDirectory() as folder:
        mesh = section.Mesh(shape, shape.wall / perWall, 4.0 * shape.wall / perWall)
        times, field = temperatures(mesh, metals[alloy], folder, fine = True)
        found = section.cycle(mesh, (metals[alloy], closeout), folder, 'cycles', fabricated, history(mesh, times, field, cycles), hardens)
        peak = {key: round(float(np.interp(rise + hot, times, field[:, n])), 1) for key, n in points(mesh).items()}
        return {'name': name, 'alloy': alloy, 'elements': len(mesh.elements), 'elementsThroughWall': perWall, 'hardens': hardens,
                'temperature_K': peak, **results(mesh, found), 'seconds': round(time.time() - began)}

#----------------------------------------------------------------------#
# -- The tests -- #
#----------------------------------------------------------------------#

def heldNumbers() -> tuple:

    '''The cylinders' list and the fatigue curves of `../hotWallLife/cylinders.py`.'''

    with open(os.path.join(here, '..', 'hotWallLife', 'cylinders.py'), encoding = 'utf-8') as handle:
        tree = ast.parse(handle.read())
    found = {node.targets[0].id: node.value for node in tree.body if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)}
    alloys = ast.literal_eval(found['alloys'])
    return ast.literal_eval(found['cylinders']), {name: entry['fatigue'] for name, entry in alloys.items()}

def life(curve: list, strain: float) -> float:

    '''Cycles to failure at a strain range [%]: a line between the curve's points in log and log, run on past both ends.'''

    cycles, strains = np.log(np.array(curve, dtype = float)).T
    k = int(np.clip(np.searchsorted(-strains, -math.log(strain)) - 1, 0, len(strains) - 2))
    slope = (cycles[k + 1] - cycles[k]) / (strains[k + 1] - strains[k])
    return float(np.exp(cycles[k] + slope * (math.log(strain) - strains[k])))

def test(case: tuple) -> dict:

    '''One cylinder: the films that give its two temperatures, four cycles on them, and the life its strain range reads.'''

    alloy, serial, measured, hotFace, drop, curve = case
    began = time.time()
    with tempfile.TemporaryDirectory() as folder:
        mesh = section.Mesh(shape, shape.wall / 4.0, shape.wall)
        at = points(mesh)

        def misses(factors: np.ndarray) -> np.ndarray:

            _, field = temperatures(mesh, metals[alloy], folder, *np.exp(factors - 1.0))
            return np.array([field[:, at['9']].max() - hotFace, (field[:, at['9']] - field[:, at['88']]).max() - drop])

        # On one plus the logarithm of each film's factor, since the step of the differences is a share of the variable. The gas's
        # starts where a wall over the benchmark's coolant would reach the temperature
        ratio = [(face - coolantFilm[1]) / (gasFilm[1] - face) for face in (hotFace, reported['temperature_K']['9'])]
        nearest = least_squares(misses, [1.0 + math.log(ratio[0] / ratio[1]), 1.05], bounds = (-1.0, 3.0), diff_step = 0.04, xtol = 1e-3,
                                ftol = 1e-4, x_scale = 0.3, max_nfev = 15)
        factors, missed = np.exp(nearest.x - 1.0), nearest.fun
        times, field = temperatures(mesh, metals[alloy], folder, *factors)
        found = results(mesh, section.cycle(mesh, (metals[alloy], closeout), folder, 'cycles', fabricated, history(mesh, times, field, 4)))
    strain = found['strainRangeMiddle_percent']
    return {'alloy': alloy, 'cylinder': serial, 'measured': measured, 'hotFace_K': hotFace, 'greatestDrop_K': drop,
            'gasFilm': float(factors[0]), 'coolantFilm': float(factors[1]), 'missed_K': [round(float(value), 1) for value in missed],
            **found, 'life': life(curve, strain), 'lifeAtLargest': life(curve, found['strainRangeLargest_percent']),
            'overMeasured': life(curve, strain) / measured,
            'seconds': round(time.time() - began)}

def main(workers: int = 4) -> None:

    cases = [('OFHC copper', 'OFHC copper', 6, 10, True), ('Half-hard Amzirc', 'Half-hard Amzirc', 6, 10, True),
             ('NARloy-Z', 'NARloy-Z', 6, 4, True), ('OFHC copper, coarse', 'OFHC copper', 4, 10, True),
             ('OFHC copper, fine', 'OFHC copper', 8, 4, True), ('OFHC copper, perfectly plastic', 'OFHC copper', 4, 10, False)]
    listed, curves = heldNumbers()
    tests = [(alloy, *entry, curves[alloy]) for alloy, entries in listed.items() for entry in entries]
    with ProcessPoolExecutor(workers) as pool:
        first, second = pool.map(benchmark, cases), pool.map(test, tests)
        found = {'reported': reported, 'benchmark': [], 'tests': []}
        for entry in first:
            found['benchmark'].append(entry)
            print({key: value for key, value in entry.items() if key != 'temperature_K'}, flush = True)
        for entry in second:
            found['tests'].append(entry)
            print(entry['alloy'], entry['cylinder'], entry['measured'], round(entry['strainRangeMiddle_percent'], 2),
                  round(entry['life']), f"{entry['overMeasured']:.2f}", entry['missed_K'], entry['seconds'], flush = True)
    with open(os.path.join(here, 'results', 'cylinders.json'), 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(found, handle, indent = 1)
        handle.write('\n')

if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
