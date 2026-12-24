# -- Life of NASA's Thermally Cycled Cylinders -- #

'''

The hot wall's cyclic life by NOVA (`NOVA.wallLife`), held to the method's own worked examples and to the
cylinders NASA cycled to failure.

**The worked examples** are Porowski, Badlani and Kasraie's, NASA CR-165585 (1981), Appendix A: OFHC copper,
which tears after 103 cycles, and NARloy-Z, which stops thinning after 88 and cracks 747 later. The report's
program lists the strain and the life at three cycles of the second.

**The cylinders** are Quentmeyer's, NASA TM X-73665 (1977): 72 channels 1.69 mm wide under a 0.889 mm wall in
a chamber at 4.14 MPa, liquid hydrogen in the channels, 3.5 s a cycle. The report gives each one's cycles to
failure in its text. The wall's temperature and the greatest range of the drop from the hot face to the
cylinder's back are its own thermal analysis, read here off Figs. 15 to 19 to about 2 percent. Four of its
cylinders carried no thermocouples and have no temperature to run.

Two things the report does not give are the worked examples': the coolant's 547 psi over the gas and the
200 degF through the ligament. Strengths and moduli are read off NASA CR-134806 (1975), Figs. 5, 6, 15, 16, 24
and 25, and the fatigue curves off its Figs. 10, 19 and 27. The expansion coefficient is the examples'.

Each cylinder is run twice, on the range its own analysis gives and on the range NOVA takes on an engine,
with the jacket at the coolant's inlet temperature through the cycle. Nothing is fitted.

    python cylinders.py results/cylinders.json results/cylinders.png

All units SI. Author: Sean Bowman

'''

# Standard library imports
import json
import os
import sys

# Third-party imports
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

# Local imports
root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
sys.path.insert(0, os.path.join(root, 'src'))
sys.path.insert(0, os.path.join(root, 'featureShowcase'))
import showcasePalette as style
from NOVA.wallLife import fatigueFactor, hardeningExponent, lifeFactor, ligamentLife, places, thinnestStrain

INCH, PSI, FAHRENHEIT = 0.0254, 6894.757, 5.0 / 9.0     # [m], [Pa], [K]
pressure = 547.0 * PSI      # [Pa] the coolant's over the gas's
drop = 200.0 * FAHRENHEIT   # [K] through the ligament
expansion = 9.5e-6 / FAHRENHEIT         # [1/K]
coolant = 28.0              # [K] liquid hydrogen as it enters
cylinder = {'width': 1.69e-3, 'rib': 1.27e-3, 'wall': 0.889e-3}         # [m]

# Yield, ultimate [MPa] and modulus [GPa] at `temperatures`, and the fatigue curve (cycles, strain range %)
temperatures = [33.1, 255.4, 533.1, 810.9]                              # [K]
alloys = {
    'OFHC copper': {'yield': [64, 55, 47, 32], 'ultimate': [410, 240, 150, 60], 'modulus': [122, 117, 110, 103],
                    'fatigue': [(100, 2.28), (600, 1.0), (1000, 0.79), (2000, 0.61), (5000, 0.486), (10000, 0.42)]},
    'NARloy-Z': {'yield': [223, 198, 167, 122], 'ultimate': [436, 331, 262, 152], 'modulus': [144, 130, 112, 86],
                 'fatigue': [(100, 5.9), (1000, 2.0), (4000, 1.0), (10000, 0.62)]},
    'Half-hard Amzirc': {'yield': [354, 325, 248, 165], 'ultimate': [470, 360, 250, 168], 'modulus': [130, 117, 102, 78],
                         'fatigue': [(100, 7.6), (1000, 2.3), (10000, 0.9)]},
}

# Serial number, cycles to failure, the hot face's temperature [K] and the greatest range of the drop to the back [K]
cylinders = {
    'OFHC copper': [(42, 56, 1000, 814), (19, 120, 889, 739), (23, 150, 1021, 893), (24, 168, 959, 811), (43, 177, 889, 736),
                    (34, 210, 807, 724), (35, 220, 727, 544), (22, 236, 817, 685), (48, 2044, 507, 462)],
    'NARloy-Z': [(8, 556, 736, 604), (9, 688, 893, 733)],
    'Half-hard Amzirc': [(46, 106, 1013, 831), (44, 119, 1134, 943), (45, 340, 751, 651), (40, 381, 825, 614),
                         (39, 505, 700, 599), (27, 944, 657, 563)],
}
unbroken = {48}             # stopped without a failure

def strainLife(points: list):

    '''Cycles to failure at a strain range, a line between the points in log and log that runs on past both ends.'''

    cycles, strains = np.log(np.array(points, dtype = float)).T

    def life(strain: float) -> float:

        at = np.log(100.0 * strain)
        k = int(np.clip(np.searchsorted(-strains, -at) - 1, 0, len(strains) - 2))
        slope = (cycles[k + 1] - cycles[k]) / (strains[k + 1] - strains[k])
        return float(np.exp(cycles[k] + slope * (at - strains[k])))

    return life

def workedExamples() -> dict:

    '''The report's two examples and three lines of its program's table, beside NOVA's.'''

    given = {'width': 0.0664 * INCH, 'rib': 0.05 * INCH, 'wall': 0.035 * INCH, 'pressure': pressure, 'drop': drop,
             'temperatureRange': 780.0 * FAHRENHEIT, 'expansion': expansion}
    copper = ligamentLife(**given, yieldStrength = 9000 * PSI, modulus = 17e6 * PSI, hardening = hardeningExponent(9000, 46000),
                          fatigue = strainLife(alloys['OFHC copper']['fatigue']))
    curve = strainLife([(10, 18.0), (100, 5.9), (4000, 1.0), (5e5, 0.1)])
    narloy = ligamentLife(**given, yieldStrength = 30000 * PSI, modulus = 18e6 * PSI, fatigue = curve,
                          hardening = hardeningExponent(30000, 55000))
    rows = [('OFHC copper, plastic strain a cycle [%]', 0.751, 100 * copper.plasticStrain),
            ('OFHC copper, bulge a cycle [in]', 0.000294, copper.bulge / INCH),
            ('OFHC copper, cycles to tear', 103, copper.cycles),
            ('OFHC copper, cycles of thinning', 289, copper.toHarden),
            ('NARloy-Z, plastic strain a cycle [%]', 0.4445, 100 * narloy.plasticStrain),
            ('NARloy-Z, bulge a cycle [in]', 0.00015, narloy.bulge / INCH),
            ('NARloy-Z, cycles of thinning', 88, narloy.toHarden),
            ('NARloy-Z, strain at the last shape [%]', 2.2416, 100 * narloy.strain),
            ('NARloy-Z, cycles at that strain', 747, curve(narloy.strain))]
    for cycle, strain, life in ((1, 1.4880, 1751.3), (62, 1.9616, 986.12), (194, 4.1032, 212.72)):
        thin, thick = (0.035 - cycle * 0.15e-3 * 0.05 / 0.1164, 0.035 + cycle * 0.15e-3 * 0.0664 * 0.05 / 0.1164**2)
        found = thinnestStrain(0.00741, 0.00741, thin + (thick - thin) * places, 0.18)
        rows += [(f'program, strain at cycle {cycle} [%]', strain, 100 * found),
                 (f'program, life at cycle {cycle}', life, curve(found))]
    # The source adds the life at the last shape to the cycles of thinning; NOVA's sum charges those too
    rows.append(('NARloy-Z, cycles to crack', 835, narloy.cycles))
    return {name: {'report': report, 'nova': float(nova), 'error_percent': 100.0 * (float(nova) / report - 1.0)}
            for name, report, nova in rows}

def predict(alloy: str, hotFace: float, temperatureRange: float, strainFactor: float = 1.0):

    '''A cylinder's life at a range of its ligament's mean temperature over its back.'''

    data = alloys[alloy]
    mean = hotFace - 0.5 * drop

    def average(name: str, scale: float) -> float:

        return 0.5 * scale * float(np.interp([mean, 293.15], temperatures, data[name]).sum())

    cold = [float(np.interp(293.15, temperatures, data[name])) for name in ('yield', 'ultimate')]
    return ligamentLife(**cylinder, pressure = pressure, temperatureRange = temperatureRange, drop = drop,
                        yieldStrength = average('yield', 1e6), modulus = average('modulus', 1e9), expansion = expansion,
                        hardening = hardeningExponent(*cold), fatigue = strainLife(data['fatigue']), strainFactor = strainFactor)

def cylinderLives() -> list:

    '''Every cylinder, on its own range and on the range NOVA takes.'''

    rows = []
    for alloy, entries in cylinders.items():
        for serial, cycles, hotFace, across in entries:
            own, bound = across - 0.5 * drop, hotFace - 0.5 * drop - coolant
            first, second = predict(alloy, hotFace, own), predict(alloy, hotFace, bound)
            rows.append({'alloy': alloy, 'serial': serial, 'measured': cycles, 'failed': serial not in unbroken,
                         'hotFace_K': hotFace, 'range_K': own, 'boundRange_K': bound,
                         'cycles': first.cycles, 'mode': first.mode, 'overMeasured': first.cycles / cycles,
                         'boundCycles': second.cycles, 'boundMode': second.mode, 'boundOverMeasured': second.cycles / cycles,
                         'designOverMeasured': predict(alloy, hotFace, bound, fatigueFactor).cycles / lifeFactor / cycles})
    return rows

def figure(rows: list, path: str) -> None:

    '''Predicted against measured cycles, on each reading of the temperature range.'''

    fig, axes = plt.subplots(1, 2, figsize = (12.5, 6.0), sharex = True, sharey = True, facecolor = style.background)
    line = np.array([4.0, 4000.0])
    marks = {'OFHC copper': ('o', style.copper), 'NARloy-Z': ('^', style.blue), 'Half-hard Amzirc': ('D', style.green)}
    panels = (('cycles', 'mode', 'On each cylinder\'s own temperature range'),
              ('boundCycles', 'boundMode', 'As NOVA runs an engine, the jacket at the coolant\'s inlet temperature'))
    for axis, (key, mode, title) in zip(axes, panels):
        axis.set_facecolor(style.panel)
        axis.plot(line, line, color = style.ink, lw = 1.2)
        for alloy, (marker, color) in marks.items():
            for thinned in (True, False):
                picked = [row for row in rows if row['alloy'] == alloy and (row[mode] == 'thinning') == thinned]
                axis.scatter([row['measured'] for row in picked], [row[key] for row in picked], marker = marker, s = 62,
                             facecolors = color if thinned else 'none', edgecolors = color, linewidths = 1.8, zorder = 3)
        axis.annotate('stopped unbroken', (2044, next(row[key] for row in rows if row['serial'] == 48)), xytext = (0, 12),
                      textcoords = 'offset points', ha = 'center', color = style.muted, fontsize = 9)
        axis.set(xscale = 'log', yscale = 'log', xlim = (40, 4000), ylim = (4, 4000), xlabel = 'Cycles to failure, measured')
        axis.set_title(title, color = style.ink, fontsize = 11, loc = 'left')
        axis.tick_params(colors = style.muted, which = 'both')
        axis.xaxis.label.set_color(style.ink)
        axis.grid(True, color = style.border, lw = 0.6)
        for spine in axis.spines.values():
            spine.set_color(style.border)
    axes[0].set_ylabel('Cycles to failure, NOVA', color = style.ink)
    axes[0].text(1800, 2300, 'equal', color = style.ink, fontsize = 9, ha = 'right')
    handles = [plt.Line2D([], [], marker = marker, color = color, ls = '', ms = 8, label = alloy) for alloy, (marker, color) in marks.items()]
    handles += [plt.Line2D([], [], marker = 's', color = style.ink, ls = '', ms = 8, label = 'thins and tears'),
                plt.Line2D([], [], marker = 's', markerfacecolor = 'none', color = style.ink, ls = '', ms = 8, label = 'cracks in fatigue')]
    legend = axes[1].legend(handles = handles, loc = 'lower right', facecolor = style.panel, edgecolor = style.border, fontsize = 9)
    for text in legend.get_texts():
        text.set_color(style.ink)
    fig.tight_layout()
    fig.savefig(path, dpi = 150, facecolor = fig.get_facecolor())
    plt.close(fig)

if __name__ == '__main__':
    found = {'workedExamples': workedExamples(), 'cylinders': cylinderLives()}
    for name, row in found['workedExamples'].items():
        print(f'{name:44s} {row["report"]:10.4g} {row["nova"]:10.4g} {row["error_percent"]:+7.2f} %')
    for row in found['cylinders']:
        print(f'{row["alloy"]:18s} {row["serial"]:3d} {row["measured"]:5d}  own {row["cycles"]:6.0f} {row["mode"]:9s} {row["overMeasured"]:5.2f}'
              f'  bound {row["boundCycles"]:6.0f} {row["boundMode"]:9s} {row["boundOverMeasured"]:5.2f}  design {row["designOverMeasured"]:5.2f}')
    if len(sys.argv) > 1:
        with open(sys.argv[1], 'w', encoding = 'utf-8', newline = '\n') as handle:
            json.dump(found, handle, indent = 2)
    if len(sys.argv) > 2:
        figure(found['cylinders'], sys.argv[2])
