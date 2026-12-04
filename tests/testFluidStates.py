# -- NOVA: Fluid State Tests -- #

'''

`NOVA.fluidStates` against its references, on every backend installed: the NIST Chemistry WebBook at 28
states of seven fluids, the IAPWS saturation equation of water, and Pioro and Mokry's pseudo-critical
temperatures of water. CI has CoolProp alone; a machine with REFPROP runs both.

The rest hold what the module adds to the backends: the same states refused on each, the properties left
blank in a mixture of liquid and vapor, and the units and names the viewer uses.

Author: Sean Bowman

'''

# Third-party imports
import numpy as np
import pytest

# Local imports
from NOVA import fluidStates
from NOVA.errors import InvalidInputError

pytest.importorskip('CoolProp')

# NIST Chemistry WebBook, SRD 69, Thermophysical Properties of Fluid Systems
# (https://webbook.nist.gov/chemistry/fluid/, isothermal data, read 12/03/2026):
# T [K], P [MPa], density [kg/m^3], enthalpy [kJ/kg], entropy, Cv and Cp [kJ/(kg K)], speed of sound [m/s],
# viscosity [uPa s], thermal conductivity [W/(m K)]
webBook = (
    ('Nitrogen', 100.0000, 2.000000, 696.8192, -73.01763, 3.360364, 0.9843307, 2.251756, 627.2962, 78.43601, 0.1026277),
    ('Nitrogen', 100.0000, 10.00000, 733.6076, -69.89398, 3.279930, 0.9996770, 2.022105, 734.2224, 93.64809, 0.1159008),
    ('Nitrogen', 300.0000, 2.000000, 22.52341, 307.0824, 5.943688, 0.7477896, 1.072139, 356.4797, 18.16647, 0.02670885),
    ('Nitrogen', 300.0000, 10.00000, 111.7254, 291.9329, 5.416536, 0.7648627, 1.194934, 379.5207, 19.96129, 0.03114127),
    ('Oxygen', 100.0000, 2.000000, 1095.807, -115.6269, 3.110711, 0.8983805, 1.723340, 832.9505, 155.6606, 0.1381365),
    ('Oxygen', 100.0000, 10.00000, 1116.287, -111.6481, 3.078184, 0.9136416, 1.672451, 877.0678, 169.4923, 0.1448863),
    ('Oxygen', 300.0000, 2.000000, 25.96702, 268.0908, 5.625479, 0.6633008, 0.9500764, 330.2452, 21.06628, 0.02735532),
    ('Oxygen', 300.0000, 10.00000, 134.5739, 249.3896, 5.156091, 0.6809489, 1.085954, 339.3532, 23.15345, 0.03146640),
    ('Methane', 120.0000, 2.000000, 411.8831, 31.84421, 0.2357142, 2.024768, 3.521130, 1273.256, 101.2837, 0.1741580),
    ('Methane', 120.0000, 10.00000, 419.7938, 43.14417, 0.1695973, 2.046701, 3.424251, 1351.899, 112.1113, 0.1832873),
    ('Methane', 300.0000, 2.000000, 13.30664, 895.5193, 5.097141, 1.731684, 2.352217, 444.3842, 11.42286, 0.03553359),
    ('Methane', 300.0000, 10.00000, 75.17549, 815.1021, 4.060231, 1.807366, 3.002261, 444.5304, 13.75340, 0.04440120),
    ('ParaHydrogen', 25.00000, 2.000000, 67.82260, 66.71191, 1.739958, 6.051779, 11.61363, 1076.078, 10.93818, 0.1060322),
    ('ParaHydrogen', 25.00000, 10.00000, 76.44112, 140.6452, 0.2887827, 6.056253, 9.121143, 1398.953, 16.79525, 0.1289340),
    ('ParaHydrogen', 200.0000, 2.000000, 2.391988, 2918.406, 38.18687, 11.97085, 16.20533, 1071.278, 6.783122, 0.1578465),
    ('ParaHydrogen', 200.0000, 10.00000, 11.28202, 2928.090, 31.36204, 12.06782, 16.63293, 1150.285, 7.026871, 0.1666976),
    ('Hydrogen', 25.00000, 2.000000, 67.97618, 65.43815, 1.681774, 5.974179, 11.44780, 1085.544, 11.01802, 0.1070659),
    ('Hydrogen', 25.00000, 10.00000, 76.49147, 139.7375, 0.2507236, 6.014937, 9.036118, 1402.974, 16.83978, 0.1223859),
    ('Hydrogen', 300.0000, 2.000000, 1.597616, 3966.638, 41.14488, 10.20195, 14.36382, 1335.417, 8.951365, 0.1890235),
    ('Hydrogen', 300.0000, 10.00000, 7.625452, 4005.232, 34.43994, 10.26705, 14.54791, 1404.418, 9.057605, 0.1956232),
    ('Helium', 20.00000, 2.000000, 47.45831, 100.0147, 7.304523, 3.130067, 5.985203, 295.2642, 4.313778, 0.03278500),
    ('Helium', 20.00000, 10.00000, 147.5009, 110.9975, 3.789185, 3.198504, 5.391364, 500.2066, 6.941911, 0.05886303),
    ('Helium', 300.0000, 2.000000, 3.179246, 1569.521, 21.78655, 3.120763, 5.193868, 1028.039, 19.99512, 0.1573514),
    ('Helium', 300.0000, 10.00000, 15.32776, 1595.431, 18.45137, 3.139809, 5.196326, 1062.906, 20.25486, 0.1622564),
    ('Water', 300.0000, 2.000000, 997.4077, 114.4018, 0.3925369, 4.123944, 4.175305, 1504.719, 853.5759, 0.6105619),
    ('Water', 300.0000, 10.00000, 1000.955, 121.7343, 0.3902902, 4.098396, 4.153625, 1518.163, 852.9921, 0.6149670),
    ('Water', 700.0000, 2.000000, 6.334623, 3307.371, 7.215145, 1.670957, 2.196515, 636.7091, 25.55293, 0.05968594),
    ('Water', 700.0000, 10.00000, 35.35487, 3177.360, 6.330518, 1.933786, 2.874149, 602.2046, 25.77311, 0.06999663),
)

# IAPWS R7-97(2012), Table 35: temperature [K], saturation pressure [MPa]
waterSaturation = ((300.0, 0.353658941e-2), (500.0, 0.263889776e1), (600.0, 0.123443146e2))

# Pioro and Mokry, 'Thermophysical Properties at Critical and Supercritical Pressures', InTech (2011),
# Table 2: pressure [MPa], pseudo-critical temperature of water [degC]
waterPseudocritical = ((23, 377.5), (24, 381.2), (25, 384.9), (26, 388.5), (27, 392.0), (28, 395.4), (29, 398.7), (30, 401.9),
                       (31, 405.0), (32, 408.1), (33, 411.0), (34, 413.9), (35, 416.7))

backends = fluidStates.installedBackends()

def _fluid(name: str, backend: str) -> str:

    return fluidStates.matchFluid(name, backend)

def _states(backend: str) -> list:

    '''Each WebBook state with the backend's own values at it.'''

    codes = ('D', 'H', 'S', 'Cv', 'Cp', 'W', 'VIS', 'TCX')
    scale = {'H': 1e3, 'S': 1e3, 'Cv': 1e3, 'Cp': 1e3, 'VIS': 1e-6}
    rows = []
    for fluid, temperature, pressure, *values in webBook:
        found = fluidStates.evaluateStates(_fluid(fluid, backend), 'TP', temperature, 1e6 * pressure, codes, backend).values
        rows.append((fluid, {code: value * scale.get(code, 1.0) for code, value in zip(codes, values)},
                     {code: float(found[code][0]) for code in codes}))

    return rows

#--------------------------------------------------------------------------------------------------------------------------#
# -- Against the references -- #
#--------------------------------------------------------------------------------------------------------------------------#

@pytest.mark.parametrize('backend', backends)
def testTheStatesAreTheWebBooks(backend):

    # REFPROP carries the WebBook's transport correlations; CoolProp has its own
    tolerance = {'VIS': 2.2e-2, 'TCX': 0.6e-2} if backend == 'CoolProp' else {}
    for fluid, reference, found in _states(backend):
        for code in ('D', 'Cv', 'Cp', 'W', 'VIS', 'TCX'):
            assert found[code] == pytest.approx(reference[code], rel = tolerance.get(code, 1e-5)), (fluid, code)

@pytest.mark.parametrize('backend', backends)
@pytest.mark.parametrize('code', ['H', 'S'])
def testEnthalpyAndEntropyDifferAsTheWebBooks(backend, code):

    # Each fluid's states against its first, since a backend may take either from a zero of its own
    first = {}
    for fluid, reference, found in _states(backend):
        start = first.setdefault(fluid, (reference[code], found[code]))
        largest = max(abs(reference[code]), abs(start[0]))
        assert found[code] - start[1] == pytest.approx(reference[code] - start[0], abs = 1e-5 * largest), fluid

@pytest.mark.parametrize('backend', backends)
def testWaterBoilsWhereIapwsHasIt(backend):

    water = _fluid('Water', backend)
    for temperature, pressure in waterSaturation:
        found = fluidStates.evaluateStates(water, 'TQ', temperature, 0.0, ('P',), backend).values['P'][0]
        assert found == pytest.approx(1e6 * pressure, rel = 1.2e-4)

@pytest.mark.parametrize('backend', backends)
def testThePseudocriticalLineIsThePublishedOne(backend):

    pressures = [1e6 * pressure for pressure, _ in waterPseudocritical]
    line = fluidStates.pseudocriticalLine(_fluid('Water', backend), backend, pressures)
    expected = [temperature + 273.15 for _, temperature in waterPseudocritical]

    # The table is printed to a tenth of a degree
    assert np.max(np.abs(line['T'] - expected)) < 0.05

#--------------------------------------------------------------------------------------------------------------------------#
# -- Where the values apply -- #
#--------------------------------------------------------------------------------------------------------------------------#

@pytest.mark.parametrize('backend', backends)
def testEveryBackendRefusesTheSameStates(backend):

    # Frozen at 1 bar, frozen under pressure, then four that exist, then past the equation's range
    states = fluidStates.evaluateStates(_fluid('Methane', backend), 'TP', [50.0, 100.0, 120.0, 150.0, 300.0, 300.0, 900.0, 5000.0],
                                        [1e5, 1e8, 1e6, 1e7, 1e5, 1e7, 1e6, 1e6], ('D', 'Cp'), backend)

    assert [fluidStates.PHASES[phase] for phase in states.phase] == ['', '', 'liquid', 'liquid', 'gas', 'supercritical', '', '']
    assert list(np.isfinite(states.values['D'])) == [phase != 0 for phase in states.phase]

@pytest.mark.parametrize('backend', backends)
def testAMixtureOfPhasesHasNoSpecificHeat(backend):

    states = fluidStates.evaluateStates(_fluid('Methane', backend), 'PQ', 1e6, [0.0, 0.5, 1.0], ('T', 'D', 'Q', 'Cp', 'W', 'VIS', 'TCX'), backend)

    assert all(fluidStates.PHASES[phase] == 'two-phase' for phase in states.phase)
    assert np.all(np.isfinite(states.values['D'])) and list(states.values['Q']) == pytest.approx([0.0, 0.5, 1.0])
    for code in ('Cp', 'W', 'VIS', 'TCX'):
        assert list(np.isfinite(states.values[code])) == [True, False, True], code

@pytest.mark.parametrize('backend', backends)
def testTheSaturationLineRunsThroughTheCriticalPoint(backend):

    fluid = _fluid('Oxygen', backend)
    limits = fluidStates.fluidLimits(fluid, backend)
    line = fluidStates.saturationLine(fluid, backend, codes = ('Cp',))
    peak = line['peak']

    assert line['T'][peak] == limits.criticalTemperature and line['P'][peak] == limits.criticalPressure
    assert np.argmax(line['T']) == peak and np.all(np.diff(line['D']) < 0.0)
    assert np.isnan(line['Cp'][peak]) and np.isfinite(line['Cp'][[0, -1]]).all()

@pytest.mark.parametrize('backend', backends)
def testAFluidsRangesHoldItsLandmarks(backend):

    marks = fluidStates.fluidLandmarks(_fluid('Hydrogen', backend), backend)
    for code in ('T', 'P', 'D', 'H', 'S'):
        low, high = marks['ranges'][code]
        assert low < marks['critical'][code] < high, code
    # Room temperature is on a cryogen's plot
    assert marks['ranges']['T'][1] >= 300.0

#--------------------------------------------------------------------------------------------------------------------------#
# -- Names, units and refusals -- #
#--------------------------------------------------------------------------------------------------------------------------#

@pytest.mark.parametrize('backend', backends)
@pytest.mark.parametrize('name', ['Hydrogen', 'Methane', 'Dodecane', 'CH4', 'O2', 'NITROUS'])
def testAConfigurationsCoolantIsFound(backend, name):

    found = fluidStates.matchFluid(name, backend)

    assert found in {fluid['name'] for fluid in fluidStates.availableFluids(backend)}
    assert fluidStates.fluidLimits(found, backend).criticalPressure > 1e5

def testAnUnknownFluidHasNoMatch():

    assert fluidStates.matchFluid('unobtainium') is None

def testEveryCommonFluidIsListed():

    for backend in backends:
        listed = [fluid['name'] for fluid in fluidStates.availableFluids(backend) if fluid['common']]
        assert listed == list(fluidStates.COMMONFLUIDS[backend]), backend

def testUnitsConvertBothWays():

    assert float(fluidStates.shownIn('T', 300.0, 'degC')) == pytest.approx(26.85)
    assert float(fluidStates.shownIn('P', 6894757.293168361, 'psi')) == pytest.approx(1000.0)
    assert float(fluidStates.shownIn('H', 2326.0, 'Btu/lbm')) == pytest.approx(1.0, rel = 1e-6)
    assert float(fluidStates.shownIn('Cp', 4186.8, 'Btu/(lbm R)')) == pytest.approx(1.0, rel = 1e-6)
    for code, row in fluidStates.unitTable().items():
        for entry in row['units']:
            shown = float(fluidStates.shownIn(code, 321.0, entry['unit']))
            assert entry['scale'] * shown + entry['offset'] == pytest.approx(321.0), (code, entry['unit'])

@pytest.mark.parametrize('pair, codes, reason', [('TH', ('D',), 'does not fix a state'), ('TP', ('COLOR',), 'not a fluid quantity')])
def testARequestItCannotAnswerSaysWhy(pair, codes, reason):

    with pytest.raises(InvalidInputError, match = reason):
        fluidStates.evaluateStates(fluidStates.matchFluid('Water'), pair, 300.0, 1e5, codes)

@pytest.mark.parametrize('backend', backends)
def testAnUnknownFluidIsRefusedByName(backend):

    with pytest.raises(InvalidInputError, match = 'NOPE'):
        fluidStates.fluidLimits('NOPE', backend)
