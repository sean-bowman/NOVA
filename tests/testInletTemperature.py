'''

Propellant inlet temperatures in the CEA interface.

A CEA card fixes its propellant at one temperature. `ceaInterface._resolveInletCard` takes a
propellant at another one by registering a copy of the card whose enthalpy is moved by the
property backend's enthalpy difference between the card's state and the inlet state.

Validation:
    Gas cards: in the ideal-gas limit the shift reproduces the enthalpy CEA itself takes from its
    thermo.lib (the NASA Glenn polynomials, McBride, Zehe and Gordon, NASA/TP-2002-211556) to
    within 0.18 percent and 17 J/mol, for O2, H2, CH4 and N2O from 200 to 600 K.
    Liquid cards: each card's enthalpy, less its gas's at 298.15 K, matches REFPROP's saturated
    liquid at the card's temperature: LOX 0.24, LH2 as para-hydrogen 0.97, CH4 1.9 and ethanol
    0.63 percent. Normal hydrogen misses by 13.7 percent, which is why LH2 maps to para-hydrogen.
    The propane card misses by 4.7 percent; that offset is the card's own and the shift does not
    change it.

Author: Sean Bowman

'''

import json
import os
import warnings

import pytest

import NOVA.ceaInterface as ci
from NOVA.ceaInterface import CEA
from NOVA.fluidProperties import fluidProps

def cardEnthalpy(name: str, kind: str) -> float:

    '''A registered card's enthalpy [J/mol].'''

    cards = ci.fuelCards if kind == 'fuel' else ci.oxCards
    unit, value = ci.ENTHALPYKEYWORD.findall(ci._cardText(cards[name]))[0]
    return float(value) * ci.JOULESPERMOLE[unit.lower()]

def registerOnce(name: str, card: str, kind: str) -> None:

    '''

    Register a reference card unless it already is.

    rocketcea empties its run cache when a name is registered again, and every solver object
    `ceaInterface` has cached then fails its next solve, so a name is registered once per process.

    '''

    cards = ci.fuelCards if kind == 'fuel' else ci.oxCards
    if name not in cards:
        (ci.add_new_fuel if kind == 'fuel' else ci.add_new_oxidizer)(name, card)

def libraryEnthalpy(species: str, temperature: float, kind: str) -> float:

    '''

    The enthalpy CEA takes from thermo.lib for a gas at a temperature [J/mol].

    A card that names a thermo.lib species and gives no enthalpy takes it from the polynomials, and
    CEA's output lists it beside the reactant.

    '''

    name = f'{species}LIB{temperature:.2f}'
    if kind == 'fuel':
        registerOnce(name, f'fuel {species}  wt%=100.  t(k)={temperature}', 'fuel')
        fuel, oxidizer, role = name, 'GOX', 'FUEL'
    else:
        registerOnce(name, f'oxid {species}  wt%=100.  t(k)={temperature}', 'oxidizer')
        fuel, oxidizer, role = 'GH2', name, 'OXIDANT'
    with ci._CEAOBJLOCK:
        text = ci.CEA_Obj(oxName = oxidizer, fuelName = fuel).get_full_cea_output(
            Pc = 30.0, MR = 3.0, eps = 2.0, short_output = 1, output = 'siunits')
    line = [line for line in text.splitlines() if line.strip().startswith(role)][0]

    return float(line.split()[-2])

def solve(fuel: str, oxidizer: str, ratio: float, pressure: float, **temperatures) -> CEA:

    '''One CEA case to an area ratio of 10.'''

    return CEA(fuelName = fuel, oxidizerName = oxidizer, chamberPressure = pressure,
               OFRatio = ratio, expansionRatio = 10.0, **temperatures)

class TestValidation:

    '''The shifted cards against references the shift does not use.'''

    @pytest.mark.parametrize('canonicalName, species, kind, temperature', [
        ('GOX', 'O2', 'oxidizer', 200.0), ('GOX', 'O2', 'oxidizer', 400.0),
        ('GOX', 'O2', 'oxidizer', 600.0), ('GH2', 'H2', 'fuel', 200.0),
        ('GH2', 'H2', 'fuel', 400.0), ('GH2', 'H2', 'fuel', 600.0),
        ('GCH4', 'CH4', 'fuel', 200.0), ('GCH4', 'CH4', 'fuel', 400.0),
        ('GCH4', 'CH4', 'fuel', 600.0), ('N2O', 'N2O', 'oxidizer', 250.0),
        ('N2O', 'N2O', 'oxidizer', 400.0), ('N2O', 'N2O', 'oxidizer', 600.0)])
    def testAGasShiftMatchesTheNasaPolynomials(self, canonicalName, species, kind, temperature):

        # At the ideal-gas pressure the shift is the ideal gas's enthalpy change, which thermo.lib
        # carries independently of REFPROP. The cards' heats of formation differ from thermo.lib's
        # by up to 0.4 kJ/mol, so shifts from 298.15 K are compared, not the enthalpies themselves.
        pressure = ci.IDEALGASPRESSURE
        derived = ci._resolveInletCard(canonicalName, temperature, pressure, kind)
        anchor = ci._resolveInletCard(canonicalName, 298.15, pressure, kind)
        novaShift = cardEnthalpy(derived, kind) - cardEnthalpy(anchor, kind)
        libraryShift = libraryEnthalpy(species, temperature, kind) - libraryEnthalpy(species, 298.15, kind)

        assert abs(novaShift - libraryShift) < 25.0                     # [J/mol]
        assert abs(novaShift - libraryShift) < 2.5e-3 * abs(libraryShift)

    @pytest.mark.parametrize('canonicalName, fluid, species, kind', [
        ('LOX', 'OXYGEN', 'O2', 'oxidizer'), ('LH2', 'PARAHYD', 'H2', 'fuel'),
        ('CH4', 'METHANE', 'CH4', 'fuel'), ('C2H5OH', 'ETHANOL', 'C2H5OH', 'fuel')])
    def testALiquidCardDescribesTheSaturatedLiquid(self, canonicalName, fluid, species, kind):

        # The shift is measured from the liquid at the card's temperature, so the card has to be
        # that liquid. Against the gas at 298.15 K the difference is the latent heat plus the gas's
        # sensible heat, and a card in another state would miss it by the latent heat.
        cards = ci.fuelCards if kind == 'fuel' else ci.oxCards
        cardTemperature = ci._cardTemperature(cards[canonicalName])
        card = cardEnthalpy(canonicalName, kind) - libraryEnthalpy(species, 298.15, 'fuel')
        molarMass = fluidProps(fluid, 'TP', 'M', 300.0, 1.0e5)
        reference = molarMass * (fluidProps(fluid, 'TQ', 'H', cardTemperature, 0.0)
                                 - fluidProps(fluid, 'TP', 'H', 298.15, ci.IDEALGASPRESSURE))

        assert abs(card - reference) < 0.025 * abs(reference)

    def testNormalHydrogenWouldMissTheHydrogenCard(self):

        # The LH2 card holds para-hydrogen, which stored liquid hydrogen is. Normal hydrogen's
        # liquid misses it by the ortho-para conversion enthalpy, about 1.1 kJ/mol.
        card = cardEnthalpy('LH2', 'fuel') - libraryEnthalpy('H2', 298.15, 'fuel')
        molarMass = fluidProps('HYDROGEN', 'TP', 'M', 300.0, 1.0e5)
        normal = molarMass * (fluidProps('HYDROGEN', 'TQ', 'H', 20.27, 0.0)
                              - fluidProps('HYDROGEN', 'TP', 'H', 298.15, ci.IDEALGASPRESSURE))

        assert abs(card - normal) > 0.1 * abs(normal)

class TestTheShiftedCard:

    '''What a shifted card holds and when one is made.'''

    def testACardInJoulesReproducesTheBuiltInCard(self):

        # The LOX card's h,cal=-3102 rewritten as joules: CEA reads h,j per mole and the
        # thermochemical calorie is 4.184 J, or the two solves would differ.
        registerOnce('LOXJOULES', 'oxid O2(L)  O 2\n h,j=%.4f  t(k)=90.18  wt%%=100.'
                     % (-3102.0 * 4.184), 'oxidizer')
        builtIn = solve('LH2', 'LOX', 6.0, 7.0e6).ceaResults
        joules = solve('LH2', 'LOXJOULES', 6.0, 7.0e6).ceaResults

        for key in ('characteristicVelocity', 'combustionChamberTemperature'):
            assert joules[key] == pytest.approx(builtIn[key], rel = 1.0e-12)

    def testALiquidShiftIsTheBackendDifferenceAtChamberPressure(self):

        derived = ci._resolveInletCard('LOX', 100.0, 7.0e6, 'oxidizer')
        molarMass = fluidProps('OXYGEN', 'TP', 'M', 300.0, 1.0e5)
        shift = molarMass * (fluidProps('OXYGEN', 'TP', 'H', 100.0, 7.0e6)
                             - fluidProps('OXYGEN', 'TP', 'H', 90.18, 7.0e6))

        assert derived == 'LOX_T100.000_P7000000'
        assert cardEnthalpy(derived, 'oxidizer') == pytest.approx(-3102.0 * 4.184 + shift, abs = 1.0e-3)
        assert ci._cardTemperature(ci.oxCards[derived]) == 100.0

    def testAGasShiftRunsFromTheIdealGas(self):

        # N2O at 280 K is a liquid at 5 MPa, so the shift carries its latent heat
        derived = ci._resolveInletCard('N2O', 280.0, 5.0e6, 'oxidizer')
        molarMass = fluidProps('N2O', 'TP', 'M', 300.0, 1.0e5)
        shift = molarMass * (fluidProps('N2O', 'TP', 'H', 280.0, 5.0e6)
                             - fluidProps('N2O', 'TP', 'H', 298.15, ci.IDEALGASPRESSURE))

        assert cardEnthalpy(derived, 'oxidizer') == pytest.approx(19467.0 * 4.184 + shift, abs = 1.0e-3)
        assert shift < -7000.0                                          # [J/mol]

    @pytest.mark.parametrize('canonicalName, kind, temperature', [
        ('LOX', 'oxidizer', 90.17), ('LOX', 'oxidizer', 90.6), ('LH2', 'fuel', 20.27),
        ('CH4', 'fuel', 111.7), ('LOX', 'oxidizer', None), ('LOX', 'oxidizer', float('nan'))])
    def testALiquidCardNearItsOwnTemperatureIsUnchanged(self, canonicalName, kind, temperature):

        assert ci._resolveInletCard(canonicalName, temperature, 7.0e6, kind) == canonicalName

    def testAGasCardFollowsEveryTemperature(self):

        # A gas card is the ideal gas, so at its own temperature the inlet still differs from it by
        # the departure at chamber pressure, and c* runs on smoothly through the card's temperature
        derived = ci._resolveInletCard('N2O', 298.15, 3.0e6, 'oxidizer')
        nearby = [solve('HTPB', 'N2O', 7.0, 3.0e6, oxidizerInitialTemperature = temperature)
                  .ceaResults['characteristicVelocity'] for temperature in (297.15, 298.15, 299.15)]

        assert derived == 'N2O_T298.150_P3000000'
        assert abs(nearby[1] - 0.5 * (nearby[0] + nearby[2])) < 1.0e-4 * nearby[1]

class TestPerformance:

    '''The inlet temperatures move the combustion the way their enthalpy does.'''

    def testWarmerPropellantsRaiseCStar(self):

        base = solve('LH2', 'LOX', 6.0, 7.0e6).ceaResults['characteristicVelocity']
        warmOxidizer = solve('LH2', 'LOX', 6.0, 7.0e6, oxidizerInitialTemperature = 110.0)
        warmFuel = solve('LH2', 'LOX', 6.0, 7.0e6, fuelInitialTemperature = 25.0)

        assert warmOxidizer.ceaResults['characteristicVelocity'] > base
        assert warmFuel.ceaResults['characteristicVelocity'] > base
        assert warmFuel.fuelCanonical == 'LH2_T25.000_P7000000'

    def testLiquidNitrousOxideBurnsCoolerThanItsVapor(self):

        # At 5 MPa N2O is a liquid at 280 K and a vapor at 300 K
        liquid = solve('HTPB', 'N2O', 7.0, 5.0e6, oxidizerInitialTemperature = 280.0).ceaResults
        vapor = solve('HTPB', 'N2O', 7.0, 5.0e6, oxidizerInitialTemperature = 300.0).ceaResults

        assert liquid['combustionChamberTemperature'] < vapor['combustionChamberTemperature'] - 20.0

class TestCardsThatCannotFollow:

    '''A card that cannot take the temperature says so and runs unchanged.'''

    def testAPropellantWithoutAnEquationOfStateWarns(self):

        with pytest.warns(UserWarning, match = 'RP_1 has no equation of state'):
            case = solve('RP-1', 'LOX', 2.6, 7.0e6, fuelInitialTemperature = 20.27)
        assert case.fuelCanonical == 'RP_1'

        with warnings.catch_warnings():
            warnings.simplefilter('error')
            assert solve('RP-1', 'LOX', 2.6, 7.0e6, fuelInitialTemperature = 298.15).fuelCanonical == 'RP_1'

    def testAStateTheBackendCannotEvaluateWarns(self):

        # Methane is a solid at liquid hydrogen temperature
        with pytest.warns(UserWarning, match = 'METHANE has no state at 20.27 K'):
            case = solve('LCH4', 'LOX', 3.4, 7.0e6, fuelInitialTemperature = 20.27)
        assert case.fuelCanonical == 'CH4'

class TestTheNozzlePassesBoth:

    '''A configuration's inlet temperatures reach the nozzle's CEA solve.'''

    def testTheConfiguredFuelTemperatureReachesCea(self):

        import matplotlib
        matplotlib.use('Agg', force = True)
        from NOVA.config import setInputs
        from NOVA.Nozzle import Nozzle

        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        with open(os.path.join(root, 'src', 'NOVA', 'assets', 'NOVANozzle.json'),
                  encoding = 'utf-8') as handle:
            config = json.load(handle)
        config.update({'fuelInitialTemperature': 25.0, 'oxidizerInitialTemperature': 100.0,
                       'plotsEnabled': False, 'export': False})

        nozzle = Nozzle()
        setInputs(nozzle, config)

        assert nozzle.ceaOutput.fuelCanonical.startswith('LH2_T25.000_P')
        assert nozzle.ceaOutput.oxidizerCanonical.startswith('LOX_T100.000_P')
        assert nozzle.regenStationState().fuelInitialTemperature == 25.0
