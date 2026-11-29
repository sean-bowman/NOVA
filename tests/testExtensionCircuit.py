'''

Tests for the extension's own coolant circuit in extensionCircuit.py.

Author: Sean Bowman

'''

import copy

import numpy as np
import pytest

from NOVA.channelGeometry import ChannelGeometryInputs
from NOVA.channelSizing import solveChannelRadii
from NOVA.errors import InvalidInputError
from NOVA.extensionCircuit import _sizingState, extensionCircuitSpan

CIRCUIT = dict(regenTruncationType = 'er', regenTruncationValue = 3.0, makeRadiativeExtension = True,
               makeInletVolute = False, makeOutletVolute = False, filmCooling = False,
               extensionCircuit = True, extensionCircuitEndAreaRatio = 12.0, extensionCoolant = 'Hydrogen',
               extensionCoolantMassFlow = 0.5, extensionCoolantInitialTemperature = 40.0,
               extensionCoolantInitialPressure = 8.0e6, extensionChannelCount = 90,
               extensionCircuitDirection = 'coflow', extensionCircuitOutlet = 'film',
               extensionFilmSlots = [{'areaRatio': 12.0, 'slotHeight': 0.012,
                                      'source': 'extensionCircuitOutlet'}])

@pytest.fixture(scope = 'module')
def dumpCooled(tmp_path_factory):

    from testDefectGuards import runConfiguration

    return runConfiguration(tmp_path_factory.mktemp('extensionCircuit'), **CIRCUIT)

class TestADumpCooledExtension:

    def testTheCircuitIsTheChamberMarchOnTheExtensionsStations(self, dumpCooled, tmp_path):

        from NOVA.regenThermal import RegenThermalContext

        solution = dumpCooled.extensionCircuitSolution
        state = dumpCooled.extensionCircuitState()
        # The circuit was solved before its own outlet film was laid, and with no chamber film the
        # extension it saw was driven by the recovery temperature; the drive kept on the nozzle
        # includes the outlet film, so it is set aside here
        state.extensionFilmDrivingTemperature = None
        geometry = ChannelGeometryInputs(numCrossSections = len(solution.stations),
                                         numCSPointsChannel = int(dumpCooled.numCSPointsChannel),
                                         nChannel = 90, channelType = 'circle',
                                         hotWallThickness = dumpCooled.hotWallThickness,
                                         infillThickness = dumpCooled.infillThickness)
        thermal = RegenThermalContext(material = dumpCooled.material, dataFolder = str(tmp_path),
                                      plotsEnabled = 'off', export = 'off')
        standalone = solveChannelRadii(_sizingState(state, solution.stations, 'coflow'), geometry, thermal)

        assert np.array_equal(standalone.channelThermalResults['temperature'],
                              solution.sizing.channelThermalResults['temperature'])

    def testTheCircuitSpansTheJointToItsFarEnd(self, dumpCooled):

        solution = dumpCooled.extensionCircuitSolution
        assert solution.stations[0] == 0
        assert solution.outletAreaRatio == pytest.approx(12.0, rel = 0.05)

    def testTheFilmStartsAtTheCircuitsOutlet(self, dumpCooled):

        solution = dumpCooled.extensionCircuitSolution
        layer = [layer for layer in dumpCooled.extensionFilmSolution.layers
                 if layer.source == 'extensionCircuitOutlet'][0]
        assert layer.coolantTemperature == solution.outletTemperature
        assert layer.massFlow == solution.massFlow

    def testTheShellStartsWhereTheCircuitEnds(self, dumpCooled):

        solution = dumpCooled.extensionCircuitSolution
        assert len(dumpCooled.extensionWallTemperature) == len(dumpCooled.xExtension) - solution.stations[-1]
        assert dumpCooled.frictionDragForce is not None

    def testTheDumpedCoolantIsADrawBesideTheChamber(self, dumpCooled):

        performance = dumpCooled.performance
        assert sum(performance.extraMassFlows.values()) == pytest.approx(0.5, rel = 1e-12)
        assert performance.engineTotalMassFlow == pytest.approx(dumpCooled.engineMassFlow + 0.5, rel = 1e-12)

class TestTheCircuitRefusals:

    def testAFarEndOffTheExtensionIsRefused(self):

        r = np.linspace(0.087, 0.32, 40)
        with pytest.raises(InvalidInputError):
            extensionCircuitSpan(np.linspace(0.0, 1.0, 40), r, 0.05, 80.0)

    def testAReturnedCircuitTheFeedCannotSupplyIsRefused(self, tmp_path):

        from testDefectGuards import runConfiguration

        with pytest.raises(InvalidInputError, match = 'carries no more'):
            runConfiguration(tmp_path, **{**CIRCUIT, 'extensionCircuitOutlet': 'return',
                                          'extensionCoolantMassFlow': 1.0, 'extensionFilmSlots': []})

@pytest.mark.parametrize('family', ['rectangular', 'helical'])
def testACircularCircuitIsCircularWhateverTheChamberJacketsSection(dumpCooled, tmp_path, family):

    '''

    An extension circuit left on its default section is built of circular channels. A chamber
    jacket of another section family, with that family's own settings, leaves it the circuit a
    circular chamber jacket gives, station for station.

    '''

    from NOVA.extensionCircuit import solveExtensionCircuit
    from NOVA.regenThermal import RegenThermalContext

    thermal = RegenThermalContext(material = dumpCooled.material, dataFolder = str(tmp_path),
                                  plotsEnabled = 'off', export = 'off')
    state = dumpCooled.extensionCircuitState()
    circular = solveExtensionCircuit(state, thermal)

    chamber = copy.deepcopy(state.channelSizingSolution)
    chamber.channelType = family
    # The settings only a rectangle or a helix reads; the depth limit binds every family, a
    # circle's as well, so the extension circuit shares it and it is left alone here
    chamber.channelHelixAngle, chamber.channelAspectRatio = 45.0, 1.0
    chamber.minChannelWidth, chamber.channelCornerRadius, chamber.maxChannelAspectRatio = 0.5e-3, 0.2e-3, 4.0
    state.channelSizingSolution = chamber
    other = solveExtensionCircuit(state, thermal)

    for key in ('temperature', 'pressure', 'wallTemperature'):
        assert np.array_equal(other.sizing.channelThermalResults[key], circular.sizing.channelThermalResults[key])
    assert np.array_equal(other.sizing.channelRadius, circular.sizing.channelRadius)
    assert other.sizing.channelType == 'circle'
    assert other.sizing.channelWidth is None and other.sizing.channelRibThickness is None

# Each family's own settings on the extension circuit, set apart from the chamber jacket's
FAMILYSETTINGS = {
    'rectangular': {'extensionMinChannelWidth': 0.6e-3, 'extensionChannelCornerRadius': 0.2e-3,
                    'extensionMaxChannelAspectRatio': 4.0},
    'helical':     {'extensionChannelHelixAngle': 30.0, 'extensionChannelAspectRatio': 1.5,
                    'extensionMinChannelWidth': 0.6e-3, 'extensionChannelCornerRadius': 0.2e-3},
}

class TestTheCircuitsOwnSection:

    '''

    The extension circuit's channel section, `extensionChannelType`, with its family's settings.

    '''

    @staticmethod
    def thermal(dumpCooled, tmp_path):

        from NOVA.regenThermal import RegenThermalContext

        return RegenThermalContext(material = dumpCooled.material, dataFolder = str(tmp_path),
                                   plotsEnabled = 'off', export = 'off')

    @staticmethod
    def circuitState(dumpCooled, family, **settings):

        state = dumpCooled.extensionCircuitState()
        state.extensionChannelType = family
        for name, value in settings.items():
            setattr(state, name, value)
        return state

    @pytest.mark.parametrize('family', ['rectangular', 'helical'])
    def testEachSectionIsTheChamberMarchOfItsFamily(self, dumpCooled, tmp_path, family):

        '''

        A circuit of a section family is the chamber jacket's march of that family on the
        extension's stations: its settings reach the march under the chamber jacket's names, and
        its geometry is what the chamber jacket's own builder makes of them, station for station.

        '''

        from NOVA.extensionCircuit import EXTENSIONSECTIONSETTINGS, solveExtensionCircuit
        from NOVA.regenChannels import _geometryInputs

        thermal = self.thermal(dumpCooled, tmp_path)
        circuit = solveExtensionCircuit(self.circuitState(dumpCooled, family, **FAMILYSETTINGS[family]), thermal)

        # The circular circuit's sizing state on the same stations, given the family and its
        # settings under the chamber jacket's names, with the chamber jacket's geometry builder
        reference = _sizingState(dumpCooled.extensionCircuitState(), circuit.stations, 'coflow')
        reference.channelType = family
        for name, value in FAMILYSETTINGS[family].items():
            setattr(reference, EXTENSIONSECTIONSETTINGS[name], value)
        reference.numCSPointsChannel = int(dumpCooled.numCSPointsChannel)
        standalone = solveChannelRadii(reference, _geometryInputs(reference), thermal)

        for key in ('temperature', 'pressure', 'wallTemperature'):
            assert np.array_equal(circuit.sizing.channelThermalResults[key],
                                  standalone.channelThermalResults[key]), key
        assert np.array_equal(circuit.sizing.channelRadius, standalone.channelRadius)
        assert np.array_equal(circuit.sizing.channelWidth, standalone.channelWidth)
        assert circuit.sizing.channelType == family

    def testTheSectionMovesTheCircuit(self, dumpCooled, tmp_path):

        '''Each family is a different circuit on the same extension, not the circle relabelled.'''

        from NOVA.extensionCircuit import solveExtensionCircuit

        thermal = self.thermal(dumpCooled, tmp_path)
        outlets = {family: solveExtensionCircuit(self.circuitState(dumpCooled, family, **FAMILYSETTINGS.get(family, {})),
                                                 thermal).outletPressure
                   for family in ('circle', 'rectangular', 'helical')}

        assert len(set(outlets.values())) == 3, outlets

    def testAnUnsetSettingIsTheChamberJacketsOwn(self, dumpCooled, tmp_path):

        '''

        A helical circuit with its settings left blank is the one given the chamber jacket's
        settings outright, because a blank setting takes the chamber jacket's.

        '''

        from NOVA.extensionCircuit import EXTENSIONSECTIONSETTINGS, solveExtensionCircuit

        thermal = self.thermal(dumpCooled, tmp_path)
        settings = FAMILYSETTINGS['helical']
        explicit = solveExtensionCircuit(self.circuitState(dumpCooled, 'helical', **settings), thermal)

        inherited = self.circuitState(dumpCooled, 'helical')
        chamber = copy.deepcopy(inherited.channelSizingSolution)
        for name, value in settings.items():
            setattr(chamber, EXTENSIONSECTIONSETTINGS[name], value)
        inherited.channelSizingSolution = chamber
        inherited = solveExtensionCircuit(inherited, thermal)

        assert np.array_equal(inherited.sizing.channelThermalResults['pressure'],
                              explicit.sizing.channelThermalResults['pressure'])
        assert np.array_equal(inherited.sizing.channelRadius, explicit.sizing.channelRadius)

    @pytest.mark.parametrize('family, settings, parameter', [
        ('helical', {}, 'extensionChannelHelixAngle'),
        ('helical', {'extensionChannelHelixAngle': 88.0}, 'extensionChannelHelixAngle'),
        ('rectangular', {'extensionMinChannelWidth': 0.2e-3}, 'extensionMinChannelWidth'),
        ('square', {}, 'extensionChannelType'),
    ])
    def testASectionItCannotBuildIsRefused(self, dumpCooled, family, settings, parameter):

        '''

        A helix with no angle on the circuit or the chamber jacket, a setting outside its range,
        or a family the solve does not build.

        '''

        from NOVA.extensionCircuit import extensionSection

        with pytest.raises(InvalidInputError) as refusal:
            extensionSection(self.circuitState(dumpCooled, family, **settings))
        assert refusal.value.context['parameterName'] == parameter

    def testATwoPassCircuitIsCircular(self, dumpCooled):

        '''The two passes alternate around the circumference, which only circles are laid out to do.'''

        from NOVA.extensionCircuit import extensionSection

        state = self.circuitState(dumpCooled, 'rectangular', extensionCircuitPasses = 2)
        with pytest.raises(InvalidInputError, match = 'alternate circular channels'):
            extensionSection(state)
        state.extensionChannelType = 'circle'
        assert extensionSection(state).extensionChannelType == 'circle'

@pytest.mark.parametrize('passes', [1, 2])
def testTheExtensionCircuitDrawsEachPassUnderItsOwnName(dumpCooled, tmp_path, monkeypatch, passes):

    '''

    Each pass of the extension circuit is drawn once, under the extension circuit's own figure
    names, so the chamber jacket's heat transfer figure is never written over.

    '''

    from NOVA import channelSizing
    from NOVA.extensionCircuit import solveExtensionCircuit
    from NOVA.regenThermal import RegenThermalContext

    drawn = []
    monkeypatch.setattr(channelSizing, 'drawRegenHeatTransfer', lambda context, **kwargs: drawn.append(kwargs))
    thermal = RegenThermalContext(material = dumpCooled.material, dataFolder = str(tmp_path),
                                  plotsEnabled = 'on', export = 'on')
    state = dumpCooled.extensionCircuitState()
    state.extensionCircuitPasses = passes
    solution = solveExtensionCircuit(state, thermal)

    if passes == 1:
        assert [(figure['fileName'], figure['results'] is solution.sizing.channelThermalResults) for figure in drawn] == [
            ('extensionHeatTransferModelOutput.html', True)]
        assert drawn[0]['titleFlare'].endswith('extension circuit')
    else:
        assert [(figure['fileName'], figure['titleFlare'].split(', ')[-1]) for figure in drawn] == [
            ('extensionHeatTransferModelOutputDownPass.html', 'extension circuit down pass'),
            ('extensionHeatTransferModelOutput.html', 'extension circuit up pass')]
        assert drawn[1]['results'] is solution.circuit.up.results
