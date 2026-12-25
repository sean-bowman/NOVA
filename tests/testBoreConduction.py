
# -- Round Channel Wall Conduction Tests -- #

'''

The wall behind a round channel (`NOVA.boreConduction`): the table's solution against closed forms, the table against the
solution, the station against the finite elements of validation/pitchSection, and what the station solve and the thermal
sizing make of it.

Author: Sean Bowman

'''

import json
import math
import os
import sys

import numpy as np
import pytest

from NOVA import channelSizing
from NOVA.boreConduction import boreWall, shapes
from NOVA.channelGeometry import ChannelGeometryInputs
from NOVA.channelSizing import solveChannelRadii
from NOVA.errors import ThermalConstraintError
from NOVA.materials import ConductivityCurve
from NOVA.regenThermal import RegenThermalContext, solveStationWallTemperature
from testFlowDirection import STATIONS, barrelState, solveBarrel

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(repositoryRoot, 'validation', 'boreConduction'))

import cell                                                         # noqa: E402

class TestTheSolution:

    def testARowOfLineSinksComesBack(self):

        # A bore is not a line: the difference falls with the square of its size over the pitch
        worst = []
        for ratio in (9.0, 19.0):
            found = cell.solve(ratio, ratio, 1e4, 0.0, along = 200, across = 40, behind = 4.0*(1.0 + ratio))
            exact = cell.exact(ratio, ratio)
            worst.append(max(abs((found[name] - found['boreMean'])/exact[name] - 1.0) for name in exact))
        assert worst[0] < 0.01 and worst[1] < 0.003
        assert worst[0] > 3.0*worst[1]

    @pytest.mark.parametrize('wall, web', [(0.2, 0.1), (5.0, 5.0)])
    def testFreelyConductingMetalLeavesTheFilmAlone(self, wall, web):

        found = cell.solve(wall, web, 1e-5, 0.0)
        for name in ('middle', 'mean', 'web', 'bore'):
            assert found[name]*math.pi*1e-5 == pytest.approx(1.0, rel = 1e-3), name

    @pytest.mark.parametrize('gas', [0.0, 3.0])
    def testMetalFarOverTheBoresCarriesTheHeatStraightIn(self, gas):

        deep, shallow = [cell.solve(wall, 1.0, 1.0, gas)['mean'] for wall in (10.0, 5.0)]
        assert deep - shallow == pytest.approx(5.0/2.0, rel = 1e-3)

class TestTheTable:

    @pytest.mark.parametrize('place', [(0.24, 0.11, 0.5, 0.15), (0.12, 0.06, 0.3, 0.1), (0.9, 0.5, 2.0, 1.0), (0.07, 3.0, 0.02, 0.05),
                                       (4.0, 0.03, 40.0, 10.0)])
    def testItReadsAsTheSolution(self, place):

        direct = cell.solve(*place)
        assert shapes(*place) == pytest.approx([direct[name] for name in cell.quantities], rel = 6e-3)

    def testItIsReadExactlyAtItsPoints(self):

        place = (cell.wallRatios[4], cell.webRatios[3], cell.coolants[7], cell.gases[2])
        direct = cell.solve(*place)
        assert shapes(*place) == pytest.approx([direct[name] for name in cell.quantities], rel = 1e-5)

    @pytest.mark.parametrize('place', [(0.02, 0.1, 0.5, 0.15), (20.0, 1.0, 1.0, 0.1), (0.2, 0.01, 0.5, 0.15), (0.2, 0.1, 5e-4, 0.05),
                                       (0.2, 0.1, 200.0, 0.1), (0.2, 0.1, 0.5, 0.005), (1.0, 1.0, 1.0, 60.0)])
    def testItRunsOnTwiceAsFarPastEachEnd(self, place):

        direct = cell.solve(*place)
        assert shapes(*place) == pytest.approx([direct[name] for name in cell.quantities], rel = 0.05)

    def testTheRecordedChecksHold(self):

        with open(os.path.join(repositoryRoot, 'validation', 'boreConduction', 'results', 'boreConduction.json'), encoding = 'utf-8') as file:
            recorded = json.load(file)
        assert max(recorded['between']['worst'].values()) < 0.01
        assert max(recorded['gridHalved'].values()) < 0.01
        assert recorded['filmAlone'] == pytest.approx([1.0, 1.0], rel = 1e-3)

class TestTheEngineSections:

    def testTheFiniteElementsAgree(self):

        rows = cell.jacketSections()
        assert len(rows) == 29
        for name in ('hottest', 'mean', 'bore'):
            assert all(abs(row[name][1] - row[name][0]) < 4.0 for row in rows), name

class TestTheWall:

    wall = dict(boreRadius = 0.004, wallThickness = 0.001, wallRadius = 0.09, pitch = 0.0095, coolantCoefficient = 36e3, gasCoefficient = 11e3,
                conductivity = 300.0)

    def testAStripIsTheTable(self):

        # Far from the axis the wedge is a strip
        far = boreWall(**{**self.wall, 'wallRadius': 1e4})
        middle, mean, over, bore = shapes(0.25, 0.0095/0.008 - 1.0, 36e3*0.004/300.0, 11e3*0.004/300.0)
        assert [far.hottest, far.mean, far.coolantSide] == pytest.approx([max(middle, over)/600.0, mean/600.0, bore/600.0], rel = 1e-5)

    def testTheFacesStandInOrder(self):

        found = boreWall(**self.wall)
        assert 0.0 < found.coolantSide < found.mean < found.hottest
        assert not found.overWeb

    def testAPoorConductorIsHottestOverTheWeb(self):

        assert boreWall(**{**self.wall, 'pitch': 0.014, 'conductivity': 20.0}).overWeb

    def testASmallBoreInAGoodConductorIsFedAllTheWayRound(self):

        # The film over the whole outline is the least resistance there is; half the outline is twice it
        small = boreWall(boreRadius = 5e-4, wallThickness = 1e-3, wallRadius = 0.05, pitch = 0.002, coolantCoefficient = 2e4,
                         gasCoefficient = 1e3, conductivity = 390.0)
        round_ = 1.0/(2.0*math.pi*5e-4*2e4)
        assert round_ < small.coolantSide < 1.1*round_

    def testTouchingChannelsHaveAnAnswer(self):

        assert boreWall(**{**self.wall, 'pitch': 0.007}).hottest > 0.0

class TestTheStation:

    radius, wallRadius, length, thickness = 0.0011, 0.05, 0.006, 0.001

    def station(self, bores = 1.0, **overrides):

        '''A throat station behind a round channel, or behind the bores that share its sector.'''

        arguments = dict(
            drivingTemperature = 3400.0, gasStaticTemperature = 3300.0, gasMachNumber = 1.0, gasGamma = 1.2, gasConstant = 378.0,
            gasMolecularWeight = 22.0, coolantTemperature = 120.0, coolantThermalConductivity = 0.12, coolantNusseltNumber = 350.0,
            coolantSpecificHeat = 14000.0, coolantMassFlow = 0.05, hydraulicDiameter = 2.0*self.radius,
            coolantWettedArea = bores*math.pi*self.radius*self.length, hotWallArea = bores*0.0028*self.length,
            hotWallThickness = self.thickness, wallRadius = self.wallRadius, pathLength = self.length,
            conductivityCurve = ConductivityCurve([300.0, 900.0], [330.0, 300.0]), chamberPressure = 5.0e6, characteristicVelocity = 1800.0,
            throatDiameter = 0.1, throatRadiusOfCurvature = 0.075, throatArea = math.pi*0.05**2, localArea = math.pi*0.05**2,
            boreRadius = self.radius, prescribedGasCoefficient = 2.0e4)
        arguments.update(overrides)

        return solveStationWallTemperature(**arguments)

    def testTheGasWorksAgainstTheMeanFace(self):

        found = self.station()
        assert found.converged
        assert found.heatTransfer == pytest.approx(2.0e4*0.0028*self.length*(3400.0 - found.meanWallTemperature), rel = 1e-9)
        assert 120.0 < found.coldWallTemperature < found.meanWallTemperature < found.hotWallTemperature < 3400.0

    def testTheWallsOwnResistanceIsBetweenItsHottestPoints(self):

        found = self.station()
        assert found.hotWallTemperature - found.coldWallTemperature == pytest.approx(found.heatTransfer*found.conductiveResistance, rel = 1e-9)

    def testRadiationWorksAgainstTheMeanFaceToo(self):

        found = self.station(wallEmissivity = 0.85, gasEmissivity = 0.25)
        assert found.radiativeHeatTransfer == pytest.approx(
            found.radiationCoefficient*0.0028*self.length*(3300.0 - found.meanWallTemperature), rel = 1e-9)

    def testTwoBoresTakeTwiceTheHeatAtOneBoresTemperatures(self):

        # Past a channel split the two circles stand apart, each with its own share of the sector
        one, two = self.station(), self.station(bores = 2.0)
        assert two.heatTransfer == pytest.approx(2.0*one.heatTransfer, rel = 1e-9)
        assert two.hotWallTemperature == pytest.approx(one.hotWallTemperature, abs = 1e-6)

    def testACoatingLeavesTheMetalCooler(self):

        bare, coated = self.station(), self.station(coatingThickness = 1.0e-4, coatingConductivity = 1.5)
        assert coated.coatingInterfaceTemperature < bare.hotWallTemperature < coated.hotWallTemperature
        assert coated.heatTransfer < bare.heatTransfer

    def testASectionWithoutABoreHasOneTemperatureOnItsFace(self):

        found = self.station(boreRadius = 0.0)
        assert found.meanWallTemperature == found.hotWallTemperature
        assert not found.hottestOverWeb

class TestTheSizing:

    def testAPoorConductorsWebIsNamed(self):

        # Inconel over 40 round channels: a small channel leaves metal the bores cannot cool, a large one cools too little
        state = barrelState('counterflow', channelSizingMode = 'thermal', maxWallTemperature = 900.0, material = 'Inconel 718', nChannel = 40)
        geometry = ChannelGeometryInputs(numCrossSections = STATIONS, numCSPointsChannel = 24, nChannel = 40, channelType = 'circle',
                                         hotWallThickness = 1.0e-3, infillThickness = 1.0e-3)
        with pytest.raises(ThermalConstraintError, match = 'metal between two channels.*spends all of the coolant'):
            solveChannelRadii(state, geometry, RegenThermalContext(material = 'Inconel 718'))

    def testTheCopperWallIsHeldAtItsLimit(self):

        state = solveBarrel('counterflow', channelSizingMode = 'thermal', maxWallTemperature = 500.0)
        assert np.asarray(state.channelWallTemperature).max() == pytest.approx(500.0, abs = 1.0)
        results = state.channelThermalResults
        film = np.asarray(results['exhaustConvectiveHeatTransferCoef'])*(np.asarray(results['drivingTemperature'])
                                                                       - np.asarray(results['meanWallTemperature']))
        assert np.asarray(results['heatFlux']) == pytest.approx(film, rel = 1e-3)

    def testALimitInsideAJumpTakesTheSizeThatHoldsIt(self, monkeypatch):

        # A wall that is 30 K hotter over any bore wider than 5 mm, with the limit in the middle of the step
        solve = channelSizing.solveRegenHeatTransfer

        def stepped(context, given):

            found, plots = solve(context, given)
            step = 30.0 if float(np.atleast_1d(given['hydraulicDiameter'])[0]) > 0.005 else 0.0
            wall = np.atleast_1d(400.0 + step + 1e3*given['hydraulicDiameter'])
            return {**found, 'metalWallTemperature': wall}, plots

        monkeypatch.setattr(channelSizing, 'solveRegenHeatTransfer', stepped)
        state = solveBarrel('counterflow', channelSizingMode = 'thermal', maxWallTemperature = 420.0)
        assert 2.0*np.asarray(state.channelRadius) == pytest.approx(np.full(STATIONS, 0.005), rel = 1e-3)
