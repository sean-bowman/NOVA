# -- Hot Wall Life Tests -- #

'''

The hot wall's life under repeated firings (`NOVA.wallLife`) against its source's worked examples and
program output (NASA CR-165585, Appendices A and C) and against the cylinders NASA cycled to failure (NASA
TM X-73665), both by `validation/hotWallLife`; the fatigue curves behind it; and what the run makes of it.

Author: Sean Bowman

'''

import copy
import json
import math
import os
import sys
import warnings

import numpy as np
import pytest

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(repositoryRoot, 'src'))
sys.path.insert(0, os.path.join(repositoryRoot, 'validation', 'hotWallLife'))

import cylinders
from NOVA import Nozzle, structuralMargins, wallLife
from NOVA.materials import fatigueLife, fatigueSource
from novaGui.analysis import resultRows

wall = dict(width = 1.7e-3, rib = 1.3e-3, wall = 0.9e-3, pressure = 3.8e6, temperatureRange = 430.0, drop = 110.0,
            yieldStrength = 150e6, modulus = 120e9, expansion = 17e-6, hardening = 0.2, fatigue = lambda strain: 1e-2 / strain**2)

class TestTheMethod:

    def testTheWorkedExamplesComeBack(self):

        for name, row in cylinders.workedExamples().items():
            # The source leaves the first 88 cycles out of NARloy-Z's fatigue sum, 7 percent of its life
            limit = 7.5 if name == 'NARloy-Z, cycles to crack' else 1.0 if 'program' not in name else 0.05
            assert abs(row['error_percent']) < limit, name

    def testTheRecordedResultsAreTodays(self):

        with open(os.path.join(repositoryRoot, 'validation', 'hotWallLife', 'results', 'cylinders.json'), encoding = 'utf-8') as handle:
            recorded = json.load(handle)['cylinders']
        for row, kept in zip(cylinders.cylinderLives(), recorded, strict = True):
            assert (row['serial'], row['mode'], row['boundMode']) == (kept['serial'], kept['mode'], kept['boundMode'])
            assert row['cycles'] == pytest.approx(kept['cycles'], rel = 1e-9)

    def testTheStandardsFactorsCoverEveryCylinder(self):

        rows = cylinders.cylinderLives()
        assert len(rows) == 17
        assert max(row['designOverMeasured'] for row in rows) < 0.3
        assert max(row['boundOverMeasured'] for row in rows) == pytest.approx(1.37, abs = 0.01)
        # The jacket held at the coolant's inlet temperature is a bound on the range the cylinders saw
        assert all(row['boundRange_K'] > row['range_K'] for row in rows)

    @pytest.mark.parametrize('change', [{'pressure': 6e6}, {'width': 2.5e-3}, {'temperatureRange': 600.0}, {'wall': 0.7e-3},
                                        {'yieldStrength': 100e6}, {'strainFactor': 1.15}])
    def testAHarderLifeIsAShorterOne(self, change):

        assert wallLife.ligamentLife(**{**wall, **change}).cycles < wallLife.ligamentLife(**wall).cycles

    def testTheBulgeIsTheFlatArcWhereThePressureIsSmall(self):

        # With no moment to speak of the section bends to R = H / 2e, a sagitta of l^2 / 16 R
        bulge = wallLife.cycleBulge(2e-3, 1e-3, 1.0, 100e6, 0.01)
        assert bulge == pytest.approx((2e-3)**2 / (16.0 * 0.5e-3 / 0.02), rel = 1e-3)

    def testAPressureTheWallCannotHoldLeavesNoLife(self):

        life = wallLife.ligamentLife(**{**wall, 'pressure': 400e6})
        assert (life.cycles, life.mode) == (0.0, 'pressure')

    def testAWallThatNeverYieldsDoesNotRatchetOnItsRange(self):

        membrane, _ = wallLife.cycleStrain(50.0, 10.0, 200e6, 120e9, 17e-6)
        assert membrane == 0.0

    def testNoPressureLeavesFatigueAtTheFreeStrain(self):

        # Held both ways, a metal that keeps its volume strains 2 a dT
        life = wallLife.ligamentLife(**{**wall, 'pressure': 0.0, 'width': 1e-6})
        assert life.mode == 'fatigue'
        assert life.strain == pytest.approx(2.0 * 17e-6 * 430.0, rel = 1e-3)
        assert life.cycles == pytest.approx(1e-2 / life.strain**2, rel = 1e-2)

class TestTheFlatLigament:

    def testASharpChannelKeepsItsWidth(self):

        width, profile = wallLife.flatLigament(4e-3, 0.0, 1e-3)
        assert width == pytest.approx(4e-3, rel = 1e-3) and np.all(profile == 1.0)

    def testADeepCircleGivesTwoRootsOfItsRadiusAndWall(self):

        width, profile = wallLife.flatLigament(2.0, 1.0, 1e-4)
        assert width == pytest.approx(2.0 * math.sqrt(1e-4), rel = 0.05)
        assert profile[0] == 1.0 and profile[-1] == pytest.approx(1.5, abs = 0.05)

    def testACircleStrainsMoreAtItsThinMiddle(self):

        flat = wallLife.thinnestStrain(0.01, 0.01, np.full(len(wallLife.places), 1e-3), 0.2)
        _, profile = wallLife.flatLigament(6e-3, 3e-3, 1e-3)
        assert flat == pytest.approx(0.02, rel = 1e-9)
        assert 1.2 * flat < wallLife.thinnestStrain(0.01, 0.01, 1e-3 * profile, 0.2) < 2.0 * flat

class TestTheFatigueCurves:

    def testAPointComesBack(self):

        assert fatigueLife('GRCop-42', 0.02, 473.15, 473.15) == pytest.approx(644, rel = 1e-9)
        assert fatigueLife('OFHC Copper', 0.0228, 293.15, 800.0) == pytest.approx(100, rel = 1e-9)

    def testACycleTakesTheShortestLifeInIt(self):

        assert fatigueLife('GRCop-42', 0.02, 78.0, 1100.0) == pytest.approx(161, rel = 1e-9)
        # 400 degC is weaker at 2 percent than 500, and lies inside the cycle
        assert fatigueLife('GRCop-42', 0.02, 293.15, 773.15) == pytest.approx(235, rel = 1e-9)

    def testAStrainPastTheTestsRunsOnAndOneUnderThemIsHeld(self):

        assert fatigueLife('GRCop-42', 0.04, 873.15, 873.15) == pytest.approx(243 / (840 / 243), rel = 1e-9)
        assert fatigueLife('GRCop-42', 0.001, 873.15, 873.15) == pytest.approx(2280, rel = 1e-9)

    def testAnAlloyWithNoCurveSaysSo(self):

        assert fatigueLife('Inconel 718', 0.01, 300.0, 800.0) is None and fatigueSource('Inconel 718') is None
        for material in ('GRCop-42', 'OFHC Copper', 'NARloy-Z'):
            assert '(' in fatigueSource(material)

class TestOnTheEngine:

    @pytest.fixture(scope = 'class')
    def engine(self):

        nozzle = Nozzle()
        with open(os.path.join(repositoryRoot, 'src', 'NOVA', 'assets', 'NOVANozzle.json'), encoding = 'utf-8') as handle:
            config = json.load(handle)
        config.update(plotsEnabled = False, export = False, fusedPart = 'off', makePlume = False, makeInletVolute = False,
                      makeOutletVolute = False)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            nozzle.generateNozzle(configPath = config)
        return nozzle

    def testTheShippedWallsLifeIsReportedWithoutAMargin(self, engine):

        life = engine.hotWallLife
        assert life.mode == 'thinning' and life.cycles == pytest.approx(8.3, abs = 0.2)
        assert life.designCycles == pytest.approx(life.cycles / 4.0, rel = 1e-6)
        assert life.cycles == life.stationCycles.min() and life.place == life.axial[life.stationCycles.argmin()]
        assert not [margin for margin in engine.structuralMargins if margin.model == 'wallLife']
        rows = {row[0]: row[1] for row in dict(resultRows(engine)[1])["Cooling"]}
        assert rows['Firings to failure, hot wall'].startswith('8')

    def testAskingForFiringsAddsAMargin(self, engine):

        nozzle = copy.copy(engine)
        nozzle.firingCycles = 1.0
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            nozzle.checkHotWallLife()
        margin, = [margin for margin in nozzle.structuralMargins if margin.model == 'wallLife']
        assert margin.quantity == 'cycles' and margin.value == pytest.approx(nozzle.hotWallLife.designCycles - 1.0, rel = 1e-9)
        nozzle.firingCycles = 50.0
        with pytest.warns(UserWarning, match = 'under the 50 asked for'):
            nozzle.checkHotWallLife()
        assert len([margin for margin in nozzle.structuralMargins if margin.model == 'wallLife']) == 1

    def testAnAlloyWithNoCurveGetsNoLife(self, engine, capsys):

        nozzle = copy.copy(engine)
        nozzle.material, nozzle.firingCycles = 'Inconel 718', 10.0
        with pytest.warns(UserWarning, match = 'no fatigue curve on record'):
            nozzle.checkHotWallLife()
        assert nozzle.hotWallLife is None and 'no fatigue curve on record' in capsys.readouterr().out

    def testTheWallIsReadAtTheHotterPass(self, engine):

        circuit = engine.coolantCircuitSolution
        loads = structuralMargins.ringLoads(engine)
        up = np.asarray(engine.channelThermalResults['metalWallTemperature'], dtype = float)
        down = np.asarray(circuit.down.results['metalWallTemperature'], dtype = float)
        assert np.all(loads['hotWallTemperature'] >= up)
        assert np.all(loads['hotWallTemperature'][circuit.down.stations] >= down)
        raised = copy.copy(engine)
        raised.coolantCircuitSolution = copy.copy(circuit)
        raised.coolantCircuitSolution.down = copy.copy(circuit.down)
        raised.coolantCircuitSolution.down.state = copy.copy(circuit.down.state)
        raised.coolantCircuitSolution.down.state.channelThermalResults = {**circuit.down.results, 'metalWallTemperature': down + 500.0}
        hotter = structuralMargins.ringLoads(raised)['hotWallTemperature']
        assert hotter[circuit.down.stations] == pytest.approx(down + 500.0)

    @pytest.mark.parametrize('value', [0.0, -5.0])
    def testFiringsUnderOneAreRefused(self, value):

        with open(os.path.join(repositoryRoot, 'src', 'NOVA', 'assets', 'NOVANozzle.json'), encoding = 'utf-8') as handle:
            config = {**json.load(handle), 'firingCycles': value}
        with pytest.raises(Exception, match = 'firingCycles'):
            Nozzle().setInputs(inputsPath = config)
