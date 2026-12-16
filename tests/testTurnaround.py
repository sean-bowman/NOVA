'''

Tests for the return bends of a two-pass jacket in turnaround.py.

The loss is held to Idelchik's Diagram 6-1 factor by factor, the sizing to its closed forms, and the
swept bend, on a cylindrical wall where its centerline is an exact half circle, to the circle, the
bore and the end sections it is built to.

Author: Sean Bowman

'''

import numpy as np
import pytest

from NOVA.errors import InvalidInputError
from NOVA.regenThermal import swameeJainFriction
from NOVA.turnaround import (returnBendLossCoefficient, returnBendSweep, sizeReturnBend, truncateAt,
                             wallCut)

BEND = dict(channelMassFlow = 0.05, density = 40.0, viscosity = 2.0e-5, downBoreRadius = 0.004,
            upBoreRadius = 0.0042, pitch = 0.0095, pressure = 1.0e7, yieldStrength = 2.0e8,
            surfaceRoughness = 3.5e-5)

class TestTheLossCoefficient:

    def testItIsTheDiagramsFactorsAtTheShippedRadius(self):

        # A1 = 0.7 + 0.35 * 180 / 90 = 1.4, B1 = 0.21 (rho/D)^-2.5 below 1, C1 = 1, Re past 3e5
        expected = 1.4 * 0.21 * 0.54**-2.5 + 0.02 * np.pi * 0.54
        assert returnBendLossCoefficient(0.54, 1.0e6, 0.02) == pytest.approx(expected, rel = 1e-14)

    def testAWideBendTakesTheOtherRadiusFactor(self):

        expected = 1.4 * 0.21 * 1.5**-0.5 + 0.02 * np.pi * 1.5
        assert returnBendLossCoefficient(1.5, 1.0e6, 0.02) == pytest.approx(expected, rel = 1e-14)

    @pytest.mark.parametrize('relativeRadius, factor', [(0.52, 1.0 + 4400.0 / 1.0e5),
                                                        (0.6, 5.45 * 1.0e5**-0.131),
                                                        (1.5, 11.5 * 1.0e5**-0.19)])
    def testTheLocalLossRisesBelowReynolds3e5(self, relativeRadius, factor):

        local = returnBendLossCoefficient(relativeRadius, 1.0e6, 0.0)
        assert returnBendLossCoefficient(relativeRadius, 1.0e5, 0.0) == pytest.approx(factor * local, rel = 1e-14)

    def testTheCorrectionIsNotReadBelow4e4(self):

        assert returnBendLossCoefficient(0.6, 1.0e4, 0.0) == returnBendLossCoefficient(0.6, 4.0e4, 0.0)

    def testAShorterTurnTakesItsOwnAngleFactor(self):

        assert returnBendLossCoefficient(1.5, 1.0e6, 0.0, turnAngle = 90.0) == pytest.approx(0.21 * 1.5**-0.5)
        assert returnBendLossCoefficient(1.5, 1.0e6, 0.0, turnAngle = 45.0) == pytest.approx(
            0.9 * np.sin(np.pi / 4) * 0.21 * 1.5**-0.5)

    @pytest.mark.parametrize('relativeRadius', [0.45, 3.5])
    def testARadiusOffTheDiagramIsRefused(self, relativeRadius):

        with pytest.raises(InvalidInputError, match = 'diagram'):
            returnBendLossCoefficient(relativeRadius, 1.0e6, 0.02)

class TestTheSizing:

    def testTheLossIsItsClosedForm(self):

        bend = sizeReturnBend(**BEND)
        bore = 0.5 * (BEND['downBoreRadius'] + BEND['upBoreRadius'])
        velocity = BEND['channelMassFlow'] / (BEND['density'] * np.pi * bore**2)
        reynolds = BEND['density'] * velocity * 2.0 * bore / BEND['viscosity']
        friction = swameeJainFriction(reynolds, BEND['surfaceRoughness'] / (2.0 * bore))
        coefficient = returnBendLossCoefficient(BEND['pitch'] / (4.0 * bore), reynolds, friction)

        assert bend.velocity == pytest.approx(velocity, rel = 1e-14)
        assert bend.bendRadius == pytest.approx(0.5 * BEND['pitch'], rel = 1e-14)
        assert bend.relativeRadius == pytest.approx(BEND['pitch'] / (4.0 * bore), rel = 1e-14)
        assert bend.pressureDrop == pytest.approx(coefficient * 0.5 * BEND['density'] * velocity**2, rel = 1e-14)

    def testTheEndWallCarriesTheClampedPlateStress(self):

        bend = sizeReturnBend(**BEND)
        bore = bend.boreRadius
        stress = 3.0 * BEND['pressure'] * bore**2 / (4.0 * bend.endWallThickness**2)

        assert stress == pytest.approx(BEND['yieldStrength'] / 1.5, rel = 1e-12)
        assert sizeReturnBend(**BEND, minWallThickness = 0.01).endWallThickness == 0.01

    def testTheChannelsEndTheBendsCrownAndItsWallShortOfTheAftFace(self):

        bend = sizeReturnBend(**BEND)
        assert bend.reach == pytest.approx(bend.bendRadius + bend.boreRadius + bend.endWallThickness, rel = 1e-14)

    def testARoughnessLeftUnsetIsASmoothBore(self):

        assert sizeReturnBend(**{**BEND, 'surfaceRoughness': float('nan')}).frictionFactor == pytest.approx(
            sizeReturnBend(**{**BEND, 'surfaceRoughness': 0.0}).frictionFactor, rel = 1e-14)

    def testChannelsThatLeaveNoLandAreRefused(self):

        with pytest.raises(InvalidInputError, match = 'no land'):
            sizeReturnBend(**{**BEND, 'pitch': 0.0084})

    @pytest.mark.parametrize('name, value', [('density', 0.0), ('pitch', -1.0), ('viscosity', float('nan'))])
    def testAnUnsizableBendIsRefused(self, name, value):

        with pytest.raises(InvalidInputError):
            sizeReturnBend(**{**BEND, name: value})

class TestTheCut:

    def testItLiesTheReachShortOfTheEndAlongTheLine(self):

        x, r = np.linspace(0.0, 0.3, 31), np.linspace(0.1, 0.2, 31)
        cut = wallCut(x, r, 0.05)
        end = truncateAt(np.column_stack([x, r]), cut)[-1]
        assert np.hypot(x[-1] - end[0], r[-1] - end[1]) == pytest.approx(0.05, rel = 1e-12)

    def testACutOnAStationEndsThere(self):

        x, r = np.linspace(0.0, 0.3, 31), np.full(31, 0.1)
        cut = wallCut(x, r, 0.05)
        assert len(truncateAt(x, cut)) == 26 and truncateAt(x, cut)[-1] == pytest.approx(0.25, rel = 1e-12)

    def testAReachLongerThanTheLineIsRefused(self):

        with pytest.raises(InvalidInputError, match = 'short of the aft face'):
            wallCut(np.linspace(0.0, 0.1, 11), np.full(11, 0.1), 0.2)

class TestTheSweep:

    '''A bend on a cylindrical wall, where the surface the centerlines run on is a cylinder.'''

    wallRadius, hotWall, slot = 0.1, 0.001, 2.0 * np.pi / 60
    upRadius, downRadius = 0.0042, 0.004

    def section(self, axial, radius, angle, phase, sense, count = 33):

        '''A circle square to the axis at a centerline angle, its points evenly round from a phase.'''

        centerline = self.wallRadius + self.hotWall + radius
        center = np.array([axial, centerline * np.cos(angle), centerline * np.sin(angle)])
        normal = np.array([0.0, np.cos(angle), np.sin(angle)])
        binormal = np.cross([1.0, 0.0, 0.0], normal)
        psi = sense * np.linspace(0.0, 2.0 * np.pi, count) + phase
        return center + radius * (np.cos(psi)[:, None] * normal + np.sin(psi)[:, None] * binormal)

    def sweep(self, numSweep = 41, downSense = 1.0):

        x, r = np.linspace(0.0, 0.2, 41), np.full(41, self.wallRadius)
        cut = wallCut(x, r, 0.02)
        up = self.section(0.18, self.upRadius, 0.0, 0.3, 1.0)
        down = self.section(0.18, self.downRadius, self.slot, 1.1, downSense)
        grid = np.stack(returnBendSweep(x, r, cut, self.hotWall, 0.0, self.slot, up, down, numSweep), axis = -1)
        return grid, up, down

    def testItsEndsAreTheChannelsLastSections(self):

        grid, up, down = self.sweep()
        assert np.array_equal(grid[:, 0], up)
        # Swept aft as the up channel is, the down channel's section winds the other way round the
        # bend's tangent, which runs forward there, so the bend reads it in reverse
        assert np.array_equal(grid[:, -1], down[::-1])
        grid, _, down = self.sweep(downSense = -1.0)
        assert np.array_equal(grid[:, -1], down)

    def testEverySectionIsACircleOfTheBore(self):

        grid, _, _ = self.sweep()
        phi = np.linspace(0.0, np.pi, grid.shape[1])
        for i in range(1, grid.shape[1] - 1):
            center = grid[:-1, i].mean(axis = 0)
            radius = self.upRadius + (self.downRadius - self.upRadius) * phi[i] / np.pi
            assert np.linalg.norm(grid[:, i] - center, axis = 1) == pytest.approx(np.full(grid.shape[0], radius), rel = 1e-12)

    def testItsCenterlineIsAHalfCircleOfHalfThePitch(self):

        grid, _, _ = self.sweep()
        centers = grid[:-1].mean(axis = 0)
        offset = self.hotWall + 0.5 * (self.upRadius + self.downRadius)
        centerline = self.wallRadius + offset
        rho = 0.5 * centerline * self.slot
        # Unrolled on the cylinder: along the axis, and round it at the centerline radius
        axial = centers[:, 0] - 0.18
        around = np.arctan2(centers[:, 2], centers[:, 1]) * centerline - rho
        assert np.hypot(axial, around) == pytest.approx(np.full(len(axial), rho), rel = 2e-3)
        assert np.max(axial) == pytest.approx(rho, rel = 2e-3)

    def testEachSectionIsSquareToTheCenterline(self):

        grid, _, _ = self.sweep()
        centers = grid[:-1].mean(axis = 0)
        tangent = np.gradient(centers, axis = 0)
        tangent /= np.linalg.norm(tangent, axis = 1)[:, None]
        for i in range(2, grid.shape[1] - 2):
            spokes = grid[:-1, i] - centers[i]
            assert np.max(np.abs(spokes @ tangent[i])) < 1e-3 * self.upRadius
