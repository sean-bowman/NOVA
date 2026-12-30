'''

Tests for the inlet manifold of a one-and-a-half-pass jacket and the shroud round each flare's
climb, in nozzleVolutes.py.

The layout, the port and the end wall are held to closed forms on a cone and a cylinder. The built
manifold and shrouds are held to what they are for: the scroll runs at the velocity asked, stands
off the shell with its wall overlapping it, and opens onto every down channel through a port that
starts inside the channel and ends inside the bore; each shroud starts on the jacket's end face,
keeps outside the gas wall, and closes the channel's climb in to a hot wall past its end; the
climb it follows is swept on stations of its own.

Author: Sean Bowman

'''

import numpy as np
import pytest

from matplotlib.path import Path

from NOVA.errors import InvalidInputError
from NOVA.fluidProperties import fluidProps
from NOVA.nozzleVolutes import (manifoldCollarOutline, manifoldEndWall, manifoldPortLayout, outlineSurface, portOverBore,
                                portTube, unfolded)
from NOVA.regenChannels import interfaceStations, interfacedStationFractions

class TestThePortLayout:

    '''A down family on a cone of half angle atan(0.5), 2 mm channels, 1 mm hot wall, 2 mm shell.'''

    x = np.linspace(0.0, 0.1, 21)
    r = 0.1 + 0.5 * x
    angle = np.arctan(0.5)
    along = np.array([np.cos(angle), np.sin(angle)])
    normal = np.array([-np.sin(angle), np.cos(angle)])

    def layout(self, lift = 5e-4):

        return manifoldPortLayout(self.x, self.r, np.full(21, 2e-3), np.full(21, 2e-3), 1e-3, 2e-3,
                                  lift = lift)

    def testThePortStartsOnTheDownCenterlineOneRadiusAftOfItsEnd(self):

        wall = np.array([0.0, 0.1]) + 2e-3 * self.along
        assert self.layout()['start'] == pytest.approx(wall + 3e-3 * self.normal, abs = 1e-15)

    def testTheBoreStandsTheLiftOffTheShellAlongTheNormal(self):

        wall = np.array([0.0, 0.1]) + 2e-3 * self.along
        # Hot wall, two channel radii and the shell, then the lift
        assert self.layout()['anchor'] == pytest.approx(wall + 7.5e-3 * self.normal, abs = 1e-15)

    def testThePortReachesItsOwnRadiusIntoTheBore(self):

        layout = self.layout()
        assert layout['portRadius'] == pytest.approx(portOverBore * 2e-3, rel = 1e-15)
        assert layout['end'] == pytest.approx(layout['anchor'] + layout['portRadius'] * self.normal, abs = 1e-15)

    def testTheScrollLeansSquareToTheWall(self):

        assert self.layout()['tilt'] == pytest.approx(-self.angle, rel = 1e-12)

class TestTheCollar(TestThePortLayout):

    '''The collar on the same cone, round ports of 1.9 mm radius with a 1 mm wall.'''

    wallThickness = 1e-3

    def corners(self, tongueRadius):

        outline = manifoldCollarOutline(self.layout(), tongueRadius, self.wallThickness)
        assert len(outline) == 4
        points = np.array([[piece[0][0], piece[1][0]] for piece in outline])
        assert np.array([[piece[0][1], piece[1][1]] for piece in outline]) == pytest.approx(np.roll(points, -1, axis = 0))
        return points

    def testItIsAWallWiderThanThePortsEachSide(self):

        points, layout = self.corners(4e-3), self.layout()
        across = (points - layout['start']) @ self.along
        assert np.sort(across) == pytest.approx(np.array([-1.0, -1.0, 1.0, 1.0]) * (layout['portRadius'] + self.wallThickness))

    def testItRunsFromTheChannelsToPastWhereThePortsMeetTheBore(self):

        # A bore of 4 mm rises 4 - sqrt(16 - 1.9^2) mm above its lowest point at a port's edge
        points, layout = self.corners(4e-3), self.layout()
        up = np.sort((points - layout['start']) @ self.normal)
        rise = 4e-3 - np.sqrt(4e-3**2 - layout['portRadius']**2)
        assert up[:2] == pytest.approx([0.0, 0.0], abs = 1e-15)
        assert up[2:] == pytest.approx(np.full(2, np.dot(layout['anchor'] - layout['start'], self.normal) + rise + 1e-4))

    @pytest.mark.parametrize('over', [1.1, 1.5, 3.0, 8.0])
    def testItsTopCornersStayInsideTheScrollsWall(self, over):

        # At the smallest section and every larger one, neither proud of the wall nor short of it
        layout = self.layout()
        tongue = over * layout['portRadius']
        points = self.corners(tongue)
        top = points[np.argsort((points - layout['start']) @ self.normal)[2:]]
        for radius in tongue * np.array([1.0, 1.5, 4.0]):
            center = layout['anchor'] + radius * self.normal
            assert np.all(np.linalg.norm(top - center, axis = 1) < radius + self.wallThickness)

class TestThePortTube:

    def testItIsARoundTubeBetweenItsEnds(self):

        angle = 0.3
        x, y, z = portTube([0.0, 0.1], [0.01, 0.12], 2e-3, angle, 33, 5)
        start = np.array([0.0, 0.1 * np.cos(angle), 0.1 * np.sin(angle)])
        end = np.array([0.01, 0.12 * np.cos(angle), 0.12 * np.sin(angle)])
        axis = (end - start) / np.linalg.norm(end - start)
        points = np.stack([x, y, z], axis = -1)
        for j in range(5):
            center = start + j / 4 * (end - start)
            spokes = points[:, j] - center
            assert np.linalg.norm(spokes, axis = 1) == pytest.approx(np.full(33, 2e-3), rel = 1e-12)
            assert np.max(np.abs(spokes @ axis)) < 1e-15

class TestTheEndWall:

    '''Up channels on a cylinder of 0.1 m, 4 mm forward of x = 0.08 and 2 mm aft of 0.1.'''

    x = np.linspace(0.0, 0.2, 201)
    r = np.full(201, 0.1)
    slot = 2.0 * np.pi / 120

    def upRadius(self, wide = 4e-3):

        return np.interp(self.x, [0.0, 0.08, 0.1, 0.2], [wide, wide, 2e-3, 2e-3])

    def testItRunsToWhereAnUpChannelFirstReachesTheDownLine(self):

        # On the cylinder the up channel reaches the down channel's band where its half width
        # passes the centerline arc to the down channel less the down channel's radius
        reach = (0.101 * self.slot - 2e-3) / (1.0 - self.slot)
        crossing = 0.08 + (4e-3 - reach) / 0.1
        wall = manifoldEndWall(self.x, self.r, self.upRadius(), 1e-3, self.slot, 0.12, 2e-3, self.x, self.r)
        assert wall == pytest.approx(0.12 - crossing, abs = 5e-5)

    def testAnUpChannelThatNeverReachesItLeavesTheWholeJacket(self):

        wall = manifoldEndWall(self.x, self.r, self.upRadius(wide = 2e-3), 1e-3, self.slot, 0.12, 2e-3,
                               self.x, self.r)
        assert wall == pytest.approx(0.12, rel = 1e-12)

# -- A one-and-a-half-pass jacket with its inlet manifold and outlet volute, built -- #

MANIFOLD = dict(regenTruncationType = 'er', regenTruncationValue = 10.0, makeRadiativeExtension = False,
                makeInletVolute = True, makeOutletVolute = True, filmCooling = False,
                numCrossSections = 30, nChannel = 48, coolantCircuit = 'oneAndHalfPass',
                coolantInletAreaRatio = 3.0, inletManifoldVelocity = 15.0)

@pytest.fixture(scope = 'module')
def manifold(tmp_path_factory):

    from testDefectGuards import runConfiguration

    return runConfiguration(tmp_path_factory.mktemp('manifold'), **MANIFOLD)

def meridional(x, y, z) -> tuple:

    return np.asarray(x, dtype = float), np.hypot(y, z)

class TestTheBuiltManifold:

    def testItsThroatRunsAtTheVelocityAsked(self, manifold):

        density = float(np.atleast_1d(fluidProps(manifold.coolant, 'TP', 'D', manifold.coolantInitialTemperature,
                                                 manifold.coolantInitialPressure))[0])
        # A ring is fed at its throat and runs half the flow each way round
        assert manifold.inletVoluteVelocity == pytest.approx(15.0, rel = 1e-12)
        assert manifold.inletVoluteThroatArea == pytest.approx(
            0.5 * manifold.coolantMassFlow / (density * 15.0), rel = 1e-12)

    def testItsTongueOpensOntoThePortItFeeds(self, manifold):

        port = 2.0 * portOverBore * float(np.asarray(manifold.coolantCircuitSolution.down.state.channelRadius)[0])
        assert manifold.inletVolute.interfaceHydraulicDiameter >= 1.1 * port * (1.0 - 1e-12)

    def testItsBoreStandsOffTheShellAndItsWallOverlapsIt(self, manifold):

        shellX, shellR = np.asarray(manifold.xNozzleShell), np.asarray(manifold.rNozzleShell)
        for body, sign in (('InletVolute', 1.0), ('InletVoluteShell', -1.0)):
            x, r = meridional(*(getattr(manifold, f'{c}{body}') for c in 'xyz'))
            near = (x > shellX.min()) & (x < shellX.max())
            gap = r[near] - np.interp(x[near], shellX, shellR)
            assert sign * gap.min() > 0.0, body

    def testThePortRunsFromTheDownChannelIntoTheBore(self, manifold):

        x, r = meridional(manifold.xInletPort, manifold.yInletPort, manifold.zInletPort)
        start = np.array([x[:-1, 0].mean(), r[:-1, 0].mean()])
        end = np.array([x[:-1, -1].mean(), r[:-1, -1].mean()])
        down = manifold.coolantCircuitSolution.down.state
        radius = float(np.asarray(down.channelRadius)[0])

        # It starts on the down channel's centerline, a channel radius aft of its forward end
        xDown, rDown = meridional(manifold.xChannelDown[:-1], manifold.yChannelDown[:-1], manifold.zChannelDown[:-1])
        centers = np.column_stack([xDown.mean(axis = 0), rDown.mean(axis = 0)])
        assert np.linalg.norm(start - centers[0]) == pytest.approx(radius, rel = 1e-2)

        # And it ends inside the scroll's bore by its own radius, at the section beside it
        xV, rV = meridional(manifold.xInletVolute, manifold.yInletVolute, manifold.zInletVolute)
        portAngle = np.arctan2(manifold.zInletPort[:-1, 0].mean(), manifold.yInletPort[:-1, 0].mean())
        angles = np.arctan2(manifold.zInletVolute[:, :-1].mean(axis = 1), manifold.yInletVolute[:, :-1].mean(axis = 1))
        section = int(np.argmin(np.abs(np.angle(np.exp(1j * (angles - portAngle))))))
        center = np.array([xV[section, :-1].mean(), rV[section, :-1].mean()])
        sectionRadius = np.hypot(xV[section, :-1] - center[0], rV[section, :-1] - center[1]).mean()
        assert sectionRadius - np.linalg.norm(end - center) == pytest.approx(portOverBore * radius, rel = 2e-2)

    def testTheCollarClosesThePortInBetweenTheShellAndTheBore(self, manifold):

        # Every point of the port's side past the shell and short of the bore lies in the collar
        loop = np.vstack([np.column_stack(piece)[:-1] for piece in manifold.inletCollarOutline])
        x, r = meridional(manifold.xInletPort, manifold.yInletPort, manifold.zInletPort)
        dense = np.linspace(0.0, 1.0, 200)[None, :]
        side = np.stack([x[:, :1] + dense * (x[:, -1:] - x[:, :1]), r[:, :1] + dense * (r[:, -1:] - r[:, :1])], axis = -1)
        xV, rV = meridional(manifold.xInletVolute, manifold.yInletVolute, manifold.zInletVolute)
        sizes = np.ptp(xV, axis = 1)
        small = int(np.argmin(sizes))
        center, radius = np.array([xV[small, :-1].mean(), rV[small, :-1].mean()]), 0.5 * sizes[small]
        shell = np.interp(side[..., 0], manifold.xNozzleShell, manifold.rNozzleShell)
        between = (side[..., 1] > shell) & (np.linalg.norm(side - center, axis = -1) > radius)
        assert np.any(between) and np.all(Path(loop).contains_points(side[between], radius = 1e-9))

    def testTheDownChannelsForwardEndIsClosed(self, manifold):

        assert manifold.inletManifoldEndWall >= manifold.minVoluteWallThickness

class TestTheManifoldRefusals:

    def testATwoPassJacketTakesNone(self, tmp_path):

        from testDefectGuards import runConfiguration

        with pytest.raises(InvalidInputError, match = 'no inlet manifold is built'):
            runConfiguration(tmp_path, **{**MANIFOLD, 'coolantCircuit': 'twoPass'})

    def testASquircleManifoldIsRefused(self, tmp_path):

        from testDefectGuards import runConfiguration

        with pytest.raises(InvalidInputError, match = 'circular section'):
            runConfiguration(tmp_path, **{**MANIFOLD, 'inletVoluteCrossSection': 'squarc'})

# -- The shroud round each flare's climb -- #

@pytest.fixture(scope = 'module')
def singlePass(tmp_path_factory):

    from testDefectGuards import runConfiguration

    return runConfiguration(tmp_path_factory.mktemp('shrouds'), makeRadiativeExtension = False)

def shrouds(manifold, singlePass):

    '''Each shroud built: the outlet's on both runs, the aft inlet's on the single pass.'''

    return [(manifold, 'outlet', 0), (singlePass, 'outlet', 0), (singlePass, 'inlet', -1)]

class TestTheShroud:

    def testThereIsOneForEachFlare(self, manifold, singlePass):

        assert manifold.inletShroudOutline is None
        for nozzle, side, _ in shrouds(manifold, singlePass):
            assert getattr(nozzle, f'{side}ShroudOutline') is not None

    def testItStartsOnTheJacketsEndFace(self, manifold, singlePass):

        for nozzle, side, end in shrouds(manifold, singlePass):
            face = getattr(nozzle, f'{side}ShroudOutline')[3]
            assert face[0] == pytest.approx([nozzle.xNozzleShell[end], nozzle.xRegenNozzleTrimmed[end]], abs = 0.0)
            assert face[1] == pytest.approx([nozzle.rNozzleShell[end], nozzle.rRegenNozzleTrimmed[end]], abs = 0.0)

    def testItKeepsOutsideTheGasWall(self, manifold, singlePass):

        for nozzle, side, _ in shrouds(manifold, singlePass):
            x, r = getattr(nozzle, f'{side}ShroudOutline')[0]
            order = np.argsort(nozzle.xNozzleWall)
            wallX, wallR = np.asarray(nozzle.xNozzleWall)[order], np.asarray(nozzle.rNozzleWall)[order]
            onWall = (x >= wallX[0]) & (x <= wallX[-1])
            # The jacket's own end point sits on the resampled wall, within microns of the wall's
            # polyline either way
            assert np.all(r[onWall] >= np.interp(x[onWall], wallX, wallR) - 2e-5)

    def climb(self, nozzle, side, end):

        '''The channel's points over a flare's climb, in the meridional plane, and the shroud's loop.'''

        outline = getattr(nozzle, f'{side}ShroudOutline')
        loop = np.vstack([np.column_stack(piece)[:-1] for piece in outline])
        count = nozzle.numOutletInterfaceCS if side == 'outlet' else nozzle.numInletInterfaceCS
        stations = np.arange(count) if end == 0 else np.arange(nozzle.xChannel.shape[1] - count, nozzle.xChannel.shape[1])
        x, r = meridional(nozzle.xChannel[:, stations], nozzle.yChannel[:, stations], nozzle.zChannel[:, stations])
        return np.column_stack([x.ravel(), r.ravel()]), loop, outline

    def testItClosesTheChannelsClimbIn(self, manifold, singlePass):

        for nozzle, side, end in shrouds(manifold, singlePass):
            points, loop, _ = self.climb(nozzle, side, end)
            assert np.all(Path(loop).contains_points(points)), side

    def testItEndsAHotWallPastTheChannelsEnd(self, manifold, singlePass):

        for nozzle, side, end in shrouds(manifold, singlePass):
            points, _, outline = self.climb(nozzle, side, end)
            capX, capR = outline[1]
            across = np.array([capX[1] - capX[0], capR[1] - capR[0]])
            facing = np.array([across[1], -across[0]]) / np.linalg.norm(across)
            behind = (points - [capX[0], capR[0]]) @ facing
            behind = behind if np.median(behind) < 0.0 else -behind
            # Every point of the climb lies behind the cap, the nearest a hot wall short of it, to
            # the fit between the stations the points are drawn from
            assert behind.max() <= -0.9 * nozzle.hotWallThickness, side

    def testItsClimbHasStationsOfItsOwn(self, manifold, singlePass):

        for nozzle, side, _ in shrouds(manifold, singlePass):
            count = nozzle.numOutletInterfaceCS if side == 'outlet' else nozzle.numInletInterfaceCS
            assert count >= min(interfaceStations, nozzle.numCrossSections // 4)

    def testItRevolvesIntoAClosedSurface(self, manifold):

        x, y, z = outlineSurface(manifold.outletShroudOutline, numAround = 40)
        assert np.allclose(np.column_stack([x[0], y[0], z[0]]), np.column_stack([x[-1], y[-1], z[-1]]))
        assert np.allclose(np.hypot(y, z)[:, 0], np.hypot(y, z)[:, 17])

class TestALineStoodOffATurn:

    '''

    A climb that runs straight off the jacket's face, turns through an angle on a 9 mm radius and runs straight again, and the
    line stood off its inner side. The face stands at zero along the first axis.

    '''

    radius, facing = 9.0, np.array([1.0, 0.0])

    def climb(self, straight: float, angle: float) -> tuple:

        turned = np.linspace(0.0, angle, 91)
        arc = np.column_stack([straight + self.radius * np.sin(turned), self.radius * (1.0 - np.cos(turned))])
        after = arc[-1] + np.linspace(0.0, 20.0, 41)[1:, None] * [np.cos(angle), np.sin(angle)]
        before = np.column_stack([np.linspace(0.0, straight, 30)[:-1], np.zeros(29)]) if straight else np.empty((0, 2))
        normals = np.column_stack([-np.sin(turned), np.cos(turned)])
        normals = np.vstack([np.tile(normals[0], (len(before), 1)), normals, np.tile(normals[-1], (len(after), 1))])
        return np.vstack([before, arc, after]), normals

    def testAThinnerShellLeavesTheLineAlone(self):

        points, normals = self.climb(5.0, 0.5 * np.pi)
        line = points + 6.0 * normals
        assert unfolded(line, self.facing) is line

    def testAThickerOneCutsTheLoopOffWhereTheLineCrosses(self):

        # 11 mm off a 9 mm turn that starts 5 mm out: the two straights meet 2 mm short of the turn
        points, normals = self.climb(5.0, 0.5 * np.pi)
        line = points + 11.0 * normals
        left = unfolded(line, self.facing)
        assert len(left) == len(line) and np.array_equal(left[[0, -1]], line[[0, -1]])
        assert np.min(np.linalg.norm(left - [3.0, 11.0], axis = 1)) < 0.2
        assert left[:, 0].max() < 3.0 + 1e-9 and left[:, 1].min() > 11.0 - 1e-9
        # No point is nearer the climb than the shell is thick, but for the corner between two points
        nearest = np.linalg.norm(left[:, None] - points[None], axis = 2).min(axis = 1)
        assert nearest.min() > 11.0 - 0.1 and np.linalg.norm(line[:, None] - points[None], axis = 2).min() < 9.5

    def testALoopThatStartsOnTheFaceRunsUpIt(self):

        points, normals = self.climb(0.0, 0.5 * np.pi)
        line = points + 12.0 * normals
        left = unfolded(line, self.facing)
        assert line[-1, 0] == pytest.approx(-3.0) and np.allclose(left[:, 0], 0.0, atol = 1e-12)
        assert left[0] == pytest.approx(line[0]) and left[-1, 1] == pytest.approx(line[-1, 1])
        assert np.all(np.diff(left[:, 1]) > 0.0)

    def testALeaningClimbLeavesTheFaceWhereItsLineCrossesIt(self):

        # The straight past the turn crosses the face (t - R)(sec(angle) - 1) up from where the line starts
        points, normals = self.climb(0.0, np.pi / 3.0)
        line = points + 12.0 * normals
        left = unfolded(line, self.facing)
        onFace = left[:, 0] < 1e-9
        assert left[onFace, 1].max() == pytest.approx(12.0 + 3.0, abs = 0.3) and left[:, 0].min() > -1e-9
        assert left[-1] == pytest.approx(line[-1])

class TestTheInterfacedStations:

    def testTheJacketKeepsItsStationsAndEachInterfaceGetsItsOwn(self):

        # A jacket spaced a little tighter forward of its throat than aft of it
        jacket = np.concatenate([np.linspace(0.02, 0.4, 25), np.linspace(0.4, 0.97, 36)[1:]])
        fractions, forward, aft = interfacedStationFractions(jacket)
        assert forward == interfaceStations and aft == interfaceStations
        assert np.array_equal(fractions[forward:len(fractions) - aft], jacket)
        assert fractions[0] == 0.0 and fractions[-1] == 1.0 and np.all(np.diff(fractions) > 0.0)

    def testALineWithoutInterfacesIsTheJacket(self):

        jacket = np.linspace(0.0, 1.0, 30)**1.2
        fractions, forward, aft = interfacedStationFractions(jacket)
        assert np.array_equal(fractions, jacket) and (forward, aft) == (0, 0)

    def testALongInterfaceIsSpacedAsTheJacketIs(self):

        # As long as the jacket's 29 steps, so it takes as many
        fractions, forward, aft = interfacedStationFractions(np.linspace(0.5, 1.0, 30))
        assert (forward, aft) == (29, 0)
        assert np.diff(fractions) == pytest.approx(np.full(58, 0.5 / 29), rel = 1e-12)

class TestTheJacketAsDrawn:

    '''

    The gas side and the channel floors as both kernels draw them, splines through the stations, against the throat the contour was
    sized to and the hot wall asked for.

    '''

    def testTheThroatIsAStationOfEveryLine(self, manifold, singlePass):

        for nozzle in (manifold, singlePass):
            for x, r in ((nozzle.xNozzleWall, nozzle.rNozzleWall), (nozzle.xRegenNozzle, nozzle.rRegenNozzle),
                         (nozzle.xRegenNozzleTrimmed, nozzle.rRegenNozzleTrimmed),
                         (nozzle.xRegenNozzleInterfaced, nozzle.rRegenNozzleInterfaced)):
                throat = int(np.argmin(r))
                assert x[throat] == 0.0 and r[throat] == pytest.approx(nozzle.nozzleScalingFactor, rel = 1e-14)

    def testTheChannelsRunThroughTheJacketsStations(self, manifold, singlePass):

        for nozzle in (manifold, singlePass):
            forward, aft = nozzle.numOutletInterfaceCS, nozzle.numInletInterfaceCS if nozzle is singlePass else 0
            onJacket = slice(forward, len(nozzle.xRegenNozzleInterfaced) - aft)
            assert np.array_equal(nozzle.xRegenNozzleInterfaced[onJacket], nozzle.xRegenNozzleTrimmed)
            assert np.array_equal(nozzle.rRegenNozzleInterfaced[onJacket], nozzle.rRegenNozzleTrimmed)
            assert len(nozzle.channelRadius) == len(nozzle.xRegenNozzleInterfaced) == len(nozzle.wrapAngles)

    def testTheThroatIsDrawnAtItsArea(self, singlePass):

        from NOVA.fusedPart import drawnPieces, jacketSection

        # The throat is a station, and a spline through stations wider apart than the 19 mm arc
        # past it dips a little below one of them just forward of it
        _, radius = drawnPieces(jacketSection(singlePass)[0], 1e-4)[0]
        assert 0.99 < (float(np.min(radius)) / (1e3 * singlePass.nozzleScalingFactor))**2 <= 1.0

    def testTheHotWallIsDrawnAtItsThickness(self, singlePass):

        from scipy.spatial import cKDTree
        from NOVA.fusedPart import drawnGrid, drawnPieces, jacketSection, pitchPassages

        # The gas side, close enough together to measure to its points
        axial, radius = drawnPieces(jacketSection(singlePass)[0], 1e-4)[0]
        along = np.insert(np.cumsum(np.hypot(np.diff(axial), np.diff(radius))), 0, 0.0)
        fine = np.arange(0.0, along[-1], 0.02)
        gasSide = np.column_stack([np.interp(fine, along, axial), np.interp(fine, along, radius)])

        channel = next(body for body in pitchPassages(singlePass) if body.name == 'channel')
        points = drawnGrid(channel, chord = 1e-3)
        x, r = points[..., 0], np.hypot(points[..., 1], points[..., 2])
        # Each section's nearest point to the gas side
        gap = cKDTree(gasSide).query(np.column_stack([x.ravel(), r.ravel()]))[0].reshape(x.shape).min(axis = 0)
        at = x.mean(axis = 0)

        # From a throat radius ahead of the throat to the throat. The flares climb back over the
        # jacket, so the position alone does not tell its sections from theirs. This jacket ends two
        # stations past the throat, where the climb bends the channel's curve off the wall's
        throat = int(np.argmin(np.hypot(at, gap)))
        beyond = np.flatnonzero(at > 1e3 * singlePass.nozzleScalingFactor)
        approach = slice(beyond[beyond < throat].max() + 1, throat + 1)
        assert np.count_nonzero(gap[approach]) > 10
        assert gap[approach] == pytest.approx(np.full(gap[approach].shape, 1e3 * singlePass.hotWallThickness), rel = 0.02)
