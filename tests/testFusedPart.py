'''

Tests for the fused part in fusedPart.py.

Both kernels are held to volumes known without either: an annulus with straight channels through it,
and one whose channels are crossed tubes, where the volume two perpendicular cylinders share is an
integral. The checks are held to the faults they are for, each built on purpose: a channel through a
wall, a void cut off from the circuit, a body one kernel lost. The outlines and meshes that are joined
without a boolean are held to what the boolean should give. One small engine then goes through the
whole export.

The exact kernel and the mesh kernel are optional, and the tests that use them skip without them.

Author: Sean Bowman

'''

import json
import os
import subprocess
import sys
import time
from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import quad

from NOVA import fusedPart
from NOVA.errors import FusedPartError, InvalidInputError
from NOVA.fusedPart import PartBodies, Revolved, Swept

needsKernels = pytest.mark.skipif(not fusedPart.kernelsInstalled(), reason = 'the cad extra is not installed')

#----------------------------------------------------------------------#
# -- Bodies with known volumes -- #
#----------------------------------------------------------------------#

innerRadius, outerRadius, length = 40.0, 60.0, 80.0        # [mm] the annulus every part is cut from
annulusVolume = np.pi * (outerRadius**2 - innerRadius**2) * length

def annulus(inner: float = innerRadius, outer: float = outerRadius, start: float = 0.0, stop: float = length) -> Revolved:

    corners = [(start, inner), (stop, inner), (stop, outer), (start, outer)]
    return Revolved('annulus', [(np.array([a[0], b[0]]), np.array([a[1], b[1]]))
                                for a, b in zip(corners, corners[1:] + corners[:1])])

def tube(radius: float, start, end, name: str = 'tube', points: int = 41, stations: int = 4, openEnds: tuple = ()) -> Swept:

    '''A straight round tube between two points.'''

    start, end = np.asarray(start, dtype = float), np.asarray(end, dtype = float)
    axis = (end - start) / np.linalg.norm(end - start)
    first = np.cross(axis, [0.0, 0.0, 1.0] if abs(axis[2]) < 0.9 else [1.0, 0.0, 0.0])
    first /= np.linalg.norm(first)
    second = np.cross(axis, first)
    angle = np.linspace(0.0, 2.0 * np.pi, points)
    ring = radius * (np.cos(angle)[:, None] * first + np.sin(angle)[:, None] * second)
    centers = start + np.linspace(0.0, 1.0, stations)[:, None] * (end - start)
    grid = ring[:, None, :] + centers[None, :, :]
    grid[-1] = grid[0]
    return Swept(name, grid, openEnds = openEnds)

def torus(ringRadius: float, sectionRadius: float, axial: float, name: str = 'torus') -> Swept:

    section, around = np.linspace(0.0, 2.0 * np.pi, 41)[:, None], np.linspace(0.0, 2.0 * np.pi, 81)[None, :]
    radial = ringRadius + sectionRadius * np.cos(section)
    grid = np.stack([axial + sectionRadius * np.sin(section) * np.ones_like(around),
                     radial * np.cos(around), radial * np.sin(around)], axis = -1)
    grid[-1], grid[:, -1] = grid[0], grid[:, 0]
    return Swept(name, grid, ring = True)

def sharedByCrossedTubes(small: float, large: float) -> float:

    '''The volume two round tubes share where their axes cross square: 8 times the integral of one octant.'''

    return 8.0 * quad(lambda x: np.sqrt((small**2 - x**2) * (large**2 - x**2)), 0.0, small, epsabs = 1e-12)[0]

def throughChannels(radius: float = 3.0, copies: int = 6) -> PartBodies:

    '''The annulus with channels straight through it, each ending in the faces it opens through.'''

    channel = tube(radius, (0.0, 50.0, 0.0), (length, 50.0, 0.0), 'channel', openEnds = (0, 1))
    return PartBodies('through', [annulus()], [channel], copies = copies, density = 8756.0)

def crossedChannels(copies: int = 5) -> PartBodies:

    '''The annulus holding sealed voids, each a tube along the axis crossed by a thinner one square to it.'''

    along = tube(4.0, (10.0, 50.0, 0.0), (70.0, 50.0, 0.0), 'along')
    across = tube(2.5, (40.0, 50.0, -12.0), (40.0, 50.0, 12.0), 'across')
    return PartBodies('crossed', [annulus()], [along, across], copies = copies)

def build(bodies: PartBodies, folder) -> dict:

    return fusedPart.buildPart(bodies, os.path.join(str(folder), bodies.name))

#----------------------------------------------------------------------#
# -- The curves both kernels draw -- #
#----------------------------------------------------------------------#

def arc(first: float, stop: float, step: float = 15.0) -> tuple:

    '''A piece of an outline on a circle of 60 mm about (0, 110), its stations `step` [deg] apart.'''

    angle = np.radians(np.arange(first, stop + 0.5 * step, step))
    return 60.0 * np.cos(angle), 110.0 + 60.0 * np.sin(angle)

def offTheArc(piece) -> np.ndarray:

    return np.abs(np.hypot(piece[0], np.asarray(piece[1]) - 110.0) - 60.0)

class TestTheCurvesTheKernelsDraw:

    def testAPieceIsReadOnItsCurve(self):

        # Straight lines between stations 15 degrees apart lie half a millimeter inside the circle
        given = arc(200.0, 320.0)
        drawn, line = fusedPart.drawnPieces([given, (np.array([0.0, 9.0]), np.array([5.0, 5.0]))], 0.01)
        middles = [0.5 * (values[1:] + values[:-1]) for values in given]
        assert offTheArc(middles).max() == pytest.approx(60.0 * (1.0 - np.cos(np.radians(7.5))), rel = 1e-6)
        assert offTheArc(drawn).max() < 0.01
        assert offTheArc([0.5 * (values[1:] + values[:-1]) for values in drawn]).max() < 0.02
        assert [values[0] for values in drawn] == pytest.approx([values[0] for values in given])
        assert [values[-1] for values in drawn] == pytest.approx([values[-1] for values in given])
        assert [len(values) for values in line] == [2, 2]

    @pytest.mark.parametrize('degrees', [203.0, 215.1, 247.0, 262.0, 318.0])
    def testAPieceCutInTwoIsStillTheCurve(self, degrees):

        given, cut = arc(200.0, 320.0), np.radians(degrees)
        near = np.array([59.7 * np.cos(cut), 110.0 + 59.7 * np.sin(cut)])
        before, after, point = fusedPart.cutPiece(given, near)
        assert point == pytest.approx([60.0 * np.cos(cut), 110.0 + 60.0 * np.sin(cut)], abs = 0.01)
        assert [values[-1] for values in before] == pytest.approx(point) == [values[0] for values in after]
        # How far the whole's own curve stands off the circle, at the same bearing
        whole = np.stack(fusedPart.drawnPieces([given], 1e-4)[0])
        bearing, radius = np.unwrap(np.arctan2(whole[1] - 110.0, whole[0])), np.hypot(whole[0], whole[1] - 110.0)
        for half in fusedPart.drawnPieces([before, after], 1e-3):
            place = np.arctan2(half[1] - 110.0, half[0])
            place += 2.0 * np.pi * np.round((bearing.mean() - place) / (2.0 * np.pi))
            assert np.abs(np.hypot(half[0], half[1] - 110.0) - np.interp(place, bearing, radius)).max() < 0.005

    def testACutAtAnEndLeavesOneHalf(self):

        given = arc(200.0, 320.0)
        before, after, _ = fusedPart.cutPiece(given, np.array([given[0][0], given[1][0]]))
        assert before is None and np.array(after)[:, [0, -1]] == pytest.approx(np.array(given)[:, [0, -1]])
        before, after, point = fusedPart.cutPiece((np.array([0.0, 10.0]), np.array([5.0, 5.0])), np.array([4.0, 5.5]))
        assert point == pytest.approx([4.0, 5.0]) and np.array(before)[0] == pytest.approx([0.0, 4.0], abs = 1e-9)
        assert np.array(after)[0] == pytest.approx([4.0, 10.0])

    def testASweptBodysPointsLieOnIt(self):

        body = torus(50.0, 5.0, 10.0)
        body = replace(body, grid = body.grid[:, ::4])
        drawn, own = fusedPart.drawnGrid(body, None, 0.01), fusedPart.drawnGrid(body, None, 0.01, True)
        for points in (drawn, own):
            assert np.hypot(np.hypot(points[..., 1], points[..., 2]) - 50.0, points[..., 0] - 10.0) == pytest.approx(
                np.full(points.shape[:2], 5.0), abs = 0.01)
        # The twenty sections it was given by, the first not again, and as many more as straight lines take to stay near it
        assert own.shape[1] == 20 < drawn.shape[1]
        turned = np.arctan2(own[0, :, 2], own[0, :, 1])
        assert np.unwrap(turned) - turned[0] == pytest.approx(np.arange(20) * np.radians(18.0), abs = 1e-9)

#----------------------------------------------------------------------#
# -- The kernels against closed forms -- #
#----------------------------------------------------------------------#

@needsKernels
class TestAgainstClosedForms:

    def testChannelsThroughAnAnnulus(self, tmp_path):

        result = build(throughChannels(), tmp_path)
        expected = annulusVolume - 6.0 * np.pi * 3.0**2 * length
        area = (2.0 * np.pi * (innerRadius + outerRadius) * length + 2.0 * np.pi * (outerRadius**2 - innerRadius**2)
                + 6.0 * (2.0 * np.pi * 3.0 * length - 2.0 * np.pi * 3.0**2))

        assert result['volume_mm3'] == pytest.approx(expected, rel = 1e-6)
        assert result['surfaceArea_mm2'] == pytest.approx(area, rel = 1e-5)
        assert result['mass_kg'] == pytest.approx(expected * 1e-9 * 8756.0, rel = 1e-6)
        # A ring has no net Euler characteristic, and each hole through it takes two
        assert result['checks']['eulerCharacteristics'] == {'exact': [-12], 'mesh': [-12]}
        assert abs(result['checks']['volumeDifference']['value']) < 5e-5

    def testCrossedTubesSealedInside(self, tmp_path):

        result = build(crossedChannels(), tmp_path)
        void = np.pi * (4.0**2 * 60.0 + 2.5**2 * 24.0) - sharedByCrossedTubes(2.5, 4.0)

        assert result['volume_mm3'] == pytest.approx(annulusVolume - 5.0 * void, rel = 1e-6)
        assert result['coolantVolume_mm3'] == pytest.approx(5.0 * void, rel = 1e-2)
        # The outside, and a ball-like surface round each void
        assert result['checks']['eulerCharacteristics']['exact'] == [0, 2, 2, 2, 2, 2]

    def testTheExactKernelIsHeldToEachPitchItJoins(self):

        # Left to itself the kernel does not join tubes that cross on their axes, and says nothing.
        # Held to the mesh part's pitch it is asked again, the seams moved round, until it does
        bodies = crossedChannels()
        mesh = fusedPart.MeshPart(bodies)
        exact = fusedPart.ExactPart(bodies).cut(mesh.pitchSurfaces)
        assert mesh.pitchSurfaces == [2] and exact.attempts <= fusedPart.pitchAttempts
        assert fusedPart.exactSurfaces(exact.shape) == mesh.surfaces()

    def testAPitchThatNeverJoinsIsRefused(self, tmp_path, monkeypatch):

        whole = fusedPart.ExactPart._boolean

        def apart(self, operation, arguments, tools):

            return arguments[0] if 'Fuse' in type(operation).__name__ else whole(self, operation, arguments, tools)

        monkeypatch.setattr(fusedPart.ExactPart, '_boolean', apart)
        # A bend in one tube's place, so what is missing shows in the pitch's own topology
        monkeypatch.setattr(fusedPart, 'exactSurfaces', lambda shape: [0])
        with pytest.raises(FusedPartError, match = 'in 8 attempts') as raised:
            build(crossedChannels(), tmp_path)
        assert raised.value.check == 'topology'

    @pytest.mark.parametrize('lost', [1, fusedPart.seamAttempts])
    def testMetalThatLosesAPieceIsJoinedAgainWithItsSeamsElsewhere(self, monkeypatch, lost):

        # Two rings through each other, the first joins made to lose one of them and say nothing. After them one at a time
        ring = torus(outerRadius, 8.0, 40.0)
        bodies = replace(throughChannels(), metal = [annulus(), ring, replace(torus(outerRadius, 6.0, 48.0), name = 'second')])
        mesh, whole, seams = fusedPart.MeshPart(bodies), fusedPart.ExactPart._fuse, []
        inTurn, turns = fusedPart.ExactPart._fuseInTurn, []

        def dropped(self, metal, trims):

            seams.append(len(metal))
            whole(self, metal[:2] if len(seams) <= lost else metal, trims)

        monkeypatch.setattr(fusedPart.ExactPart, '_fuse', dropped)
        monkeypatch.setattr(fusedPart.ExactPart, '_fuseInTurn', lambda *given: (turns.append(1), inTurn(*given)))
        exact = fusedPart.ExactPart(bodies, mesh = mesh)
        assert (len(seams), len(turns)) == ((2, 0) if lost == 1 else (fusedPart.seamAttempts, 1))
        assert exact.metalSurfaces == mesh.metalSurfaces
        assert fusedPart.sizesOf(exact.shape)[0] == pytest.approx(mesh.metal.volume(), rel = fusedPart.metalTolerance)

    @pytest.mark.parametrize('atOnce', [True, False])
    def testASmallBodyThatGoesMissingIsJoinedAgain(self, monkeypatch, atOnce):

        # A pin that adds 49 mm^3 to 6e5, left out of one join: its volume and its surface tell nothing, only its faces do
        bodies = replace(throughChannels(), metal = [annulus(), torus(outerRadius, 8.0, 40.0),
                                                     tube(1.5, (20.0, 57.0, 0.0), (20.0, 67.0, 0.0), 'pin')])
        mesh, joined, joins = fusedPart.MeshPart(bodies), fusedPart.ExactPart._boolean, []
        assert 'pin' in mesh.shown(mesh.metal)
        assert mesh.metalSurfaces == fusedPart.MeshPart(replace(bodies, metal = bodies.metal[:2])).metalSurfaces

        def dropped(self, operation, arguments, tools):

            shape = joined(self, operation, arguments, tools)
            if 'Fuse' not in type(operation).__name__:
                return shape
            joins.append(len(tools))
            if len(joins) != (1 if atOnce else 2):
                return shape
            return joined(self, type(operation)(), arguments, tools[:-1]) if atOnce else arguments[0]

        if not atOnce:
            exact = fusedPart.ExactPart(bodies, mesh = mesh)
        monkeypatch.setattr(fusedPart.ExactPart, '_boolean', dropped)
        if atOnce:
            exact = fusedPart.ExactPart(bodies, mesh = mesh)
            assert joins == [2, 2]
        else:
            # A pin has no seam to move, so it joins the annulus it stands on first, and the ring comes after
            exact._fuseInTurn(mesh, [])
            assert joins == [1, 1, 1, 1]
        assert exact.metalSurfaces == mesh.metalSurfaces
        bare = fusedPart.ExactPart(replace(bodies, metal = bodies.metal[:2]))
        # To the outside of the annulus, which the pin's middle leaves at its radius and its sides a little under it
        added = fusedPart.sizesOf(exact.shape)[0] - fusedPart.sizesOf(bare.shape)[0]
        assert added == pytest.approx(np.pi * 1.5**2 * 7.0, rel = 0.01)
        assert added < fusedPart.metalTolerance * mesh.metal.volume()

    def testABodyInsideAnotherIsNotMissed(self):

        # A pin within the wall shows on neither kernel's metal, and the first join stands
        bodies = replace(throughChannels(), metal = [annulus(), tube(1.5, (40.0, 0.0, 45.0), (40.0, 0.0, 55.0), 'pin')])
        mesh = fusedPart.MeshPart(bodies)
        exact = fusedPart.ExactPart(bodies, mesh = mesh)
        assert exact.shown == mesh.shown(mesh.metal) == {'annulus'}

    def testMetalWithAHoleThroughItIsJoinedAgain(self, monkeypatch):

        # The first join of the right size with a handle too many
        bodies = replace(throughChannels(), metal = [annulus(), torus(outerRadius, 8.0, 40.0)])
        mesh, counted, found = fusedPart.MeshPart(bodies), fusedPart.exactSurfaces, []

        def holed(shape):

            found.append(counted(shape))
            return [found[0][0] - 2] if len(found) == 1 else found[-1]

        monkeypatch.setattr(fusedPart, 'exactSurfaces', holed)
        exact = fusedPart.ExactPart(bodies, mesh = mesh)
        assert len(found) == 2 and exact.metalSurfaces == mesh.metalSurfaces
        # The mesh it was held to stays the part's, however fine it was drawn to settle which kernel was wrong
        assert exact.mesh is mesh

    def testAStepThatLosesMetalIsTakenAgain(self, monkeypatch):

        # One body at a time, the second made to join wrong twice: once to lose the rest, once with a hole through it
        bodies = replace(throughChannels(), metal = [annulus(), torus(outerRadius, 8.0, 40.0)])
        mesh, joined, counted = fusedPart.MeshPart(bodies), fusedPart.ExactPart._boolean, fusedPart.exactSurfaces
        joins, counts = [], []

        def dropped(self, operation, arguments, tools):

            if 'Fuse' not in type(operation).__name__:
                return joined(self, operation, arguments, tools)
            joins.append(1)
            return tools[0] if len(joins) == 1 else joined(self, operation, arguments, tools)

        def holed(shape):

            counts.append(counted(shape))
            return [counts[-1][0] - 2] if len(counts) == 2 else counts[-1]

        exact = fusedPart.ExactPart(bodies, mesh = mesh)
        monkeypatch.setattr(fusedPart.ExactPart, '_boolean', dropped)
        monkeypatch.setattr(fusedPart, 'exactSurfaces', holed)
        exact._fuseInTurn(mesh, [])
        assert len(joins) == 3 and exact.metalSurfaces == mesh.metalSurfaces
        assert fusedPart.sizesOf(exact.shape)[0] == pytest.approx(mesh.metal.volume(), rel = fusedPart.metalTolerance)

    @pytest.mark.parametrize('spoiled', ['surfaces', 'faces'])
    def testABodyThatWillNotJoinTheRestIsPairedFirst(self, monkeypatch, spoiled):

        # A pin through two rings round an annulus. Each join of it with anything but the second ring alone goes wrong: with a hole
        # too many, or with the pin left out. The pair then joins what the second ring was joined to, and holds the metal it should
        bodies = replace(throughChannels(), metal = [annulus(), torus(outerRadius, 8.0, 30.0),
                                                     replace(torus(outerRadius, 8.0, 50.0), name = 'second'),
                                                     tube(1.5, (20.0, 64.0, 0.0), (60.0, 64.0, 0.0), 'pin')])
        mesh, joined, counted, joins = fusedPart.MeshPart(bodies), fusedPart.ExactPart._boolean, fusedPart.exactSurfaces, []
        exact = fusedPart.ExactPart(bodies, mesh = mesh)
        whole, pin = fusedPart.sizesOf(exact.shape), fusedPart.sizesOf(exact._measured(bodies.metal[3]))[0]
        second = fusedPart.sizesOf(exact._measured(bodies.metal[2]))[0]
        held = lambda shape, size: fusedPart.sizesOf(shape)[0] == pytest.approx(size, rel = 1e-9)

        def dropped(self, operation, arguments, tools):

            if 'Fuse' not in type(operation).__name__:
                return joined(self, operation, arguments, tools)
            withPin = held(tools[0], pin)
            joins.append('pair' if withPin and held(arguments[0], second) else 'pin' if withPin else 'other')
            if joins[-1] == 'pin' and spoiled == 'faces':
                return arguments[0]
            return joined(self, operation, arguments, tools)

        def holed(shape):

            return [counted(shape)[0] - 2] if joins and joins[-1] == 'pin' and spoiled == 'surfaces' else counted(shape)

        monkeypatch.setattr(fusedPart.ExactPart, '_boolean', dropped)
        monkeypatch.setattr(fusedPart, 'exactSurfaces', holed)
        exact._fuseInTurn(mesh, [])
        assert joins == ['other', 'other', 'pin', 'pair', 'other']
        assert exact.metalSurfaces == mesh.metalSurfaces
        assert fusedPart.sizesOf(exact.shape) == pytest.approx(whole, rel = 1e-6)

    def testMetalTheKernelCannotJoinIsRefused(self, monkeypatch):

        # The kernel can hand back an empty shape for bodies it cannot join, and say nothing
        bodies = replace(throughChannels(), metal = [annulus(), torus(outerRadius, 8.0, 40.0)])
        mesh, tried = fusedPart.MeshPart(bodies), []
        monkeypatch.setattr(fusedPart.ExactPart, '_fuse', lambda self, metal, trims: tried.append(setattr(self, 'shape', None)))
        monkeypatch.setattr(fusedPart, 'sizesOf', lambda shape: (0.0, 0.0))
        with pytest.raises(FusedPartError, match = 'lost metal where it joined the annulus') as raised:
            fusedPart.ExactPart(bodies, mesh = mesh)
        assert raised.value.check == 'exact boolean' and len(tried) == fusedPart.seamAttempts

    def testTurningARingsSeamLeavesTheRing(self):

        ring = torus(outerRadius, 8.0, 40.0)
        turned = [fusedPart.turnedSeam(ring, attempt, place) for attempt, place in ((1, 0), (1, 1), (1, 2))]
        assert fusedPart.turnedSeam(ring, 0, 3) is ring
        for body in turned:
            np.testing.assert_array_equal(body.grid[:, 0], body.grid[:, -1])
            assert np.ptp(body.grid[0, 0] - ring.grid[0, 0]) > 1.0
        # Each body of one attempt at a place of its own round the axis
        assert len({tuple(np.round(body.grid[0, 0], 6)) for body in turned}) == 3

    def testTurningARevolvedBodysSeamLeavesTheBody(self):

        from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt

        body, exact = annulus(), object.__new__(fusedPart.ExactPart)
        exact.axis = gp_Ax1(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(1.0, 0.0, 0.0))
        turned = [fusedPart.turnedSeam(body, 1, place) for place in (0, 1, 2)]
        assert fusedPart.turnedSeam(body, 0, 3) is body and len({each.seam for each in turned} | {body.seam}) == 4
        sizes = [fusedPart.sizesOf(exact._revolved(each)) for each in (body, *turned)]
        np.testing.assert_allclose(sizes, [sizes[0]] * 4, rtol = 1e-9)

    def testMovingASeamLeavesTheSurface(self):

        body = torus(50.0, 5.0, 10.0)
        moved = fusedPart.reseamed(body, 3, 1)
        assert not np.allclose(moved.grid, body.grid)
        parameters, corners = np.linspace(0.0, 1.0, 33)[:-1], tube(3.0, (0.0, 0.0, 0.0), (9.0, 0.0, 0.0))
        assert fusedPart.reseamed(Swept('cornered', corners.grid, 1), 3, 1).grid is corners.grid
        # Both fits are the torus to the cubic's error on a circle, so both lie on it
        for each in (body, moved):
            vertices, _ = fusedPart.sweptMesh(each, len(parameters))
            assert np.hypot(np.hypot(vertices[:, 1], vertices[:, 2]) - 50.0, vertices[:, 0] - 10.0) == pytest.approx(
                np.full(len(vertices), 5.0), abs = 2e-5)

    def testAnOpenEndRunsOnSmoothlyPastItsSurface(self):

        # A channel that tapers and turns, so its last span is not a straight one
        stations = np.linspace(0.0, 1.0, 9)
        angle = np.linspace(0.0, 2.0 * np.pi, 41)[:, None]
        radius = 4.0 - 1.5 * stations**2
        grid = np.stack([60.0 * stations * np.ones_like(angle), 50.0 + 6.0 * stations**2 + radius * np.cos(angle),
                         radius * np.sin(angle)], axis = -1)
        grid[-1] = grid[0]
        fit, carried = (fusedPart.sweptFit(Swept('channel', grid, openEnds = ends)) for ends in ((), (0, 1)))

        from scipy.interpolate import BSpline
        inside = np.linspace(0.0, 1.0, 401)
        lines = [BSpline(each['alongKnotVector'], np.moveaxis(each['net'], 1, 0), 3) for each in (fit, carried)]
        assert lines[1](inside) == pytest.approx(lines[0](inside), abs = 1e-9)
        first, last = carried['alongKnots'][[0, -1]]
        assert first < 0.0 and last > 1.0
        # One continuous derivative across the old end, and an end that is the section moved straight out
        assert lines[1](1.0 + 1e-9, nu = 1) == pytest.approx(lines[1](1.0 - 1e-9, nu = 1), abs = 1e-4)
        out = lines[1](last) - lines[1](1.0)
        assert out == pytest.approx(np.broadcast_to(out[0], out.shape), abs = 1e-9)
        assert np.linalg.norm(out[0]) == pytest.approx(2.5, rel = 1e-3)

    def testTheSharedVolumeOfEqualTubesIsSteinmetzs(self):

        assert sharedByCrossedTubes(3.0, 3.0) == pytest.approx(16.0 * 3.0**3 / 3.0, rel = 1e-10)

    def testARingVoidInsideARing(self, tmp_path):

        bodies = PartBodies('ring', [annulus()], [tube(2.0, (15.0, 50.0, 0.0), (40.0, 50.0, 0.0), 'channel')],
                            copies = 4, bores = [torus(50.0, 5.0, 40.0)])
        result = build(bodies, tmp_path)

        assert result['checks']['networks'] == {'found': 1, 'expected': 1}
        assert result['checks']['eulerCharacteristics']['exact'] == [0, 0]
        # The torus and what of each channel stands outside it, which is a little over the straight
        # run from its end to the torus's far side of center
        void = annulusVolume - result['volume_mm3']
        assert 2.0 * np.pi**2 * 50.0 * 25.0 < void < 2.0 * np.pi**2 * 50.0 * 25.0 + 4.0 * np.pi * 4.0 * 25.0

    def testChannelsThatBreakIntoARingAtItsCorner(self, tmp_path):

        # A squircle bore's section: flats joined by arcs, drawn in straight pieces, its corner inward
        corner = np.linspace(0.0, np.pi / 2.0, 7)
        arc = np.stack([2.5 + 2.5 * np.cos(corner), 2.5 + 2.5 * np.sin(corner)], axis = -1)
        turns = [np.array([[0.0, -1.0], [1.0, 0.0]]), -np.eye(2), np.array([[0.0, 1.0], [-1.0, 0.0]])]
        section = np.vstack([arc] + [arc @ turn.T for turn in turns] + [arc[:1]])
        lean = np.pi / 4.0
        section = section @ np.array([[np.cos(lean), np.sin(lean)], [-np.sin(lean), np.cos(lean)]])
        around = np.linspace(0.0, 2.0 * np.pi, 81)
        radial = 50.0 + section[:, 1]
        grid = np.stack([np.outer(40.0 + section[:, 0], np.ones(81)), np.outer(radial, np.cos(around)),
                         np.outer(radial, np.sin(around))], axis = -1)
        grid[:, -1] = grid[:, 0]
        bodies = PartBodies('corner', [annulus()], [tube(2.0, (12.0, 50.0, 0.0), (36.0, 50.0, 0.0), 'channel')],
                            copies = 24, bores = [Swept('bore', grid, 1, ring = True)])
        result = build(bodies, tmp_path)

        assert result['checks']['networks'] == {'found': 1, 'expected': 1}
        assert result['checks']['eulerCharacteristics']['exact'] == [0, 0]

    @pytest.mark.parametrize('width, filled', [(0.1, True), (1.0, False)])
    def testAHollowBetweenBodiesIsFilledWhereItIsAFractionOfAMillimeter(self, tmp_path, width, filled):

        # A groove round a tube, and a band over it that reaches part of the way in
        corners = [(0.0, 3.0), (20.0, 3.0), (20.0, 5.0), (10.0 + width, 5.0), (10.0 + width, 4.8), (10.0, 4.8), (10.0, 5.0), (0.0, 5.0)]
        grooved = Revolved('grooved', [(np.array([a[0], b[0]]), np.array([a[1], b[1]]))
                                       for a, b in zip(corners, corners[1:] + corners[:1])])
        bodies = PartBodies('groove', [grooved, replace(annulus(4.9, 6.0, 5.0, 15.0), name = 'band')],
                            [tube(0.5, (2.0, 4.0, 0.0), (8.0, 4.0, 0.0), 'channel')], copies = 2)
        result = build(bodies, tmp_path)

        hollow = np.pi * (4.9**2 - 4.8**2) * width
        assert result['filledHollows']['count'] == filled
        assert result['filledHollows']['volume_mm3'] == pytest.approx(filled * hollow, rel = 1e-3)
        assert result['checks']['eulerCharacteristics']['exact'] == ([0, 2, 2] if filled else [0, 0, 2, 2])
        whole = np.pi * ((5.0**2 - 3.0**2) * 20.0 + (6.0**2 - 5.0**2) * 10.0) - 2.0 * np.pi * 0.5**2 * 6.0
        assert result['volume_mm3'] == pytest.approx(whole - (not filled) * hollow, rel = 1e-6)

    def testTheFilesHoldThePart(self, tmp_path):

        result = build(throughChannels(), tmp_path)
        stl = fusedPart.checkStl(str(tmp_path / 'through.stl'))
        shape = fusedPart.readStep(str(tmp_path / 'through.step'))

        assert stl['badEdges'] == 0 and stl['triangles'] == result['triangles']
        assert stl['volume'] == pytest.approx(result['volume_mm3'], rel = 2e-3)
        assert fusedPart.sizesOf(shape) == pytest.approx((result['volume_mm3'], result['surfaceArea_mm2']), rel = 1e-9)
        assert 'through' in (tmp_path / 'through.step').read_text(encoding = 'utf-8')[:20000]

#----------------------------------------------------------------------#
# -- A part sewn from one pitch of it -- #
#----------------------------------------------------------------------#

def squareChannels(angle: float = 0.0, copies: int = 12, taper: float = 0.0, side: float = 6.0) -> PartBodies:

    '''The annulus with square channels through it, the first at an angle, narrowing by a taper.'''

    corners = np.array([(-1.0, -1.0), (-1.0, 1.0), (1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)]) * side / 2.0
    stations = np.linspace(0.0, 1.0, 9)
    scale = 1.0 - taper * stations**2
    across, radial = np.outer(corners[:, 0], scale), 50.0 + np.outer(corners[:, 1], scale)
    grid = np.stack([np.broadcast_to(length * stations, across.shape),
                     radial * np.cos(angle) - across * np.sin(angle),
                     radial * np.sin(angle) + across * np.cos(angle)], axis = -1)
    return PartBodies('square', [annulus()], [Swept('channel', grid, 1, openEnds = (0, 1))], copies = copies)

class TestTheWedge:

    @pytest.mark.parametrize('angle', [0.0, 1.0, np.pi, -2.5])
    def testItHoldsOnePitch(self, angle):

        # Half a pitch either side of the channel, wherever round the axis that is
        start = fusedPart.wedgeStart(squareChannels(angle))
        assert np.exp(1j * (start + np.pi / 12.0)) == pytest.approx(np.exp(1j * angle), abs = 1e-9)

    def testOnlyWhereEveryPitchIsTheSameAndApart(self):

        from dataclasses import replace

        square = squareChannels()
        assert fusedPart.wedgeStart(throughChannels()) is None
        assert fusedPart.wedgeStart(replace(square, bores = [torus(50.0, 5.0, 40.0)])) is None
        assert fusedPart.wedgeStart(replace(square, metal = [annulus(), annulus()])) is None
        assert fusedPart.wedgeStart(replace(square, copies = 1)) is None
        # Six millimeters of channel every 6.3 round the middle of the wall, and more than that at the bottom
        assert fusedPart.wedgeStart(replace(square, copies = 50)) is None

@needsKernels
class TestSewnFromOnePitch:

    def testSquareChannelsThroughAnAnnulus(self, tmp_path):

        result = build(squareChannels(), tmp_path)
        area = (2.0 * np.pi * (innerRadius + outerRadius) * length + 2.0 * np.pi * (outerRadius**2 - innerRadius**2)
                + 12.0 * (4.0 * 6.0 * length - 2.0 * 6.0**2))

        assert result['volume_mm3'] == pytest.approx(annulusVolume - 12.0 * 6.0**2 * length, rel = 1e-6)
        assert result['surfaceArea_mm2'] == pytest.approx(area, rel = 1e-6)
        assert result['checks']['eulerCharacteristics'] == {'exact': [-24], 'mesh': [-24]}
        # Four sides a channel and the four faces of the annulus, once a pitch
        assert result['faces'] == 12 * 8

    def testTheBooleanMakesTheSamePart(self, monkeypatch):

        bodies = squareChannels(angle = 1.0, taper = 0.3)
        sewn = fusedPart.ExactPart(bodies).cut().shape
        monkeypatch.setattr(fusedPart, 'wedgeStart', lambda bodies: None)
        cut = fusedPart.ExactPart(bodies).cut().shape

        assert fusedPart.exactSurfaces(sewn) == fusedPart.exactSurfaces(cut) == [-24]
        assert fusedPart.sizesOf(sewn) == pytest.approx(fusedPart.sizesOf(cut), rel = 1e-6)

    def testAWedgeThroughAChannelIsRefused(self, monkeypatch):

        monkeypatch.setattr(fusedPart, 'wedgeStart', lambda bodies: 0.0)
        with pytest.raises(FusedPartError, match = 'does not close when its 12 pitches are sewn') as raised:
            fusedPart.ExactPart(squareChannels()).cut()
        assert raised.value.check == 'topology'

    def testRefittedEdgesAreTheSameEdges(self, monkeypatch):

        from OCP.BRep import BRep_Tool
        from OCP.BRepCheck import BRepCheck_Analyzer
        from OCP.Geom import Geom_BSplineCurve
        from OCP.TopAbs import TopAbs_EDGE
        from OCP.TopoDS import TopoDS

        def poles(shape) -> list:

            curves = [BRep_Tool.Curve_s(TopoDS.Edge(edge), 0.0, 1.0) for edge in fusedPart._shapesOf(shape, TopAbs_EDGE)]
            return [curve.NbPoles() for curve in curves if isinstance(curve, Geom_BSplineCurve)]

        # A cone across the channels' end, whose crossing with a tapering side is no line or circle
        bodies = squareChannels(taper = 0.3)
        bodies.metal[0].pieces[1:] = [
            (np.array([length, length - 8.0]), np.array([innerRadius, outerRadius])),
            (np.array([length - 8.0, 0.0]), np.array([outerRadius, outerRadius])),
            (np.array([0.0, 0.0]), np.array([outerRadius, innerRadius]))]
        asCut = fusedPart.ExactPart(bodies).cut().shape
        monkeypatch.setattr(fusedPart, 'mostPoles', 10)
        refitted = fusedPart.ExactPart(bodies).cut().shape

        assert max(poles(asCut)) < fusedPart.edgePoints and poles(refitted).count(fusedPart.edgePoints) >= 12 * 4
        assert BRepCheck_Analyzer(refitted).IsValid()
        assert fusedPart.exactSurfaces(refitted) == [-24]
        assert fusedPart.sizesOf(refitted) == pytest.approx(fusedPart.sizesOf(asCut), rel = 1e-6)

    def testOneFaceOfEachKindStandsForItsCopies(self):

        from OCP.BRepGProp import BRepGProp
        from OCP.GProp import GProp_GProps

        shape, whole = fusedPart.ExactPart(squareChannels(taper = 0.3)).cut().shape, (GProp_GProps(), GProp_GProps())
        BRepGProp.VolumeProperties_s(shape, whole[0], 1e-7)
        BRepGProp.SurfaceProperties_s(shape, whole[1], 1e-6)
        assert fusedPart.sizesOf(shape) == pytest.approx([each.Mass() for each in whole], rel = 1e-6)

#----------------------------------------------------------------------#
# -- The checks against faults -- #
#----------------------------------------------------------------------#

@needsKernels
class TestTheChecksCatch:

    def testAChannelThroughAWall(self, tmp_path):

        # A quarter of a millimeter of the channel stands proud of the outside, along its whole length
        bodies = PartBodies('leak', [annulus()], [tube(3.0, (10.0, 57.25, 0.0), (70.0, 57.25, 0.0))], copies = 6)
        with pytest.raises(FusedPartError, match = 'in 6 places where the design leaves 0') as raised:
            build(bodies, tmp_path)
        assert raised.value.check == 'openings'
        assert 'r = 60' in raised.value.message
        assert os.listdir(tmp_path) == []

    def testAPinholeLeak(self, tmp_path):

        # Twenty microns proud: 0.02 percent of a channel's volume, and the count is the same
        bodies = PartBodies('pinhole', [annulus()], [tube(3.0, (40.0, 50.0, 0.0), (40.0, 60.02, 0.0))], copies = 3)
        with pytest.raises(FusedPartError, match = 'in 3 places') as raised:
            build(bodies, tmp_path)
        assert raised.value.check == 'openings'

    def testAVoidCutOffFromTheCircuit(self, tmp_path):

        channel = tube(2.0, (15.0, 50.0, 0.0), (30.0, 50.0, 0.0), 'channel')
        bodies = PartBodies('cutOff', [annulus()], [channel], copies = 4, bores = [torus(50.0, 5.0, 30.0), torus(50.0, 3.0, 60.0)])
        with pytest.raises(FusedPartError, match = '2 separate networks where the circuit has 1') as raised:
            build(bodies, tmp_path)
        assert raised.value.check == 'networks' and 'support' not in raised.value.message

    def testASupportThatWallsALobeOff(self, tmp_path):

        # A ring of metal across the bore at its middle radius, as a print support's wall is
        angle = np.linspace(0.0, 2.0 * np.pi, 81)
        corners = np.array([(-6.0, 49.6), (6.0, 49.6), (6.0, 50.4), (-6.0, 50.4), (-6.0, 49.6)])
        grid = np.stack([np.outer(40.0 + corners[:, 0], np.ones(81)), np.outer(corners[:, 1], np.cos(angle)),
                         np.outer(corners[:, 1], np.sin(angle))], axis = -1)
        grid[:, -1] = grid[:, 0]
        bodies = PartBodies('walled', [annulus()], [tube(2.0, (40.0, 42.5, 0.0), (40.0, 47.0, 0.0))], copies = 4,
                            bores = [torus(50.0, 5.0, 40.0)], supports = [Swept('wall', grid, 1, ring = True)])
        with pytest.raises(FusedPartError, match = 'walls one lobe of it off') as raised:
            build(bodies, tmp_path)
        assert raised.value.check == 'networks'

    def testABodyTheExactKernelLost(self, tmp_path, monkeypatch):

        # One channel short, which the exact kernel's own validity check passes
        whole = fusedPart.ExactPart._boolean

        def losing(self, operation, arguments, tools):

            return whole(self, operation, arguments, tools[:-1] if len(tools) > 2 else tools)

        monkeypatch.setattr(fusedPart.ExactPart, '_boolean', losing)
        with pytest.raises(FusedPartError, match = 'did not build the same part') as raised:
            build(throughChannels(), tmp_path)
        assert raised.value.check == 'topology'

    def testAPartOfTheWrongSize(self, tmp_path, monkeypatch):

        # The exact part's channels cut two percent thin, its bodies still measured as they should be:
        # the same topology, and 0.09 percent too much metal
        whole, count = fusedPart.ExactPart._boolean, [0]
        thin = throughChannels(radius = 3.0 * 0.98).pitch[0]

        def cutThin(self, operation, arguments, tools):

            count[0] += 1
            if len(tools) < 2:
                return whole(self, operation, arguments, tools)
            from OCP.gp import gp_Trsf
            from OCP.TopLoc import TopLoc_Location
            turns = []
            for k in range(6):
                rotation = gp_Trsf()
                rotation.SetRotation(self.axis, 2.0 * np.pi * k / 6.0)
                turns.append(self._swept(thin).Moved(TopLoc_Location(rotation)))
            return whole(self, operation, arguments, turns)

        monkeypatch.setattr(fusedPart.ExactPart, '_boolean', cutThin)
        with pytest.raises(FusedPartError, match = 'differ in size') as raised:
            build(throughChannels(), tmp_path)
        assert raised.value.check == 'size' and count[0] >= 2

@needsKernels
class TestThePrintMesh:

    def testCornersTheFileCannotTellApart(self, tmp_path):

        '''A bipyramid with one side a tenth of a nanometer long, which 32-bit numbers at 100 mm make a point.'''

        ring = np.array([[100.0, 100.0], [100.0, 100.0 + 1e-7], [-20.0, 60.0], [-30.0, -40.0], [50.0, -60.0]])
        rim = np.column_stack([ring, np.zeros(5)])
        ends = [np.array([10.0, 10.0, 40.0]), np.array([10.0, 10.0, -40.0])]
        corners = np.array([[rim[k], rim[(k + 1) % 5], ends[0]] for k in range(5)] + [[rim[(k + 1) % 5], rim[k], ends[1]] for k in range(5)])
        kept = fusedPart._apart(corners)
        assert np.count_nonzero(~kept) == 2 and not kept[0] and not kept[5]
        for facets, bad in ((corners, 2), (corners[kept], 0)):
            fusedPart.writeFacets(str(tmp_path / 'thin.stl'), facets, 'thin')
            assert fusedPart.checkStl(str(tmp_path / 'thin.stl'))['badEdges'] == bad

class TestRefining:

    def testAMeshThatAgreesIsKept(self):

        mesh = fusedPart.checkedMesh(throughChannels())
        assert fusedPart.refinedUntil(mesh, lambda each: True) is mesh

    def testTheMeshIsHalvedUntilItAgrees(self):

        mesh = fusedPart.checkedMesh(throughChannels())
        finer = fusedPart.refinedUntil(mesh, lambda each: each.chord < 0.015)
        assert finer.chord == pytest.approx(0.01)
        # A chord's sag is what the mesh loses, so half the sag is half the metal missing
        whole = annulusVolume - 6.0 * np.pi * 3.0**2 * length
        assert (finer.volume - whole) == pytest.approx(0.5 * (mesh.volume - whole), rel = 0.1)

    def testItStopsAtTheFinestChord(self):

        chords = []
        last = fusedPart.refinedUntil(fusedPart.checkedMesh(throughChannels()), lambda each: chords.append(each.chord))
        assert chords == pytest.approx([0.02, 0.01, 0.005]) and last.chord == fusedPart.finestChord

    def testMetalTheKernelsJoinDifferentlyIsRefused(self, tmp_path, monkeypatch):

        build_ = fusedPart.ExactPart.__init__

        def other(self, *arguments):

            build_(self, *arguments)
            self.metalSurfaces = [-2]

        monkeypatch.setattr(fusedPart.ExactPart, '__init__', other)
        with pytest.raises(FusedPartError, match = r'did not join the metal bodies alike.*\[-2\].*\[0\]') as raised:
            build(throughChannels(), tmp_path)
        assert raised.value.check == 'topology' and os.listdir(tmp_path) == []

#----------------------------------------------------------------------#
# -- Joining without a boolean -- #
#----------------------------------------------------------------------#

def enclosed(outline: list) -> float:

    '''The volume an outline of straight pieces sweeps, by Pappus.'''

    points = np.vstack([np.column_stack(piece)[:-1] for piece in outline])
    a, r = points.T
    cross = a * np.roll(r, -1) - np.roll(a, -1) * r
    return abs(2.0 * np.pi * np.sum((r + np.roll(r, -1)) * cross) / 6.0)

class TestSplicedOutlines:

    @pytest.mark.parametrize('reverse', [False, True])
    def testTwoRingsThatShareAFaceBecomeOne(self, reverse):

        first, second = annulus().pieces, annulus(start = length, stop = 100.0).pieces
        if reverse:
            second = [(a[::-1], r[::-1]) for a, r in second[::-1]]
        joined = fusedPart.spliceOutlines(first, [second])

        assert len(joined) == 6
        assert enclosed(joined) == pytest.approx(annulusVolume * 100.0 / length, rel = 1e-12)
        for piece, after in zip(joined, joined[1:] + joined[:1]):
            assert (piece[0][-1], piece[1][-1]) == pytest.approx((after[0][0], after[1][0]), abs = 1e-12)

    def testBothEndsTakeOne(self):

        joined = fusedPart.spliceOutlines(annulus().pieces, [annulus(start = length, stop = 100.0).pieces,
                                                             annulus(start = -20.0, stop = 0.0).pieces])
        assert len(joined) == 8 and enclosed(joined) == pytest.approx(annulusVolume * 120.0 / length, rel = 1e-12)

    def testOutlinesThatShareNoFaceAreRefused(self):

        with pytest.raises(FusedPartError, match = 'should share a face'):
            fusedPart.spliceOutlines(annulus().pieces, [annulus(start = 90.0, stop = 100.0).pieces])

class TestStitchedMeshes:

    def meshes(self, shift: float = 0.0) -> list:

        return [fusedPart.sweptMesh(tube(3.0, (0.0, 0.0, 0.0), (10.0, 0.0, 0.0)), 24),
                fusedPart.sweptMesh(tube(3.0, (10.0 + shift, 0.0, 0.0), (25.0, 0.0, 0.0)), 24)]

    @staticmethod
    def volume(mesh: tuple) -> float:

        corners = mesh[0][mesh[1]]
        return float(np.einsum('ij,ij->i', corners[:, 0], np.cross(corners[:, 1], corners[:, 2])).sum() / 6.0)

    @pytest.mark.parametrize('shift', [0.0, 3e-12])
    def testTubesEndToEndBecomeOneClosedMesh(self, shift):

        pieces = self.meshes(shift)
        joined = fusedPart.stitched(pieces)

        assert len(joined) == 1
        assert self.volume(joined[0]) == pytest.approx(sum(self.volume(piece) for piece in pieces), rel = 1e-9)
        assert fusedPart.meshSurfaces(joined[0][1]) == [2]
        edges = np.sort(np.concatenate([joined[0][1][:, [0, 1]], joined[0][1][:, [1, 2]], joined[0][1][:, [2, 0]]]), axis = 1)
        assert np.all(np.unique(edges, axis = 0, return_counts = True)[1] == 2)

    def testTubesThatDoNotMeetStayApart(self):

        assert len(fusedPart.stitched(self.meshes(0.5))) == 2

class TestTheEulerCharacteristic:

    def testOfATubeARingAndBoth(self):

        ball = fusedPart.sweptMesh(tube(3.0, (0.0, 0.0, 0.0), (10.0, 0.0, 0.0)))[1]
        ring = fusedPart.sweptMesh(torus(50.0, 5.0, 0.0))[1]
        assert fusedPart.meshSurfaces(ball) == [2] and fusedPart.meshSurfaces(ring) == [0]
        assert fusedPart.meshSurfaces(np.vstack([ring, ball + ring.max() + 1])) == [0, 2]

    @needsKernels
    def testOfExactShapes(self):

        exact = fusedPart.ExactPart.__new__(fusedPart.ExactPart)
        from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt
        exact.axis = gp_Ax1(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(1.0, 0.0, 0.0))
        assert fusedPart.exactSurfaces(exact._swept(tube(3.0, (0.0, 0.0, 0.0), (10.0, 0.0, 0.0)))) == [2]
        assert fusedPart.exactSurfaces(exact._swept(torus(50.0, 5.0, 0.0))) == [0]
        assert fusedPart.exactSurfaces(exact._revolved(annulus())) == [0]

    def testTheMeshKeepsToItsChordTolerance(self):

        vertices, triangles = fusedPart.sweptMesh(torus(50.0, 5.0, 0.0))
        middle = vertices[triangles].mean(axis = 1)
        depth = 5.0 - np.hypot(np.hypot(middle[:, 1], middle[:, 2]) - 50.0, middle[:, 0])
        # A facet sags in both directions of the surface, and the cubic fit adds its microns
        assert 0.0 < depth.max() < 2.0 * fusedPart.chordTolerance + 1e-4

#----------------------------------------------------------------------#
# -- The child process -- #
#----------------------------------------------------------------------#

@needsKernels
class TestTheChildProcess:

    def testItWritesThePartAndItsReport(self, tmp_path):

        result = fusedPart.fusePart(throughChannels(), str(tmp_path / 'through'))

        assert sorted(os.listdir(tmp_path)) == ['through.step', 'through.stl', 'throughReport.json']
        assert json.loads((tmp_path / 'throughReport.json').read_text(encoding = 'utf-8')) == result
        assert result['checks']['openings'] == {'found': 12, 'expected': 12}

    def testAFailedCheckComesBackAndLeavesNothing(self, tmp_path):

        bodies = PartBodies('leak', [annulus()], [tube(3.0, (10.0, 58.0, 0.0), (70.0, 58.0, 0.0))], copies = 6)
        with pytest.raises(FusedPartError) as raised:
            fusedPart.fusePart(bodies, str(tmp_path / 'leak'))
        assert raised.value.check == 'openings' and os.listdir(tmp_path) == []

    def testAChildThatDiesIsReported(self, tmp_path, monkeypatch):

        monkeypatch.setattr(fusedPart, '_childCommand', lambda folder: [
            sys.executable, '-c', 'import os; print("kernel went down", flush = True); os._exit(7)'])
        with pytest.raises(FusedPartError, match = 'exit code 7.*kernel went down') as raised:
            fusedPart.fusePart(throughChannels(), str(tmp_path / 'through'))
        assert raised.value.check == 'kernel' and os.listdir(tmp_path) == []

    def testEachStepIsReported(self, tmp_path):

        from NOVA import progress

        events = []
        with progress.reporting(events.append, stepInterval = 0.0):
            fusedPart.fusePart(throughChannels(), str(tmp_path / 'through'))
        done = [event['done'] for event in events if event['type'] == 'step']
        assert done and max(done) == len(fusedPart.steps) and events[-1]['total'] == len(fusedPart.steps)

def testAChildEndsWithTheProcessThatStartedIt():

    source = os.path.dirname(os.path.dirname(os.path.abspath(fusedPart.__file__)))
    child = subprocess.Popen([sys.executable, '-c',
                              'import time; from NOVA import fusedPart; fusedPart._endWithParent(); '
                              'print("up", flush = True); time.sleep(120)'],
                             stdin = subprocess.PIPE, stdout = subprocess.PIPE, text = True,
                             env = dict(os.environ, PYTHONPATH = source))
    try:
        while child.stdout.readline().strip() != 'up':
            assert child.poll() is None
        time.sleep(0.5)
        assert child.poll() is None
        # The pipe closes when its other end's process goes, however it goes
        child.stdin.close()
        assert child.wait(timeout = 20) == 1
    finally:
        child.kill()

def testTheStandaloneBuildStartsItself(monkeypatch):

    monkeypatch.setattr(sys, 'frozen', True, raising = False)
    assert fusedPart._childCommand('job') == [sys.executable, fusedPart.childFlag, 'job']

def testWithoutTheKernelsItSaysWhatToInstall(tmp_path, monkeypatch):

    monkeypatch.setattr(fusedPart, 'kernelPackages', ('OCP', 'noSuchKernel'))
    with pytest.raises(FusedPartError, match = r'nova-nozzle\[cad\]') as raised:
        fusedPart.fusePart(throughChannels(), str(tmp_path / 'part'))
    assert raised.value.check == 'kernels'

#----------------------------------------------------------------------#
# -- A small engine through the whole export -- #
#----------------------------------------------------------------------#

ENGINE = dict(regenTruncationType = 'er', regenTruncationValue = 6.0, makeRadiativeExtension = False,
              makeInletVolute = True, makeOutletVolute = True, filmCooling = False, numCrossSections = 30,
              nChannel = 48, coolantCircuit = 'oneAndHalfPass', coolantInletAreaRatio = 2.5,
              inletVoluteSkirt = True, outletVoluteSkirt = True, printDatums = True, printMachiningStock = 1.0e-3)

@pytest.fixture(scope = 'module')
def engine(tmp_path_factory):

    if not fusedPart.kernelsInstalled():
        pytest.skip('the cad extra is not installed')
    from testDefectGuards import runConfiguration

    return runConfiguration(tmp_path_factory.mktemp('fusedEngine'), export = True, fusedPart = True, **ENGINE)

class TestAnEngine:

    def testItsRunWritesOneSoundPart(self, engine):

        written = set(os.listdir(engine.dataFolder))
        assert {'guardPart.step', 'guardPart.stl', 'guardPartReport.json'} <= written
        checks = engine.fusedPartReport['checks']

        # One circuit, sealed: the outside, and a cavity of two scroll loops joined by a path for each
        # of the 48 channel pairs and, forward of the inlet manifold, each pair's port
        assert checks['networks'] == {'found': 1, 'expected': 1} and checks['openings'] == {'found': 0, 'expected': 0}
        assert checks['eulerCharacteristics']['exact'] == [-96, 0]
        assert abs(checks['volumeDifference']['value']) < 1e-4

    def testItIsLighterThanItsBodiesAndHeavierThanItsJacketCut(self, engine):

        # The metal is less than the jacket and shells together, and the coolant fills every passage
        report = engine.fusedPartReport
        assert report['mass_kg'] == pytest.approx(report['volume_mm3'] * 1e-9 * report['density_kgm3'], rel = 1e-12)
        bodies = fusedPart.partBodies(engine, 'guardPart')
        mesh = fusedPart.MeshPart(bodies)
        assert mesh.volume == pytest.approx(report['volume_mm3'], rel = 2e-2)
        assert report['volume_mm3'] < sum(mesh.bodyVolumes[body.name] for body in bodies.metal)

    def testTheResultTableShowsItsMass(self, engine):

        from novaGui import analysis

        rows = dict(dict(analysis.resultRows(engine)[1])['Fused part'])
        assert rows['Mass'] == f"{engine.fusedPartReport['mass_kg']:.2f} kg" and rows['Coolant networks'] == '1'

    def testItsVolutesStandOnTheirSkirts(self, engine):

        # Both shells hang over the bell with the exit on the plate; nothing outside needs a support
        printing = engine.fusedPartReport['print']
        assert not any(group['kind'] == 'outside' for group in printing['groups'])
        assert printing['supports']['columns'] == 0

    def testItCarriesItsDatums(self, engine):

        from NOVA import figures
        from novaGui import analysis

        datums = engine.fusedPartReport['datums']
        # The band finds the chamber's barrel, forward of the throat and clear of the outlet volute
        low, high = datums['B']['printedAxial_mm']
        assert 1e3 * float(np.max(engine.xOutletVoluteShell)) < low < high < 0.0
        assert datums['stock_mm'] == 1.0 and datums['C']['clocking_deg'] == datums['places'][2]['clocking_deg'] == 0.0
        # The throat plane from the finished end face is the jacket's own length aft of the throat
        assert datums['places'][0]['x_mm'] == pytest.approx(datums['A']['axial_mm'])

        rows = dict(dict(analysis.resultRows(engine)[1])['Datums'])
        assert rows['Stock on each datum'] == '1.00 mm' and 'Outlet volute throat from A' in rows

        # The view draws each where it was printed: the band and the flat's edges at the printed radius
        surfaces = figures._datumSurfaces(datums)
        assert np.allclose(surfaces['A'][..., 0], -datums['A']['printedAxial_mm'])
        for key in 'BC':
            assert np.allclose(np.hypot(surfaces[key][..., 1], surfaces[key][..., 2]), datums['B']['printedRadius_mm'])
        names = [trace.name for trace in figures.printOverhangsFigure(engine).data]
        assert sum((name or '').startswith('Datum') for name in names) == 3

    def testTheBodiesOnTheirOwnAreStillWritten(self, engine):

        assert {'guardJacket.step', 'guardChannel.step', 'guardInletCollar.step'} <= set(os.listdir(engine.dataFolder))

class TestTheSwitch:

    def testAFailedPartWarnsAndTheRunGoesOn(self, monkeypatch, tmp_path):

        from NOVA import Nozzle

        def failing(nozzle, stem):

            raise FusedPartError('a passage breaks through its wall', check = 'openings')

        # The package's name for the class hides the module it is in
        monkeypatch.setattr(sys.modules['NOVA.Nozzle'], 'writeFusedPart', failing)
        nozzle = Nozzle()
        nozzle.dataFolder, nozzle.filename = str(tmp_path), 'engine'
        with pytest.warns(UserWarning, match = 'No fused part was written: a passage breaks through its wall'):
            nozzle.exportFusedPart()
        assert nozzle.fusedPartReport is None

    def testAskedForWithoutTheKernelsTheRunIsRefusedAtTheStart(self, monkeypatch, tmp_path):

        from testDefectGuards import runConfiguration

        monkeypatch.setattr(fusedPart, 'kernelPackages', ('noSuchKernel',))
        with pytest.raises(InvalidInputError, match = r'nova-nozzle\[cad\]'):
            runConfiguration(tmp_path, export = True, fusedPart = True)

    def testACutwaterScrollIsRefused(self, tmp_path):

        # Both kernels close a scroll into a ring, which would draw a cutwater's throat down to its tongue
        # in each and pass every check
        from types import SimpleNamespace

        from novaGui import design
        from testDefectGuards import runConfiguration

        if fusedPart.kernelsInstalled():
            with pytest.raises(InvalidInputError, match = 'cutwater'):
                runConfiguration(tmp_path, export = True, fusedPart = True, makeInletVolute = True, voluteScrollType = 'cutwater')
        config = {'makeCoolingChannels': True, 'makeOutletVolute': True, 'voluteScrollType': 'cutwater'}
        said = lambda **changes: [problem for problem in design.crossFieldProblems({**config, **changes}) if 'Scroll type' in problem]
        assert len(said(fusedPart = True)) == 1 and len(said(outletLineFitting = 'stub')) == 1 and not said()

        # A nozzle built with one is refused too, however it came to be fused
        turn, angle = np.linspace(0.0, 1.9 * np.pi, 20)[:, None], np.linspace(0.0, 2.0 * np.pi, 9)[None]
        radius = 0.12 + 0.01 * np.cos(angle)
        scroll = {f'{axis}InletVolute': values for axis, values in zip('xyz', (
            0.01 * np.sin(angle) + 0.0 * turn, radius * np.cos(turn), radius * np.sin(turn)))}
        straight = np.linspace(0.0, 0.2, 5)
        nozzle = SimpleNamespace(
            makeCoolingChannels = 'on', channelType = 'circle', nChannel = 1, xRegenNozzleTrimmed = straight,
            rRegenNozzleTrimmed = np.full(5, 0.09), xNozzleShell = straight, rNozzleShell = np.full(5, 0.1),
            xChannel = np.zeros((9, 5)), yChannel = np.zeros((9, 5)), zChannel = np.zeros((9, 5)),
            inletVolute = SimpleNamespace(circlePrintability = 'off'), inletVolutePrintability = 'off', **scroll)
        with pytest.raises(FusedPartError, match = 'cutwater'):
            fusedPart.partBodies(nozzle)

    def testTheDesignFormSaysTheKernelsAreMissing(self, monkeypatch):

        from novaGui import design

        config = {'makeCoolingChannels': True, 'fusedPart': True}
        said = [problem for problem in design.crossFieldProblems(config) if 'Fused part' in problem]
        assert said == ([] if fusedPart.kernelsInstalled() else said)
        monkeypatch.setattr(fusedPart, 'kernelPackages', ('noSuchKernel',))
        assert any('nova-nozzle[cad]' in problem for problem in design.crossFieldProblems(config))
        assert not any('Fused part' in problem for problem in design.crossFieldProblems({**config, 'fusedPart': False}))

    def testThePartsFilesAreGeometryInTheExportDialog(self):

        from novaGui import outputs

        assert {outputs.categoryOf(f'enginePart{end}') for end in ('.step', '.stl', 'Report.json')} == {'geometry'}
        assert outputs.categoryOf('engineChannelProfile.json') == 'profile'

    def testANozzleWithoutAJacketHasNothingToFuse(self):

        from types import SimpleNamespace

        with pytest.raises(InvalidInputError, match = 'no jacket'):
            fusedPart.partBodies(SimpleNamespace(makeCoolingChannels = 'off'))
