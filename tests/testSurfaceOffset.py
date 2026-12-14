'''

Tests for the swept surface offset in geometryTools.py.

`offsetSweptSurface` moves each point of a grid of closed sections along the surface's normal, so
the offset stands its distance off the surface square to it. Each case here has a closed form for
that distance:

**A torus offsets to a torus.** Every point of a torus of tube radius `a` offset by `t` lies `a + t`
from the tube's centre circle, which holds the closed sweep and the closed sections.

**A cone offsets to a cone.** A section whose radius grows along a straight sweep leans out of its
plane by the cone's half angle `alpha`. The offset stands `t` off the cone measured square to it;
an offset drawn in each section's plane stands only `t cos(alpha)` off.

**A crease is mitered.** Two cones meeting in a valley crease at the section where they meet. Named
as a crease, the offset there stands `t` off both cones; an offset along the averaged normal stands
`t cos(alpha)` off each.

**A corner is mitered.** A square tube's offset, its corners named, is the square `t` wider on
every side.

Author: Sean Bowman

'''

import numpy as np
import pytest

from NOVA.geometryTools import offsetSweptSurface

def torusGrid(bend, tube, sections = 61, points = 41):

    '''A torus, sections closed round the tube and the sweep closed round the bend.'''

    theta = np.linspace(0.0, 2*np.pi, sections)[:, None]
    phi = np.linspace(0.0, 2*np.pi, points)[None, :]
    radial = bend + tube*np.cos(phi)
    return radial*np.cos(theta), radial*np.sin(theta), tube*np.sin(phi)*np.ones_like(theta)

def coneGrid(radius, sections = 21, points = 41, length = 0.05):

    '''Circular sections on a straight sweep along z, each of the radius `radius(z)` gives.'''

    z = np.linspace(0.0, length, sections)[:, None]
    phi = np.linspace(0.0, 2*np.pi, points)[None, :]
    r = radius(z)
    return r*np.cos(phi), r*np.sin(phi), z*np.ones_like(phi)

class TestOffsetSweptSurface:

    '''The offset against the closed form of each surface.'''

    bend, tube, thickness = 0.10, 0.012, 1.0e-3

    def testATorusOffsetsToATorus(self):

        x, y, z = offsetSweptSurface(*torusGrid(self.bend, self.tube), self.thickness)
        distance = np.hypot(np.hypot(x, y) - self.bend, z)

        assert np.allclose(distance, self.tube + self.thickness, rtol = 1e-12)

    def testTheOffsetLeavesWhicheverWayTheSectionRuns(self):

        x, y, z = (value[:, ::-1] for value in torusGrid(self.bend, self.tube))
        x, y, z = offsetSweptSurface(x, y, z, self.thickness)

        assert np.allclose(np.hypot(np.hypot(x, y) - self.bend, z), self.tube + self.thickness,
                           rtol = 1e-12)

    def testANegativeDistanceOffsetsInward(self):

        x, y, z = offsetSweptSurface(*torusGrid(self.bend, self.tube), -self.thickness)

        assert np.allclose(np.hypot(np.hypot(x, y) - self.bend, z), self.tube - self.thickness,
                           rtol = 1e-12)

    def testAConeOffsetsSquareToItsLean(self):

        start, alpha = 0.006, np.deg2rad(14.0)
        grid = coneGrid(lambda z: start + z*np.tan(alpha))
        x, y, z = offsetSweptSurface(*grid, self.thickness)
        # Distance square to the cone, from a point at radius rho and height z
        square = (np.hypot(x, y) - start - z*np.tan(alpha))*np.cos(alpha)

        assert np.allclose(square, self.thickness, rtol = 1e-12)

        # The same offset drawn in each section's plane stands off by the cosine of the lean
        inPlane = (np.hypot(*grid[:2]) + self.thickness - start - grid[2]*np.tan(alpha))*np.cos(alpha)
        assert np.allclose(inPlane, self.thickness*np.cos(alpha), rtol = 1e-12)

    def testEachSectionTakesItsOwnDistance(self):

        start, alpha = 0.006, np.deg2rad(10.0)
        grid = coneGrid(lambda z: start + z*np.tan(alpha))
        distance = np.linspace(0.8e-3, 1.6e-3, grid[0].shape[0])
        x, y, z = offsetSweptSurface(*grid, distance)
        square = (np.hypot(x, y) - start - z*np.tan(alpha))*np.cos(alpha)

        assert np.allclose(square, distance[:, None], rtol = 1e-12)

    @pytest.mark.parametrize('creased', [True, False])
    def testAValleyCreaseIsMitered(self, creased):

        sections, alpha, length, floor = 21, np.deg2rad(14.0), 0.05, 0.006
        grid = coneGrid(lambda z: floor + np.abs(z - length/2)*np.tan(alpha), sections = sections,
                        length = length)
        middle = sections // 2
        x, y, z = offsetSweptSurface(*grid, self.thickness,
                                     sweepCreases = (middle,) if creased else ())
        rho, height = np.hypot(x[middle], y[middle]), z[middle]
        # Square to each cone of the valley
        before = (rho - floor - (length/2 - height)*np.tan(alpha))*np.cos(alpha)
        after = (rho - floor - (height - length/2)*np.tan(alpha))*np.cos(alpha)

        expected = self.thickness if creased else self.thickness*np.cos(alpha)
        assert np.allclose(before, expected, rtol = 1e-12)
        assert np.allclose(after, expected, rtol = 1e-12)

    def testASquareTubeOffsetsToTheWiderSquare(self):

        half, perSide = 0.01, 6
        steps = np.linspace(-half, half, perSide + 1)[:-1]
        ring = np.concatenate([np.column_stack([steps, np.full(perSide, -half)]),
                               np.column_stack([np.full(perSide, half), steps]),
                               np.column_stack([-steps, np.full(perSide, half)]),
                               np.column_stack([np.full(perSide, -half), -steps])])
        ring = np.vstack([ring, ring[:1]])
        z = np.linspace(0.0, 0.03, 5)[:, None]
        x, y = ring[:, 0][None, :]*np.ones_like(z), ring[:, 1][None, :]*np.ones_like(z)
        corners = tuple(range(0, 4*perSide, perSide))

        x, y, _ = offsetSweptSurface(x, y, z*np.ones_like(x), self.thickness, sectionCorners = corners)

        assert np.allclose(np.maximum(np.abs(x), np.abs(y)), half + self.thickness, rtol = 1e-12)

    def testAnOpenSectionIsRefused(self):

        x, y, z = torusGrid(self.bend, self.tube)
        with pytest.raises(ValueError, match = 'every section closed'):
            offsetSweptSurface(x[:, :-1], y[:, :-1], z[:, :-1], self.thickness)

    def testADistanceForEachSectionMustMatchTheSections(self):

        with pytest.raises(ValueError, match = 'one distance per section'):
            offsetSweptSurface(*torusGrid(self.bend, self.tube), np.full(5, self.thickness))
