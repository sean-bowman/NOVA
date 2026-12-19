'''

Tests for the datums in datumFeatures.py.

The band, its flat and the datum frame are held to closed forms: Pappus's theorem for the band's
volume, quadrature written here for the flat's area, places worked out by hand for the frame. Both
kernels then fuse a ring with all three datums on it, whose volume has a closed form too.

The kernels are optional, and the tests that use them skip without them.

Author: Sean Bowman

'''

# Third-party imports
import numpy as np
import pytest
from scipy.integrate import quad

# Local imports
from NOVA import datumFeatures, fusedPart, printPreparation
from NOVA.datumFeatures import DatumSettings
from NOVA.errors import FusedPartError, InvalidInputError
from NOVA.fusedPart import PartBodies, Revolved, Swept

from testPrintPreparation import annulus, innerRadius, length, outerRadius, shippedConfig, tube

needsKernels = pytest.mark.skipif(not fusedPart.kernelsInstalled(), reason = 'the cad extra is not installed')

limit, root = 45.0, 1.0                                          # [deg], [mm]
shell = (np.linspace(0.0, length, 33), np.full(33, outerRadius)) # [mm]
aftFace = (np.array([0.0, 0.0]), np.array([innerRadius, outerRadius]))

def laid(settings: DatumSettings = DatumSettings(), stock: float = 0.0, blocked: tuple = (), throats: tuple = (),
         face: tuple = aftFace, outward: float = -1.0) -> dict:

    '''The datums on the annulus the print tests use, standing on its aft face unless told otherwise.'''

    return datumFeatures.layout(settings, face, outward, shell, list(blocked), list(throats), [('far end', length)],
                                stock, limit, root)

#----------------------------------------------------------------------#
# -- The band -- #
#----------------------------------------------------------------------#

class TestTheBand:

    def testItStandsProudOfTheShellAndPrints(self):

        pieces, finished, (low, high) = datumFeatures.bandOutline(*shell, 40.0, 10.0, 3.0, 0.5, 1.0, limit, root)
        points = [(float(a[0]), float(r[0])) for a, r in pieces]
        assert finished == pytest.approx(outerRadius + 3.0)
        # The land, its upper side square to the axis, and its lower side at 45 degrees into the shell
        assert points == [pytest.approx(p) for p in ((45.0, 59.0), (45.0, 63.5), (35.0, 63.5), (30.5, 59.0))]
        assert (low, high) == pytest.approx((30.5, 45.0))

    def testItsLowerSideFacesThePlateWhicheverWayItBuilds(self):

        pieces, _, _ = datumFeatures.bandOutline(*shell, 40.0, 10.0, 3.0, 0.0, -1.0, limit, root)
        points = [(float(a[0]), float(r[0])) for a, r in pieces]
        assert points == [pytest.approx(p) for p in ((35.0, 59.0), (35.0, 63.0), (45.0, 63.0), (49.0, 59.0))]

    def testOnASlopeItClearsTheWidestShellUnderIt(self):

        # A cone widening toward the plate: the band's height counts from the foot of its lower side
        axial = np.linspace(0.0, 100.0, 201)
        radial = 80.0 - 0.3 * axial
        pieces, finished, (low, high) = datumFeatures.bandOutline(axial, radial, 60.0, 10.0, 3.0, 0.0, 1.0, limit, root)
        assert finished == pytest.approx(80.0 - 0.3 * low + 3.0)
        foot = (float(pieces[3][0][0]), float(pieces[3][1][0]))
        assert foot[1] == pytest.approx(80.0 - 0.3 * foot[0] - root)
        assert finished - foot[1] == pytest.approx(55.0 - foot[0])

    def testOffTheEndOfTheJacketItIsRefused(self):

        with pytest.raises(FusedPartError, match = 'run off the jacket'):
            datumFeatures.bandOutline(*shell, 4.0, 10.0, 3.0, 0.0, 1.0, limit, root)

    def testItFindsTheLongestClearCylinder(self):

        # A barrel of 30 mm, a cone, and a barrel of 60 mm with a scroll over its middle third
        axial = np.array([0.0, 30.0, 50.0, 110.0])
        radial = np.array([60.0, 60.0, 80.0, 80.0])
        assert datumFeatures.clearStretch(axial, radial, []) == pytest.approx((50.0, 110.0))
        assert datumFeatures.clearStretch(axial, radial, [(70.0, 85.0)]) == pytest.approx((0.0, 30.0))
        assert datumFeatures.clearStretch(axial[1:3], radial[1:3], []) is None

    def testWithoutRoomItAsksForAPosition(self):

        with pytest.raises(FusedPartError, match = 'datumBandPosition'):
            laid(blocked = ((8.0, 72.0),))
        with pytest.raises(FusedPartError, match = 'meets the body'):
            laid(DatumSettings(position = 40.0), blocked = ((44.0, 60.0),))

#----------------------------------------------------------------------#
# -- The flat and the frame -- #
#----------------------------------------------------------------------#

class TestTheFlat:

    def testItsWidthAndArea(self):

        radius, distance, width = 64.0, 62.5, 10.0
        assert datumFeatures.flatWidth(radius, distance) == pytest.approx(2.0 * np.sqrt(64.0**2 - 62.5**2))
        for angle in (45.0, 30.0):
            side, _ = quad(lambda rho: 2.0 * np.sqrt(rho**2 - distance**2), distance, radius)
            expected = width * datumFeatures.flatWidth(radius, distance) + np.tan(np.radians(angle)) * side
            assert datumFeatures.flatArea(radius, distance, width, angle) == pytest.approx(expected, rel = 1e-9)

    def testItsBlockTakesOnlyTheBand(self):

        grid = datumFeatures.flatCut(64.0, 62.5, 30.0, (30.0, 45.0))
        side = datumFeatures.sideNormal(30.0)
        assert np.allclose(grid[:, 0] @ side, 62.5) and np.all(grid[:, 1] @ side > 64.0)
        # It reaches past the band along the axis and across the chord, and never down to the shell
        assert grid[..., 0].min() < 30.0 and grid[..., 0].max() > 45.0
        across = grid[:, 0] @ np.cross(side, [1.0, 0.0, 0.0])
        assert np.abs(across).min() > 0.5 * datumFeatures.flatWidth(64.0, 62.5)
        assert np.hypot(grid[..., 1], grid[..., 2]).min() > outerRadius

class TestTheFrame:

    @pytest.mark.parametrize('outward', [-1.0, 1.0])
    def testItIsRightHandedWithItsXIntoThePart(self, outward):

        origin, axes = datumFeatures.datumFrame(12.0, outward, 70.0)
        assert np.allclose(axes @ axes.T, np.eye(3)) and np.linalg.det(axes) == pytest.approx(1.0)
        assert axes[0] == pytest.approx([-outward, 0.0, 0.0])
        assert axes[2] == pytest.approx(datumFeatures.sideNormal(70.0))
        assert origin.tolist() == [12.0, 0.0, 0.0]

    def testPlacesAreMeasuredFromTheFinishedDatums(self):

        # A throat on the +Y side, 50 mm up from the aft face: the flat turns to face it
        first, second = np.array([50.0, 70.0, 0.0]), np.array([20.0, 0.0, -66.0])
        report = laid(stock = 1.5, face = (np.array([-1.5, -1.5]), aftFace[1]),
                      throats = (('outlet volute', first), ('inlet volute', second)))['report']
        assert report['A']['axial_mm'] == pytest.approx(0.0) and report['A']['printedAxial_mm'] == pytest.approx(1.5)
        assert report['B']['radius_mm'] == pytest.approx(63.0) and report['B']['printedRadius_mm'] == pytest.approx(64.5)
        assert report['C']['clocking_deg'] == pytest.approx(270.0)
        assert report['C']['distance_mm'] == pytest.approx(61.5) and report['C']['printedDistance_mm'] == pytest.approx(63.0)
        far, outlet, inlet = report['places']
        assert far['x_mm'] == pytest.approx(length)
        assert (outlet['x_mm'], outlet['radius_mm'], outlet['clocking_deg']) == pytest.approx((50.0, 70.0, 0.0))
        # From +Y on to +Z and -Y, the -Z side is three quarters of a turn about +X
        assert (inlet['x_mm'], inlet['radius_mm'], inlet['clocking_deg']) == pytest.approx((20.0, 66.0, 270.0))

    def testAClockingGivenIsKept(self):

        report = laid(DatumSettings(clocking = 25.0), throats = (('outlet volute', np.array([50.0, 70.0, 0.0])),))['report']
        assert report['C']['clocking_deg'] == pytest.approx(25.0)
        assert report['places'][1]['clocking_deg'] == pytest.approx(245.0)

    def testTheSettingsAreHeldToTheirRanges(self):

        for bad in ({'width': 0.0}, {'height': -1.0}):
            with pytest.raises(ValueError):
                DatumSettings(**bad)

#----------------------------------------------------------------------#
# -- On a fused part -- #
#----------------------------------------------------------------------#

def datumPart(stock: float = 0.75, extra: tuple = ()) -> PartBodies:

    '''The annulus with six channels, all three datums and their stock.'''

    ring = printPreparation.endFaceRing(aftFace, -1.0, stock)
    outline = fusedPart.spliceOutlines(annulus().pieces, [ring])
    face = printPreparation.endFace(outline, -1.0)
    datums = laid(stock = stock, face = face, throats = (('outlet volute', np.array([50.0, 40.0, 40.0])),))
    channel = tube(3.0, (20.0, 50.0, 0.0), (length, 50.0, 0.0), openEnds = (1,))
    return PartBodies('datums', [Revolved('annulus', outline), Revolved(datumFeatures.bandName, datums['band']), *extra],
                      [channel], copies = 6, trims = [Swept(datumFeatures.flatName, datums['cut'], 1)],
                      datums = datums['report'])

@needsKernels
class TestOnAFusedPart:

    def testBothKernelsBuildTheDatums(self, tmp_path):

        stock = 0.75
        report = fusedPart.buildPart(datumPart(stock), str(tmp_path / 'part'))

        # The annulus and its stock, less the channels; the band outside the shell, its land and its
        # side at 45 degrees, less the segment the flat takes off both
        outer, flat = outerRadius + 3.0 + stock, outerRadius + 1.5 + stock

        def segment(rho: float) -> float:

            return rho**2 * np.arccos(flat / rho) - flat * np.sqrt(rho**2 - flat**2)

        band = np.pi * (outer**2 - outerRadius**2) * 10.0 + quad(lambda rho: np.pi * (rho**2 - outerRadius**2), outerRadius,
                                                                 outer)[0]
        taken = 10.0 * segment(outer) + quad(segment, flat, outer)[0]
        tubes = 6.0 * np.pi * 3.0**2 * (length - 20.0)
        volume = np.pi * (outerRadius**2 - innerRadius**2) * (length + stock) + band - taken - tubes
        assert report['volume_mm3'] == pytest.approx(volume, rel = 1e-6)
        assert report['checks']['eulerCharacteristics']['exact'] == report['checks']['eulerCharacteristics']['mesh']
        # The flat's edges lie on the mesh's chords, which narrows it by up to half the chord tolerance
        # over its 1.5 mm depth
        for key, tolerance in (('A', 1e-3), ('B', 1e-3), ('C', 0.5 * fusedPart.chordTolerance / 1.5)):
            assert report['datums'][key]['measured_mm2'] == pytest.approx(report['datums'][key]['area_mm2'], rel = tolerance)
        # The band and its flat print with nothing under them
        assert report['print']['regionsNeedingAction'] == 0

    def testABodyOverADatumIsCaught(self):

        # A ring over the flat's side of the band, buried in it
        corners = [(38.0, 58.0), (42.0, 58.0), (42.0, 70.0), (38.0, 70.0)]
        cover = Revolved('cover', [(np.array([a[0], b[0]]), np.array([a[1], b[1]]))
                                   for a, b in zip(corners, corners[1:] + corners[:1])])
        bodies = datumPart(extra = (cover,))
        with pytest.raises(FusedPartError, match = 'Datum B'):
            datumFeatures.measured(fusedPart.MeshPart(bodies), bodies.datums)

def testDatumsAskForABuildAlongTheAxis(tmp_path, monkeypatch):

    from NOVA import Nozzle
    monkeypatch.setattr(Nozzle, '_getOutputRoot', lambda self: str(tmp_path))
    plain = {f'{side}Volute{key}': value for side in ('inlet', 'outlet')
             for key, value in (('Printability', 'off'), ('Skirt', False))} | {'printDatums': True, 'fusedPart': True}
    if fusedPart.kernelsInstalled():
        with pytest.raises(InvalidInputError, match = 'printDatums'):
            Nozzle().setInputs(inputsPath = shippedConfig(**plain, printTilt = 90.0))
    with pytest.raises(InvalidInputError, match = 'datumBandWidth'):
        Nozzle().setInputs(inputsPath = shippedConfig(**plain, datumBandWidth = 0.0))
