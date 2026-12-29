# -- The Fused Part's Two Alloys Tests -- #

'''

The part of a liner and a jacket of another alloy, divided along the bond (`partAlloys`).

Both kernels are held to parts whose two volumes are known without either. One is an annulus with straight channels, divided along
a cylinder, with a port up from each channel out through the bond, whose share of each side is an integral. The other is the annulus
and its channels with a bond that turns in to the gas side short of one end. The faults the checks are for are built on purpose.
One small engine with a flange on a neck then goes through the whole export.

The kernels are optional, and the tests that use them skip without them.

Author: Sean Bowman

'''

# Standard library imports
import os
from dataclasses import replace

# Third-party imports
import numpy as np
import pytest
from scipy.integrate import dblquad

# Local imports
from NOVA import figures, fusedPart, partAlloys
from NOVA.bimetalJacket import bondTurns, interfaceCurve
from NOVA.errors import FusedPartError
from NOVA.fusedPart import Revolved
from NOVA.voluteMouths import _outsideLiner
from testFusedPart import (ENGINE, innerRadius, length, needsKernels, outerRadius, sharedByCrossedTubes, throughChannels, tube)

bondRadius, channelRadius, portRadius, onRadius, copies = 54.5, 3.0, 2.0, 50.0, 6     # [mm], [mm], [mm], [mm], [-]
alloys = (('GRCop-42', 8756.0), ('Inconel 718 deposited', 8190.0))

def bondAt(radii: list) -> Revolved:

    '''Everything inside a line of straight pieces, from past one end of the annulus to past the other.'''

    corners = [(-5.0, radii[0]), *((length * (k + 1) / (len(radii) - 1), r) for k, r in enumerate(radii[1:-1])), (length + 5.0, radii[-1]),
               (length + 5.0, 20.0), (-5.0, 20.0)]
    return Revolved('bond', [(np.array([a[0], b[0]]), np.array([a[1], b[1]])) for a, b in zip(corners, corners[1:] + corners[:1])])

def ported() -> fusedPart.PartBodies:

    '''The annulus with channels through it and a port from each out through the shell, its two alloys meeting on a cylinder.'''

    bodies = throughChannels(channelRadius, copies)
    port = tube(portRadius, (0.4 * length, onRadius, 0.0), (0.4 * length, outerRadius + 5.0, 0.0), 'port', openEnds = (1,))
    return replace(bodies, name = 'ported', pitch = [*bodies.pitch, port], bond = bondAt([bondRadius, bondRadius]), alloys = alloys)

def portUnder(radius: float) -> float:

    '''The volume of a port between the channel's axis and a cylinder about the nozzle's [mm^3].'''

    return dblquad(lambda z, x: np.sqrt(radius**2 - z**2) - onRadius, -portRadius, portRadius,
                   lambda x: -np.sqrt(portRadius**2 - x**2), lambda x: np.sqrt(portRadius**2 - x**2), epsabs = 1e-10)[0]

@pytest.fixture(scope = 'module')
def divided(tmp_path_factory):

    if not fusedPart.kernelsInstalled():
        pytest.skip('the cad extra is not installed')
    stem = os.path.join(str(tmp_path_factory.mktemp('alloys')), 'ported')
    return fusedPart.buildPart(ported(), stem), stem

class TestAgainstClosedForms:

    def testEachAlloysVolume(self, divided):

        liner, jacket = divided[0]['alloys']['solids']
        inside = portUnder(bondRadius) - 0.5 * sharedByCrossedTubes(portRadius, channelRadius)
        assert liner['volume_mm3'] == pytest.approx(
            np.pi * (bondRadius**2 - innerRadius**2) * length - copies * (np.pi * channelRadius**2 * length + inside), rel = 1e-6)
        assert jacket['volume_mm3'] == pytest.approx(
            np.pi * (outerRadius**2 - bondRadius**2) * length - copies * (portUnder(outerRadius) - portUnder(bondRadius)), rel = 1e-6)

    def testEachAlloysMass(self, divided):

        report, _ = divided
        for solid, (name, density) in zip(report['alloys']['solids'], alloys):
            assert solid['material'] == name and solid['mass_kg'] == pytest.approx(1e-9 * density * solid['volume_mm3'], rel = 1e-12)
        assert report['mass_kg'] == pytest.approx(sum(solid['mass_kg'] for solid in report['alloys']['solids']), rel = 1e-12)
        assert abs(report['alloys']['fills']['value']) < 1e-6

    def testTheirSurfaces(self, divided):

        # A void that meets the outside at n mouths takes 2 n - 2 from a ring's: three for a channel with its port, two for a hole
        liner, jacket = divided[0]['alloys']['solids']
        assert liner['eulerCharacteristics'] == [-4 * copies] and jacket['eulerCharacteristics'] == [-2 * copies]

    def testTheStepFileHoldsTwoNamedSolids(self, divided):

        from OCP.TopAbs import TopAbs_SOLID

        _, stem = divided
        solids = fusedPart._shapesOf(fusedPart.readStep(stem + '.step'), TopAbs_SOLID)
        assert len(solids) == 2 and all(fusedPart._isValid(solid) for solid in solids)
        with open(stem + '.step', encoding = 'utf-8') as handle:
            text = ' '.join(handle.read().split())
        assert "'ported liner, GRCop-42'" in text and "'ported jacket, Inconel 718 deposited'" in text

    def testTheLinerIsWhatIsPrinted(self, divided):

        report, stem = divided
        stl = fusedPart.checkStl(stem + 'Liner.stl')
        assert stl['badEdges'] == 0
        assert stl['volume'] == pytest.approx(report['alloys']['solids'][0]['volume_mm3'], rel = 1e-3)
        printing = report['print']
        assert printing['body'] == 'liner'
        # Each channel is a passage of its own and drains through both its ends and its port's mouth in the bond
        assert len(printing['networks']) == copies and all(network['mouths'] == 3 for network in printing['networks'])

@needsKernels
class TestABondThatTurnsIn:

    def testEachAlloyIsWhatTheClosedFormSays(self, tmp_path):

        # The liner stops 20 mm short of the end, and all of the ring there is the jacket's
        ends, channels = 0.75 * length, copies * np.pi * channelRadius**2
        corners = [(-5.0, bondRadius), (ends, bondRadius), (ends, 20.0), (-5.0, 20.0)]
        bond = Revolved('bond', [(np.array([a[0], b[0]]), np.array([a[1], b[1]])) for a, b in zip(corners, corners[1:] + corners[:1])])
        bodies = replace(throughChannels(channelRadius, copies), name = 'turned', bond = bond, alloys = alloys)
        liner, jacket = fusedPart.buildPart(bodies, os.path.join(str(tmp_path), 'turned'))['alloys']['solids']
        inner = (np.pi * (bondRadius**2 - innerRadius**2) - channels) * ends
        assert liner['volume_mm3'] == pytest.approx(inner, rel = 1e-6)
        assert jacket['volume_mm3'] == pytest.approx((np.pi * (outerRadius**2 - innerRadius**2) - channels) * length - inner, rel = 1e-6)
        assert liner['eulerCharacteristics'] == jacket['eulerCharacteristics'] == [-2 * copies]

    def testGrownItMovesOutAtItsEndsToo(self):

        bond = bondAt([bondRadius, bondRadius])
        grown = partAlloys._grown(bond, 0.2)
        assert partAlloys._reach(grown) == pytest.approx((-5.2, length + 5.2))
        assert max(float(np.max(radial)) for _, radial in grown.pieces) == pytest.approx(bondRadius + 0.2)
        assert min(float(np.min(radial)) for _, radial in grown.pieces) == 20.0

@needsKernels
class TestItsFaults:

    def testAJacketInTwoPiecesIsRefused(self, tmp_path):

        # The bond rises through the shell's outside between the ends, so the jacket is a ring at each
        bodies = replace(throughChannels(), bond = bondAt([55.0, 65.0, 55.0]), alloys = alloys)
        with pytest.raises(FusedPartError, match = '3 solids') as raised:
            fusedPart.buildPart(bodies, os.path.join(str(tmp_path), 'apart'))
        assert raised.value.check == 'alloys'

    def testASolidThatIsNotTheMeshsIsRefused(self, tmp_path, monkeypatch):

        # The mesh kernel divides somewhere else
        monkeypatch.setattr(partAlloys, '_meshBond', lambda mesh, bond, whole = partAlloys._meshBond: whole(mesh, partAlloys._grown(bond, 0.2)))
        with pytest.raises(FusedPartError, match = 'differ in volume') as raised:
            fusedPart.buildPart(replace(ported(), printing = None), os.path.join(str(tmp_path), 'other'))
        assert raised.value.check == 'alloys'

    def testAPartOfOneAlloyIsOneSolid(self, tmp_path):

        report = fusedPart.buildPart(replace(throughChannels(), printing = None), os.path.join(str(tmp_path), 'one'))
        assert report['alloys'] is None and not os.path.isfile(os.path.join(str(tmp_path), 'oneLiner.stl'))

#----------------------------------------------------------------------#
# -- A small engine through the whole export -- #
#----------------------------------------------------------------------#

@pytest.fixture(scope = 'module')
def engine(tmp_path_factory):

    if not fusedPart.kernelsInstalled():
        pytest.skip('the cad extra is not installed')
    from testDefectGuards import runConfiguration

    return runConfiguration(tmp_path_factory.mktemp('alloyEngine'), export = True, fusedPart = True, **ENGINE,
                            shellMaterial = 'Inconel 718 deposited', closeoutThickness = 0.001, injectorFlange = True)

class TestAnEngine:

    def testItsRunWritesTwoSolids(self, engine):

        assert {'guardPart.step', 'guardPart.stl', 'guardPartLiner.stl'} <= set(os.listdir(engine.dataFolder))
        report = engine.fusedPartReport
        liner, jacket = report['alloys']['solids']
        assert (liner['material'], jacket['material']) == ('GRCop-42', 'Inconel 718 deposited')
        assert liner['volume_mm3'] + jacket['volume_mm3'] == pytest.approx(report['volume_mm3'], rel = 1e-5)
        assert abs(liner['volumeDifference']) < 1e-3 and abs(jacket['volumeDifference']) < 1e-3
        assert report['print']['body'] == 'liner' and all(network['drains'] for network in report['print']['networks'])

    def testTheBondTurnsInBehindTheNeck(self, engine):

        flange = engine.interfaceFlanges['injector']
        (outward, place), = bondTurns(engine)
        assert outward == 1.0 and 0.0 < -flange.root - place <= flange.joint.ring.hubSmall + 1e-9
        assert partAlloys._reach(fusedPart.partBodies(engine, 'guardPart').bond)[1] == pytest.approx(1e3 * place, abs = 1e-6)
        places, bonded = 1e3 * np.column_stack(interfaceCurve(engine, beyond = 0.1)).T * [[-1.0], [1.0]]
        rising = np.argsort(places)
        line, turns = (places[rising], bonded[rising]), bondTurns(engine)
        # Everything of the flange but the gas side it runs along stands outside the liner
        for axial, radial in flange.path[1:]:
            assert np.diag(_outsideLiner(-1e3 * np.asarray(axial), 1e3 * np.asarray(radial), *line, turns)).min() > 0.0
        # So does the neck, though its metal is under the bond's own line
        across = 1e3 * place + np.array([-2.0, -0.1, 0.1, 2.0])
        under = np.array([np.interp(across, *line).min() - 5.0])
        assert (_outsideLiner(across, under, *line, [])[:, 0] <= -5.0).all()
        assert _outsideLiner(across, under, *line, turns)[1:, 0] == pytest.approx([-0.1, 0.1, 2.0])

    def testNoCollarTurnsIt(self, engine, monkeypatch):

        monkeypatch.setitem(engine.interfaceFlanges, 'injector', replace(engine.interfaceFlanges['injector'], root = None))
        assert bondTurns(engine) == []
        monkeypatch.undo()
        monkeypatch.setattr(engine, 'shellMaterial', None)
        assert bondTurns(engine) == []

    def testItsMarginsReadBothAlloys(self, engine):

        margins = engine.structuralMargins
        assert {margin.check.split(' at x')[0] for margin in margins if margin.model == 'bondMargins'} == {'bond over a rib', 'bond in shear'}
        # The volutes are the jacket's alloy
        walls = [margin for margin in margins if margin.model == 'voluteMargins' and margin.mode == 'yield']
        assert walls and all(margin.strength > 900e6 for margin in walls)

    def testTheResultTableShowsBoth(self, engine):

        from novaGui import analysis

        sections = dict(analysis.resultRows(engine)[1])
        fused, cooling = dict(sections['Fused part']), dict(sections['Cooling'])
        assert fused['  jacket, Inconel 718 deposited'].endswith(' kg') and cooling['Jacket alloy'] == 'Inconel 718 deposited'
        assert cooling['Closeout, part of the shell'] == '1.00 mm'

    def testTheViewShowsWhereTheyMeet(self, engine):

        shown = [trace for trace in figures.volutesFigure(engine).data if trace.name == 'GRCop-42 liner under Inconel 718 deposited']
        assert len(shown) == 1
        across = np.hypot(shown[0].y, shown[0].z)
        assert np.ptp(across, axis = 1).max() < 1e-12 and across[:, 0] == pytest.approx(interfaceCurve(engine)[1])

    def testWhatChordsLeaveInTheChannelsFallsWithTheChord(self, engine):

        # Polygons in the channels leave the mesh's liner metal the exact one lacks, which a second mesh takes out
        report = engine.fusedPartReport
        exact = report['alloys']['solids'][0]['volume_mm3'] / report['volume_mm3']
        bodies, over = fusedPart.partBodies(engine, 'guardPart'), []
        for chord in (0.04, 0.02, 0.01):
            mesh = fusedPart.checkedMesh(bodies, chord = chord)
            liner, _ = mesh.part.split(partAlloys._meshBond(mesh, bodies.bond))
            over.append(float(liner.volume()) / mesh.volume - exact)
        # A whole number of sides goes into each circle, which takes a little off the factor of two
        assert over[2] > 0.0 and all(1.6 < wide / fine < 2.2 for wide, fine in zip(over, over[1:]))
        assert abs(2.0 * over[2] - over[1]) < 0.4 * over[2] and over[2] < 2e-3 * exact
