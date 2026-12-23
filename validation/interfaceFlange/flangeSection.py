# -- Cross-Check: Bolted Flanges Against Finite Elements -- #

'''

The flange method of `NOVA.boltedJoint` against an elastic finite-element solution of the same section.

    python flangeSection.py [results.json]

Each case is a ring on a wall, axisymmetric, in six-node triangles. The bolts pull on the face at the bolt
circle and the seal pushes back at its own circle, which is the bolted-up condition and turns the ring with
W (C - G) / 2 and nothing else. From the solution the script reads

    the turn of the ring, the slope of a straight line through its axial displacements,
    the wall's bending moment where it leaves the ring and where its hub ends, summed from the nodal
        forces the elements on one side of that section put on it, which balances exactly,
    the hoop stress at the ring's inner edge on the face,

and sets them beside the rigidity index (0.3 degrees at 1), S_H, f S_H and S_T of the method. Three sets of
cases:

    plain     hubs that taper gently, where the appendix's thin-shell theory should hold: this checks the
              hub factors for a tapered hub against a solution that uses none of their equations
    ribbed    a ring on a shell with ribs, the rib layer an orthotropic material with no hoop stiffness and
              the ribs' share of the alloy's in the plane of the section: this checks the equivalent wall
    drawn     the sections NOVA draws on its shipped engine, the 45 degree back whole, beside the smaller
              hub the method counts

The mesh is halved once for each case and the change is reported.

Runs in any environment with numpy, scipy and gmsh; NOVA's two modules are loaded from the checkout.

'''

import concurrent.futures
import json
import math
import os
import sys
import types

import gmsh
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

here = os.path.dirname(os.path.abspath(__file__))
source = os.path.join(here, '..', '..', 'src', 'NOVA')

# NOVA's package imports the whole solver, which needs more than this environment holds; only the modules
# under test are loaded
package = types.ModuleType('NOVA')
package.__path__ = [source]
sys.modules.setdefault('NOVA', package)
from NOVA import boltedJoint as joint   # noqa: E402

modulus, poisson = 1.0, 0.3
# Gauss points of a triangle, exact to degree 4
gaussA, gaussB = 0.445948490915965, 0.091576213509771
gaussPoints = np.array([[gaussA, gaussA], [1 - 2*gaussA, gaussA], [gaussA, 1 - 2*gaussA],
                        [gaussB, gaussB], [1 - 2*gaussB, gaussB], [gaussB, 1 - 2*gaussB]])
gaussWeights = 0.5 * np.array([0.223381589678011]*3 + [0.109951743655322]*3)

def shapes(points: np.ndarray) -> tuple:

    '''The six-node triangle's shape functions and their derivatives, node order as gmsh gives it.'''

    s, t = points[:, 0], points[:, 1]
    r = 1.0 - s - t
    values = np.stack([r*(2*r - 1), s*(2*s - 1), t*(2*t - 1), 4*r*s, 4*s*t, 4*t*r], axis = 1)
    zero = np.zeros_like(s)
    bySt = np.stack([np.stack([1 - 4*r, 4*s - 1, zero, 4*(r - s), 4*t, -4*t], axis = 1),
                     np.stack([1 - 4*r, zero, 4*t - 1, -4*s, 4*s, 4*(r - t)], axis = 1)], axis = 1)
    return values, bySt

def elasticity(share: float | None = None) -> np.ndarray:

    '''
    Stress from strain, in the order axial, radial, hoop, shear. A share makes the rib layer: that share of
    a plate's stiffness in the plane of the section and none round the axis.
    '''

    if share is None:
        c = modulus / ((1 + poisson)*(1 - 2*poisson))
        d = np.full((3, 3), poisson)*c + np.eye(3)*(1 - 2*poisson)*c
        out = np.zeros((4, 4))
        out[:3, :3], out[3, 3] = d, 0.5*modulus/(1 + poisson)
        return out
    out = np.zeros((4, 4))
    out[:2, :2] = share*modulus/(1 - poisson**2)*np.array([[1.0, poisson], [poisson, 1.0]])
    out[2, 2], out[3, 3] = 1e-9*modulus, 0.5*share*modulus/(1 + poisson)
    return out

def mesh(regions: list, size: float, corner: tuple, scale: float, level: float) -> tuple:

    '''
    Conforming second-order triangles over polygons that share edges: nodes, elements and each element's region.
    `size` at the corner where the wall leaves the ring, growing away from it with the wall's thickness `scale`, to a
    sixteenth of a region's thinner dimension at most, a quarter in a wall; `level` scales it all.
    '''

    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    gmsh.model.add('flange')
    occ = gmsh.model.occ
    surfaces = []
    for polygon in regions:
        # A corner two dimensions put in one place is one corner
        polygon = [q for q, before in zip(polygon, [polygon[-1], *polygon[:-1]]) if math.dist(q, before) > 1e-12]
        points = [occ.addPoint(x, r, 0.0) for x, r in polygon]
        lines = [occ.addLine(a, b) for a, b in zip(points, points[1:] + points[:1])]
        surfaces.append(occ.addPlaneSurface([occ.addCurveLoop(lines)]))
    if len(surfaces) > 1:
        _, parts = occ.fragment([(2, surfaces[0])], [(2, s) for s in surfaces[1:]])
    else:
        parts = [[(2, surfaces[0])]]
    occ.synchronize()
    for option in ('MeshSizeFromPoints', 'MeshSizeExtendFromBoundary', 'MeshSizeFromCurvature'):
        gmsh.option.setNumber(f'Mesh.{option}', 0)
    field = gmsh.model.mesh.field
    fields = [field.add('MathEval')]
    field.setString(fields[0], 'F', f'{level*size}*(1+0.25*sqrt((x-{corner[0]})^2+(y-{corner[1]})^2)/{scale})')
    for polygon in regions:
        across = np.ptp(np.array(polygon), axis = 0)
        fields.append(field.add('Box'))
        for key, value in {'VIn': level*across.min()/(16 if across[0] < 6*across[1] else 4), 'VOut': 1e3,
                           'XMin': min(q[0] for q in polygon), 'XMax': max(q[0] for q in polygon),
                           'YMin': min(q[1] for q in polygon), 'YMax': max(q[1] for q in polygon), 'ZMin': -1, 'ZMax': 1}.items():
            field.setNumber(fields[-1], key, value)
    least = field.add('Min')
    field.setNumbers(least, 'FieldsList', fields)
    field.setAsBackgroundMesh(least)
    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.setOrder(2)
    tags, coordinates, _ = gmsh.model.mesh.getNodes()
    index = np.zeros(int(tags.max()) + 1, dtype = int)
    index[tags.astype(int)] = np.arange(len(tags))
    nodes = coordinates.reshape(-1, 3)[:, :2]
    elements, owner = [], []
    for k, part in enumerate(parts):
        for dim, tag in part:
            if dim != 2:
                continue
            kinds, _, connected = gmsh.model.mesh.getElements(2, tag)
            for kind, nodesOf in zip(kinds, connected):
                assert kind == 9
                found = index[nodesOf.astype(int)].reshape(-1, 6)
                elements.append(found)
                owner.append(np.full(len(found), k))
    gmsh.finalize()
    return nodes, np.vstack(elements), np.concatenate(owner)

class Section:

    '''One solved section.'''

    def __init__(self, regions: list, materials: list, size: float, corner: tuple, scale: float, level: float, loads: list,
                 held: float):

        '''
        loads: (x, low, high, force) spreads `force` along the axis evenly over the face at x between two radii,
        each a corner of the outline; held: where the wall's far end is held along the axis.
        '''

        self.nodes, self.elements, self.owner = mesh(regions, size, corner, scale, level)
        x = self.nodes[self.elements]
        values, bySt = shapes(gaussPoints)
        jacobian = np.einsum('gdn,enk->egdk', bySt, x)
        det = np.linalg.det(jacobian)
        assert (det > 0).all() or (det < 0).all()
        byX = np.einsum('egdk,gkn->egdn', np.linalg.inv(jacobian), bySt)
        radius = np.einsum('gn,en->eg', values, x[..., 1])
        count = len(x)
        b = np.zeros((count, 6, 4, 12))
        b[:, :, 0, 0::2] = byX[:, :, 0]
        b[:, :, 1, 1::2] = byX[:, :, 1]
        b[:, :, 2, 1::2] = values[None]/radius[..., None]
        b[:, :, 3, 0::2], b[:, :, 3, 1::2] = byX[:, :, 1], byX[:, :, 0]
        d = np.stack([elasticity(m) for m in materials])[self.owner]
        weight = 2*math.pi*radius*np.abs(det)*gaussWeights
        self.stiffness = np.zeros((count, 12, 12))
        for g in range(6):
            db = np.matmul(d, b[:, g])
            self.stiffness += np.matmul(np.transpose(b[:, g], (0, 2, 1)), db*weight[:, g, None, None])
        dof = np.stack([2*self.elements, 2*self.elements + 1], axis = -1).reshape(count, 12)
        size_ = 2*len(self.nodes)
        rows, columns = np.repeat(dof, 12, axis = 1).ravel(), np.tile(dof, (1, 12)).ravel()
        k = coo_matrix((self.stiffness.ravel(), (rows, columns)), shape = (size_, size_)).tocsc()
        force = np.zeros(size_)
        for at, low, high, total in loads:
            on = np.flatnonzero((np.abs(self.nodes[:, 0] - at) < 1e-9) & (self.nodes[:, 1] > low - 1e-9) & (self.nodes[:, 1] < high + 1e-9))
            on = on[np.argsort(self.nodes[on, 1])]
            r = self.nodes[on, 1]
            assert len(on) % 2 == 1 and abs(r[0] - low) < 1e-9 and abs(r[-1] - high) < 1e-9
            share = np.zeros(len(on))
            for n in range(0, len(on) - 2, 2):
                # Consistent loads of an even pressure on a quadratic edge turned about the axis
                share[n:n + 3] += (r[n + 2] - r[n])/6*np.array([r[n], 4*r[n + 1], r[n + 2]])
            force[2*on] += total*share/share.sum()
        fixed = 2*np.flatnonzero(np.abs(self.nodes[:, 0] - held) < 1e-9)
        free = np.setdiff1d(np.arange(size_), fixed)
        self.u = np.zeros(size_)
        self.u[free] = splu(k[free][:, free]).solve(force[free])
        self.dof, self.b, self.d = dof, b, d

    def turn(self, region: int) -> float:

        '''The slope of a region's axial displacement across the radius [rad].'''

        on = np.unique(self.elements[self.owner == region])
        return float(np.polyfit(self.nodes[on, 1], self.u[2*on], 1)[0])

    def ringBending(self, radius: float, thickness: float) -> float:

        '''The bending stress in the ring along the radius, from a straight line through the radial stress over its thickness.'''

        inside = self.owner == 0
        points = self.nodes[self.elements[inside]]
        values, _ = shapes(gaussPoints)
        at = np.einsum('gn,enk->egk', values, points).reshape(-1, 2)
        stress = np.einsum('eij,egjk,ek->egi', self.d[inside], self.b[inside], self.u[self.dof[inside]])[..., 1].ravel()
        near = np.abs(at[:, 1] - radius) < 0.15*thickness
        return float(abs(np.polyfit(at[near, 0], stress[near], 1)[0])*0.5*thickness)

    def across(self, side: list, others: list, center: float) -> tuple:

        '''
        The axial force and the bending moment about a radius that the regions `side` put on `others` through
        the edge they share, per unit of circumference at that radius.
        '''

        mine, theirs = np.isin(self.owner, side), np.isin(self.owner, others)
        shared = np.intersect1d(np.unique(self.elements[mine]), np.unique(self.elements[theirs]))
        nodal = np.zeros(2*len(self.nodes))
        forces = np.einsum('eij,ej->ei', self.stiffness[mine], self.u[self.dof[mine]])
        np.add.at(nodal, self.dof[mine], forces)
        axial, radial = nodal[2*shared], nodal[2*shared + 1]
        arm = self.nodes[shared, 1] - center
        place = self.nodes[shared, 0]
        round_ = 2*math.pi*center
        return float(axial.sum())/round_, float((axial*arm).sum() - (radial*(place - place.mean())).sum())/round_

    def hoop(self, x: float, r: float) -> float:

        '''The hoop stress at a free corner, where it is the only stress: E u / r.'''

        node = int(np.argmin(np.hypot(self.nodes[:, 0] - x, self.nodes[:, 1] - r)))
        return float(modulus*self.u[2*node + 1]/self.nodes[node, 1])

def compare(name: str, ring: joint.FlangeRing, regions: list, materials: list, size: float, drawn: bool = False) -> dict:

    '''
    A ring pulled at its bolt circle and pushed at its seal's, by the method and by finite elements.

    Region 0 is the ring, with any metal that closes the jacket inside it. On a plain wall the last region is the
    wall past the hub, and the hub stands between them. The mesh is finest at the wall's root, the foot of the
    cone on a section `drawn` by NOVA.
    '''

    moment, end = 1.0, max(x for polygon in regions for x, _ in polygon)
    pull = moment/(0.5*(ring.boltCircle - ring.sealCircle))
    reach = 0.15*(ring.boltCircle - ring.sealCircle)
    patches = [(0.5*circle - reach, 0.5*circle + reach) for circle in (ring.boltCircle, ring.sealCircle)]
    # The loads' edges are corners of the ring's face, so an element ends at each
    first = regions[0]
    regions = [[*first[:1], *((0.0, r) for r in sorted(np.ravel(patches))), *first[1:]], *regions[1:]]
    corner = regions[-1][1] if drawn else (ring.thickness, 0.5*ring.bore + ring.hubBack)
    found = []
    for level in (1.0, 0.5):
        solved = Section(regions, materials, size, corner, ring.hubSmall, level,
                         [(0.0, *patches[0], -pull), (0.0, *patches[1], pull)], end)
        entry = {'turn': abs(solved.turn(0)), 'hoop': abs(solved.hoop(0.0, first[0][1])),
                 'radial': solved.ringBending(0.5*ring.bore + ring.hubBack + 0.15*ring.thickness, ring.thickness)}
        others = list(range(1, len(regions)))
        if ring.ribs is None:
            entry['hubMoment'] = abs(solved.across(others, [0], 0.5*(ring.bore + ring.hubBack))[1])
            entry['wallMoment'] = abs(solved.across([others[-1]], [others[-1] - 1], 0.5*(ring.bore + ring.hubSmall))[1])
        else:
            entry['hubMoment'] = entry['wallMoment'] = abs(solved.across(others, [0], ring.wallCenter)[1])
        found.append(entry)
    coarse, fine = found
    factors = joint.flangeFactors(ring)
    stresses = joint.flangeStresses(ring, moment, factors)
    if ring.ribs is None:
        # Past the ring the drawn section is its whole back, far thicker than the hub counted, so its wall is read at the foot
        wall = max(0.0 if drawn else 6*fine['hubMoment']/ring.hubBack**2, 6*fine['wallMoment']/ring.hubSmall**2)
    else:
        wall = ring.ribs.stresses(fine['hubMoment'], ring.wallCenter)[0]
    greatest = max(fine['hoop'], fine['radial'])
    effective = max(wall/joint.hubLimit, greatest, 0.5*(wall + greatest))
    turn = math.radians(joint.rigidityFactor)*joint.rotationIndex(ring, moment, modulus, factors) + joint.plateTurn(ring, moment, modulus)
    pairs = {'turn': (turn, fine['turn']), 'wallStress': (stresses['hub'], wall), 'ringRadial': (stresses['radial'], fine['radial']),
             'ringHoop': (stresses['tangential'], fine['hoop']), 'effective': (stresses['effective'], effective)}
    result = {'hubRatio': ring.hubBack/ring.hubSmall, 'hubLength': ring.hubLength/ring.shellLength, 'outsideOverBore': ring.outside/ring.bore,
              **{key: {'method': a, 'solved': b, 'ratio': a/b} for key, (a, b) in pairs.items()},
              'meshChange': {key: fine[key]/coarse[key] - 1 for key in fine}}
    text = '  '.join(f"{key} {result[key]['ratio']:.3f}" for key in pairs)
    print(f"{name:32s} g1/g0 {result['hubRatio']:.2f} h/h0 {result['hubLength']:.2f}  method over solution: {text}  (mesh "
          + ' '.join(f"{key} {100*value:+.1f}" for key, value in result['meshChange'].items()) + ')', flush = True)
    return result

def plain(bore: float, shell: float, ratio: float, length: float, thickness: float, outside: float, boltShare: float = 0.6,
          sealShare: float = 0.2, drawn: tuple | None = None) -> tuple:

    '''A ring on a tapered hub and a wall eight shell lengths long, the hub `length` shell lengths itself.'''

    h = length*math.sqrt(bore*shell)
    back = ratio*shell
    room = 0.5*(outside - bore)
    ring = joint.FlangeRing(bore, outside, thickness, back, shell, h, bore + 2*boltShare*room, bore + 2*sealShare*room)
    a, end = 0.5*bore, thickness + h + 8*math.sqrt(bore*shell)
    regions = [[(0, a), (0, 0.5*outside), (thickness, 0.5*outside), (thickness, a + back), (thickness, a)]]
    if h > 0:
        regions.append([(thickness, a), (thickness, a + back), (thickness + h, a + shell), (thickness + h, a)])
    regions.append([(thickness + h, a), (thickness + h, a + shell), (end, a + shell), (end, a)])
    return ring, regions, [None]*len(regions)

def ribbed(bore: float, shell: float, depth: float, share: float, thickness: float, outside: float, closure: float,
           hotWall: float) -> tuple:

    '''
    A ring on a shell with ribs inside it. The jacket's end is closed by solid metal over `closure`, shell to gas
    side; past it come the ribs. The hot wall under them is left out, as the method leaves it out.
    '''

    ribs = joint.RibbedWall(shell, depth, share)
    room = 0.5*(outside - bore)
    ring = joint.FlangeRing(bore, outside, thickness, shell, shell, 0.0, bore + 1.2*room, bore + 0.4*room, ribs)
    a, end = 0.5*bore, thickness + 8*math.sqrt(bore*ribs.thickness)
    solid = min(closure, thickness)
    regions = [[(0, a - depth - hotWall), (0, 0.5*outside), (thickness, 0.5*outside), (thickness, a + shell), (thickness, a), (solid, a),
                (solid, a - depth), (solid, a - depth - hotWall)],
               [(thickness, a), (thickness, a + shell), (end, a + shell), (end, a)],
               [(solid, a - depth), (solid, a), *([(thickness, a)] if solid < thickness else []), (end, a), (end, a - depth)]]
    return ring, regions, [None, None, share]

def drawnCase(bore: float, shell: float, thickness: float, outside: float, circle: float, seal: float) -> tuple:

    '''The section NOVA draws: the ring's back a 45 degree cone from its edge to the neck, all of it metal.'''

    room = 0.5*(outside - bore)
    back = min(0.5*(circle - bore), joint.widestHub*shell)
    ring = joint.FlangeRing(bore, outside, thickness, back, shell, back - shell, circle, seal)
    a, foot = 0.5*bore, thickness + room - shell
    end = foot + 8*math.sqrt(bore*shell)
    regions = [[(0, a), (0, 0.5*outside), (thickness, 0.5*outside), (thickness, a)],
               [(thickness, a), (thickness, 0.5*outside), (foot, a + shell), (foot, a)],
               [(foot, a), (foot, a + shell), (end, a + shell), (end, a)]]
    return ring, regions, [None]*3

cases = {
    # The worked example's flange, then tapered hubs of the appendix's usual proportions on a thin shell:
    # bore, wall, g1/g0, h/h0, ring thickness, outside
    'plain': {
        'worked example, one thickness': (16.0, 0.75, 1.0, 0.0, 1.75, 22.0),
        'thin shell, one thickness':     (2.0, 0.01, 1.0, 0.0, 0.06, 2.4),
        'thin shell, hub 2, long':       (2.0, 0.01, 2.0, 1.0, 0.06, 2.4),
        'thin shell, hub 3, long':       (2.0, 0.01, 3.0, 1.0, 0.06, 2.4),
        'thin shell, hub 2, short':      (2.0, 0.01, 2.0, 0.4, 0.06, 2.4),
        'thin shell, hub 4, longer':     (2.0, 0.01, 4.0, 1.6, 0.06, 2.4)},
    # bore, shell, rib depth and share, ring thickness, outside, solid end, hot wall [m]
    'ribbed': {
        'shipped extension':             (0.6725, 0.002, 0.016, 0.061, 0.0150, 0.7163, 0.0150, 0.001),
        'shipped, wider ribs':           (0.6725, 0.002, 0.016, 0.300, 0.0150, 0.7163, 0.0150, 0.001),
        'large engine':                  (2.7698, 0.002, 0.037, 0.165, 0.0100, 2.8137, 0.0060, 0.001)},
    # bore, wall, ring thickness, outside, bolt circle, seal circle [m]
    'drawn': {
        'shipped injector':              (0.180, 0.0054, 0.0485, 0.2479, 0.2129, 0.1929),
        'methane booster':               (0.340, 0.0150, 0.1000, 0.4639, 0.3889, 0.3529)}}

def solveCase(kind: str, name: str) -> tuple:

    '''One case, for a process of its own.'''

    dimensions = cases[kind][name]
    ring, regions, materials = {'plain': plain, 'ribbed': ribbed, 'drawn': drawnCase}[kind](*dimensions)
    return kind, name, compare(name, ring, regions, materials, min(dimensions[1]/3, ring.thickness/12), kind == 'drawn')

def main() -> None:

    '''Every case, four at a time, written as a results file.'''

    results = {kind: {} for kind in cases}
    with concurrent.futures.ProcessPoolExecutor(4) as pool:
        waiting = [pool.submit(solveCase, kind, name) for kind in cases for name in cases[kind]]
        for done in waiting:
            kind, name, result = done.result()
            results[kind][name] = result
    if len(sys.argv) > 1:
        with open(sys.argv[1], 'w', encoding = 'utf-8', newline = '\n') as handle:
            json.dump(results, handle, indent = 1)
            handle.write('\n')

if __name__ == '__main__':
    main()
