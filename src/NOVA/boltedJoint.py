# -- NOVA: Bolted Flange Joints -- #

'''

The strength of a bolted flange: its ring, its hub, its bolts and the threads they hold in.

**The flange** is the integral flange of ASME BPVC Section VIII Division 1, Mandatory Appendix 2 (the
Taylor Forge method): a flat ring on a hub that tapers into a shell. The bolts pull at one circle and
the pressure and the seal push at others, so the ring turns, and the hub and the shell resist it. With
B the bore, C the bolt circle, G the seal's circle, g1 and g0 the hub's thickness at the ring and at the
shell, and h the hub's length, the moments on the ring are

    firing     M = H_D h_D + H_T h_T + H_G h_G
    bolted up  M = W h_G

    H_D = pi/4 B^2 P + F + 4 M_e / G     h_D = (C - B - g1) / 2
    H_T = pi/4 (G^2 - B^2) P             h_T = (h_D + g1/2 + h_G) / 2
    H_G = W - H_D - H_T                  h_G = (C - G) / 2

and the stresses, with the shape factors F, V, f, T, U, Y and Z of the appendix,

    S_H = f M / (L g1^2 B)     S_R = (4 t e/3 + 1) M / (L t^2 B)     S_T = Y M / (t^2 B) - Z S_R

against 1.5 S along the hub, S in the ring and S on the mean of the hub's and either of the ring's. The
rigidity index J holds the ring's turn to 0.3 degrees, what a seal is taken to stand. The hub factors are
the appendix's own equations (Table 2-7.1) rather than its charts.

**A wall with ribs.** A flange round a cooling jacket's end runs into the shell and the ribs under it, which bend
as one T section: with a shell t_s thick over ribs of height h that fill a share s of the circumference, the
section's I is many times the bare shell's. The ribs do nothing in hoop. The appendix's cylinder has one
thickness for both, so the wall is put in as the cylinder that has the same two stiffnesses, a thickness
g = sqrt(12 I / t_s) and a modulus t_s / g of the alloy's. d, which weighs the ring against the wall, scales
by that ratio, and so does J. The wall's bending moment, S_H g^2 / 6, is then put back on the T section, and
the shear it passes through the ribs, beta times it, on the ribs' least width. The hot wall past the ribs is not
counted: it runs at the alloy's limit and yields at each firing. The coolant's own load in the ribs is not
added either.

**Far-apart bolts** load the ring unevenly between them. Past a spacing of 2 a + t, a being the bolt's diameter,
the moments grow by B_sc = sqrt(B_s / (2 a + t)), and the spacing stays under 2 a + 6 t / (m + 0.5) (Appendix 2,
2-3 and 2-5).

Four things are taken otherwise than the appendix takes them, all on the safe side. The bolts pull with their
greatest preload, not with the least a gasket asks for, since a joint that closes metal to metal keeps what it is
tightened to. The clamping force is taken at the seal's circle, though the face carries it on a land outside the
seal, nearer the bolts. The end load's tension in the wall, which the appendix leaves out, is added to S_H, since
a flight wall is sized to its pressure and has little to spare. And the appendix's ring turns as a rigid section,
where a thin one also bends as a plate between the wall and the bolts; that slope is added to the turn.

**The seal** sits in a gland, so the faces close metal to metal and the depth of the gland sets its
squeeze. Two kinds are held, `assets/flangeJoints.json`: an O-ring by Parker's face seal glands, and a
metal C-ring by Technetics' catalog. Pressure helps either to seal, so neither asks the bolts for more
as it rises: the appendix's m and y are 0, and a C-ring's own seating load stands instead of them. G is the
gland's outside, the farthest the pressure reaches.

**The bolts** follow NASA-STD-5020B. The nominal preload is `preloadShare` of the bolt's yield on its
stress area; lubricated and torqued it varies by a quarter either way (Table 3) and relaxes by 5 percent
(Table 1). A bolt in the part has five margins or four:

    separation   P_min - seal   against  1.15 x 1.40 x the load          (eq. 19)
    yield        eq. 15 or 16, whichever of separation and yield comes first
    ultimate     eq. 6 or 7, whichever of separation and rupture comes first
    threads      the greatest preload on the threads in the part's own metal, in shear

1.40 is NASA-STD-5012C's factor on separation where it is safety critical and 1.15 the fitting factor
NASA-STD-5020B asks of a joint that must not part. The share of the load a bolt feels, phi, comes from
the stiffness of the bolt and of the 30 degree cone of metal round it (Shigley's Mechanical Engineering
Design, eq. 8-20).

**The threads** are cut in the part, so a bolt needs no nut and nothing behind the flange. The engagement
is what makes the bolt break before the threads strip (NASA-STD-5020B, 4.7.4), on half the cylinder at
the thread's diameter, and never under 1.5 diameters.

`sizeJoint` goes through the bolts and takes the joint with the least metal in its ring.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**The flange method is validated against a published worked example.** tests/testInterfaceFlange.py
repeats Pressure Vessel Engineering's Appendix 2 calculation of a 16 inch integral flange ("Loads on
Flanges", pages 12 to 14): the loads, arms, moments, factors, stresses and rigidity agree within the
digits it prints. At a hub of one thickness F and V come to 0.908920 and 0.550103, the constants the
appendix gives.

**Cross-checked against finite elements** in validation/interfaceFlange, an elastic solution of eleven
sections. The stress a ring is sized by is 0.95 to 1.11 times the solution's on tapered hubs and on a
jacket's shell and ribs, and 1.26 and 1.72 times on two sections drawn with a cone behind the ring. The
solution turns a ring up to 15 percent farther than the method, which `turnAllowance` covers.

**Not validated:** how the clamping force and the preload share themselves out in a printed ring with
tapped holes; the change of preload with temperature, which is not counted; the threads' strength in a
printed alloy, which `threadShare` takes conservatively from the shear area alone. A torque-tension test
and a proof test of the bolted joint would close them.

Lengths are meters, forces newtons and stresses pascals.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
from dataclasses import dataclass
from functools import lru_cache

# Third-party imports
import numpy as np

# Local imports
from .errors import InvalidInputError
from .structuralMargins import Margin, SafetyFactors

__all__ = ['FLANGESEALS', 'Bolts', 'FlangeRing', 'Joint', 'RibbedWall', 'Seal', 'boltGrades', 'boltSizes', 'chooseSeal',
           'flangeFactors', 'flangeMoments', 'flangeStresses', 'hubFactors', 'plateTurn', 'ringFactors', 'rotationIndex',
           'sealSections', 'sizeJoint', 'spacingFactor', 'widestSpacing']

# What a flange's gland can hold
FLANGESEALS = ('cRing', 'oRing')

INCH = 0.0254                   # [m]
POUNDPERINCH = 4.4482216152605 / INCH   # [N/m]
model = 'interfaceFlange'       # the entry in docs/validationStatus.json these margins stand on

preloadShare = 0.65             # [-] of the bolt's yield, the nominal preload
preloadScatter = 0.25           # [-] either way, lubricated and torqued (NASA-STD-5020B Table 3)
preloadRelaxation = 0.05        # [-] of the least initial preload (NASA-STD-5020B Table 1)
separationFactor = 1.40         # [-] NASA-STD-5012C Table 1, joint separation, safety critical
fittingFactor = 1.15            # [-] NASA-STD-5020B 4.2.2, a separation-critical joint
threadShare = 0.5               # [-] of the cylinder at the thread's diameter, the area that shears
shearYield = 1.0 / math.sqrt(3.0)   # [-] of the yield, von Mises
leastEngagement = 1.5           # [-] thread diameters
leastBolts = 8                  # [-]
leastSpacing = 2.5              # [-] bolt diameters between neighbors round the circle
smallestBolt = 6e-3             # [m] the smallest thread taken where none is named, since a smaller one is easily overtightened
edgeDistance = 1.25             # [-] bolt diameters from a hole's center to the flange's edge
gasketMaterialFactor = 0.0      # [-] the appendix's m for a seal the pressure energizes
land = 3e-3                     # [m] of flat face on either side of the gland
rigidityFactor = 0.3            # [-] K_I of an integral flange
turnAllowance = 1.2             # [-] by which finite elements turn a ring farther than the method does, at the most
steelModulus = 200e9            # [Pa] of the bolts
hubLimit = 1.5                  # [-] on the stress along the hub, a bending stress in a section that can redistribute it
widestHub = 5.0                 # [-] g1 over g0 at which the appendix's charts end
thinnestRing = 4e-3             # [m]
thickestRing = 0.25             # [-] of the bore, where the ring is called impossible

#----------------------------------------------------------------------#
# -- The integral flange (ASME BPVC VIII-1, Mandatory Appendix 2) -- #
#----------------------------------------------------------------------#

@dataclass(frozen = True)
class RibbedWall:

    '''

    A shell with ribs along its inside, per unit of its circumference.

    Attributes:
    -----------
    shell, depth : float
        The shell's thickness and the ribs' height [m].
    share : float
        Of the circumference the ribs fill where they are narrowest [-].

    '''

    shell: float
    depth: float
    share: float

    @property
    def center(self) -> float:

        '''From the shell's outside to the section's centroid [m].'''

        return (0.5 * self.shell**2 + self.share * self.depth * (self.shell + 0.5 * self.depth)) / self.area

    @property
    def inertia(self) -> float:

        '''The section's second moment of area per unit of circumference [m^3].'''

        middle = self.center
        return (self.shell**3 / 12.0 + self.shell * (middle - 0.5 * self.shell)**2 + self.share * self.depth**3 / 12.0
                + self.share * self.depth * (self.shell + 0.5 * self.depth - middle)**2)

    @property
    def area(self) -> float:

        '''Of the section per unit of circumference [m].'''

        return self.shell + self.share * self.depth

    @property
    def thickness(self) -> float:

        '''Of the plain cylinder that bends and stretches in the same proportion [m].'''

        return math.sqrt(12.0 * self.inertia / self.shell)

    @property
    def softness(self) -> float:

        '''That cylinder's modulus over the alloy's [-].'''

        return self.shell / self.thickness

    def stresses(self, moment: float, radius: float) -> tuple:

        '''

        The bending stress at the section's farther face and the shear in the ribs [Pa] where a moment per
        unit of circumference [N] runs into the wall, at its radius [m].

        '''

        middle, inertia = self.center, self.inertia
        across = moment * 1.285 / math.sqrt(radius * self.thickness)
        return (moment * max(middle, self.shell + self.depth - middle) / inertia,
                across * self.shell * (middle - 0.5 * self.shell) / (inertia * self.share))

@dataclass(frozen = True)
class FlangeRing:

    '''

    An integral flange's section [m].

    Attributes:
    -----------
    bore, outside : float
        Diameters.
    thickness : float
        Of the ring.
    hubBack, hubSmall, hubLength : float
        The hub's thickness at the ring and at the shell, and its length.
    boltCircle, sealCircle : float
        Diameters the bolts pull at and the seal's reaction acts at.
    ribs : RibbedWall | None
        The wall the ring stands on where it is a jacket's shell; the hub is then the shell alone.

    '''

    bore:       float
    outside:    float
    thickness:  float
    hubBack:    float
    hubSmall:   float
    hubLength:  float
    boltCircle: float
    sealCircle: float
    ribs:       RibbedWall | None = None

    @property
    def wall(self) -> tuple:

        '''The wall as a plain cylinder: its thickness [m] and its modulus over the ring's [-].'''

        return (self.hubSmall, 1.0) if self.ribs is None else (self.ribs.thickness, self.ribs.softness)

    @property
    def shellLength(self) -> float:

        '''sqrt(B g0), the length over which the shell carries the ring's moment away [m].'''

        return math.sqrt(self.bore * self.wall[0])

    @property
    def wallCenter(self) -> float:

        '''The radius the wall carries the end load at [m].'''

        if self.ribs is None:
            return 0.5 * (self.bore + self.hubBack)
        return 0.5 * self.bore + self.hubSmall - self.ribs.center

def ringFactors(ratio: float) -> tuple:

    '''The ring's factors T, U, Y and Z at an outside over bore of `ratio` (Fig. 2-7.1, Poisson's ratio 0.3).'''

    square, log = ratio**2, math.log10(ratio)
    top = square * (1.0 + 8.55246 * log) - 1.0
    return (top / ((1.04720 + 1.9448 * square) * (ratio - 1.0)),
            top / (1.36136 * (square - 1.0) * (ratio - 1.0)),
            (0.66845 + 5.71690 * square * log / (square - 1.0)) / (ratio - 1.0),
            (square + 1.0) / (square - 1.0))

def hubFactors(ratio: float, length: float) -> tuple:

    '''

    The integral hub's factors F, V and f (Table 2-7.1, Poisson's ratio 0.3).

    The table solves the hub's bending by three trial functions, and writes the three 3 by 3 systems
    out by Cramer's rule; they are solved here.

    Parameters:
    -----------
    ratio : float
        g1 / g0, the hub's thickness at the ring over the shell's [-].
    length : float
        h / h0, the hub's length over sqrt(B g0) [-].

    Returns:
    --------
    tuple
        F and V of the ring's equations, and f, the stress at the hub's small end over that at its
        large end, no less than 1.

    '''

    if ratio - 1.0 < 1e-6 or length < 1e-4:
        # A shell of one thickness has a closed form, which the table's trial functions come within half a percent of
        return 0.908920, 0.550103, 1.0
    a, c = ratio - 1.0, 43.68 * length**4
    c1, c2, c3 = 1/3 + a/12, 5/42 + 17*a/336, 1/210 + a/360
    c4 = 11/360 + 59*a/5040 + (1 + 3*a)/c
    c5 = 1/90 + 5*a/1008 - (1 + a)**3/c
    c6 = 1/120 + 17*a/5040 + 1/c
    c7 = 215/2772 + 51*a/1232 + (60/7 + 225*a/14 + 75*a**2/7 + 5*a**3/2)/c
    c8 = 31/6930 + 128*a/45045 + (6/7 + 15*a/7 + 12*a**2/7 + 5*a**3/11)/c
    c9 = 533/30240 + 653*a/73920 + (1/2 + 33*a/14 + 39*a**2/28 + 25*a**3/84)/c
    c10 = 29/3780 + 3*a/704 - (1/2 + 33*a/14 + 81*a**2/28 + 13*a**3/12)/c
    c11 = 31/6048 + 1763*a/665280 + (1/2 + 6*a/7 + 15*a**2/28 + 5*a**3/42)/c
    c12 = 1/2925 + 71*a/300300 + (8/35 + 18*a/35 + 156*a**2/385 + 6*a**3/55)/c
    c13 = 761/831600 + 937*a/1663200 + (1/35 + 6*a/35 + 11*a**2/70 + 3*a**3/70)/c
    c14 = 197/415800 + 103*a/332640 - (1/35 + 6*a/35 + 17*a**2/70 + a**3/10)/c
    c15 = 233/831600 + 97*a/554400 + (1/35 + 3*a/35 + a**2/14 + 2*a**3/105)/c
    (c17, c18, c19), (c20, c21, c22), (c23, c24, c25) = np.linalg.solve(
        np.array([[c1, c2, c3], [c2, c7, c8], [c3, c8, c12]]), np.array([[c4, c5, c6], [c9, c10, c11], [c13, c14, c15]]))
    quarter = c / 4.0
    c26, c29, c30 = -quarter**0.25, -quarter**0.5, -quarter**0.75
    c27 = c20 - c17 - 5/12 + c17*c26
    c28 = c22 - c19 - 1/12 + c19*c26
    c31, c32 = 3*a/2 - c17*c30, 1/2 - c19*c30
    c33 = 0.5*c26*c32 + c28*c31*c29 - (0.5*c30*c28 + c32*c27*c29)
    c34, c35 = 1/12 + c18 - c21 - c18*c26, c18*c30
    c36 = (c28*c35*c29 - c32*c34*c29)/c33
    c37 = (0.5*c26*c35 + c34*c31*c29 - (0.5*c30*c34 + c35*c27*c29))/c33
    e1 = c17*c36 + c18 + c19*c37
    e2 = c20*c36 + c21 + c22*c37
    e3 = c23*c36 + c24 + c25*c37
    e4 = 1/4 + c37/12 + c36/4 - e3/5 - 3*e2/2 - e1
    e5 = e1*(1/2 + a/6) + e2*(1/4 + 11*a/84) + e3*(1/70 + a/105)
    e6 = e5 - c36*(7/120 + a/36 + 3*a/c) - 1/40 - a/72 - c37*(1/60 + a/120 + 1/c)
    return (-e6 / ((c/2.73)**0.25 * (1 + a)**3 / c), e4 / ((2.73/c)**0.25 * (1 + a)**3), max(1.0, c36/(1 + a)))

def flangeFactors(ring: FlangeRing) -> dict:

    '''Every shape factor of the appendix for one flange, by the letter it gives it; d in m^3 and e in 1/m.'''

    length, (thick, softness) = ring.shellLength, ring.wall
    F, V, f = hubFactors(ring.hubBack / ring.hubSmall, ring.hubLength / length)
    T, U, Y, Z = ringFactors(ring.outside / ring.bore)
    d, e, t = softness * U / V * length * thick**2, F / length, ring.thickness
    return {'F': F, 'V': V, 'f': f, 'T': T, 'U': U, 'Y': Y, 'Z': Z, 'd': d, 'e': e, 'L': (t * e + 1.0) / T + t**3 / d}

def flangeMoments(ring: FlangeRing, pressure: float, clamp: float, axialForce: float = 0.0, bendingMoment: float = 0.0,
                  firingClamp: float | None = None) -> dict:

    '''

    The loads on a flange and the moments they turn its ring with.

    Parameters:
    -----------
    ring : FlangeRing
        The flange's section.
    pressure : float
        Inside the seal [Pa].
    clamp : float
        What all the bolts pull with, bolted up [N].
    axialForce, bendingMoment : float
        On the joint from outside, tension positive [N, N m]. The moment counts as the axial force that
        pulls as hard at the seal's circle, 4 M / G.
    firingClamp : float | None
        What the bolts pull with under pressure [N]; None keeps `clamp`.

    Returns:
    --------
    dict
        'hydrostatic', the load that parts the joint, with its shares 'onBore' and 'onFace'; 'arms', h_D,
        h_T and h_G [m]; and 'firing' and 'boltedUp', the moments [N m].

    '''

    half = 0.5 * (ring.boltCircle - ring.bore)
    toSeal = 0.5 * (ring.boltCircle - ring.sealCircle)
    toHub = 0.5 * ring.boltCircle - ring.wallCenter
    toFace = 0.5 * (half + toSeal)
    onBore = 0.25 * math.pi * ring.bore**2 * pressure + axialForce + 4.0 * abs(bendingMoment) / ring.sealCircle
    onFace = 0.25 * math.pi * (ring.sealCircle**2 - ring.bore**2) * pressure
    load = onBore + onFace
    held = max((clamp if firingClamp is None else firingClamp) - load, 0.0)
    return {'hydrostatic': load, 'onBore': onBore, 'onFace': onFace, 'arms': (toHub, toFace, toSeal),
            'firing': onBore * toHub + onFace * toFace + held * toSeal, 'boltedUp': clamp * toSeal}

def flangeStresses(ring: FlangeRing, moment: float, factors: dict | None = None, endLoad: float = 0.0) -> dict:

    '''

    The stresses a moment [N m] puts in a flange [Pa], with the tension an end load [N] adds along its wall.

    Returns:
    --------
    dict
        'hub', along the hub, or in the ribbed wall it stands on; 'radial' and 'tangential', in the ring;
        'ribShear', in the ribs; and 'effective', the one stress that meets the alloy's allowable where every
        one of the appendix's limits is met.

    '''

    k = flangeFactors(ring) if factors is None else factors
    t, B, shear = ring.thickness, ring.bore, 0.0
    if ring.ribs is None:
        hub = k['f'] * moment / (k['L'] * ring.hubBack**2 * B)
    else:
        hub, shear = ring.ribs.stresses(moment / (6.0 * k['L'] * B), ring.wallCenter)
    hub += endLoad / (2.0 * math.pi * ring.wallCenter * (ring.hubSmall if ring.ribs is None else ring.ribs.area))
    radial = (4.0 * t * k['e'] / 3.0 + 1.0) * moment / (k['L'] * t**2 * B)
    tangential = k['Y'] * moment / (t**2 * B) - k['Z'] * radial
    return {'hub': hub, 'radial': radial, 'tangential': tangential, 'ribShear': shear,
            'effective': max(hub / hubLimit, radial, tangential, 0.5 * (hub + max(radial, tangential)), shear / shearYield)}

def rotationIndex(ring: FlangeRing, moment: float, modulus: float, factors: dict | None = None) -> float:

    '''The rigidity index J, 1 where the ring turns by the 0.3 degrees the appendix allows an integral flange.'''

    k, (thick, softness) = flangeFactors(ring) if factors is None else factors, ring.wall
    return 52.14 * k['V'] * moment / (k['L'] * softness * modulus * thick**2 * rigidityFactor * ring.shellLength)

def plateTurn(ring: FlangeRing, moment: float, modulus: float) -> float:

    '''

    How far a ring bends as a plate between its wall and the bolts [rad]: the slope at the bolt circle of a plate
    held at the wall, the moment even as far as the seal and falling to nothing at the bolts.

    '''

    root = 0.5 * ring.bore + ring.hubBack
    lever = max(0.5 * ring.sealCircle - root, 0.0) + 0.25 * (ring.boltCircle - ring.sealCircle)
    return moment / (math.pi * ring.boltCircle) * lever * 12.0 * 0.91 / (modulus * ring.thickness**3)

def spacingFactor(spacing: float, boltDiameter: float, thickness: float) -> float:

    '''B_sc, what the moments grow by where the bolts stand far apart (Appendix 2, 2-3), no less than 1.'''

    return max(1.0, math.sqrt(spacing / (2.0 * boltDiameter + thickness)))

def widestSpacing(boltDiameter: float, thickness: float) -> float:

    '''The most the bolts may stand apart [m] (Appendix 2, 2-3).'''

    return 2.0 * boltDiameter + 6.0 * thickness / (gasketMaterialFactor + 0.5)

#----------------------------------------------------------------------#
# -- Seals and bolts -- #
#----------------------------------------------------------------------#

@lru_cache(maxsize = 1)
def _catalog() -> dict:

    '''The bolts, grades and seals, as their sources print them.'''

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'assets', 'flangeJoints.json')
    with open(path, encoding = 'utf-8') as handle:
        return json.load(handle)

def boltSizes() -> list:

    '''The metric coarse threads held, as `flangeBoltSize` names them.'''

    return list(_catalog()['bolts']['pitch'])

def boltGrades() -> list:

    '''The bolt grades held, as `flangeBoltGrade` names them.'''

    return [name for name, value in _catalog()['grades'].items() if isinstance(value, dict)]

def sealSections(kind: str) -> list:

    '''The sections a seal comes in, as `flangeSealSection` names them, in inches.'''

    return [row['section'] for row in _catalog()[kind]['sections']]

@dataclass(frozen = True)
class Seal:

    '''

    A seal in its gland [m].

    Attributes:
    -----------
    kind, section : str
        What it is, and its section in inches as its source names it.
    size : str | None
        An O-ring's AS568 dash number; None where the standard has none this large.
    depth, width : float
        Of the gland.
    outside : float
        The gland's outside diameter.
    seatingLoad : float
        To close the faces on it, along its circumference [N/m].

    '''

    kind:        str
    section:     str
    size:        str | None
    depth:       float
    width:       float
    outside:     float
    seatingLoad: float = 0.0

    @property
    def label(self) -> str:

        '''The seal in words.'''

        name = 'metal C-ring' if self.kind == 'cRing' else 'O-ring'
        return f'{name}, {self.section} in section' + (f', AS568-{self.size}' if self.size else '')

    @property
    def load(self) -> float:

        '''To close the faces on the whole seal [N].'''

        return self.seatingLoad * math.pi * self.outside

def chooseSeal(kind: str, innerDiameter: float, section: str | None = None) -> Seal:

    '''

    The seal and gland that fit outside a diameter.

    An O-ring in a gland under internal pressure stands against the gland's outside, so the smallest AS568
    ring whose gland clears `innerDiameter` is taken and the gland drawn to it: its outside is the ring's
    mean outside less 0.5 percent, half the squeeze Parker allows. Past the standard's largest ring the
    gland is drawn to a ring cut to length. A C-ring is made to its groove.

    Parameters:
    -----------
    kind : str
        One of `FLANGESEALS`.
    innerDiameter : float
        The least the gland's inside may be [m].
    section : str | None
        As `sealSections` names it; None takes the first of 0.139, 0.210 and 0.275 in the standard has a ring
        for, or a 0.125 in C-ring.

    Raises:
    -------
    InvalidInputError
        For a section that is not held, or a C-ring outside its section's range.

    '''

    rows = {row['section']: row for row in _catalog()[kind]['sections']}
    if section is not None and section not in rows:
        raise InvalidInputError(message = f'flangeSealSection names no {kind} section NOVA holds: {section!r}.',
                                parameterName = 'flangeSealSection', value = section, validRange = ', '.join(rows))
    if kind == 'cRing':
        row = rows[section or '0.125']
        outside = innerDiameter + 2.0 * INCH * row['width']
        ring = outside / INCH - row['clearance'] - 2.0 * _catalog()['cRing']['plating']
        if ring < row['least'] or (row['most'] is not None and ring > row['most']):
            most = 'up' if row['most'] is None else f"to {row['most']:g}"
            raise InvalidInputError(message = f"A {row['section']} in C-ring comes from {row['least']:g} in {most} and this joint takes "
                                              f'{ring:.2f} in.',
                                    parameterName = 'flangeSealSection', value = section, validRange = 'another section')
        return Seal(kind, row['section'], None, INCH * row['depth'], INCH * row['width'], outside, POUNDPERINCH * row['load718'])

    def gland(row: dict, ringInside: float) -> float:

        '''The gland's outside for an O-ring of an inside diameter [in].'''

        mean = ringInside + 2.0 * row['width']
        return mean - min(0.005 * mean, 0.030)

    chosen = None
    for name in ([section] if section else ['0.139', '0.210', '0.275']):
        row = rows[name]
        width = 0.5 * sum(row['widthGas'])
        fits = [(dash, gland(row, inside)) for dash, inside in row['sizes']
                if INCH * (gland(row, inside) - 2.0 * width) >= innerDiameter - 1e-9]
        if fits:
            chosen = (row, str(min(fits, key = lambda entry: entry[1])[0]), min(entry[1] for entry in fits))
            break
        chosen = (row, None, innerDiameter / INCH + 2.0 * width)
    row, size, outside = chosen
    return Seal(kind, row['section'], size, INCH * 0.5 * sum(row['depth']), INCH * 0.5 * sum(row['widthGas']), INCH * outside)

@dataclass(frozen = True)
class Bolts:

    '''

    A circle of equal bolts.

    Attributes:
    -----------
    size, grade : str
        The thread, 'M8', and the alloy.
    count : int
        Round the circle.
    diameter, pitch : float
        Of the thread [m].
    yieldStrength, ultimate : float
        At room temperature [Pa].

    '''

    size:          str
    grade:         str
    count:         int
    diameter:      float
    pitch:         float
    yieldStrength: float
    ultimate:      float

    @classmethod
    def named(cls, size: str, grade: str, count: int) -> 'Bolts':

        '''The bolts of a size and grade held in the table.'''

        table, grades = _catalog()['bolts']['pitch'], boltGrades()
        if size not in table:
            raise InvalidInputError(message = f'flangeBoltSize names no thread NOVA holds: {size!r}.',
                                    parameterName = 'flangeBoltSize', value = size, validRange = ', '.join(table))
        if grade not in grades:
            raise InvalidInputError(message = f'flangeBoltGrade names no grade NOVA holds: {grade!r}.',
                                    parameterName = 'flangeBoltGrade', value = grade, validRange = ', '.join(grades))
        strength = _catalog()['grades'][grade]
        return cls(size, grade, int(count), 1e-3 * float(size[1:]), 1e-3 * table[size], 1e6 * strength['yield'],
                   1e6 * strength['ultimate'])

    @property
    def area(self) -> float:

        '''The stress area of one bolt [m^2].'''

        return 0.25 * math.pi * (self.diameter - 0.9382 * self.pitch)**2

    @property
    def tapDrill(self) -> float:

        '''The hole its thread is cut in [m].'''

        return self.diameter - self.pitch

    @property
    def preload(self) -> float:

        '''The nominal preload of one bolt [N].'''

        return preloadShare * self.yieldStrength * self.area

    @property
    def most(self) -> float:

        '''The greatest preload of one bolt [N], eq. 3 of NASA-STD-5020B.'''

        return (1.0 + preloadScatter) * self.preload

    @property
    def least(self) -> float:

        '''The least preload of one bolt once it has relaxed [N], eqs. 2 and 4 of NASA-STD-5020B.'''

        return (1.0 - preloadRelaxation) * (1.0 - preloadScatter) * self.preload

    def engagement(self, parentYield: float) -> float:

        '''The thread in the part that yields no sooner than the bolt [m], and no less than 1.5 diameters.'''

        strips = self.area * self.yieldStrength / (threadShare * math.pi * self.diameter * shearYield * parentYield)
        return max(leastEngagement * self.diameter, strips)

    def loadShare(self, grip: float, engagement: float, modulus: float) -> float:

        '''

        phi, the share of the load on the joint a bolt feels while the faces stay shut [-], for a clamped
        thickness [m] of the softer metal's modulus [Pa]. The bolt stretches over the grip and a third of
        its engagement. The clamped metal is a 30 degree cone from a washer of 1.5 diameters.

        '''

        d = self.diameter
        clamped = 0.5774 * math.pi * modulus * d / math.log((1.155 * grip + 0.5 * d) * 2.5 * d / ((1.155 * grip + 2.5 * d) * 0.5 * d))
        bolt = steelModulus * self.area / (grip + engagement / 3.0)
        return bolt / (bolt + clamped)

#----------------------------------------------------------------------#
# -- The joint -- #
#----------------------------------------------------------------------#

@dataclass(frozen = True)
class Joint:

    '''

    A sized flange: its ring, seal and bolts, what loads it and how it stands.

    Attributes:
    -----------
    ring : FlangeRing
    seal : Seal
    bolts : Bolts
    engagement : float
        Of the thread in the part [m].
    loads : dict
        From `flangeMoments`, with 'clampMost' and 'clampLeast', every bolt's greatest and least preload [N].
    stresses : dict
        'boltedUp' and 'firing', each from `flangeStresses` [Pa].
    rotation : float
        The ring's turn over the 0.3 degrees a seal is taken to stand, the greater of the two conditions' [-].
    share : float
        phi, of the load on the joint, what the bolts feel [-].
    pressure : float
        Inside the seal [Pa].

    '''

    ring:       FlangeRing
    seal:       Seal
    bolts:      Bolts
    engagement: float
    loads:      dict
    stresses:   dict
    rotation:   float
    share:      float
    pressure:   float = 0.0

    @property
    def effective(self) -> float:

        '''The ring's effective stress in the worse condition [Pa].'''

        return max(found['effective'] for found in self.stresses.values())

    @property
    def metalArea(self) -> float:

        '''Of the ring outside its bore, a half section [m^2].'''

        return 0.5 * (self.ring.outside - self.ring.bore) * self.ring.thickness

    @property
    def label(self) -> str:

        '''The bolts in words.'''

        return f'{self.bolts.count} x {self.bolts.size} {self.bolts.grade}'

    def margins(self, body: str, yieldStrength: float, ultimate: float | None, factors: SafetyFactors = SafetyFactors()) -> list:

        '''

        The joint's margins of safety.

        Parameters:
        -----------
        body : str
            What the joint is called.
        yieldStrength, ultimate : float
            Of the part's alloy at the flange's temperature [Pa]; no ultimate leaves its checks out.

        '''

        found = []
        for name, check in (('boltedUp', 'ring and hub bolted up'), ('firing', 'ring and hub firing')):
            stress = self.stresses[name]['effective']
            found.append(Margin(body, check, 'yield', stress, yieldStrength, factors.onYield, model))
            if ultimate is not None:
                found.append(Margin(body, check, 'ultimate', stress, ultimate, factors.onUltimate, model))
        bolts, count = self.bolts, self.bolts.count
        load = self.loads['hydrostatic'] / count
        name = f'{body} bolts'
        if load > 0.0:
            clamp = bolts.least - self.seal.load / count
            found.append(Margin(name, 'faces parting', 'separation', load / bolts.area, max(clamp, 1e-9) / bolts.area,
                                separationFactor * fittingFactor, model))
            parts = bolts.most / max(1.0 - self.share, 1e-9)
            for mode, strength, factor in (('yield', bolts.yieldStrength, factors.onYield),
                                           ('ultimate', bolts.ultimate, factors.onUltimate)):
                # The load that breaks a bolt before the faces part, on top of its preload, or all of it
                # where they part first (NASA-STD-5020B eqs. 6, 7, 10, 11, 15 to 17)
                breaks = (strength * bolts.area - bolts.most) / max(self.share, 1e-9)
                capacity = strength * bolts.area if parts < breaks else breaks
                found.append(Margin(name, 'tension over the greatest preload', mode, load / bolts.area,
                                    max(capacity, 1e-9) / bolts.area, factor, model))
        shear = bolts.most / (threadShare * math.pi * bolts.diameter * self.engagement)
        found.append(Margin(f'{body} threads', 'shear at the greatest preload', 'yield', shear, shearYield * yieldStrength,
                            factors.onYield, model))
        return found

def sizeJoint(bore: float, shell: float, clear: float, pressure: float, allowable: float, yieldStrength: float, modulus: float,
              sealKind: str = 'cRing', sealSection: str | None = None, grade: str = 'A453 660', size: str | None = None,
              count: int | None = None, thickness: float | None = None, axialForce: float = 0.0, bendingMoment: float = 0.0,
              slope: float = 1.0, cover: float = 2e-3, ribs: RibbedWall | None = None) -> Joint:

    '''

    The bolted flange with the least metal that carries a load.

    Each thread in turn is given the bolts it takes to hold the faces shut, or more, and the ring thickness
    that brings the effective stress to `allowable`, the rigidity index to 1 and the bolts' spacing within
    what the appendix allows. The ring is thick enough to hide a blind tapped hole.

    Parameters:
    -----------
    bore, shell : float
        The shell's inside diameter and its thickness [m].
    clear : float
        The least the gland's inside diameter may be [m], less the land.
    pressure : float
        Inside the seal [Pa].
    allowable : float
        The stress the ring is sized to [Pa].
    yieldStrength, modulus : float
        Of the part's alloy at the flange [Pa].
    sealKind, sealSection, grade : str
        See `chooseSeal` and `Bolts.named`.
    size, count, thickness :
        The thread, the bolts and the ring's thickness [m]; None sizes each.
    axialForce, bendingMoment : float
        On the joint from outside [N, N m].
    slope : float
        Axial over radial run of the ring's back, a cone down to the shell [-].
    cover : float
        Metal between a hole's bottom and the ring's back [m].
    ribs : RibbedWall | None
        The jacket's shell and ribs, where the ring stands on them rather than on a plain wall.

    Raises:
    -------
    InvalidInputError
        Where no thread held makes a joint.

    '''

    seal = chooseSeal(sealKind, clear + 2.0 * land, sealSection)
    best, refused = None, []
    for name in ([size] if size else [name for name in boltSizes() if 1e-3 * float(name[1:]) >= smallestBolt]):
        single = Bolts.named(name, grade, 1)
        engagement = single.engagement(yieldStrength)
        circle = seal.outside + 2.0 * land + single.diameter
        outside = circle + 2.0 * edgeDistance * single.diameter
        room = int(math.pi * circle / (leastSpacing * single.diameter))
        hub = shell if ribs is not None else max(min(0.5 * (circle - bore), widestHub * shell), shell)

        def section(depth: float) -> FlangeRing:

            return FlangeRing(bore, outside, depth, hub, shell, slope * (hub - shell), circle, seal.outside, ribs)

        load = flangeMoments(section(1.0), pressure, 0.0, axialForce, bendingMoment)['hydrostatic']
        least = max(leastBolts, math.ceil((separationFactor * fittingFactor * load + seal.load) / single.least - 1e-9))
        least += least % 2
        if (count or least) > room:
            refused.append(f'{count or least} x {name} do not fit round {1e3*circle:.0f} mm, which has room for {room}')
            continue
        # The ring's back is a cone, deeper than its edge by the hole's distance from the edge
        hidden = engagement + 2.0 * single.pitch + cover - slope * (edgeDistance * single.diameter - 0.5 * single.tapDrill)

        def joint(bolts: Bolts, depth: float) -> Joint:

            ring, clamp = section(depth), bolts.count * bolts.most
            share = bolts.loadShare(depth, engagement, min(modulus, steelModulus))
            loads = flangeMoments(ring, pressure, clamp, axialForce, bendingMoment, clamp + share * load)
            apart = spacingFactor(math.pi * circle / bolts.count, bolts.diameter, depth)
            loads.update(clampMost = clamp, clampLeast = bolts.count * bolts.least, spacing = apart)
            factors = flangeFactors(ring)
            stresses = {key: flangeStresses(ring, apart * loads[key], factors, loads['onBore'] if key == 'firing' else 0.0)
                        for key in ('boltedUp', 'firing')}
            greatest = apart * max(loads['boltedUp'], loads['firing'])
            turn = rotationIndex(ring, greatest, modulus, factors) + plateTurn(ring, greatest, modulus) / math.radians(rigidityFactor)
            return Joint(ring, seal, bolts, engagement, loads, stresses, turn, share, pressure)

        def holds(bolts: Bolts, depth: float) -> bool:

            found = joint(bolts, depth)
            return (found.effective <= allowable and turnAllowance * found.rotation <= 1.0
                    and math.pi * circle / bolts.count <= widestSpacing(bolts.diameter, depth))

        # More bolts than hold the faces shut stand closer together, which can take a thinner ring
        counts = [int(count)] if count else sorted({min(room - room % 2, 2 * round(0.5 * least * 1.25**k)) for k in range(12)})
        for wanted in counts:
            bolts = Bolts.named(name, grade, wanted)
            if thickness is not None:
                found = joint(bolts, float(thickness))
            else:
                low, high = max(thinnestRing, hidden), max(thickestRing * bore, 4.0 * thinnestRing, 2.0 * hidden)
                if not holds(bolts, high):
                    refused.append(f'{wanted} x {name} want a ring over {1e3*high:.0f} mm thick')
                    continue
                if holds(bolts, low):
                    high = low
                for _ in range(24):
                    middle = 0.5 * (low + high)
                    low, high = (low, middle) if holds(bolts, middle) else (middle, high)
                found = joint(bolts, math.ceil(2e3 * high - 1e-6) / 2e3)
            if best is None or found.metalArea < best.metalArea * (1.0 - 1e-9):
                best = found
    if best is None:
        raise InvalidInputError(message = 'No bolt circle holds the flange: ' + '; '.join(refused) + '.',
                                parameterName = 'flangeBoltGrade', value = grade,
                                validRange = 'a stronger grade, another flangeBoltSize, or more bolts')
    return best
