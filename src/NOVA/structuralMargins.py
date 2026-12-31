# -- NOVA: Structural Margins -- #

'''

The margin of safety of a body against the loads it carries, in closed form.

    MS = strength / (stress * factor of safety) - 1

as NASA-STD-5012C writes it, with the stress at the maximum design condition. Zero meets the
standard and a negative margin does not.

**The factors** are inputs. Their defaults are the standard's Table 1 for metallic structures: 1.10
on net section yield, 1.40 on net section ultimate, and 1.50 on ultimate under pressure alone. Note 4
of the table sends a line of 2 in or less to the requirements for pressurized systems instead, whose
burst factors are AFSPCMAN 91-710 volume 3, Table 12.3: 4.0 under 1.5 in and 2.5 over it.
`pressureFactor` applies that rule where no factor is given; a volute and the jacket are not lines and
take 1.50. A load a displacement drives, a thermal mismatch, takes no factor on yield or ultimate in the
standard (section 5.1) and is checked as a point strain instead, 2.08 on the strain against the alloy's
elongation.

**The strengths** are the materials store's, at the warmer of the coolant and room temperature, where
a part is proof tested. They are typical values and not design allowables, so a margin here is a
sizing margin. An alloy with no ultimate strength on record gets no ultimate margin, and the run says
so rather than guess one.

**A line's checks** are these:

- *Wall under pressure.* The mean stress across the wall, p (d / 2s + 1/2), with the factor the inner
  side of a bend adds (KTA 3201.2, eq. A 4-9).
- *Joint under pressure.* The area-pressure balance. In the plane through both bores' axes, the
  pressure on the open area around the crotch is held by the metal within an effective length of it:

      stress = p (A_p / A_metal + 1/2),   length = sqrt((d + s) s) along each wall.

  The balance is equilibrium; the effective length is the part that is empirical. It is W. Stikvoort's
  statement of the European codes' rule (IJMSM 2(4), 2025), at the full value that holds for an opening
  up to four such lengths across. The shipped engine's scrolls open into their lines at two. A joint is
  no stronger than the scroll it opens into, so where the scroll's own wall carries more, its stress is
  the joint's.
- *Wall, bend and joint under the feed system's loads.* Pressure and bending together, KTA 3201.2 eq.
  8.4-1, with its primary stress indices for a straight pipe, a bend (eqs. 8.4-34 and 8.4-35) and a
  tee (eq. 8.4-49). The force is taken square to the arm from the fitting to the section and the
  moment the same way, whichever way they point.

**A scroll's checks** are its wall, by the same mean stress at the inner crotch of the torus it is, and
where it has a roof, the roof. A roof's flats carry the pressure in bending: the teardrop is solved as a
closed ring of its own shape by Castigliano's method (`roofFrame`), and its greatest membrane and bending
stress on the wall's own thickness, with the 1.5 credit on bending a rectangular section has, is the
roof's stress. A uniform roofed wall is sized to it. A wall that thickens toward the apex is read cut by cut
off a finite-element solution (`roofCrown`).

**A skirt's check** is the strain its tie between the scroll and the jacket can be made to carry, no
more than the whole free mismatch between their temperatures.

**The jacket's check** is its ring on the net section through a channel, the hot wall's and the shell's
ligaments together under the gas's pressure and the coolant's in the cut channel, and along the axis
under the gas's push on the walls downstream (`jacketStresses`). Each ligament's strength is taken at its
own temperature. Where the jacket is of a second alloy the liner's own closes the channels under it, and the section has
three ligaments (`bimetalJacket`). The check runs at every station of the jacketed wall on that station's channel depth
and shell. A station's net section carries its own load, so the shell can be sized station by station
to a margin (`jacketShellProfile`); the run also reports the uniform shell that brings the least margin
to zero (`jacketShellNeeded`).

**The hot wall's check** is on the wall over one channel. The coolant's pressure over the gas's bends it
between the ribs, as a fixed beam whose thickness follows the channel's bore (`ligamentRatio`), and its
heat strains it against the cold jacket it is part of. That is checked as a point strain: the whole free mismatch
held in two directions, doubled over a channel with round corners, whose thinnest wall gathers it
(`hotWallMargins`). The hoop force the hot wall carries is the ring's check, and the two are not added.

**The ribs' check** is their tension. The coolant's pressure pushes the shell off the hot wall over each channel's width,
and the rib beside it holds the two together (`ribMargins`).

**Pressure does not bend a line.** Cut a pressurized line anywhere: the pressure on the piece beyond
the cut, its end closed or joined to more pipe, sums to one force through the middle of the section
along its axis. Steady flow adds its momentum flux to that force and nothing else. So a turn in the
route costs the factor at the bend's inner side and no bending moment, and what bends a line is what
the feed system does to its fitting.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**The joint is cross-checked, not validated.** No test of a line printed into a ring scroll was found.
Two finite-element results stand in for one:

- The published limit pressures of 30 plain tees (Lee, Ryu, Kim and Yoon, 17th European Conference on
  Fracture, 2008, eq. 1; radius ratios 0.4 to 1.0, radius over wall 5 to 20). The area-pressure stress
  is 1.12 to 1.26 times the stress those limits imply. Tresca over von Mises is 1.155 of that, so the
  balance is a close limit and errs to the safe side in every case.
- NOVA's own joint, ball end and all, in `validation/lineJoint`.

**The wall's stress is a closed form** and its test holds it to the thick cylinder's mean.

**The load indices are a design code's**, and the tee's is used past the range it was written for: a
line is wider than the scroll it joins. `validation/lineJoint` carries the joint's limit moments beside
the index's.

**The roof's frame analysis is cross-checked, not validated.** A plane-strain finite-element solution
of the roofed section, written for the purpose and held to Lame's thick cylinder within 0.02 percent,
stands in for a test (`validation/roofBending`). Along a flat, away from where its bending changes sign,
the frame follows it within 5 percent at a wall a tenth of the radius and by up to 30 percent at half the
radius, where a thin ring stops being one. Read at the apex, as the roof's stress is, the frame is 18 to 44 percent over the solution's
greatest stress across a flat in every case, so the sizing errs to the safe side by that much.

**The jacket's ring check is cross-checked, not validated.** Its hoop and axial forces are statics, and its tests hold them
to the plain cylinder and to a cone at one pressure; that the section's limit is both ligaments yielded is
the net section rule the standard asks for. A finite-element limit analysis of the shipped engine's barrel, which
goes with its ring, collapses at 1.2 times the ring's limit (`validation/pitchSection`). No test of a printed
jacket taken to burst was found.

**The hot wall's beam is cross-checked, not validated.** It is the fixed beam in closed form for a channel
with sharp corners (Roark). Over a circle it is held to a plane-strain finite-element solution of a pitch
of the jacket, whose solver reproduces Jeffery's exact stress over a pressurized hole near a free face
within 0.12 percent (`validation/hotWall`): the beam's bending is 1.15
to 2.6 times the solution's, on the safe side in every case. The thermal strain is held to an elastic-plastic
solution of the shipped engine's sections through three firings (`validation/pitchSection`). The strain range over a round
channel's middle, on the mean across the wall, is at most 0.98 of the free mismatch, and on the bore's face at most 1.8 of
it over channels 4 to 9 walls wide under a hot face at 800 K. At 914 K it comes to 2.0, which is `strainGathers`, so that
factor is calibrated on such sections and not validated. The wall temperature it multiplies agrees with theirs within 5 K.
Life under repeated firings is `wallLife`'s.

**The ribs' tension is cross-checked, not validated.** Every section of the shipped engine's bell collapses with its ribs, in a
finite-element limit analysis that puts it at 1.12 to 1.20 times the pressure the closed form gives (`validation/pitchSection`).

**The ring, the hot wall's bending and the ribs together err to the safe side.** The same analysis has all three in one
solution. At each of 29 sections of the shipped engine it carries 1.1 to 1.8 times what the least of the closed forms
gives.

**The skirt's check is a bound, unvalidated.** Its test holds the bound over two rings tied together at
any ratio of their stiffness.

**What is not checked** is a squircle section's flat sides in bending, the stiffening a skirt or the
jacket gives a joint, the closeout's local bending over a rectangular channel, fatigue anywhere but in the hot
wall, and the stress concentration at a crotch or at a roof's apex, which a net section check leaves out. The jacket where its
channels open into a volute is `voluteMouths`'s.

All units SI. Author: Sean Bowman

'''

# Standard library imports
import math
from dataclasses import dataclass
from functools import lru_cache

# Local imports
from .materials import ultimateStrength, wallMaterialCurves

__all__ = ['Margin', 'SafetyFactors', 'bendIndices', 'channelRibs', 'channelSpans', 'checkHotWall', 'checkJacket', 'checkRibs',
           'equivalentWall', 'extensionPush', 'hotWallMargins', 'jacketMargins',
           'jacketShellNeeded', 'jacketShellProfile', 'jacketStationMargins', 'jacketStresses', 'junctionStress',
           'junctionWall', 'ligamentRatio', 'lineLoadStress', 'lineMargins', 'lineMomentCapacity', 'pressureAllowable', 'pressureFactor',
           'ribMargins', 'ringLoads', 'roofFrame', 'roofStress', 'roofStressRatio', 'roofWallRatio', 'sectionModulus', 'safetyFactorsOf',
           'shellMaterialOf', 'skirtMargins', 'strengths', 'voluteMargins', 'wallFamilies', 'wallFor', 'wallStress', 'worst']

INCH = 0.0254               # [m]
smallLine = 2.0 * INCH      # [m] bore up to which Table 1's note 4 asks for a pressurized system's factors
smallerLine = 1.5 * INCH    # [m] where Table 12.3 changes from 4.0 to 2.5
thickest = 2.0              # [-] of a bore's radius, the widest a joint's wall is taken before it is called impossible
thickestRoof = 3.0          # [-] of a bore's radius, the widest a roofed wall is taken before it is called impossible
thickestShell = 0.05        # [m] the thickest shell the jacket's check looks for
bendingCredit = 1.5         # [-] on bending in a rectangular section, ASME BPVC VIII-2 5.2.2.4
strainFactor = 2.08         # [-] on point strain at the maximum design condition, NASA-STD-5012C Table 1
strainGathers = 2.0         # [-] point strain at a round channel's thinnest wall over the free mismatch (validation/pitchSection)

#----------------------------------------------------------------------#
# -- Factors, strengths and margins -- #
#----------------------------------------------------------------------#

@dataclass(frozen = True)
class SafetyFactors:

    '''

    Factors of safety a margin is written with.

    Attributes:
    -----------
    onYield, onUltimate : float
        On the net section, under every load together [-].
    onPressure : float | None
        On ultimate under pressure alone [-]; None takes the standard's, by the line's bore.

    '''

    onYield:    float = 1.10
    onUltimate: float = 1.40
    onPressure: float | None = None

@dataclass(frozen = True)
class Margin:

    '''

    One check on one body.

    Attributes:
    -----------
    body, check : str
        What is checked and where, 'inlet line' and 'joint under pressure'.
    mode : str
        'yield' or 'ultimate', or how a wall that is fired again and again fails.
    stress, strength : float
        At the design condition, and of the alloy there [Pa], a strain and the alloy's elongation [-]
        where `quantity` is 'strain', or the firings asked for and the wall's life where it is 'cycles' [-].
    factor : float
        Of safety [-].
    model : str
        The entry in docs/validationStatus.json the stress stands on.
    quantity : str
        'stress', 'strain' for a load a displacement drives, which the standard checks by strain, or
        'cycles' for a life.

    '''

    body:     str
    check:    str
    mode:     str
    stress:   float
    strength: float
    factor:   float
    model:    str
    quantity: str = 'stress'

    @property
    def value(self) -> float:

        '''The margin of safety [-].'''

        return self.strength / (self.stress * self.factor) - 1.0

    @property
    def label(self) -> str:

        '''The check in words, for a table or a message.'''

        return f'{self.body[:1].upper()}{self.body[1:]}, {self.check}, {self.mode}'

def worst(margins: list) -> Margin | None:

    '''The smallest of a list of margins, None for an empty list.'''

    return min(margins, key = lambda entry: entry.value, default = None)

def pressureFactor(bore: float | None, factors: SafetyFactors = SafetyFactors()) -> float:

    '''

    The factor on ultimate a body takes under pressure alone [-].

    1.50 by Table 1 of NASA-STD-5012C for an engine's pressure-loaded components, and for a line over
    2 in. Its note 4 holds a smaller line to a pressurized system's, 2.5 down to 1.5 in and 4.0 under
    it. A body that is not a line, a volute or the jacket, has no bore here.

    '''

    if factors.onPressure is not None:
        return factors.onPressure
    if bore is None or bore > smallLine:
        return 1.5
    return 2.5 if bore >= smallerLine else 4.0

def strengths(material, temperature: float) -> tuple:

    '''

    Yield and ultimate strength of a jacket alloy at a temperature [Pa].

    The ultimate is None where the store has none on record. Outside the range a property was measured
    over it is held at the nearest measured value.

    '''

    from numpy import interp

    curves = wallMaterialCurves(material if isinstance(material, str) else 'GRCop-42')
    return (float(interp(temperature, curves['temperatureK'], curves['yieldStrength'])),
            ultimateStrength(curves['material'], temperature))

def pressureAllowable(bore: float, yieldStrength: float, ultimate: float | None, factors: SafetyFactors,
                      sizingFactor: float) -> float:

    '''

    The stress a line's metal is sized to under pressure [Pa]: the least that `sizingFactor` on yield
    and each factor of safety allow.

    '''

    allowed = [yieldStrength / max(sizingFactor, factors.onYield)]
    if ultimate is not None:
        allowed.append(ultimate / max(pressureFactor(bore, factors), factors.onUltimate))
    return min(allowed)

#----------------------------------------------------------------------#
# -- Stresses -- #
#----------------------------------------------------------------------#

def wallStress(pressure: float, bore: float, wall: float, bendRadius: float | None = None) -> float:

    '''

    Mean stress across a line's wall under pressure [Pa], at the inner side of a bend where there is one
    (KTA 3201.2, eq. A 4-9).

    '''

    bend = 1.0 if bendRadius is None else (2.0 * bendRadius - 0.5 * bore) / (2.0 * bendRadius - bore - wall)
    return pressure * (bore / (2.0 * wall) * bend + 0.5)

def wallFor(pressure: float, bore: float, allowable: float, bendRadius: float | None = None) -> float:

    '''

    The wall that holds a pressure at a stress [m], `wallStress` solved for it.

    Raises:
    -------
    ValueError
        Where no wall holds it: a stress under half the pressure, or a bend so tight that its inner
        side closes first.

    '''

    if allowable <= 0.5 * pressure:
        raise ValueError(f'no wall holds {1e-6*pressure:.1f} MPa at {1e-6*allowable:.1f} MPa of stress')
    load = pressure * bore / (2.0 * (allowable - 0.5 * pressure))
    if bendRadius is None:
        return load
    # s^2 - (2r - d) s + load (2r - d/2) = 0, the thinner root
    room, product = 2.0 * bendRadius - bore, load * (2.0 * bendRadius - 0.5 * bore)
    inside = room**2 - 4.0 * product
    if inside < 0.0:
        raise ValueError(f'no wall holds {1e-6*pressure:.1f} MPa round a bend of {1e3*bendRadius:.1f} mm')
    return 0.5 * (room - math.sqrt(inside))

def junctionStress(pressure: float, boreA: float, wallA: float, boreB: float, wallB: float) -> float:

    '''

    Mean stress at the crotch where two bores meet square, by the area-pressure balance [Pa].

    Neither bore has to be the wider: the balance is the same seen from either.

    Parameters:
    -----------
    pressure : float
        [Pa].
    boreA, wallA, boreB, wallB : float
        Each bore and the wall it has within its effective length of the crotch [m].

    Returns:
    --------
    float

    '''

    alongA, alongB = math.sqrt((boreA + wallA) * wallA), math.sqrt((boreB + wallB) * wallB)
    metal = wallA * alongA + wallB * alongB + wallA * wallB
    opened = 0.5 * boreA * (0.5 * boreB + wallB + alongA) + 0.5 * boreB * (alongB + wallA)
    return pressure * (opened / metal + 0.5)

def junctionWall(pressure: float, bore: float, wall: float, otherBore: float, otherWall: float, allowable: float) -> float:

    '''

    The wall a line needs at its joint for the balance to hold at a stress [m], never under `wall`.

    Raises:
    -------
    ValueError
        Where no wall up to `thickest` radii does.

    '''

    if junctionStress(pressure, bore, wall, otherBore, otherWall) <= allowable:
        return wall
    low, high = wall, max(thickest * 0.5 * bore, 2.0 * wall)
    if junctionStress(pressure, bore, high, otherBore, otherWall) > allowable:
        raise ValueError(f'no wall up to {1e3*high:.0f} mm holds {1e-6*pressure:.1f} MPa at the joint')
    for _ in range(60):
        middle = 0.5 * (low + high)
        if junctionStress(pressure, bore, middle, otherBore, otherWall) > allowable:
            low = middle
        else:
            high = middle
    return high

def sectionModulus(bore: float, wall: float) -> float:

    '''Elastic section modulus of a round tube [m^3].'''

    outer = bore + 2.0 * wall
    return math.pi * (outer**4 - bore**4) / (32.0 * outer)

def bendIndices(bore: float, wall: float, bendRadius: float | None = None) -> tuple:

    '''

    The primary stress indices of a pipe, on pressure and on bending [-]: 0.5 and 1 for a straight one,
    and KTA 3201.2 eqs. 8.4-34 and 8.4-35 round a bend.

    '''

    if bendRadius is None:
        return 0.5, 1.0
    factor = 4.0 * wall * bendRadius / (bore + wall)**2
    return min(max(0.4 * factor - 0.1, 0.0), 0.5), max(1.3 / factor**(2.0 / 3.0), 1.0)

def equivalentWall(pressure: float, outer: float, stress: float) -> float:

    '''The wall of the plain pipe of one outside diameter that carries a pressure at a stress [m] (KTA 3201.2, eq. A 4-29).'''

    return pressure * outer / (2.0 * stress + pressure)

def lineLoadStress(section: str, pressure: float, bore: float, wall: float, force: float, moment: float, arm: float,
                   bendRadius: float | None = None, jointStress: float | None = None) -> float:

    '''

    Primary stress at one of a line's sections under pressure and the feed system's loads [Pa].

    Parameters:
    -----------
    section : str
        'wall', 'bend' or 'joint'.
    pressure, bore, wall : float
        [Pa], [m].
    force, moment : float
        On the fitting's face, each taken to point the worst way [N], [N m].
    arm : float
        From the face to the section [m].
    bendRadius : float | None
        Of the bend's centerline [m], for a 'bend'.
    jointStress : float | None
        `junctionStress` at the joint [Pa], for a 'joint': the joint stands in for the plain pipe that
        carries the pressure at that stress.

    Returns:
    --------
    float

    '''

    outer = bore + 2.0 * wall
    if section == 'joint':
        wall = equivalentWall(pressure, outer, jointStress)
        onPressure, onBending = 0.5, max(0.5 * (outer / (2.0 * wall))**(2.0 / 3.0), 1.0)
        middle = outer - wall
        modulus, area = 0.25 * math.pi * middle**2 * wall, math.pi * middle * wall
    else:
        onPressure, onBending = bendIndices(bore, wall, bendRadius if section == 'bend' else None)
        modulus, area = sectionModulus(bore, wall), 0.25 * math.pi * (outer**2 - bore**2)
    return onPressure * pressure * outer / (2.0 * wall) + onBending * (moment + force * arm) / modulus + force / area

#----------------------------------------------------------------------#
# -- A line -- #
#----------------------------------------------------------------------#

def _jointStress(line, pressure: float) -> float:

    '''A line's joint under pressure [Pa]: the balance, or the scroll's own wall beside it where that carries more.'''

    return max(junctionStress(pressure, line.bore, line.jointWall, line.scrollBore, line.scrollWall),
               wallStress(pressure, line.scrollBore, line.scrollWall))

def _sections(line) -> list:

    '''A line's sections under load: (name, arm from the fitting's face [m], wall [m], bend radius [m] or None).'''

    import numpy as np

    path = line.path
    marks = [('wall', line.thickenedTo, line.wallThickness, None), ('joint', -line.jointOffset, line.jointWall, None)]
    if path.turn > 0.0:
        marks.append(('bend', path.rise, line.wallThickness, path.bendRadius))
    return [(name, float(np.linalg.norm(line.face - path.at(max(where, 0.0))[0][0])) + max(-where, 0.0), wall, bend)
            for name, where, wall, bend in marks]

def lineMargins(line, yieldStrength: float, ultimate: float | None, factors: SafetyFactors = SafetyFactors(),
                force: float = 0.0, moment: float = 0.0) -> list:

    '''

    The margins of one feed or drain line.

    Parameters:
    -----------
    line : feedLines.FeedLine
        Sized and routed.
    yieldStrength, ultimate : float
        Of its alloy, from `strengths` [Pa].
    factors : SafetyFactors
    force, moment : float
        What the feed system puts on the fitting's face, whichever way it points [N], [N m].

    Returns:
    --------
    list
        Of `Margin`: the wall and the joint under pressure, and where there is a load the wall, the
        joint and any bend under both.

    '''

    body, pressure = f'{line.side} line', line.wallPressure
    bend = line.path.bendRadius if line.path.turn > 0.0 else None
    joint = _jointStress(line, pressure)

    def both(check: str, stress: float, factor: float) -> list:

        found = [Margin(body, check, 'yield', stress, yieldStrength, factors.onYield, 'lineMargins')]
        if ultimate is not None:
            found.append(Margin(body, check, 'ultimate', stress, ultimate, factor, 'lineMargins'))
        return found

    alone = pressureFactor(line.bore, factors)
    margins = both('wall under pressure', wallStress(pressure, line.bore, line.wallThickness, bend), alone)
    margins += both('joint under pressure', joint, alone)
    if force > 0.0 or moment > 0.0:
        for name, arm, wall, radius in _sections(line):
            margins += both(f'{name} under load', lineLoadStress(name, pressure, line.bore, wall, force, moment, arm, radius, joint),
                            factors.onUltimate)
    return margins

def lineMomentCapacity(line, yieldStrength: float, ultimate: float | None, factors: SafetyFactors = SafetyFactors()) -> tuple:

    '''

    The moment a line's fitting can take, with no force on it, before a margin reaches zero.

    Returns:
    --------
    tuple
        The moment [N m], 0 where pressure alone has used the margin up, and the section that sets it,
        'wall', 'bend' or 'joint'.

    '''

    pressure = line.wallPressure
    joint = _jointStress(line, pressure)
    allowed = min([yieldStrength / factors.onYield] + ([] if ultimate is None else [ultimate / factors.onUltimate]))
    found = []
    for name, arm, wall, radius in _sections(line):
        still = lineLoadStress(name, pressure, line.bore, wall, 0.0, 0.0, arm, radius, joint)
        perMoment = lineLoadStress(name, pressure, line.bore, wall, 0.0, 1.0, arm, radius, joint) - still
        found.append((max((allowed - still) / perMoment, 0.0), name))
    return min(found)

#----------------------------------------------------------------------#
# -- A roofed section -- #
#----------------------------------------------------------------------#

@lru_cache(maxsize = 512)
def roofFrame(wallOverRadius: float, overhangAngle: float, count: int = 1500) -> tuple:

    '''

    Membrane force and bending moment round a roofed circular section under internal pressure, by
    thin-ring theory (Castigliano's method on a closed ring of any shape, Roark's Formulas for Stress
    and Strain, chapter 9).

    The section is the teardrop `printPreparation.roofSection` draws on a circle: the two lines tangent
    to it at the overhang limit either side of the build direction, meeting at an apex. Its wall is
    uniform, so the shell is the same teardrop on the circle a wall larger and the centerline the one
    half a wall larger. Half the ring is solved, from the apex down one flat and round the arc to the
    bottom. Both ends lie on the roof's axis of symmetry, where the shear is zero and the section neither
    turns nor moves across the axis. Those two conditions, no net rotation and no net displacement across
    the axis between the ends, fix the force and the moment at the apex; statics gives the rest. The
    pressure acts on the bore.

    Parameters:
    -----------
    wallOverRadius : float
        The wall over the bore's radius [-].
    overhangAngle : float
        The limit, the angle of a flat's outward normal from the build direction [deg]. Zero is a plain
        circle.
    count : int
        Points on the flat and on the arc.

    Returns:
    --------
    tuple
        Arrays along the centerline from the apex: the membrane force over p R and the bending moment
        over p R^2, R the bore's radius [-].

    '''

    import numpy as np

    limit = math.radians(overhangAngle)

    def half(radius: float) -> np.ndarray:

        apex = np.array([0.0, radius / math.cos(limit)])
        touch = radius * np.array([math.sin(limit), math.cos(limit)])
        # A plain circle has no flat; its apex is the arc's first point
        flat = apex + np.linspace(0.0, 1.0, count if limit > 0.0 else 1)[:, None] * (touch - apex)
        angles = np.linspace(limit, math.pi, count)[1:]
        return np.vstack([flat, radius * np.column_stack([np.sin(angles), np.cos(angles)])])

    bore, middle = half(1.0), half(1.0 + 0.5 * wallOverRadius)

    # The pressure on each step of the bore, outward, and its running sum from the apex with its
    # running moment about the origin
    step = np.diff(bore, axis = 0)
    force = np.column_stack([-step[:, 1], step[:, 0]])
    centre = 0.5 * (bore[:-1] + bore[1:])
    total = np.vstack([[0.0, 0.0], np.cumsum(force, axis = 0)])
    turning = np.concatenate([[0.0], np.cumsum(centre[:, 0] * force[:, 1] - centre[:, 1] * force[:, 0])])

    # The moment at each centerline point of the pressure from the apex to it, and of a unit force at
    # the apex square to the axis
    pressureMoment = turning - (middle[:, 0] * total[:, 1] - middle[:, 1] * total[:, 0])
    arm = middle[:, 1] - middle[0, 1]
    length = np.linalg.norm(np.diff(middle, axis = 0), axis = 1)
    weight = np.concatenate([[0.5 * length[0]], 0.5 * (length[:-1] + length[1:]), [0.5 * length[-1]]])
    system = np.array([[weight.sum(), (arm * weight).sum()], [(arm * weight).sum(), (arm * arm * weight).sum()]])
    apexMoment, apexForce = np.linalg.solve(system, -np.array([(pressureMoment * weight).sum(),
                                                                (pressureMoment * arm * weight).sum()]))
    moment = apexMoment + apexForce * arm + pressureMoment
    tangent = np.gradient(middle, axis = 0)
    tangent /= np.linalg.norm(tangent, axis = 1)[:, None]
    membrane = np.abs(((total + np.array([apexForce, 0.0])) * tangent).sum(axis = 1))
    return membrane, moment

def roofStressRatio(wallOverRadius: float, overhangAngle: float) -> float:

    '''

    The greatest stress round a roofed section over the pressure in it, apart from the radial part [-].

    Membrane and bending on the wall's own thickness everywhere (`roofFrame`), the bending taken at
    `bendingCredit` of its elastic value. The credit is the rectangular section's shape factor, the
    1.5 ASME BPVC Section VIII Division 2 (5.2.2.4) allows membrane and bending together against
    membrane alone. The corner at the apex is thicker than the wall, so reading it on the wall's
    thickness errs to the safe side; `validation/roofBending` measures by how much.

    '''

    membrane, moment = roofFrame(round(float(wallOverRadius), 12), round(float(overhangAngle), 9))
    return float((membrane / wallOverRadius + 6.0 * abs(moment) / wallOverRadius**2 / bendingCredit).max())

def roofStress(pressure: float, radius: float, wall: float, overhangAngle: float) -> float:

    '''The stress a roofed circular section's wall carries under pressure, with the mean radial part [Pa].'''

    return pressure * (roofStressRatio(wall / radius, overhangAngle) + 0.5)

def roofWallRatio(pressure: float, allowable: float, overhangAngle: float) -> float:

    '''

    The wall over the bore's radius at which a roofed section holds a pressure at a stress [-].

    The stress falls as the wall grows, so the ratio is found by bisection.

    Raises:
    -------
    ValueError
        Where no wall up to `thickestRoof` radii holds it.

    '''

    target = allowable / pressure - 0.5
    low, high = 1e-3, thickestRoof
    if roofStressRatio(high, overhangAngle) > target:
        raise ValueError(f'no roofed wall up to {thickestRoof:g} radii holds {1e-6*pressure:.1f} MPa '
                         f'at {1e-6*allowable:.1f} MPa of stress')
    for _ in range(50):
        middle = 0.5 * (low + high)
        if roofStressRatio(middle, overhangAngle) > target:
            low = middle
        else:
            high = middle
    return high

#----------------------------------------------------------------------#
# -- A volute -- #
#----------------------------------------------------------------------#

def voluteMargins(body: str, volute, pressure: float, yieldStrength: float, ultimate: float | None,
                  factors: SafetyFactors = SafetyFactors(), roofAngle: float | None = None) -> list:

    '''

    The margins of one scroll under its coolant's pressure, at its weakest section.

    Parameters:
    -----------
    body : str
        'inlet volute', 'outlet volute' or 'inlet manifold'.
    volute : Volute.Volute
        Built, with a hydraulic diameter, a wall and a bend radius at each section, and the angle of its
        shell's flats where its roof tapers.
    pressure : float
        Across its wall [Pa].
    yieldStrength, ultimate : float
        Of its alloy at its sizing temperature [Pa].
    factors : SafetyFactors
    roofAngle : float | None
        The roof's overhang limit [deg] where the scroll is a circle with a roof.

    Returns:
    --------
    list
        Of `Margin`: the wall, and the roof where there is one.

    '''

    import numpy as np

    bore = np.atleast_1d(np.asarray(volute.hydraulicDiameter, dtype = float))
    wall = np.broadcast_to(np.asarray(volute.wallThickness, dtype = float), bore.shape)
    bend = getattr(volute, 'sectionBendRadius', None)
    bend = np.full(bore.shape, np.nan) if bend is None else np.broadcast_to(np.asarray(bend, dtype = float), bore.shape)
    alone = pressureFactor(None, factors)

    def both(check: str, stress: float, model: str) -> list:

        found = [Margin(body, check, 'yield', stress, yieldStrength, factors.onYield, model)]
        if ultimate is not None:
            found.append(Margin(body, check, 'ultimate', stress, ultimate, max(alone, factors.onUltimate), model))
        return found

    hoop = max(wallStress(pressure, d, s, None if np.isnan(r) else r) for d, s, r in zip(bore, wall, bend))
    margins = both('wall under pressure', hoop, 'voluteMargins')
    if roofAngle is not None:
        shellAngle = getattr(volute, 'roofShellAngle', None)
        if shellAngle is None or shellAngle <= roofAngle:
            roof = max(roofStress(pressure, 0.5 * d, s, roofAngle) for d, s in zip(bore, wall))
        else:
            # The crown's module reads this one's bending credit, so it is imported here
            from .roofCrown import crownStress
            roof = max(crownStress(pressure, 0.5 * d, s, shellAngle, roofAngle) for d, s in zip(bore, wall))
        margins += both('roof under pressure', roof, 'voluteMargins')
    return margins

#----------------------------------------------------------------------#
# -- A skirt -- #
#----------------------------------------------------------------------#

def skirtMargins(body: str, material, scrollTemperature: float, coolantTemperatures) -> list:

    '''

    The margin of a skirt's joint between its scroll and the jacket against their thermal mismatch.

    The skirt is solid metal from the scroll's shell down into the jacket, so it ties two rings that
    run at different temperatures. A load a displacement drives takes no factor on yield or ultimate in
    NASA-STD-5012C (section 5.1); it is checked as a point strain on ultimate, 2.08 on the strain at the
    maximum design condition against the alloy's elongation (Table 1). The strain the joint can be made
    to carry is no more than the whole free mismatch between the two temperatures, taken here at the
    largest expansion coefficient the store holds for the alloy and across the full range of the
    coolant's temperatures in the jacket. The elongation is the least the store holds over that range.

    Parameters:
    -----------
    body : str
        'inlet skirt' or 'outlet skirt'.
    material : str
    scrollTemperature : float
        The coolant's in the scroll [K].
    coolantTemperatures : iterable
        The coolant's anywhere in the jacket [K].

    Returns:
    --------
    list
        One `Margin`, on strain.

    '''

    import numpy as np

    curves = wallMaterialCurves(material if isinstance(material, str) else 'GRCop-42')
    temperatures = np.asarray(list(coolantTemperatures) + [scrollTemperature], dtype = float)
    spread = float(np.max(np.abs(temperatures - scrollTemperature)))
    expansion = float(np.max(np.atleast_1d(curves['cte'])))
    grid = np.asarray(curves['temperatureK'], dtype = float)
    span = np.clip([temperatures.min(), temperatures.max()], grid[0], grid[-1])
    inside = (grid >= span[0]) & (grid <= span[1])
    elongation = float(np.min(np.concatenate([np.interp(span, grid, curves['elongation']),
                                              np.asarray(curves['elongation'])[inside]]))) / 100.0
    return [Margin(body, 'joint to the jacket under thermal strain', 'ultimate', expansion * spread, elongation, strainFactor,
                   'skirtMargins', 'strain')]

#----------------------------------------------------------------------#
# -- The jacket -- #
#----------------------------------------------------------------------#

def jacketStresses(axial, gasRadius, gasPressure, channelDepth, hotWall: float, shell: float, coolantPressure: float,
                   beyond: float = 0.0) -> tuple:

    '''

    Membrane stresses in the jacket's ring at each station [Pa], on its net section through a channel.

    **Hoop.** Cut the jacket on a plane through the axis and through a channel. The gas pushes the half
    ring out with p_g r_g along each unit of length, and the coolant in the channel, cut too, pushes on
    the cut with p_c h. The metal at the cut, the hot wall's and the shell's ligaments, carries both:

        N = p_g r_g + p_c h.

    The coolant's pressure on the shell is otherwise held locally, between the hot wall and the shell
    through the ribs, and puts no further load round the ring. The gas pressure is the load: nothing
    relieves it while the engine fires.

    **Along the axis.** The gas pushes every wall downstream of a station forward where the nozzle
    widens and back where it narrows, and the thrust is taken at the forward end, so the jacket at a
    station carries that push, `beyond` adding the walls past the cooled length. It is spread over the
    two ligaments' rings and the ribs between them are left out.

    Parameters:
    -----------
    axial, gasRadius, gasPressure, channelDepth : array-like
        At each station: place [m], gas-side radius [m], the gas's static pressure at the wall [Pa] and
        the channel's radial depth [m].
    hotWall, shell : float
        The two ligaments [m].
    coolantPressure : float
        [Pa].
    beyond : float
        The gas's forward push on the walls downstream of the last station [N].

    Returns:
    --------
    tuple
        Hoop, axial (tension positive) and the mean radial stress across the shell [Pa], each an array.

    '''

    import numpy as np

    radius, pressure, depth = (np.asarray(values, dtype = float) for values in (gasRadius, gasPressure, channelDepth))
    net = hotWall + shell
    hoop = (pressure * radius + coolantPressure * depth) / net
    ring = 0.5 * (pressure[:-1] + pressure[1:]) * math.pi * np.diff(radius**2)
    forward = beyond + np.concatenate([np.cumsum(ring[::-1])[::-1], [0.0]])
    along = -forward / (2.0 * math.pi * (radius + hotWall + 0.5 * depth) * net)
    radial = np.full(radius.shape, -0.5 * coolantPressure)
    return hoop, along, radial

def _ringMargins(axial, gasRadius, gasPressure, channelDepth, hotWallTemperature, hotWall: float, shell,
                 coolantPressure: float, shellTemperature: float, material, factors: SafetyFactors, beyond: float,
                 shellMaterial = None, closeout: float = 0.0) -> list:

    '''

    The ring's margin at every station, on yield and where the alloy has an ultimate on record on ultimate.

    Returns:
    --------
    list
        Of (mode, factor, intensity, strength, margin), the last three arrays over the stations.

    '''

    import numpy as np

    hoop, along, radial = jacketStresses(axial, gasRadius, gasPressure, channelDepth, hotWall, shell, coolantPressure, beyond)
    stacked = np.vstack([hoop, along, radial])
    intensity = stacked.max(axis = 0) - stacked.min(axis = 0)
    shell = np.broadcast_to(np.asarray(shell, dtype = float), intensity.shape)
    net = hotWall + shell
    cold, jacket = strengths(material, shellTemperature), strengths(shellMaterial or material, shellTemperature)
    found = [strengths(material, float(temperature)) for temperature in np.asarray(hotWallTemperature, dtype = float)]
    # What the liner's own alloy leaves over the channels, none where the shell is all one alloy
    left = np.minimum(closeout, shell) if shellMaterial else np.zeros(shell.shape)

    def held(k: int):

        return (np.array([entry[k] for entry in found]) * hotWall + jacket[k] * (shell - left) + cold[k] * left) / net

    rows = [('yield', factors.onYield, held(0))]
    if jacket[1] is not None and cold[1] is not None and all(u is not None for _, u in found):
        rows.append(('ultimate', max(pressureFactor(None, factors), factors.onUltimate), held(1)))
    return [(mode, factor, intensity, strength, strength / (intensity * factor) - 1.0) for mode, factor, strength in rows]

def jacketMargins(axial, gasRadius, gasPressure, channelDepth, hotWallTemperature, hotWall: float, shell,
                  coolantPressure: float, shellTemperature: float, material, factors: SafetyFactors = SafetyFactors(),
                  beyond: float = 0.0, shellMaterial = None, closeout: float = 0.0) -> list:

    '''

    The margins of the jacket's ring under the gas's and the coolant's pressure, at its weakest station.

    The stress is Tresca's intensity of the membrane stresses (`jacketStresses`). The section's strength
    is its two ligaments' together, each at its own temperature: the hot wall at its metal's gas-side and
    the shell at `shellTemperature`. A net section's limit is reached when both have yielded, and a
    thermal stress, which is self-equilibrated, does not move it. The shell is one thickness or one per
    station [m].

    With `shellMaterial` the shell is two ligaments, `closeout` [m] of the liner's alloy over the channels and the rest of
    the shell in the second alloy, each at its own strength. A nickel alloy strains three to six times as far as a copper
    alloy before it yields, so the copper has yielded and carries its full share by then.

    Returns:
    --------
    list
        Of `Margin`, on yield and on ultimate, each at the station where it is least.

    '''

    import numpy as np

    places = np.asarray(axial, dtype = float)
    margins = []
    for mode, factor, intensity, strength, margin in _ringMargins(axial, gasRadius, gasPressure, channelDepth,
                                                                  hotWallTemperature, hotWall, shell, coolantPressure,
                                                                  shellTemperature, material, factors, beyond,
                                                                  shellMaterial, closeout):
        k = int(np.argmin(margin))
        margins.append(Margin('jacket', f'ring at x = {1e3*places[k]:.0f} mm', mode, float(intensity[k]),
                              float(strength[k]), factor, 'jacketMargins'))
    return margins

def jacketStationMargins(axial, gasRadius, gasPressure, channelDepth, hotWallTemperature, hotWall: float, shell,
                         coolantPressure: float, shellTemperature: float, material,
                         factors: SafetyFactors = SafetyFactors(), beyond: float = 0.0, shellMaterial = None,
                         closeout: float = 0.0):

    '''The ring's least margin at every station, the smaller of yield's and ultimate's [-], as an array.'''

    import numpy as np

    return np.min([row[-1] for row in _ringMargins(axial, gasRadius, gasPressure, channelDepth, hotWallTemperature,
                                                   hotWall, shell, coolantPressure, shellTemperature, material,
                                                   factors, beyond, shellMaterial, closeout)], axis = 0)

def jacketShellNeeded(axial, gasRadius, gasPressure, channelDepth, hotWallTemperature, hotWall: float, shell: float,
                      coolantPressure: float, shellTemperature: float, material, factors: SafetyFactors = SafetyFactors(),
                      beyond: float = 0.0, shellMaterial = None, closeout: float = 0.0) -> float | None:

    '''

    The uniform shell at which the jacket's least margin is zero [m], the shell as it is where that
    already holds, and None where no shell up to `thickestShell` does.

    '''

    def least(trial: float) -> float:

        return min(margin.value for margin in jacketMargins(axial, gasRadius, gasPressure, channelDepth, hotWallTemperature,
                                                            hotWall, trial, coolantPressure, shellTemperature, material,
                                                            factors, beyond, shellMaterial, closeout))

    if least(shell) >= 0.0:
        return shell
    if least(thickestShell) < 0.0:
        return None
    low, high = shell, thickestShell
    for _ in range(50):
        middle = 0.5 * (low + high)
        if least(middle) < 0.0:
            low = middle
        else:
            high = middle
    return high

def jacketShellProfile(axial, gasRadius, gasPressure, channelDepth, hotWallTemperature, hotWall: float, floor: float,
                       coolantPressure: float, shellTemperature: float, material, factors: SafetyFactors = SafetyFactors(),
                       beyond: float = 0.0, shellMaterial = None, closeout: float = 0.0, margin: float = 0.0):

    '''

    The thinnest shell at each station whose ring meets `margin` [m], never under `floor`.

    A station's net section carries its own load on its own shell (`jacketStresses`), so each station is
    sized alone, by bisection on its least margin, which rises with the shell. A station that no shell up
    to `thickestShell` brings to `margin` takes `thickestShell`, and its check reports the shortfall.

    Parameters:
    -----------
    floor : float
        The thinnest shell the process prints [m].
    margin : float
        The least margin each station is sized to [-].

    Other parameters are `jacketMargins`'.

    Returns:
    --------
    numpy.ndarray
        The shell at each station [m].

    '''

    import numpy as np

    def least(trial):

        return jacketStationMargins(axial, gasRadius, gasPressure, channelDepth, hotWallTemperature, hotWall, trial,
                                    coolantPressure, shellTemperature, material, factors, beyond, shellMaterial, closeout)

    count = len(np.asarray(axial, dtype = float))
    low, high = np.full(count, float(floor)), np.full(count, max(thickestShell, float(floor)))
    enough = least(low) >= margin
    for _ in range(50):
        middle = 0.5 * (low + high)
        holds = least(middle) >= margin
        high, low = np.where(holds, middle, high), np.where(holds, low, middle)
    return np.where(enough, float(floor), high)

def extensionPush(outerRadius, wallPressure) -> float:

    '''

    The gas's forward push on the walls downstream of the cooled length [N], from the extension's radius
    [m] and the gas's static pressure at its wall [Pa] at each of its stations; zero with no extension.

    '''

    import numpy as np

    if outerRadius is None or wallPressure is None:
        return 0.0
    outer, push = (np.asarray(values, dtype = float).ravel() for values in (outerRadius, wallPressure))
    if len(outer) != len(push) or len(outer) < 2:
        return 0.0
    return float(np.sum(0.5 * (push[:-1] + push[1:]) * math.pi * np.diff(outer**2)))

def safetyFactorsOf(source) -> SafetyFactors:

    '''The factors of safety a configuration sets, the standard's where it sets none.'''

    return SafetyFactors(float(source.yieldFOS or 1.10), float(source.ultimateFOS or 1.40), source.pressureFOS)

def shellMaterialOf(source) -> str:

    '''

    The alloy of the structural jacket and of everything that stands on it: the volutes, their lines, the flanges and the
    instruments' bosses. It is the liner's own where the engine names no second one.

    '''

    return getattr(source, 'shellMaterial', None) or source.material

def ringLoads(source) -> dict | None:

    '''

    What the jacket's ring check reads, all but the shell, off a solved engine or the channel build's
    state: the stations of the jacketed wall and the depth the shell closes over at each.

    The coolant is taken at its inlet pressure, the highest it has in the jacket, and the shell at the
    warmest of its inlet, outlet and room temperatures. The hot wall is at its metal's gas-side
    temperature, which under a barrier coating is the coating's inner face: the coating's surface can
    stand thousands of kelvin over the metal that carries the load. Where two passes' channels run side by
    side it is the hotter of the walls over them. The gas pushes on the walls
    downstream of the cooled length as well, so a radiation-cooled extension's push joins the jacket's.

    Returns:
    --------
    dict | None
        Keyword arguments of `jacketMargins` without `shell`; None where the jacket is not solved.

    '''

    import numpy as np

    # The solve reports the wall's surface and the metal under it apart; with no coating they are one
    metal = (getattr(source, 'channelThermalResults', None) or {}).get('metalWallTemperature')
    needed = (source.xRegenNozzleTrimmed, source.rRegenNozzleTrimmed, source.regenSectionNearWallPressureTrimmed,
              getattr(source, 'channelDepthTrimmed', None), source.channelWallTemperature if metal is None else metal)
    if any(values is None for values in needed) or source.hotWallThickness is None:
        return None
    axial, radius, pressure, depth, temperature = (np.asarray(values, dtype = float) for values in needed)
    if len({len(axial), len(radius), len(pressure), len(depth), len(temperature)}) != 1:
        return None
    circuit = getattr(source, 'coolantCircuitSolution', None)
    if circuit is not None:
        results = circuit.down.results
        beside = np.asarray(results.get('metalWallTemperature', results['wallTemperature']), dtype = float)
        temperature = temperature.copy()
        temperature[circuit.down.stations] = np.maximum(temperature[circuit.down.stations], beside)
    warmest = max(293.15, float(source.coolantInitialTemperature), float(source.coolantExitTemperature or 0.0))
    factors = safetyFactorsOf(source)
    return {'axial': axial, 'gasRadius': radius, 'gasPressure': pressure, 'channelDepth': depth,
            'hotWallTemperature': temperature, 'hotWall': float(source.hotWallThickness),
            'coolantPressure': float(source.coolantInitialPressure), 'shellTemperature': warmest,
            'material': source.material, 'factors': factors,
            'shellMaterial': getattr(source, 'shellMaterial', None), 'closeout': float(getattr(source, 'closeoutThickness', None) or 0.0),
            'beyond': extensionPush(getattr(source, 'rExtension', None), getattr(source, 'extensionNearWallPressure', None))}

def checkJacket(nozzle) -> tuple | None:

    '''

    The jacket's margins on a solved engine, the uniform shell that would close them, and the run's words
    on them.

    The ring is checked on the shell the jacket was built with, one thickness per station
    (`shellThicknessTrimmed`), or `shellThickness` where the engine carries none.

    Parameters:
    -----------
    nozzle : Nozzle
        With its jacket solved.

    Returns:
    --------
    tuple | None
        The margins, the uniform shell [m] or None, a line to print and a warning or None; None where the
        engine has no jacket to check.

    '''

    import numpy as np

    loads = ringLoads(nozzle)
    if loads is None or nozzle.shellThickness is None:
        return None
    built = getattr(nozzle, 'shellThicknessTrimmed', None)
    shell = np.full(len(loads['axial']), float(nozzle.shellThickness)) if built is None else np.asarray(built, dtype = float)
    if len(shell) != len(loads['axial']):
        return None
    margins = jacketMargins(**loads, shell = shell)
    needs = jacketShellNeeded(**loads, shell = float(nozzle.shellThickness))
    least = worst(margins)
    thinnest, thickest = 1e3 * float(shell.min()), 1e3 * float(shell.max())
    span = f'{thinnest:.2f} mm' if thickest - thinnest < 5e-3 else f'{thinnest:.2f} to {thickest:.2f} mm'
    summary = f'  Jacket ring: least margin {least.value:+.2f} ({least.check}, {least.mode}), shell {span}'
    warning = None
    if least.value < 0.0:
        k = int(np.argmin(jacketStationMargins(**loads, shell = shell)))
        if needs is None:
            closes = f'no uniform shell up to {1e3*thickestShell:.0f} mm closes it'
        else:
            closes = f'a uniform shell of {1e3*needs:.1f} mm closes it'
        if getattr(nozzle, 'shellSizing', None) != 'sized':
            closes += ', or a sized shell (shellSizing \'sized\') thickens only where the load needs it'
        warning = (f'The jacket\'s ring has a negative margin, {least.value:+.2f} on {least.mode} at '
                   f'{least.check.removeprefix("ring at ")} with a {1e3*shell[k]:.1f} mm shell there; {closes}.')
    return margins, needs, summary, warning

#----------------------------------------------------------------------#
# -- The hot wall -- #
#----------------------------------------------------------------------#

@lru_cache(maxsize = 4096)
def ligamentRatio(widthOverWall: float, cornerOverWall: float = 0.0, count: int = 2001) -> tuple:

    '''

    What the coolant's pressure puts in the hot wall over one channel, over that pressure [-].

    The wall over a channel is a beam one channel wide, held at both ribs, under the pressure of the
    coolant over the gas. Its thickness follows the channel's bore: the wall's own over the floor, and
    more round each corner,

        h(x) = t + r - sqrt(r^2 - (x - x_f)^2),

    with x from the channel's middle and x_f where the corner starts. A circle is all corner. Neither end
    turns, so with M(x) = M_0 - p x^2 / 2 the moment at the middle is

        M_0 = (p / 2) int x^2 / h^3 dx / int 1 / h^3 dx.

    With no corner this is the fixed beam under a uniform load, p w^2 / 24 at the middle and p w^2 / 12 at
    the ribs. A circle deep against its wall tends to 2 p r / t at the middle, as the exact stress on a
    free face over a pressurized hole does. The beam's own thrust and its shear deflection are left out.

    Parameters:
    -----------
    widthOverWall, cornerOverWall : float
        The channel's width and corner radius over the hot wall's thickness [-].
    count : int
        Points over the half span.

    Returns:
    --------
    tuple
        The largest bending stress at a face, 6 M / h^2, and the largest shear stress, the mean across
        the wall [-].

    '''

    import numpy as np

    half = 0.5 * widthOverWall
    corner = min(max(cornerOverWall, 0.0), half)
    place = np.linspace(0.0, half, count)
    into = np.clip(place - (half - corner), 0.0, corner)
    # A float's square and an array's can round apart, so a circle's edge can fall a hair under zero
    height = 1.0 + corner - np.sqrt(np.maximum(corner**2 - into**2, 0.0))
    step = place[1] - place[0]
    compliance = 1.0 / height**3
    middle = 0.5 * np.trapezoid(place**2 * compliance, dx = step) / np.trapezoid(compliance, dx = step)
    bending = 6.0 * np.abs(middle - 0.5 * place**2) / height**2
    return float(bending.max()), float((place / height).max())

def hotWallMargins(axial, width, corner: float, hotWall: float, gasPressure, coolantPressure: float, wallTemperature,
                   coldest: float, material, factors: SafetyFactors = SafetyFactors()) -> list:

    '''

    The margins of the hot wall over a channel, at its weakest stations.

    **Pressure.** The coolant's pressure over the gas's bends the wall between the ribs (`ligamentRatio`).
    The stress is the larger of the bending, with the 1.5 credit a rectangular section has, and Tresca's
    intensity of the shear, against the alloy's strength at the gas-side wall's temperature.

    **Heat.** The wall is hot and the jacket it is part of is cold, and a temperature drives its strain, so
    it is checked as a point strain, 2.08 on the strain against the elongation (NASA-STD-5012C, Table 1).
    What it is made to carry on the mean is the whole free mismatch with the coldest metal, held both round the
    jacket and along it. Metal keeps its volume as it yields, so a strain e held in two directions is an
    equivalent strain of 2 e:

        strain = 2 alpha (T_wall - T_coldest).

    Over a channel with round corners the wall is thinnest at the channel's middle and the strain gathers there, on
    the bore's face, by `strainGathers`.

    The expansion coefficient is the largest the store holds for the alloy and the elongation the least it
    holds between the two temperatures.

    Parameters:
    -----------
    axial, width, gasPressure, wallTemperature : array-like
        At each station: place [m], the channel's width [m], the gas's static pressure at the wall [Pa]
        and the gas-side temperature of the metal [K].
    corner : float | array-like
        The channel's corner radius, half its width for a circle [m].
    hotWall : float
        Thinnest over the channel [m].
    coolantPressure : float
        [Pa].
    coldest : float
        The coldest the metal round the channel can be, the coolant's inlet temperature [K].
    material : str
    factors : SafetyFactors

    Returns:
    --------
    list
        Of `Margin`: under pressure on yield and, where the alloy has one on record, on ultimate, and under
        heat on strain, each at the station where it is least.

    '''

    import numpy as np

    places, width, gas, temperature = (np.asarray(values, dtype = float)
                                       for values in (axial, width, gasPressure, wallTemperature))
    corner = np.broadcast_to(np.asarray(corner, dtype = float), width.shape)
    ratios = np.array([max(bending / bendingCredit, 2.0 * shear) for bending, shear in
                       (ligamentRatio(float(w / hotWall), float(c / hotWall)) for w, c in zip(width, corner))])
    stress = np.maximum(np.abs(coolantPressure - gas) * ratios, 1.0)
    found = [strengths(material, float(value)) for value in temperature]
    rows = [('yield', factors.onYield, np.array([entry[0] for entry in found]))]
    if all(entry[1] is not None for entry in found):
        rows.append(('ultimate', max(pressureFactor(None, factors), factors.onUltimate), np.array([entry[1] for entry in found])))
    margins = []
    for mode, factor, strength in rows:
        k = int(np.argmin(strength / (stress * factor)))
        margins.append(Margin('hot wall', f'over a channel under pressure at x = {1e3*places[k]:.0f} mm', mode, float(stress[k]),
                              float(strength[k]), factor, 'hotWallMargins'))

    curves = wallMaterialCurves(material if isinstance(material, str) else 'GRCop-42')
    grid, elongation = np.asarray(curves['temperatureK'], dtype = float), np.asarray(curves['elongation'], dtype = float) / 100.0
    expansion = float(np.max(np.atleast_1d(curves['cte'])))
    strain = np.maximum(np.where(corner > 0.0, strainGathers, 1.0) * 2.0 * expansion * np.abs(temperature - coldest), 1e-9)
    ductility = []
    for value in temperature:
        low, high = min(value, coldest), max(value, coldest)
        between = elongation[(grid >= low) & (grid <= high)]
        ductility.append(min([*np.interp([low, high], grid, elongation), *between]))
    ductility = np.array(ductility)
    k = int(np.argmin(ductility / strain))
    margins.append(Margin('hot wall', f'under thermal strain at x = {1e3*places[k]:.0f} mm', 'ultimate', float(strain[k]),
                          float(ductility[k]), strainFactor, 'hotWallMargins', 'strain'))
    return margins

def channelSpans(nozzle) -> tuple | None:

    '''

    The channels' width and corner radius at each station of the jacketed wall [m], None where they are not
    solved. A circle's are its diameter, the larger family's where two run side by side, and its radius. Where
    a channel splits in two the section is read as the one circle its radius draws.

    '''

    import numpy as np

    from .channelSections import rectangularWidth
    from .geometryTools import parallelOffset

    depth = getattr(nozzle, 'channelDepthTrimmed', None)
    if depth is None:
        return None
    depth = np.asarray(depth, dtype = float)
    if nozzle.channelType == 'rectangular':
        _, coldWall = parallelOffset(nozzle.xRegenNozzleTrimmed, nozzle.rRegenNozzleTrimmed, nozzle.hotWallThickness)
        width = rectangularWidth(coldWall, nozzle.nChannel, nozzle.infillThickness, ribRatios(nozzle))
    elif nozzle.channelType == 'helical':
        width = depth / float(nozzle.channelAspectRatio or 1.0)
    else:
        return depth, 0.5 * depth
    return width, np.minimum(float(nozzle.channelCornerRadius or 0.0), 0.5 * np.minimum(width, depth))

def ribRatios(source):

    '''The ribs' thickness over the width beside them that a pass was laid out to at each station (`jacketRibs`) [-], zero where they are uniform.'''

    import numpy as np

    ratio = getattr(source, 'channelRibRatio', None)
    return np.zeros(len(source.xRegenNozzleTrimmed)) if ratio is None else np.asarray(ratio, dtype = float)

def splitAlongWall(nozzle):

    '''How far through a channel split each station of the jacketed wall is [-], None without one. The built line's own is on its own stations.'''

    solved = getattr(nozzle, 'channelSizingSolution', None)
    return getattr(nozzle if solved is None else solved, 'channelSplitBlend', None)

def wallFamilies(nozzle) -> list:

    '''

    The channels that cool the wall, one entry a pass: stations, the channels' width and corner radius [m], their pitch round
    the cold wall square to the channel [m], the cosine of the channels' lean, the metal's temperature at the ligament's two
    faces [K] and the thickness over width their ribs were laid out to [-].

    A channel that leans round the wall has less than its share of the circumference, by the cosine the solve laid it out on.

    '''

    import numpy as np

    from .channelSections import helicalSpacing
    from .geometryTools import parallelOffset

    circuit = getattr(nozzle, 'coolantCircuitSolution', None)
    every = np.arange(len(nozzle.xRegenNozzleTrimmed))
    if circuit is None:
        width, corner = channelSpans(nozzle)
        families = [(every, width, corner, nozzle.channelThermalResults, nozzle)]
    else:
        families = [(entry.stations, 2.0 * np.asarray(entry.state.channelRadius, dtype = float),
                     np.asarray(entry.state.channelRadius, dtype = float), entry.results, entry.state)
                    for entry in (circuit.up, circuit.down)]
    if nozzle.channelType == 'circle':
        # Round the wall the channels sit side by side, the two passes' between each other where both run
        count = np.full(len(every), float(nozzle.nChannel))
        if circuit is not None:
            count[:] = 0.0
            for entry in (circuit.up, circuit.down):
                count[entry.stations] += entry.channelCount
        blend = splitAlongWall(nozzle)
        if blend is not None:
            count = np.where(np.asarray(blend, dtype = float) > 0.0, 2.0 * count, count)
        pitch = 2.0 * np.pi * (np.asarray(nozzle.rRegenNozzleTrimmed, dtype = float) + nozzle.hotWallThickness) / count
    else:
        _, coldWall = parallelOffset(nozzle.xRegenNozzleTrimmed, nozzle.rRegenNozzleTrimmed, nozzle.hotWallThickness)
        angle = float(nozzle.channelHelixAngle) if nozzle.channelType == 'helical' else 0.0
        pitch = helicalSpacing(coldWall, nozzle.nChannel, angle)
    found = []
    for stations, width, corner, results, laidOut in families:
        lean = getattr(laidOut, 'channelLean', None) if nozzle.channelType == 'circle' else None
        lean = np.ones(len(stations)) if lean is None else np.asarray(lean, dtype = float)
        surface = np.asarray(results.get('metalWallTemperature', results['wallTemperature']), dtype = float)
        found.append({'stations': np.asarray(stations), 'width': np.asarray(width, dtype = float),
                      'corner': np.broadcast_to(np.asarray(corner, dtype = float), np.shape(width)),
                      'pitch': pitch[stations] * lean, 'lean': lean,
                      'ribRatio': ribRatios(laidOut), 'gasSide': surface,
                      'coolantSide': np.asarray(results['coldWallTemperature'], dtype = float)})
    return found

def channelRibs(nozzle) -> list | None:

    '''

    What holds the shell to the hot wall, one entry a pass: the stations, the width the coolant opens [m], the rib that
    holds across it [m] and the metal's temperature at the rib's root [K]; None where the channels are not solved.

    A rib between circles is thinnest at their middle, where it is the pitch less the diameter, both square to the channel.
    Where a channel splits, both daughters pull on the one rib until they stand clear of each other. The packing never leaves
    a rib under `infillThickness`, or under the thickness it was sized to (`jacketRibs`), so none is read thinner.

    '''

    import numpy as np

    from .channelSplit import splitSeparation
    from .jacketRibs import ribBeside

    if channelSpans(nozzle) is None or 'coldWallTemperature' not in (getattr(nozzle, 'channelThermalResults', None) or {}):
        return None
    found, blend = [], splitAlongWall(nozzle)
    for family in wallFamilies(nozzle):
        stations, opened, ratio = family['stations'], family['width'], family['ribRatio']
        if nozzle.channelType == 'circle':
            coldWall = np.asarray(nozzle.rRegenNozzleTrimmed, dtype = float)[stations] + nozzle.hotWallThickness
            middle = coldWall + 0.5 * opened
            pitch = family['pitch'] * middle / coldWall
            if blend is not None:
                split = np.asarray(blend, dtype = float)[stations]
                pitch = np.where(split > 0.0, 2.0 * pitch, pitch)
                opened = np.minimum(2.0 * opened, opened + family['lean'] * splitSeparation(split, middle, nozzle.nChannel))
            rib = np.maximum(pitch - opened, ribBeside(opened, float(nozzle.infillThickness), ratio))
        else:
            rib = np.maximum(family['pitch'] - opened, ribBeside(opened, float(nozzle.infillThickness), ratio))
        found.append({'stations': stations, 'opened': opened, 'rib': rib, 'temperature': family['coolantSide']})
    return found

def ribMargins(axial, opened, rib, coolantPressure: float, temperature, material, factors: SafetyFactors = SafetyFactors()) -> list:

    '''

    The margins of the ribs in tension, at their weakest stations.

    The coolant's pressure pushes the shell off the hot wall over the width it opens, and the ribs hold the two together:

        stress = p_c w / t_rib.

    The shell's hoop tension and the arch of the hot wall carry some of that push. They are left out, which errs to the safe
    side: the least where the jacket is widest and its walls are flattest.

    Parameters:
    -----------
    axial, opened, rib, temperature : array-like
        At each station: place [m], the width the coolant opens [m], the rib that holds across it [m] and the metal's
        temperature at its root [K].
    coolantPressure : float
        [Pa].
    material : str
    factors : SafetyFactors

    Returns:
    --------
    list
        Of `Margin`: on yield and, where the alloy has one on record, on ultimate, each at the station where it is least.

    '''

    import numpy as np

    places, opened, rib, temperature = (np.asarray(values, dtype = float) for values in (axial, opened, rib, temperature))
    stress = np.maximum(coolantPressure * opened / rib, 1.0)
    found = [strengths(material, float(value)) for value in temperature]
    rows = [('yield', factors.onYield, np.array([entry[0] for entry in found]))]
    if all(entry[1] is not None for entry in found):
        rows.append(('ultimate', max(pressureFactor(None, factors), factors.onUltimate), np.array([entry[1] for entry in found])))
    margins = []
    for mode, factor, strength in rows:
        k = int(np.argmin(strength / (stress * factor)))
        margins.append(Margin('jacket', f'rib in tension at x = {1e3*places[k]:.0f} mm', mode, float(stress[k]), float(strength[k]),
                              factor, 'ribMargins'))
    return margins

def checkRibs(nozzle) -> tuple | None:

    '''

    The ribs' margins on a solved engine and the run's words on them, the coolant at its inlet pressure as in the ring's check.

    Returns:
    --------
    tuple | None
        The margins, a line to print and a warning or None; None where there is no jacket to check.

    '''

    import numpy as np

    loads, ribs = ringLoads(nozzle), channelRibs(nozzle)
    if loads is None or ribs is None:
        return None
    joined = {name: np.concatenate([family[name] for family in ribs]) for name in ('stations', 'opened', 'rib', 'temperature')}
    margins = ribMargins(loads['axial'][joined['stations']], joined['opened'], joined['rib'], loads['coolantPressure'],
                         joined['temperature'], loads['material'], loads['factors'])
    least, warning = worst(margins), None
    if least.value < 0.0:
        warning = (f'The ribs between the channels have a negative margin, {least.value:+.2f} on {least.mode} at '
                   f'{least.check.removeprefix("rib in tension at ")}; ribs sized to the check (ribSizing), thicker '
                   f'ones (infillThickness) or narrower channels raise it.')
    return margins, f'  Jacket ribs: least margin {least.value:+.2f} ({least.check}, {least.mode})', warning

def checkHotWall(nozzle) -> tuple | None:

    '''

    The hot wall's margins on a solved engine and the run's words on them.

    The loads are the ring's (`ringLoads`): the coolant at its inlet pressure and the wall at the metal's
    gas-side temperature.

    Returns:
    --------
    tuple | None
        The margins, a line to print and a warning or None; None where there is no jacket to check.

    '''

    loads, spans = ringLoads(nozzle), channelSpans(nozzle)
    if loads is None or spans is None:
        return None
    margins = hotWallMargins(loads['axial'], *spans, loads['hotWall'], loads['gasPressure'], loads['coolantPressure'],
                             loads['hotWallTemperature'], float(nozzle.coolantInitialTemperature), loads['material'],
                             loads['factors'])
    least = worst(margins)
    summary = f'  Hot wall: least margin {least.value:+.2f} ({least.check}, {least.mode})'
    closes = {'stress': 'a thicker hot wall or narrower channels raise it',
              'strain': 'a cooler wall or a more ductile alloy raises it'}
    messages = [f'The hot wall has a negative margin, {margin.value:+.2f} on {margin.mode} {margin.check}; '
                f'{closes[margin.quantity]}.' for margin in margins if margin.value < 0.0]
    return margins, summary, '\n'.join(messages) or None
