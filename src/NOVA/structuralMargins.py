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
`pressureFactor` applies that rule where no factor is given.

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

**What is not checked** is a roof's flat faces in bending, the stiffening a skirt or the jacket gives a
joint, fatigue, and the stress concentration at the crotch, which a net section check leaves out.

All units SI. Author: Sean Bowman

'''

# Standard library imports
import math
from dataclasses import dataclass

# Local imports
from .materials import ultimateStrength, wallMaterialCurves

__all__ = ['Margin', 'SafetyFactors', 'bendIndices', 'equivalentWall', 'junctionStress', 'junctionWall', 'lineLoadStress',
           'lineMargins', 'lineMomentCapacity', 'pressureAllowable', 'pressureFactor', 'sectionModulus', 'strengths', 'wallFor',
           'wallStress', 'worst']

INCH = 0.0254               # [m]
smallLine = 2.0 * INCH      # [m] bore up to which Table 1's note 4 asks for a pressurized system's factors
smallerLine = 1.5 * INCH    # [m] where Table 12.3 changes from 4.0 to 2.5
thickest = 2.0              # [-] of a bore's radius, the widest a joint's wall is taken before it is called impossible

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
        'yield' or 'ultimate'.
    stress, strength : float
        At the design condition, and of the alloy there [Pa].
    factor : float
        Of safety [-].
    model : str
        The entry in docs/validationStatus.json the stress stands on.

    '''

    body:     str
    check:    str
    mode:     str
    stress:   float
    strength: float
    factor:   float
    model:    str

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

def pressureFactor(bore: float, factors: SafetyFactors = SafetyFactors()) -> float:

    '''

    The factor on ultimate a line takes under pressure alone [-].

    1.50 by Table 1 of NASA-STD-5012C for a line over 2 in. Its note 4 holds a smaller one to a
    pressurized system's, 2.5 down to 1.5 in and 4.0 under it.

    '''

    if factors.onPressure is not None:
        return factors.onPressure
    if bore > smallLine:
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
