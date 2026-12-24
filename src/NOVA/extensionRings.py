# -- NOVA: Extension Stiffening Rings -- #

'''

Rings that hold a thin nozzle extension round against the air outside it.

An extension is a shell a millimeter or two thick and up to two meters across, so it buckles under a part of an
atmosphere. In vacuum nothing pushes on it. Started or shut down in air, a nozzle built for vacuum runs
overexpanded: the exhaust stays on the wall down to the place where its pressure has fallen to a third or so of
the air's, and separates there. That place moves down the bell as the chamber pressure comes up and back as it
goes down, and not evenly all round. This module takes the ambient pressure an engine starts and stops in, finds
what that puts on the extension, and sizes rings that hold it.

**The pressure outside over inside.** The exhaust separates where the wall's pressure has fallen to

    p_i / p_a = (1.88 M - 1)^-0.64                        Schmucker, NASA TM-77395, eq. 13

of the ambient, M the Mach number at the wall. A place the exhaust reaches at full chamber pressure has carried
p_a - p_i just after the flow first closed on it, the most it ever carries. A place it never reaches carries what
the air drawn in behind the separation leaves: the wall there runs at 0.7 to 0.9 of the ambient on average (the
same report, 3.2.1.1), and 0.7 is taken.

**The shell between two rings** is a truncated cone held round at its ends, which collapses at

    p = 0.92 g E / [(L / R)(R / t)^(5/2)],   g = 0.75     NASA SP-8019, eq. 7 and 8

with L the slant length and R the mean radius of curvature. A short bay yields first, at p = s t / R, and between
the two the pressures join as 1/p^2 = 1/p_elastic^2 + 1/p_yield^2. SP-8019 advises against its formulas for a cone
buckling together with its rings, so each ring here is stiff enough to stay round while the bays beside it fail.

**A ring** is a blade on the shell's outside, in the plane square to the axis, with one at the exit, where the
shell would otherwise end free. It buckles in its own plane at a load round it of

    q = 3 E I / R^3,                                      Levy; Trilling, U.S. EMB Report 396, eq. 4

and carries the pressure on half a bay to either side. I is the blade's with the strip of shell that works with
it, 1.56 sqrt(R t) wide, ASME VIII-1 UG-29's. The blade is no taller for its width than leaves its free edge
buckling at twice its yield, as a plate held along one side (Timoshenko, k = 0.43).

**The side load.** The separation line sits farther aft on one side by up to

    dl = 0.115 / |d ln(p_w / p_i) / dx|,                  the same report's eq. 16 to 20
    F  = 2 r K dl (p_a - p_i),                            eq. 21

less as the flow nears the exit: from four fifths of the chamber pressure that fills the bell the load falls to
nothing, as the report has it and the J-2S shows. K is the shape of the line: 0.3 to 0.4 matches
the mean loads measured on the J-2S, and 1, the most it can be, is taken for the peak. The report prints 0.05 for
the 0.115. Its own curves for the J-2S, and the loads measured, follow from that with the slope in decades,
0.05 ln 10 in the natural logarithm used here. F bends the extension about its joint as a beam, which takes its
share of each bay's strength with the pressure (the two shares add). It comes suddenly, near the extension's own
frequencies, so it counts twice, a step's overshoot on an undamped structure.

On the ring it stands at, the side load is a pressure over part of the way round, which bends the ring out of
round. The shell takes a share by carrying it forward to the joint and to the other rings. For the pressure's
harmonics q_n cos(n a) that is a line of springs on a beam: the shell stretches along its length and shears
but not round its hoops (Vlasov's semi-membrane shell), each ring resists with E I (n^2 - 1)^2 / R^3, and the
pressure outside takes p (n^2 - 1) away. The moment is raised by 1.3, what finite elements find over it at
worst. The arc and the station that give each ring its greatest moment are taken. A ring built out of round
bends besides, by the pressure on it over 1 - q / q_critical.

**Temperature.** The metal is taken at the shell's own solved temperature, as it is when the engine shuts down. A
ring runs cooler than its shell: it is a fin that radiates from both faces, solved for and reported. At a start
the shell is hot in seconds and the ring is not. The whole of that mismatch, with the bend it puts in the shell
beside the ring, is held against the alloy's elongation as a strain, as NASA-STD-5012C asks of a load a
displacement drives.

**The layout.** The bays are as long as leaves each the same margin, and there are the fewest that hold: a ring's
second moment goes with the bay it carries, so many small rings weigh more than a few large ones. Where the shell
is too thin for any number of rings, none are drawn and the run says how thick it would have to be.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**The shell between rings, validated** against 36 steel cylinders collapsed under outside pressure (Windenburg and
Trilling, 1934, Table 3), R/t 73 to 260 and L/R 0.25 to 4. The tests run 0.99 to 2.00 times `bayPressure`, 1.43 on
average, and one of the 36 falls under it, by 1 %. Without the knockdown the tests average 1.11 times the formula
with a standard deviation of 0.11. Those shells were machined or rolled to within a wall's thickness of round, and
none was a cone; cones and R/t up to 600 are cross-checked by finite elements, which run 1.19 to 1.53 times the
formula without its knockdown.

**The rings' stiffness, validated** against 20 cylinders with light frames (Trilling, U.S. EMB Report 396, 1935).
Each held at least 1.02 times what the lesser of a bay and a frame is given here. Levy's formula leaves out the
shell's help, so it is far under the tests for the lightest frames, by up to a factor of 14.

**The side load, calibrated, not validated.** The coefficient reproduces the J-2S's mean side load between 45 and 51
times the ambient, 6.1 to 7.3 kN against 6.9 to 7.1 measured, at K = 0.4. Nearer full flow it gives 10.8 kN at most,
1.5 times the measured peak. No other engine's loads were found free of its own motion. The peak shape and the
factor of 2 for suddenness are bounds, and no measured peak checks them.

**The bending of the rings, cross-checked** against finite elements of three ringed extensions
(validation/extensionRings): the greatest stress at a ring's edge is 0.95 to 1.28 times the beam on springs, which
the allowance of 1.3 covers. In the same solutions the ringed shell buckles at 1.96 to 2.11 times what its weakest
bay is given without its knockdown, bay by bay with the rings standing. The elements repeat Donnell's cylinder within
0.3 % and Levy's ring within 0.4 %.

**Not validated:** creep, fatigue, a weld's strength, vibration of the extension, and the temperature of a ring,
which takes no heat from the shell's radiation or a plume. C103's strengths between its data sheet's two temperatures
come from a table that names no source (`materials`).

----------------------------------------------------------------------

Lengths are meters, the axis on x with the exit toward +x.

Author: Sean Bowman

'''

# Standard library imports
import math
from dataclasses import dataclass, field

# Third-party imports
import numpy as np
from scipy.linalg import LinAlgError, solveh_banded

# Local imports
from .blends import leastRadius, radiusOver, settingsFor, stressFactor
from .errors import InvalidInputError
from .materials import shellCurves
from .structuralMargins import Margin, SafetyFactors, strainFactor, worst

__all__ = ['ExtensionRings', 'Ring', 'bayPressure', 'bendingMoment', 'checkExtensionRings', 'finProfile', 'ringSection',
           'separationRatio', 'sideLoad', 'stiffenExtension', 'wallLoad']

model = 'extensionRings'        # the entry in docs/validationStatus.json these margins stand on
poisson = 0.3                   # [-]
stefanBoltzmann = 5.670374419e-8 # [W/m^2-K^4]
roomTemperature = 293.15        # [K]
pressureKnockdown = 0.75        # [-] of theory, a cone under outside pressure, NASA SP-8019 eq. 8
coneBendingKnockdown = 0.41     # [-] of theory, a cone in bending, NASA SP-8019 eq. 6
separatedShare = 0.7            # [-] of the ambient, the least mean pressure behind a separation (NASA TM-77395, 3.2.1.1)
lineSpread = 0.05 * math.log(10.0) # [-] of the wall's pressure, how far it wanders at the separation (NASA TM-77395, 3.2.3.1)
filling = 0.8                   # [-] of the pressure that fills the bell, where the side load is greatest (NASA TM-77395, 3.2.2)
lineShape = 1.0                 # [-] K of the peak side load
suddenness = 2.0                # [-] on the side load, a step's overshoot
bendingAllowance = 1.3          # [-] on the side load's moment in a ring, the most finite elements find over the beam on springs
stripWidth = 1.56               # [-] of sqrt(R t), the shell that works with a ring (ASME VIII-1 UG-29)
outOfRound = 0.005              # [-] of the radius, a ring's amplitude as built: 1 % between diameters, ASME VIII-1 UG-80
plateFactor = 0.43              # [-] a long plate held along one side
edgeReserve = 2.0               # [-] on yield, where the blade's free edge buckles
sizeStep = 0.1e-3               # [m] blades and shells come in
smallestBlade = 1.0e-3          # [m] wide
stationCount = 1500             # the shell is worked out at
outlineCount = 160              # points the shell's faces are drawn through
ovalStations = 240              # of them the shell's ovaling is worked out between
waves = np.arange(2, 21)        # round the circumference, that a ring's bending is summed over

#----------------------------------------------------------------------#
# -- The load -- #
#----------------------------------------------------------------------#

def separationRatio(machNumber):

    '''The wall's pressure where the exhaust separates, over the ambient [-], at the Mach number there.'''

    return (1.88 * np.asarray(machNumber, dtype = float) - 1.0) ** -0.64

def wallLoad(pressure, machNumber, ambient: float) -> tuple:

    '''

    The most the air outside pushes on each station over what the exhaust pushes back, through a start and a stop.

    Parameters:
    -----------
    pressure, machNumber : array_like
        Of the exhaust at the wall at full chamber pressure [Pa], [-].
    ambient : float
        Outside [Pa].

    Returns:
    --------
    tuple
        (net pressure [Pa], whether the exhaust reaches the station at full chamber pressure).

    '''

    ratio = separationRatio(machNumber)
    reached = np.asarray(pressure, dtype = float) > ratio * ambient
    # Once the flow has left the wall it does not come back to it farther down
    reached = np.logical_and.accumulate(reached)
    return ambient * np.where(reached, np.maximum(1.0 - ratio, 1.0 - separatedShare), 1.0 - separatedShare), reached

def sideLoad(axial, radius, pressure, machNumber, ambient: float, shape: float = lineShape) -> tuple:

    '''

    The side load while the separation stands at each station.

    Parameters:
    -----------
    axial, radius : array_like
        Of the wall, as far as the exit [m].
    pressure, machNumber : array_like
        Of the exhaust there at full chamber pressure [Pa], [-].
    ambient : float
        Outside [Pa].
    shape : float
        K, how the line's displacement is spread round the circumference [-].

    Returns:
    --------
    tuple
        (force [N], the line's displacement [m], the pressure that acts over it [Pa]).

    '''

    axial, ratio = np.asarray(axial, dtype = float), separationRatio(machNumber)
    slope = np.abs(np.gradient(np.log(np.asarray(pressure, dtype = float) / ratio), axial))
    spread = lineSpread / np.maximum(slope, 1e-9)
    # The chamber pressure that puts the separation at each station, over the one that fills the bell. The line cannot
    # leave the bell, so the load falls away as the flow fills the last of it
    filled = ratio / np.asarray(pressure, dtype = float)
    filled = filled / filled[-1]
    spread = np.minimum(np.minimum(spread, axial[-1] - axial),
                        np.interp(filling, filled, spread) * np.clip((1.0 - filled) / (1.0 - filling), 0.0, 1.0)
                        + np.where(filled < filling, np.inf, 0.0))
    step = ambient * (1.0 - ratio)
    return 2.0 * np.asarray(radius, dtype = float) * shape * spread * step, spread, step

#----------------------------------------------------------------------#
# -- The shell between two rings -- #
#----------------------------------------------------------------------#

def bayPressure(slant, curvature, thickness: float, modulus, yieldStrength, knockdown: float = pressureKnockdown):

    '''

    The outside pressure that collapses a cone or a cylinder held round at both ends [Pa].

    Parameters:
    -----------
    slant, curvature : float or array_like
        Length along the wall and mean radius of curvature, the radius over the cosine of the wall's angle [m].
    thickness : float
        [m]
    modulus, yieldStrength : float or array_like
        [Pa]
    knockdown : float
        On the theoretical buckling pressure [-].

    '''

    elastic = 0.92 * knockdown * modulus / ((slant / curvature) * (curvature / thickness) ** 2.5)
    plastic = yieldStrength * thickness / curvature
    return 1.0 / np.sqrt(elastic**-2.0 + plastic**-2.0)

def bendingMoment(radius, cosine, thickness: float, modulus):

    '''

    The moment that buckles a cone or a cylinder in bending [N m].

    NASA SP-8019's eq. 5, with the smaller of its own knockdown and the equivalent cylinder's
    (NASA SP-8007), which it uses under 10 deg.

    '''

    curvature = radius / cosine
    cylinder = 1.0 - 0.731 * (1.0 - np.exp(-np.sqrt(curvature / thickness) / 16.0))
    return (np.minimum(cylinder, coneBendingKnockdown) * np.pi * modulus * thickness**2 * radius * cosine**2
            / math.sqrt(3.0 * (1.0 - poisson**2)))

#----------------------------------------------------------------------#
# -- A ring -- #
#----------------------------------------------------------------------#

def ringSection(width: float, height: float, thickness: float, strip: float) -> tuple:

    '''

    A blade on a strip of shell.

    Returns:
    --------
    tuple
        (area [m^2], centroid from the shell's inner face [m], second moment about it [m^4]).

    '''

    blade, shell = width * height, strip * thickness
    area = blade + shell
    centroid = (blade * (thickness + 0.5 * height) + shell * 0.5 * thickness) / area
    second = (blade * height**2 / 12.0 + blade * (thickness + 0.5 * height - centroid) ** 2
              + shell * thickness**2 / 12.0 + shell * (centroid - 0.5 * thickness) ** 2)
    return area, centroid, second

def outstandLimit(modulus: float, yieldStrength: float) -> float:

    '''A blade's greatest height over its width [-], where its free edge buckles at `edgeReserve` times yield.'''

    return math.sqrt(plateFactor * math.pi**2 * modulus / (12.0 * (1.0 - poisson**2) * edgeReserve * yieldStrength))

def finProfile(base: float, height: float, width: float, conductivity: float, emissivity: float, sink: float = 4.0,
               count: int = 61) -> tuple:

    '''

    A ring's temperature from the shell out, a fin that radiates from both faces and its edge.

    Parameters:
    -----------
    base : float
        The shell's temperature [K].
    height, width : float
        [m]
    conductivity : float
        [W/m-K]
    emissivity : float
        With the view factor of a face in it [-].
    sink : float
        What it radiates to [K].

    Returns:
    --------
    tuple
        (distance from the shell [m], temperature [K]).

    '''

    z = np.linspace(0.0, height, count)
    step = z[1]
    radiated = emissivity * stefanBoltzmann * step**2 / (conductivity * width)
    temperature = np.full(count, float(base))
    for _ in range(60):
        # Newton on the balance of each slice: what comes in along the fin, less what its faces radiate
        residual = np.zeros(count)
        matrix = np.zeros((count, count))
        inner = np.arange(1, count - 1)
        residual[inner] = (temperature[inner - 1] - 2.0 * temperature[inner] + temperature[inner + 1]
                           - 2.0 * radiated * (temperature[inner] ** 4 - sink**4))
        matrix[inner, inner - 1], matrix[inner, inner + 1] = 1.0, 1.0
        matrix[inner, inner] = -2.0 - 8.0 * radiated * temperature[inner] ** 3
        # The last half slice radiates from its faces and from the edge
        edge = radiated * (1.0 + width / step)
        residual[-1] = temperature[-2] - temperature[-1] - edge * (temperature[-1] ** 4 - sink**4)
        matrix[-1, -2], matrix[-1, -1] = 1.0, -1.0 - 4.0 * edge * temperature[-1] ** 3
        residual[0], matrix[0, 0] = base - temperature[0], 1.0
        change = np.linalg.solve(matrix, -residual)
        change[0] = residual[0]
        temperature = np.maximum(temperature + change, sink)
        if np.max(np.abs(change)) < 1e-6 * base:
            break
    return z, temperature

@dataclass
class Ring:

    '''

    One ring.

    Attributes:
    -----------
    axial, radius : float
        Middle of the blade along the axis, and the shell's inner radius there [m].
    width, height : float
        Along the axis, and from the shell's outside [m].
    bay : float
        Length of shell whose pressure it carries [m].
    load, critical : float
        Round it from the pressure, and what buckles it [N/m].
    moment : float
        What the side load bends it by, with its suddenness and the factor on yield in it [N m].
    temperature, edgeTemperature : float
        Of the shell under it and of its outer edge, running steadily [K].
    mass : float
        Of the blade [kg].

    '''

    axial:           float
    radius:          float
    width:           float
    height:          float
    bay:             float
    load:            float
    critical:        float
    moment:          float
    temperature:     float
    edgeTemperature: float
    mass:            float

@dataclass
class ExtensionRings:

    '''

    An extension's shell and its rings.

    Attributes:
    -----------
    rings : list
        Of `Ring`, from the joint to the exit.
    axial, radius : ndarray
        The shell's inner face [m].
    thickness : float
        Of the shell [m].
    pressure : ndarray
        The most the outside pushes over the inside at each station [Pa].
    ambient : float
        The engine starts and stops in [Pa].
    sideForce, sideAxial : float
        The greatest side load [N], without its suddenness, and where the separation stands then [m].
    jointForce, jointMoment : float
        What the side load puts on the joint to the jacket, with its suddenness [N], [N m].
    shellMass, ringMass : float
        [kg]
    outline : list
        The closed half section, (axial, radial) pieces [m].
    margins : list
        Of structuralMargins.Margin.
    neededThickness : float | None
        Of the shell for rings to hold it, where this one is too thin for any [m].
    fillets : list
        The (radius [m], stress factor [-]) of each fillet at the rings' feet.

    '''

    rings:           list
    axial:           np.ndarray
    radius:          np.ndarray
    thickness:       float
    pressure:        np.ndarray
    ambient:         float
    sideForce:       float
    sideAxial:       float
    jointForce:      float
    jointMoment:     float
    shellMass:       float
    ringMass:        float
    outline:         list
    margins:         list = field(default_factory = list)
    neededThickness: float | None = None
    fillets:         list = field(default_factory = list)

    def stepOutline(self) -> list:

        '''The half section in the export frame, whose X runs from the exit forward: (axial, radial) pieces [m].'''

        return [(-np.asarray(axial), np.asarray(radial)) for axial, radial in self.outline]

    def summary(self) -> dict:

        '''What the results and the report list.'''

        return {'count': len(self.rings), 'wall_mm': 1e3 * self.thickness,
                'neededWall_mm': None if self.neededThickness is None else 1e3 * self.neededThickness,
                'rings': [{name: float(value) for name, value in (
                    ('axial_mm', 1e3 * ring.axial), ('width_mm', 1e3 * ring.width), ('height_mm', 1e3 * ring.height),
                    ('mass_kg', ring.mass), ('temperature_K', ring.temperature), ('edgeTemperature_K', ring.edgeTemperature))}
                          for ring in self.rings],
                'filletRadius_mm': [1e3 * float(radius) for radius, _ in self.fillets],
                'filletFactor': max((float(factor) for _, factor in self.fillets), default = None),
                'ringMass_kg': float(self.ringMass), 'shellMass_kg': self.shellMass, 'pressure_Pa': float(np.max(self.pressure)),
                'sideLoad_N': self.sideForce, 'jointForce_N': self.jointForce, 'jointMoment_Nm': self.jointMoment}

#----------------------------------------------------------------------#
# -- The layout -- #
#----------------------------------------------------------------------#

class _Shell:

    '''The extension at `stationCount` places along its wall: its shape, its metal there and the loads on it.'''

    def __init__(self, axial, radius, thickness: float, temperature, pressure, machNumber, ambient: float, curves: dict,
                 factors: SafetyFactors, sideForce: float | None) -> None:

        given = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(axial), np.diff(radius)))])
        self.along = np.linspace(0.0, given[-1], stationCount)
        self.axial, self.radius, self.temperature, mach = (
            np.interp(self.along, given, values) for values in (axial, radius, temperature, machNumber))
        flow = np.exp(np.interp(self.along, given, np.log(pressure)))
        self.cosine = np.clip(np.gradient(self.axial, self.along), 0.2, 1.0)
        self.curves, self.factors, self.ambient = curves, factors, ambient
        self.modulus = curves['elasticModulus'](self.temperature)
        self.yieldStrength = curves['yieldStrength'](self.temperature)
        self.pressure, reached = wallLoad(flow, mach, ambient)
        # The side load acts where the separation can stand, and its moment at a station is the worst of those aft
        force, spread, step = sideLoad(self.axial, self.radius, flow, mach, ambient)
        force, line = np.where(reached, force, 0.0), np.where(reached, spread * step, 0.0)
        if sideForce is not None:
            # A given force stands at every station the separation passes, over half the way round
            force = np.where(reached, sideForce, 0.0)
            line = force / (2.0 * self.radius)
        self.force, self.line = force, line
        arms = np.maximum((self.axial + 0.5 * spread)[None, :] - self.axial[:, None], 0.0)
        self.moment = suddenness * np.max(arms * force[None, :], axis = 1)
        self.setThickness(thickness)

    def setThickness(self, thickness: float) -> None:

        self.thickness = thickness
        self.bending = self.moment / bendingMoment(self.radius, self.cosine, thickness, self.modulus)

    def baysFrom(self, start: int) -> tuple:

        '''The bay from one station to each after it: its collapse pressure, and the pressure that uses as much of it as its loads do.'''

        rest = slice(start + 1, None)
        slant = self.along[rest] - self.along[start]
        cosine = np.clip((self.axial[rest] - self.axial[start]) / slant, 0.2, 1.0)
        curvature = 0.5 * (self.radius[rest] + self.radius[start]) / cosine
        capacity = bayPressure(slant, curvature, self.thickness, np.minimum.accumulate(self.modulus[start:])[1:],
                               np.minimum.accumulate(self.yieldStrength[start:])[1:])
        pressure = np.maximum.accumulate(self.pressure[start:])[1:]
        bending = np.maximum.accumulate(self.bending[start:])[1:]
        return capacity, pressure + bending * capacity

    def bays(self, use: float, most: int) -> list | None:

        '''The bays' ends when each takes the share `use` of its strength, None where `most` bays fall short of the exit.'''

        ends, last = [0], stationCount - 1
        while ends[-1] < last:
            if len(ends) > most:
                return None
            capacity, load = self.baysFrom(ends[-1])
            within = np.nonzero(self.factors.onUltimate * load <= use * capacity)[0]
            if not len(within):
                return None
            ends.append(ends[-1] + 1 + int(within[-1]))
        return ends

    def divide(self, count: int) -> tuple:

        '''The ends of so many bays, each with the same share of its strength used, and that share [-].'''

        low, high = 0.0, 1.0
        while self.bays(high, count) is None:
            high *= 2.0
            if high > 1e6:
                raise InvalidInputError(message = 'The extension cannot be divided into bays.', parameterName = 'extensionRingCount',
                                        value = count, validRange = 'a shell with length and thickness')
        for _ in range(40):
            middle = 0.5 * (low + high)
            low, high = (low, middle) if self.bays(middle, count) is not None else (middle, high)
        return self.bays(high, count), high

    def strip(self, station: int, forward: float, aft: float) -> float:

        '''The shell that works with a ring there [m], no more of it than the bays beside it have.'''

        half = 0.5 * stripWidth * math.sqrt(self.radius[station] / self.cosine[station] * self.thickness)
        return min(half, 0.5 * forward) + min(half, 0.5 * aft)

    def ovaling(self, stations: list, sections: list, factor: float) -> np.ndarray | None:

        '''

        The greatest moment in each ring as the side load passes [N m], with every load times a factor.

        Parameters:
        -----------
        stations : list
            Of the rings.
        sections : list
            Each ring's (second moment [m^4], radius of its centroid [m]).
        factor : float
            [-]

        Returns:
        --------
        ndarray | None
            None where the shell and its rings buckle together under the pressure alone.

        '''

        nodes = np.unique(np.concatenate([np.linspace(0, stationCount - 1, ovalStations).astype(int), stations]))
        at = np.searchsorted(nodes, stations)
        long, radius = np.diff(self.along[nodes]), self.radius[nodes]
        middle = 0.5 * (radius[1:] + radius[:-1])
        sine, cosine = np.diff(radius) / long, np.diff(self.axial[nodes]) / long
        modulus = 0.5 * (self.modulus[nodes][1:] + self.modulus[nodes][:-1])
        pressure = factor * 0.5 * (self.pressure[nodes][1:] + self.pressure[nodes][:-1])
        lean = self.cosine[stations]
        leanSine = np.interp(self.along[nodes[at]], 0.5 * (self.along[nodes][1:] + self.along[nodes][:-1]), sine)
        second, centroid = (np.asarray(values) for values in zip(*sections))
        stiff = self.modulus[stations] * second
        line = factor * bendingAllowance * suddenness * self.line[stations]

        size = 2 * len(nodes)
        arcs, around = np.linspace(0.1, 0.5 * np.pi, 30), np.linspace(0.0, np.pi, 37)
        # Moment in ring k at an angle, from a pressure over an arc of ring j
        moments = np.zeros((len(arcs), len(around), len(stations), len(stations)))
        for n in waves:
            # Rows for the strain along the wall, the shear and the displacement at each element's middle, over the
            # displacements along the wall and square to it at its two ends
            zero = np.zeros_like(long)
            stretch = np.stack([-1.0 / long, zero, 1.0 / long, zero])
            # The hoops do not stretch, so the displacement round them is -(W cos + U sin) / n
            shear = np.stack([-0.5 * n / middle + sine * ((1.0 / long) + 0.5 * sine / middle) / n,
                              cosine * ((1.0 / long) + 0.5 * sine / middle) / n,
                              -0.5 * n / middle + sine * ((-1.0 / long) + 0.5 * sine / middle) / n,
                              cosine * ((-1.0 / long) + 0.5 * sine / middle) / n])
            normal = np.stack([zero, zero + 0.5, zero, zero + 0.5])
            membrane = modulus * self.thickness * middle * long
            hoop = (modulus * self.thickness**3 / (12.0 * (1.0 - poisson**2)) * (n**2 - 1.0) ** 2 / middle**3
                    - pressure * (n**2 - 1.0)) * long
            element = (np.einsum('ie,je,e->ije', stretch, stretch, membrane)
                       + np.einsum('ie,je,e->ije', shear, shear, membrane / (2.0 * (1.0 + poisson)))
                       + np.einsum('ie,je,e->ije', normal, normal, hoop))
            banded = np.zeros((4, size))        # upper form
            first = 2 * np.arange(len(long))
            for i in range(4):
                for j in range(i, 4):
                    np.add.at(banded, (3 + i - j, first + j), element[i, j])
            # A ring moves out by W cos + U sin
            spring = stiff * (n**2 - 1.0) ** 2 / centroid**3
            np.add.at(banded, (3, 2 * at), spring * leanSine**2)
            np.add.at(banded, (3, 2 * at + 1), spring * lean**2)
            np.add.at(banded, (2, 2 * at + 1), spring * leanSine * lean)
            loads = np.zeros((size, len(stations)))
            loads[2 * at, np.arange(len(stations))] = centroid * leanSine
            loads[2 * at + 1, np.arange(len(stations))] = centroid * lean
            try:
                # The joint holds the first station
                moved = solveh_banded(banded[:, 2:], loads[2:], check_finite = False)
            except LinAlgError:
                return None
            moved = np.vstack([np.zeros((2, len(stations))), moved])
            out = moved[2 * at] * leanSine[:, None] + moved[2 * at + 1] * lean[:, None]
            moment = stiff[:, None] * (n**2 - 1.0) / centroid[:, None] ** 2 * out * line[None, :]
            moments += (2.0 / (np.pi * n) * np.sin(n * arcs)[:, None, None, None] * np.cos(n * around)[None, :, None, None]
                        * moment[None, None])
        return np.max(np.abs(moments), axis = (0, 1, 3))

    def fewest(self) -> list | None:

        '''The bays' ends with the fewest rings that hold the shell, None where they would stand closer than the strip each works with.'''

        ends = self.bays(1.0, stationCount)
        if ends is None:
            return None
        count = len(ends) - 1
        ends, _ = self.divide(count)
        spacing = np.diff(self.along[ends])
        strips = stripWidth * np.sqrt(self.radius[ends[1:]] / self.cosine[ends[1:]] * self.thickness)
        return ends if np.all(spacing >= strips) else None

    def holdingThickness(self) -> float | None:

        '''The thinnest shell, in steps of `sizeStep`, that rings can hold [m].'''

        given = self.thickness
        try:
            for step in range(1, 400):
                self.setThickness(round((given + step * sizeStep) / sizeStep) * sizeStep)
                if self.fewest() is not None:
                    return self.thickness
        finally:
            self.setThickness(given)
        return None

class _Blade:

    '''What a ring at one station has to carry, and how a blade there does.'''

    def __init__(self, shell: _Shell, station: int, forward: float, aft: float) -> None:

        self.shell, self.station = shell, station
        self.radius = shell.radius[station]
        self.temperature = shell.temperature[station]
        self.modulus, self.yieldStrength = shell.modulus[station], shell.yieldStrength[station]
        self.ultimate = float(shell.curves['tensileStrength'](self.temperature))
        self.bay = 0.5 * (forward + aft)
        near = np.abs(shell.along - shell.along[station]) <= 0.5 * max(forward, aft)
        self.load = float(np.max(shell.pressure[near])) * self.bay
        self.strip = shell.strip(station, forward, aft)
        self.outstand = outstandLimit(self.modulus, self.yieldStrength)

    def section(self, width: float, height: float) -> tuple:

        '''(area [m^2], second moment [m^4], distance to the farther face [m], radius of the centroid [m], buckling load [N/m]).'''

        area, centroid, second = ringSection(width, height, self.shell.thickness, self.strip)
        depth = height + self.shell.thickness
        middle = self.radius + centroid
        return area, second, max(centroid, depth - centroid), middle, 3.0 * self.modulus * second / middle**3

    def stress(self, width: float, height: float, factor: float, moment: float) -> float:

        '''The greatest stress in the ring [Pa] under its loads times a factor, infinite past its buckling load.'''

        area, second, reach, middle, critical = self.section(width, height)
        load = factor * self.load
        if load >= critical:
            return math.inf
        moment += load * middle * outOfRound * middle / (1.0 - load / critical)
        return load * middle / area + moment * reach / second

    def holds(self, width: float, height: float, moments: tuple) -> bool:

        factors = self.shell.factors
        return (self.stress(width, height, factors.onYield, moments[0]) <= self.yieldStrength
                and self.stress(width, height, factors.onUltimate, moments[1]) <= self.ultimate)

    def size(self, width: float | None, height: float | None, moments: tuple) -> tuple:

        '''

        The smallest blade that holds, in steps of `sizeStep`.

        A given width or height is kept, and the largest blade it allows taken where none holds. `moments` are the
        side load's in the ring, with the loads times the factor on yield and on ultimate [N m].

        '''

        if width is not None and height is not None:
            return width, height
        for step in range(1, 2000):
            if width is not None:
                blade = (width, step * sizeStep)
                if blade[1] > self.outstand * width:
                    return width, max(1, step - 1) * sizeStep
            elif height is not None:
                wide = max(smallestBlade, height / self.outstand) + (step - 1) * sizeStep
                blade = (math.ceil(wide / sizeStep - 1e-9) * sizeStep, height)
                if blade[0] > height:
                    return blade
            else:
                wide = smallestBlade + (step - 1) * sizeStep
                blade = (wide, math.floor(self.outstand * wide / sizeStep) * sizeStep)
            if self.holds(*blade, moments):
                return blade
        return blade

    def margins(self, name: str, width: float, height: float, moments: tuple) -> list:

        '''The ring's margins: its buckling, and its stress on yield and ultimate.'''

        factors, checked = self.shell.factors, []
        critical = self.section(width, height)[4]
        checked.append(Margin(name, 'its plane under outside pressure', 'buckling', self.load / self.bay, critical / self.bay,
                              factors.onUltimate, model))
        for mode, strength, factor, moment in (('yield', self.yieldStrength, factors.onYield, moments[0]),
                                               ('ultimate', self.ultimate, factors.onUltimate, moments[1])):
            stress = self.stress(width, height, factor, moment)
            checked.append(Margin(name, 'side load and outside pressure', mode, min(stress, 1e12) / factor, strength, factor, model))
        return checked

def _sizeRings(shell: _Shell, blades: list, width: float | None, height: float | None) -> tuple:

    '''

    Every ring's blade, and the side load's moment in it at each factor.

    A ring takes a larger share of the side load the stiffer it is, so the blades start at what the pressure alone
    asks for and grow until each holds the moment it draws.

    '''

    stations = [blade.station for blade in blades]
    factors = (shell.factors.onYield, shell.factors.onUltimate)
    sizes = [blade.size(width, height, (0.0, 0.0)) for blade in blades]
    for _ in range(100):
        sections = [(second, middle) for _, second, _, middle, _ in (blade.section(*size) for blade, size in zip(blades, sizes))]
        moments = [shell.ovaling(stations, sections, factor) for factor in factors]
        # None: the shell and its rings buckle together, which any larger ring helps
        moments = [np.full(len(blades), 1e12) if found is None else found for found in moments]
        drawn = list(zip(*moments))
        grown = [size if blade.holds(*size, pair) else max(size, blade.size(width, height, pair), key = lambda one: one[0] * one[1])
                 for blade, size, pair in zip(blades, sizes, drawn)]
        if grown == sizes:
            break
        sizes = grown
    return sizes, drawn

#----------------------------------------------------------------------#
# -- The extension -- #
#----------------------------------------------------------------------#

def _rootFillet(corner: tuple, slope: float, side: float, thickness: float, room: float, settings) -> tuple:

    '''

    The arc between the shell's outside and one side of a ring, tangent to both.

    Parameters:
    -----------
    corner : tuple
        Where the two meet, (axial, radial) [m].
    slope : float
        Of the shell's outside there [-].
    side : float
        -1 for the ring's forward side, +1 for its aft one.
    thickness : float
        Of the shell, the wall that carries the stress there [m].
    room : float
        The most of the shell or the ring either end of the arc may take [m].
    settings : blends.BlendSettings
        What it is sized to.

    Returns:
    --------
    tuple
        The arc from the shell to the ring, (axial, radial), its radius [m] and the stress factor it leaves [-].

    '''

    shell, ring = np.array([side, side * slope]) / math.hypot(1.0, slope), np.array([0.0, 1.0])
    opened = math.acos(float(shell @ ring))
    radius = 1e-3 * (settings.radius or max(leastRadius, 1e3 * thickness * radiusOver(settings.factor, math.degrees(opened))))
    radius = min(radius, room * math.tan(0.5 * opened))
    middle = (shell + ring) / np.linalg.norm(shell + ring)
    center = np.array(corner) + radius / math.sin(0.5 * opened) * middle
    ends = [np.array(corner) + radius / math.tan(0.5 * opened) * way - center for way in (shell, ring)]
    first, last = (math.atan2(end[1], end[0]) for end in ends)
    turn = first + np.linspace(0.0, 1.0, 9) * (math.remainder(last - first, 2.0 * math.pi))
    return (center[0] + radius * np.cos(turn), center[1] + radius * np.sin(turn)), radius, stressFactor(radius / thickness, math.degrees(opened))

def _outline(shell: _Shell, rings: list, settings = None) -> tuple:

    '''

    The closed half section of the shell with its rings: (axial, radial) pieces that run smooth from corner to corner,
    and the (radius [m], stress factor) of the fillets at the rings' feet, where `settings` asks for them.

    '''

    # The ends are cut square to the axis, so the outer face is drawn over the same stations, the wall's thickness out
    axial = shell.axial
    outer = shell.radius + shell.thickness * np.hypot(1.0, np.gradient(shell.radius, axial))

    def face(profile: np.ndarray, low: float, high: float) -> tuple:
        places = np.linspace(low, high, max(3, int(math.ceil(outlineCount * (high - low) / (axial[-1] - axial[0])))))
        return places, np.interp(places, axial, profile)

    def edge(first: tuple, second: tuple) -> tuple:
        return tuple(np.array(pair) for pair in zip(first, second))

    pieces, fillets, start = [], [], float(axial[0])
    grade = np.gradient(outer, axial)
    for ring in rings:
        front, back = ring.axial - 0.5 * ring.width, min(ring.axial + 0.5 * ring.width, float(axial[-1]))
        if back > axial[-1] - 1e-9:
            back = float(axial[-1])
        foot, tip = float(np.interp(front, axial, outer)), float(np.interp(ring.axial, axial, outer)) + ring.height
        if settings is None:
            pieces += [face(outer, start, front), edge((front, foot), (front, tip))]
        else:
            arc, *found = _rootFillet((front, foot), float(np.interp(front, axial, grade)), -1.0, shell.thickness, 0.45 * ring.height, settings)
            before = face(outer, start, float(arc[0][0]))
            pieces += [(before[0], np.append(before[1][:-1], arc[1][0])), arc, edge((front, float(arc[1][-1])), (front, tip))]
            fillets.append(tuple(found))
        pieces.append(edge((front, tip), (back, tip)))
        start = back
        # The last ring's aft face is the exit, drawn below down to the bore
        if back < axial[-1]:
            foot = float(np.interp(back, axial, outer))
            if settings is None:
                pieces.append(edge((back, tip), (back, foot)))
                continue
            arc, *found = _rootFillet((back, foot), float(np.interp(back, axial, grade)), 1.0, shell.thickness, 0.45 * ring.height, settings)
            pieces += [edge((back, tip), (back, float(arc[1][-1]))), (arc[0][::-1], arc[1][::-1])]
            fillets.append(tuple(found))
            start = float(arc[0][0])
    if start < axial[-1]:
        pieces.append(face(outer, start, float(axial[-1])))
    inside = tuple(values[::-1] for values in face(shell.radius, float(axial[0]), float(axial[-1])))
    last, first = (float(pieces[-1][0][-1]), float(pieces[-1][1][-1])), (float(pieces[0][0][0]), float(pieces[0][1][0]))
    return [*pieces, edge(last, (float(inside[0][0]), float(inside[1][0]))), inside,
            edge((float(inside[0][-1]), float(inside[1][-1])), first)], fillets

def stiffenExtension(axial, radius, thickness: float, temperature, pressure, machNumber, material: str, ambient: float = 101325.0,
                     count: int | None = None, width: float | None = None, height: float | None = None,
                     sideForce: float | None = None, conductivity: float = 45.0, emissivity: float = 0.7, sink: float = 4.0,
                     factors: SafetyFactors = SafetyFactors(), blends = None) -> ExtensionRings:

    '''

    An extension's rings, laid out and sized.

    Parameters:
    -----------
    axial, radius : array_like
        The shell's inner face from its joint to the exit [m].
    thickness : float
        Of the shell [m].
    temperature : array_like
        Of the shell, running [K].
    pressure, machNumber : array_like
        Of the exhaust at the wall at full chamber pressure [Pa], [-].
    material : str
        One `materials.shellCurves` reads.
    ambient : float
        The engine starts and stops in [Pa].
    count, width, height : int | None, float | None, float | None
        Of the rings [-], [m]; None sizes each.
    sideForce : float | None
        The side load [N], None for Schmucker's estimate.
    conductivity, emissivity, sink : float
        Of the rings [W/m-K], [-], and what they radiate to [K].
    factors : SafetyFactors
    blends : blends.BlendSettings | None
        What the fillets at the rings' feet are sized to, None for sharp corners. They add metal the margins leave out.

    Returns:
    --------
    ExtensionRings

    '''

    curves = shellCurves(material)
    shell = _Shell(axial, radius, thickness, temperature, pressure, machNumber, ambient, curves, factors, sideForce)
    needed, ends = None, [0]
    if ambient > 0.0:
        ends = shell.divide(count)[0] if count else shell.fewest()
        if ends is None:
            needed, ends = shell.holdingThickness(), [0]

    margins, rings = [], []
    lengths = np.diff(shell.along[ends])
    bays = []
    for number, (start, end) in enumerate(zip(ends[:-1], ends[1:]), start = 1):
        capacity, load = (values[end - start - 1] for values in shell.baysFrom(start))
        bays.append(Margin(f'extension bay {number}', 'shell under outside pressure and side load', 'buckling', float(load),
                           float(capacity), factors.onUltimate, model))
    if bays:
        margins.append(worst(bays))

    checked = []
    blades = [_Blade(shell, station, *beside) for station, beside in zip(ends[1:], zip(lengths, [*lengths[1:], 0.0]))]
    sizes, drawn = _sizeRings(shell, blades, width, height) if blades else ([], [])
    for number, (station, blade, (wide, tall), moments) in enumerate(zip(ends[1:], blades, sizes, drawn), start = 1):
        _, heat = finProfile(blade.temperature, tall, wide, conductivity, emissivity, sink)
        _, _, _, _, critical = blade.section(wide, tall)
        # The last ring's aft face is the exit
        place = shell.axial[station] - (0.5 * wide if number == len(lengths) else 0.0)
        middle = blade.radius + shell.thickness + 0.5 * tall
        rings.append(Ring(place, blade.radius, wide, tall, blade.bay, blade.load, critical, float(moments[0]), blade.temperature,
                          float(heat[-1]), 2.0 * math.pi * middle * wide * tall * curves['density']))
        checked.append(blade.margins(f'extension ring {number}', wide, tall, moments))
        # A cold ring holds a hot shell in: the strain between them, and the bend that goes with it in the shell beside it
        swing = np.linspace(roomTemperature, blade.temperature, 40)
        mismatch = float(np.max(curves['cte'](swing))) * (blade.temperature - roomTemperature)
        checked[-1].append(Margin(f'extension ring {number}', 'shell beside it under thermal strain', 'ultimate',
                                  mismatch * math.sqrt(3.0 / (1.0 - poisson**2)), float(np.min(curves['elongation'](swing))) / 100.0,
                                  strainFactor, model, 'strain'))
    margins += [worst(list(kind)) for kind in zip(*checked)]

    span = 0.5 * (shell.radius[1:] + shell.radius[:-1]) + 0.5 * shell.thickness
    shellMass = 2.0 * math.pi * float(np.sum(span * np.diff(shell.along))) * shell.thickness * curves['density']
    greatest = int(np.argmax(shell.force))
    outline, fillets = _outline(shell, rings, blends)
    return ExtensionRings(rings = rings, axial = shell.axial, radius = shell.radius, thickness = shell.thickness,
                          pressure = shell.pressure, ambient = ambient, sideForce = float(shell.force[greatest]),
                          sideAxial = float(shell.axial[greatest]), jointForce = suddenness * float(np.max(shell.force)),
                          jointMoment = float(shell.moment[0]), shellMass = shellMass, ringMass = sum(ring.mass for ring in rings),
                          outline = outline, margins = margins, neededThickness = needed, fillets = fillets)

def checkExtensionRings(nozzle) -> tuple | None:

    '''

    The rings a configuration asks for on its extension.

    Parameters:
    -----------
    nozzle : Nozzle
        With its radiative extension solved.

    Returns:
    --------
    tuple | None
        (ExtensionRings, one line for the run's output, a warning or None), None where the run has no
        radiation-cooled extension.

    '''

    solution = getattr(nozzle, 'radiativeExtensionSolution', None)
    if solution is None:
        return None
    from .extensionCircuit import radiativeRemainder

    part = radiativeRemainder(nozzle.extensionCircuitSolution, len(nozzle.xExtension))
    found = stiffenExtension(
        np.asarray(nozzle.xExtension)[part], np.asarray(nozzle.rExtension)[part], nozzle.extensionThickness,
        np.asarray(solution.extensionWallTemperature), np.asarray(nozzle.extensionNearWallPressure)[part],
        np.asarray(nozzle.extensionNearWallMachNumber)[part], nozzle.extensionMaterial,
        ambient = nozzle.extensionStartPressure, count = nozzle.extensionRingCount, width = nozzle.extensionRingWidth,
        height = nozzle.extensionRingHeight, sideForce = nozzle.extensionSideLoad,
        conductivity = nozzle.extensionThermalConductivity,
        emissivity = nozzle.extensionOuterEmissivity * nozzle.extensionOuterViewFactor, sink = nozzle.extensionSinkTemperature,
        factors = SafetyFactors(onYield = nozzle.yieldFOS, onUltimate = nozzle.ultimateFOS),
        blends = settingsFor(nozzle) if nozzle.blends == 'on' else None)

    if found.neededThickness is not None or not found.rings and found.ambient > 0.0:
        thick = ('' if found.neededThickness is None else
                 f' Rings can hold one of {1e3 * found.neededThickness:.1f} mm.')
        return found, 'Extension rings: none', (f'The extension\'s shell, {1e3 * found.thickness:.1f} mm, is too thin for rings to hold '
                                                f'against {1e-3 * found.ambient:.0f} kPa outside, so none are drawn.{thick}')
    if not found.rings:
        return found, 'Extension rings: none are needed with no pressure outside', None
    least = worst(found.margins)
    blades = ', '.join(f'{1e3 * ring.width:.1f} x {1e3 * ring.height:.1f}' for ring in found.rings)
    line = (f'Extension rings: {len(found.rings)}, {blades} mm, {found.ringMass:.2f} kg on a shell of {found.shellMass:.2f} kg. '
            f'Side load {1e-3 * found.sideForce:.2f} kN, {1e-3 * found.jointForce:.2f} kN and {1e-3 * found.jointMoment:.2f} kN m '
            f'at the joint as it comes suddenly. Least margin {least.value:+.2f}, {least.label}')
    said = [] if least.value >= 0.0 else [f'The extension does not hold its loads: {least.label}, margin {least.value:+.2f}.']
    peak, measured = float(np.max(solution.extensionWallTemperature)), shellCurves(nozzle.extensionMaterial)['hottest']
    if peak > measured:
        said.append(f'The extension reaches {peak:.0f} K and its rings are sized with the strength of {nozzle.extensionMaterial} '
                    f'at {measured:.0f} K, the hottest it was measured at.')
    return found, line, ' '.join(said) or None
