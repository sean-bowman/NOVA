
# -- NOVA: Nozzle Class Definition -- #

r'''

NOVA:

- Nozzle
- Optimization for
- Variable
- Applications

      / \__
     (    @\___
     /         O
    /   (_____/
   /_____/   U

You heard the man, make da nozzle!

This class definition structures the generation of nozzle geometry.

----------------------------------------------------------------------
                Geometry Generation Conventions
----------------------------------------------------------------------

> To maintain geometric conventions across geometry generators, and to
enforce a cartesian axis convention onto the otherwise radially
symmetric nozzle, the coordinate axes are defined as follows:

For nozzle contour generation (2D Axisymmetric):
    - X (i_hat) is the direction of the outgoing plume along the
      nozzle axis.
    - Y/R (j_hat) is the orthogonal direction to the nozzle axis
      and represents the radial direction away from the nozzle axis

For cooling channel generation (3D):
    - X (i_hat) is the direction of the outgoing fluid from
      the inlet/outlet of the nozzle volute
    - Y (j_hat) is the direction orthogonal to X (i_hat) in the plane
      of the scroll of the nozzle volute
    - Z (k_hat) completes orthogonality, and is the direction of the
      nozzle axis

> To that end, when planar cooling channel cross sections are drawn
they are created in the YZ plane. This geometry convention aligns with
the conventions of traditional CAD softwares such that importing nozzle
geometry from this generator will line up with expectations and
conventions for typical CAD softwares.

> All units are in Mass Base SI
    - Length      [m]
    - Area        [m^2]
    - Volume      [m^3]
    - Temperature [K]
    - Pressure    [Pa]
    - Mass Flow   [kg/s]

Author: Sean Bowman

'''

# The facade holds configuration, delegates each stage to the module that owns it, and stores
# what comes back. Numerics, plotting and dataframes belong to those modules, so the only
# third-party name this file needs is numpy.
import os
import warnings
from typing import Any
import numpy as np
# The CEA interface needs rocketcea, which is the one dependency here that is
# commonly missing, so the failure names it.
# The state objects and solvers each stage delegates to. Nothing arrives by wildcard, so this
# block is the whole of what the module binds for its own use.
try:
    from .figures import exportInteractiveFigures, exportStaticFigures
    from .regenChannels import RegenChannelState, regenChannelOutputs, solveRegenChannels
    from .nozzleVolutes import RegenVoluteState, regenVoluteOutputs, solveRegenVolutes
    from .chamber import (ConvergingSectionState, convergingSectionOutputs,
                          solveConvergingSection)
    from .regenStations import RegenStationState, regenStationOutputs, solveRegenStations
    from .geometryTools import sizedThroatRadius
    from .radiativeCooling import (RadiativeShell, radiativeExtensionOutputs,
                                   radiativeNozzleExtension)
    from .config import setInputs as readConfiguration
    from .errors import FusedPartError
    from .exports import exportData as writeExportData, pickleNozzle as writePickledNozzle
    from .fusedPart import exportFusedPart as writeFusedPart
    from .printPreparation import announce as announcePrintCheck
    from .regenThermal import RegenThermalContext
    from .characteristics import CharacteristicGas
    from .contourKernel import ThroatGeometry
    from .contour import (ContourSolution, contourSolutionOutputs, throatScalingFactor,
                          solveConicalContour, divergingSectionFamily,
                          truncatedIdealContour as solveTruncatedIdealContour,
                          thrustOptimizedParabolicContour as solveThrustOptimizedParabolicContour,
                          thrustOptimizedContour as solveThrustOptimizedContourWall,
                          solveDesignPoint)
except ImportError as error:
    raise ImportError('Could not import NOVA\'s modules: {}. If the CEA interface is the problem, install its backend with "pip install rocketcea".'.format(error)) from error

#--------------------------------------------------------------------------------------------------------------------------#
# -- Exhaust Plume -- #
#--------------------------------------------------------------------------------------------------------------------------#

# Nozzle.plumeStructure and Nozzle.plumeField below are the product face of the plume correlations
# in plume.py and the station march in stationMarch.py. Code that wants those modules' own names
# imports them from there.

from .boundaryLayer import frictionPerformanceDebit, solveBoundaryLayer, wallTemperatureProfile
from .extensionCircuit import (ExtensionCircuitState, extensionWallProfile, radiativeRemainder,
                               solveExtensionCircuit)
from .extensionFilm import ExtensionFilmState, solveExtensionFilm
from .errors import InvalidInputError
from .performance import summarizePerformance
from .turbineExhaust import turbineExhaustState
from .validation import specified
from . import progress
from .plume import PlumeContour, PlumeField, plumeCharacteristicSeed, solvePlumeStructure
from .stationMarch import plumeFieldDefaultReach, plumeFieldRadialPoints, solveStationField

# What a front end following the run calls each diverging section family's stage
divergingSectionLabels = {
    'conical':                 'Conical contour',
    'truncatedIdeal':          'Truncated ideal contour',
    'thrustOptimizedParabola': 'Thrust-optimized parabola',
    'thrustOptimizedContour':  'Thrust-optimized contour',
}

class Nozzle:

    '''

    A nozzle: its wall, its cooling jacket, and the exhaust that leaves it.

    The class carries one engine's configuration and delegates each stage of a run to the module
    that owns it. It holds state and sequences the work; the physics lives in `contour`,
    `chamber`, `regenChannels`, `channelSizing`, `regenThermal`, `nozzleVolutes`, `feedLines`,
    `structuralMargins`, `radiativeCooling` and `plume`.

    ----------------------------------------------------------------------
                                What it builds
    ----------------------------------------------------------------------

    Diverging wall, in four families selected by `divergingSectionType`: a cone, a truncated
    ideal contour solved by the axisymmetric method of characteristics, a thrust-optimized
    parabola read off the Rao chart, and a thrust-optimized contour searched over a cubic Bezier
    bell.

    Converging section and combustion chamber, sized from `Lstar` or `chamberLength`.

    Regenerative cooling jacket: circular, rectangular or helical channels, sized station by
    station against a wall temperature limit, with the coolant marched from inlet to outlet. Film
    cooling and an uncooled radiation-cooled extension attach to the same solve.

    Inlet and outlet volutes, the inlet at the aft end of the jacket and the outlet at the
    injector face.

    Exhaust plume, either from correlations or by continuing the characteristics march past the
    lip.

    ----------------------------------------------------------------------
                                    Units
    ----------------------------------------------------------------------

    Every quantity crossing a public method boundary is mass-base SI: meters, square and cubic
    meters, kilograms, seconds, kelvin, pascals and kilograms per second. Angles are degrees, as
    configurations name them. Conversions belong at the edge, in `units`.

    ----------------------------------------------------------------------
                                Primary inputs
    ----------------------------------------------------------------------

    Set by `setInputs` from a configuration, or assigned directly.

    Fuel, Oxidizer : str
        CEA propellant names, case sensitive.
    OFRatio : float
        Oxidizer to fuel mass ratio [-], or 'maxisp' to let CEA pick it.
    chamberPressure : float
        Chamber stagnation pressure [Pa].
    thrust : float
        Target thrust [N]. Specify this or `engineMassFlow`, not both.
    engineMassFlow : float
        Engine mass flow [kg/s]. Specify this or `thrust`, not both.
    expansionRatio : float
        Exit area ratio [-]. Specify this or `targetExitPressure`, not both.
    targetExitPressure : float
        Target exit static pressure [Pa]. Specify this or `expansionRatio`, not both.
    divergingSectionType : str
        'cone', 'tic' (truncated ideal contour), 'top' (thrust-optimized parabola) or 'toc'
        (thrust-optimized contour, searched).
    lengthFraction : float
        Length as a fraction of the equivalent 15 degree cone [-].

    Cooling jacket:

    material : str
        Wall alloy, resolved against the materials store.
    coolant : str
        REFPROP fluid name, case sensitive.
    coolantInitialTemperature, coolantInitialPressure, coolantMassFlow : float
        Coolant state at the jacket inlet [K], [Pa], [kg/s].
    channelType : str
        Cross-section family: 'circle', 'rectangular' or 'helical'. A rectangle's width fills the
        pitch at the cold wall less the rib, and its depth is sized. A helix runs at a constant
        angle to the meridian with a fixed aspect ratio, its size is sized, and its rib varies.
    channelHelixAngle, channelAspectRatio : float
        A helix's angle from the meridian [deg] and its depth as a multiple of its width [-].
    minChannelWidth, channelCornerRadius, maxChannelAspectRatio, maxChannelDepth : float
        A rectangle's narrowest width [m], corner radius [m], and the depth it may reach as a
        multiple of its width [-] and outright [m].
    nChannel : int
        Channels around the circumference [-].
    hotWallThickness, shellThickness, infillThickness : float
        Wall between coolant and exhaust, outer shell, and material left between neighboring
        channels [m]. A sized shell is never thinner than shellThickness, nor a sized rib than
        infillThickness.
    ribSizing, ribMargin
        How the ribs between the channels are set: 'uniform' at infillThickness, or 'sized' to the
        rib check's margin at every station (jacketRibs).
    shellSizing, shellProfile, shellProfileKey, shellMargin
        How the shell runs along the jacket: 'uniform' at shellThickness, a 'profile' of
        [key, thickness] pairs in the key named, or 'sized' to the ring check's margin at every
        station (jacketShell).
    shellMaterial, closeoutThickness
        The alloy of the structural jacket and all that stands on it, None where it is the liner's, and
        the liner's metal left over the channels under it, part of the shell's thickness [m]
        (bimetalJacket).
    maxWallTemperature : float
        Hot wall temperature the sizing loop solves each station to [K].
    climbWallThickness : float | None
        What the hot wall thickens to where the channels climb to a volute [m]. None keeps it as it is.

    ----------------------------------------------------------------------
                                Primary outputs
    ----------------------------------------------------------------------

    xNozzleWall, rNozzleWall : numpy.ndarray
        Wall coordinates, axial and radial [m].
    thrustCoef : float
        Thrust coefficient of the generated contour [-].
    exitExpansionRatio : float
        Area ratio the contour actually reaches [-].
    nozzleNearWallTemperature, nozzleNearWallPressure : numpy.ndarray
        Exhaust state along the wall [K], [Pa].
    channelRadius : numpy.ndarray
        Solved channel radius at each station [m].

    An output still None after a run means that branch was never reached, which is kept rather
    than hidden behind a zero.

    ----------------------------------------------------------------------
                                    Methods
    ----------------------------------------------------------------------

    Contour:

        truncatedIdealContour               characteristics wall, returns its figure of merit
        thrustOptimizedParabolicContour     Rao chart parabola
        thrustOptimizedContour              searched cubic Bezier bell
        solveTruncatedIdealDesignPoint      solves the design Mach for a requested design point
        conicalNozzle                       straight-walled cone
        convergingSection                   chamber and converging wall onto the diverging contour
        truncateForRegen                    splits the contour into jacket and extension

    Cooling:

        generateRegenChannels               channels and the jacket around them
        generateRegenVolutes                inlet and outlet volutes
        checkVoluteMouths                   the jacket where its channels open into them
        generateRadiativeExtension          wall temperature of the uncooled extension

    Plume:

        plumeContour                        characteristics net a plume is seeded from
        plumeStructure                      correlated jet boundary, shock cells and Mach disk
        plumeCharacteristicSeed             mesh and gas state the march starts from
        plumeField                          plume interior, continuing the march past the lip

    Configuration, export and the whole run:

        setInputs                           read a configuration and close the design point
        exportData                          contours, geometry, channel profile and performance
        exportFusedPart                     the cooled nozzle as one part, STEP and STL
        pickleNozzle                        pickle the object
        generateNozzle                      the full pipeline, from configuration to export

    Each solver is fed by a state builder of the same name: `convergingSectionState`,
    `regenStationState`, `regenChannelState`, `regenThermalContext`, `regenVoluteState` and
    `radiativeExtensionInputs`. They gather what the solver reads off this object, so the solver
    itself never touches a `Nozzle`.

    ----------------------------------------------------------------------
                                     Use
    ----------------------------------------------------------------------

    The whole pipeline from a configuration:

    >>> nozzle = Nozzle()
    >>> nozzle.generateNozzle()                                # the shipped reference nozzle
    >>> nozzle.generateNozzle(configPath = 'myEngine.json')    # or one of your own

    Or a stage at a time, setting the inputs directly:

    >>> nozzle = Nozzle()
    >>> nozzle.Fuel = 'HDPE'
    >>> nozzle.Oxidizer = 'O2'
    >>> nozzle.chamberPressure = 15e6
    >>> nozzle.thrust = 150e3
    >>> nozzle.OFRatio = 2.7
    >>> nozzle.targetExitPressure = 101325
    >>> nozzle.solveTruncatedIdealDesignPoint(lengthFraction = 0.8)

    Requires rocketcea for the thermochemistry and ctREFPROP for coolant properties.

    '''

    # ------------------------------------------------------------------------------------------------------------------------------------- #
    # -- Default values for nozzle object -- #
    # ------------------------------------------------------------------------------------------------------------------------------------- #

    def __init__(self):

        '''

        Declare every attribute a run will touch.

        Little of this is a default in the useful sense. Six of the attributes below are read
        while still empty; every other one is overwritten by the configuration reader, or by
        the solver that owns it, before anything looks at it. What the block provides is a
        single declaration point: the state builders copy fields off the Nozzle by name, so
        an attribute missing from here is dropped silently rather than raising, and the unit
        of each one is recorded beside it.

        None is the placeholder throughout. The exceptions are the channel point clouds,
        which are concatenated into while still empty and so have to be arrays.

        '''

        # -- Nozzle Contour Properties -- #

        # Primary Parameters

        self.Fuel                                     = None     # [case sensitive string of CEA propellant name]
        self.Oxidizer                                 = None     # [case sensitive string of CEA propellant name]
        self.chamberPressure: float | None            = None     # [Pa]

        # Specify one - Calculate other: Engine Design Constraints
        # Set 1:
        self.thrust                                   = None     # [N]
        self.engineMassFlow: float | None             = None     # [kg/s]
        # Set 2:
        self.targetExitPressure: float | None         = None     # [Pa]
        self.plumeAmbientPressure                     = None     # [Pa] ambient the plume is drawn against
        self.plumeFieldReach                          = None     # [-] lip radii the plume march runs; None skips it
        self.expansionRatio                           = None     # [-]

        # Additional optional properties
        self.lengthFraction                           = None     # [float]
        self.OFRatio: float | str | None              = None     # [-]
        self.fuelInitialTemperature                   = None     # [K]
        self.oxidizerInitialTemperature               = None     # [K]
        self.numContourPoints: int | None             = None     # [int]
        self.regenTruncationType                      = None     # [str] 'none', 'temp' or 'er'
        self.regenTruncationValue                     = None     # [K] or [-], by regenTruncationType
        self.convergingSectionAngle                   = None     # [deg]
        self.chamberDiameter: float | None            = None     # [m]

        # Combustion chamber sizing. Specify one; leave the other unset.
        self.Lstar                                    = None     # [m] characteristic length, Vc / At
        self.chamberLength                            = None     # [m] cylindrical barrel length

        # Chamber outputs, filled by _prependCombustionChamber()
        self.chamberBarrelLength: float | None        = None     # [m]
        self.chamberVolume: float | None              = None     # [m^3]
        self.chamberLstarActual: float | None         = None     # [m]
        self.chamberContractionRatio: float | None    = None     # [-]

        # # Non-dimensional parameters (From Rao Nozzle)
        self.throatRadiusNonDimensional               = 1        # [-] Non-dimensional
        self.throatInletCurvatureNonDimensional       = 1.5      # [-] Non-dimensional
        self.throatOutletCurvatureNonDimensional      = 0.382    # [-] Non-dimensional
        self.transonicModel                           = 'sauer'  # [str] starting-line solution
        self.nearWallStateModel                       = 'transonic'  # [str] converging near-wall state
        self.initialWallAngleFraction                 = 0.25     # [-] of the design Prandtl-Meyer angle
        self.divergingSectionDesignVariables          = None     # [tuple] pins the searched wall
        self.nozzleScalingFactor: float | None        = None     # [-] Non-dimensional

        # Calculated Properties

        # CEA
        self.ceaOutput: Any                           = None     # CEA object; set once CEA runs, guarded by hasattr
        self.chamberRGasConstant: float | None        = None     # [-]
        self.gammaModel                               = 'chamber' # [str]
        self.combustionChamberGamma                   = None     # [-]
        self.effectiveGamma                           = None     # [-]
        self.chamberGamma: float | None               = None     # [-]
        self.throatGamma: float | None                = None     # [-]
        self.chamberStagnationTemperature: float | None = None   # [K]
        self.maxAdiabaticVelocity: float | None       = None     # [m/s]
        self.exitMachNumber                           = None     # [-]
        self.idealMachNumber: float | None            = None     # [-]

        # Truncated Ideal Contour/Converging Section
        self.numCharacteristics                       = None     # [int]
        self.throatArea                               = None     # [m^2]
        self.theoreticalCharacteristicVelocity        = None     # [m/s]
        self.deliveredCharacteristicVelocity          = None     # [m/s]
        self.xNozzleWallDivergingNonDimensional       = None     # [-]
        self.rNozzleWallDivergingNonDimensional       = None     # [-]
        self.xNozzleWall: np.ndarray | None           = None     # [m]
        self.rNozzleWall: np.ndarray | None           = None     # [m]
        self.nozzleNearWallTemperature                = None     # [K]
        self.nozzleNearWallPressure                   = None     # [Pa]
        self.nozzleNearWallVelocity                   = None     # [m/s]
        self.nozzleNearWallMachNumber                 = None     # [-]
        self.thrustCoef                               = None     # [-], against targetExitPressure
        self.performance                              = None     # PerformanceSummary, estimated and delivered

        self.xRegenNozzle: np.ndarray | None          = None     # [m]
        self.rRegenNozzle: np.ndarray | None          = None     # [m]
        self.regenSectionNearWallTemperature: np.ndarray | None = None # [K]
        self.regenSectionNearWallRecoveryTemperature: np.ndarray | None = None # [K]
        self.regenSectionNearWallPressure: np.ndarray | None = None # [Pa]
        self.regenSectionNearWallVelocity             = None     # [m/s]
        self.regenSectionNearWallMachNumber: np.ndarray | None = None # [-]

        self.xExtension                               = None     # [m]
        self.rExtension                               = None     # [m]

        self.thermalConductivityRegenSection          = None     # [W/m-K]
        self.viscosityRegenSection                    = None     # [Pa-s]
        self.prandtlNumberRegenSection                = None     # [-]
        self.gammaRegenSection: np.ndarray | None     = None     # [-]
        self.gasConstantRegenSection: np.ndarray | None = None   # [J/K]
        self.specificHeatRegenSection                 = None     # [J/kg-K]
        self.densityRegenSection                      = None     # [kg/m^3]
        self.reynoldsNumberRegenSection               = None     # [-]
        self.molecularWeightRegenSection: np.ndarray | None = None # [kg/mol]

        self.exitExpansionRatio                       = None     # [-]
        self.inletContractionRatio                    = None     # [-]
        self.areaRatioArray                           = None     # [-]

        # -- Regenerative Cooling Jacket Properties -- #

        # Geometric Inputs
        self.hotWallThickness: float | None           = None     # [m]
        self.shellThickness: float | None             = None     # [m] uniform, or the thinnest a sized shell may be
        self.shellSizing: str                         = 'uniform'  # 'uniform', 'profile' or 'sized' (jacketShell)
        self.shellProfile                             = None     # [key, thickness [m]] pairs, or one thickness
        self.shellProfileKey: str                     = 'areaRatio'  # the key shellProfile is written in
        self.shellMargin: float                       = 0.0      # [-] the least margin a sized shell meets at every station
        self.shellMaterial: str | None                = None     # a second alloy's name, None where the part is one alloy (bimetalJacket)
        self.closeoutThickness: float                 = 0.001    # [m] the liner's metal over the channels under a jacket of a second alloy
        self.shellThicknessTrimmed                    = None     # [m] at each station of the jacketed wall, as built
        self.channelDepthTrimmed                      = None     # [m] the depth the shell closes over at those stations
        self.numCSPointsChannel: int | None           = None     # [int]
        self.numCrossSections: int | None             = None     # [int]f
        self.infillThickness                          = None     # [m]
        self.ribSizing: str                           = 'uniform'  # 'uniform' or 'sized' (jacketRibs)
        self.ribMargin: float                         = 0.0      # [-] the least margin a sized rib meets at every station

        # dynamicChannelRadii
        self.dcrData                                  = {}
        self.channelType                              = None     # [str]
        self.channelSizingMode                        = 'thermal' # [str]
        self.manualChannelProfile                     = None     # [m], or [key, m] pairs, or a path
        self.manualChannelProfileKey                  = 'areaRatio' # [str]
        self.gasSideAxialModel                        = None     # [str]
        self.coolantGeometryCorrections               = None     # [bool]
        self.coolantRoughnessModel                    = None     # [str]
        self.channelSurfaceRoughness                  = None     # [m]
        self.minChannelRadius                         = 0.00075  # [m], half the depth of a rectangle
        self.minChannelWidth: float | None            = None     # [m], rectangles
        self.channelCornerRadius: float | None        = None     # [m], rectangles
        self.maxChannelAspectRatio: float | None      = None     # [-], rectangles
        self.maxChannelDepth: float | None            = None     # [m], rectangles
        self.channelHelixAngle: float | None          = None     # [deg], helices
        self.channelAspectRatio: float | None         = None     # [-], helices
        self.channelRibThickness: np.ndarray | None   = None     # [m]
        self.channelRibRatio: np.ndarray | None       = None     # [-] the rib's thickness over the width beside it
        self.channelLean: np.ndarray | None           = None     # [-] cosine of the channel's angle round the wall
        self.channelWidth: np.ndarray | None          = None     # [m]
        self.channelDepth: np.ndarray | None          = None     # [m]
        self.channelWallTemperature: np.ndarray | None = None    # [K]
        self.channelThermalResults: dict | None = None           # station arrays of the jacket solve, by quantity
        self.channelProfilePoints: np.ndarray | None  = None     # [-], [m]
        self.maxChannelRadius                         = None     # [m]
        self.coolantExitPressure                      = None     # Pa
        self.coolantExitTemperature                   = None     # K

        # Regen Outputs
        self.nChannel: int | None                     = None     # [int]
        self.channelRadius: np.ndarray | None         = None     # [m]
        self.xChannelCenterline2D                     = None     # [m]
        self.rChannelCenterline2D                     = None     # [m]
        self.wrapAngles                               = None     # [m]
        self.xChannelCenterline3D: np.ndarray | None  = None     # [m]
        self.yChannelCenterline3D                     = None     # [m]
        self.zChannelCenterline3D                     = None     # [m]
        self.rChannelCenterline3D                     = None     # [m]
        self.xNozzleShell: np.ndarray | None          = None     # [m]
        self.rNozzleShell: np.ndarray | None          = None     # [m]

        self.xRegenNozzleTrimmed                      = None     # [m]
        self.rRegenNozzleTrimmed: np.ndarray | None   = None     # [m]
        self.gammaRegenSectionTrimmed: np.ndarray | None = None  # [-]
        self.molecularWeightRegenSectionTrimmed: np.ndarray | None = None # [kg/mol]
        self.gasConstantRegenSectionTrimmed: np.ndarray | None = None # [J/K]
        self.regenSectionNearWallTemperatureTrimmed: np.ndarray | None = None # [K]
        self.regenSectionNearWallRecoveryTemperatureTrimmed: np.ndarray | None = None # [K]
        self.regenSectionNearWallMachNumberTrimmed: np.ndarray | None = None # [-]
        self.regenSectionNearWallPressureTrimmed: np.ndarray | None = None # [Pa]

        self.xRegenNozzleInterfaced: np.ndarray | None = None    # [m]
        self.rRegenNozzleInterfaced                   = None     # [m]
        self.numOutletInterfaceCS                     = None     # [int]
        self.numInletInterfaceCS                      = None     # [int]
        self.xOutletInterface                         = None     # [m]
        self.rOutletInterface                         = None     # [m]
        self.xInletInterface                          = None     # [m]
        self.rInletInterface                          = None     # [m]

        self.xNozzleHotWallMesh                       = None     # [m]
        self.yNozzleHotWallMesh                       = None     # [m]
        self.zNozzleHotWallMesh                       = None     # [m]

        self.xNozzleColdWallMesh                      = None     # [m]
        self.yNozzleColdWallMesh                      = None     # [m]
        self.zNozzleColdWallMesh                      = None     # [m]

        self.xNozzleShellMesh                         = None     # [m]
        self.yNozzleShellMesh                         = None     # [m]
        self.zNozzleShellMesh                         = None     # [m]

        self.yChannel: np.ndarray                     = np.array([]) # [m]
        self.xChannel: np.ndarray                     = np.array([]) # [m]
        self.zChannel: np.ndarray                     = np.array([]) # [m]

        # Volute Inputs
        self.makeInletVolute                          = None     # 'on' , 'off'
        self.makeOutletVolute                         = None     # 'on' , 'off'
        self.numCSPointsVolute                        = None     # [int]
        self.voluteRelativeRoll                       = None     # [deg]
        self.voluteScrollType                         = 'ring'   # 'ring' , 'cutwater'
        self.maxVoluteBore                            = 0.15     # [m]
        self.minVoluteWallThickness                   = 1.0e-3   # [m]
        self.voluteFOS                                = 1.5      # []
        self.voluteRoofWall                           = 'uniform' # 'uniform' , 'tapered' wall under a volute's roof
        self.climbWallThickness: float | None         = None     # [m] the wall under a climb to a volute, None the hot wall's

        self.inletVoluteCrossSection                  = None     # 'circle' , 'squarc'
        self.inletVoluteAlignment                     = None     # 'n' , 's' , 'o' , 'i' , 'no' , 'ni' , 'so' , 'si' , 'c'  (outward is 'i')
        self.inletVolutePrintability                  = None     # 'off' , 'thick' , 'thin
        self.inletVoluteSupportThickness              = 0.75e-3  # [m] support wall width, one or one per section
        self.inletVoluteTilt                          = None     # [deg]
        self.inletVoluteAxialOffset                   = None     # [m]

        self.outletVoluteCrossSection                 = None     # 'circle' , 'squarc'
        self.outletVoluteAlignment                    = None     # 'n' , 's' , 'o' , 'i' , 'no' , 'ni' , 'so' , 'si' , 'c'
        self.outletVolutePrintability                 = None     # 'off' , 'thick' , 'thin
        self.outletVoluteSupportThickness             = 0.75e-3  # [m] support wall width, one or one per section
        self.outletVoluteTilt                         = None     # [deg]
        self.outletVoluteAxialOffset                  = None     # [m]
        self.outletVoluteFlareRoverD                  = None     # [-]
        self.outletVoluteFlareLength                     = None     # [m]

        # The line from each volute's throat to its fitting (feedLines)
        self.inletLineFitting                              = 'off'    # 'off' , 'stub' , 'grayloc' , 'flared' , 'flange'
        self.inletLineSize: str | None                     = None     # the fitting's size, None for the smallest that fits
        self.inletLineBore: float | None                   = None     # [m] None holds the scroll's velocity
        self.inletLineLean: float | None                   = None     # [deg] from radial toward the forward end, None to print
        self.inletLineTurn                                 = 0.0      # [deg] of the one bend
        self.inletLineClocking                             = 0.0      # [deg] the way it bends, 0 further forward
        self.inletLineLength                               = 0.05     # [m] straight run to the fitting
        self.inletLineForce                                = 0.0      # [N] the feed system puts on the fitting, any way it points
        self.inletLineMoment                               = 0.0      # [N m] the same
        self.outletLineFitting                             = 'off'    # 'off' , 'stub' , 'grayloc' , 'flared' , 'flange'
        self.outletLineSize: str | None                    = None     # the fitting's size, None for the smallest that fits
        self.outletLineBore: float | None                  = None     # [m] None holds the scroll's velocity
        self.outletLineLean: float | None                  = None     # [deg] from radial toward the forward end, None to print
        self.outletLineTurn                                = 0.0      # [deg] of the one bend
        self.outletLineClocking                            = 0.0      # [deg] the way it bends, 0 further forward
        self.outletLineLength                              = 0.05     # [m] straight run to the fitting
        self.outletLineForce                               = 0.0      # [N] the feed system puts on the fitting, any way it points
        self.outletLineMoment                              = 0.0      # [N m] the same
        self.lineBendRadius                                = 1.5      # [-] centerline radius of a bend over the bore
        # The flanges the jacket bolts to its injector and an extension by (interfaceFlanges)
        self.injectorFlange                                = 'off'    # 'on' , 'off'
        self.injectorFlangeForce                           = 0.0      # [N] pulling the joint open besides the gas
        self.injectorFlangeMoment                          = 0.0      # [N m] the same
        self.injectorFlangeStandoff: float | None          = None     # [m] face ahead of the wall's forward end, None for the nearest that clears
        self.extensionFlange                               = 'off'    # 'on' , 'off'
        self.extensionFlangeForce                          = 0.0      # [N] pulling the joint open besides the gas
        self.extensionFlangeMoment                         = 0.0      # [N m] the same
        self.flangeSeal                                    = 'cRing'  # 'cRing' , 'oRing'
        self.flangeSealSection: str | None                 = None     # the seal's section [in], None for one that suits the bore
        self.flangeBoltGrade                               = 'A453 660' # of boltedJoint.boltGrades
        self.flangeBoltSize: str | None                    = None     # a metric coarse thread, None for the least metal
        self.flangeBoltCount: int | None                   = None     # [-] None for the least metal
        self.flangeThickness: float | None                 = None     # [m] of the ring, None for the least that holds
        # The rings that hold a radiation-cooled extension round (extensionRings)
        self.extensionRings                                = 'off'    # 'on' , 'off'
        self.extensionRingCount: int | None                = None     # [-] None for the fewest that hold
        self.extensionRingWidth: float | None              = None     # [m] along the axis, None for the least metal
        self.extensionRingHeight: float | None             = None     # [m] off the shell, None for the least metal
        self.extensionStartPressure                        = 101325.0 # [Pa] outside while the engine starts and stops
        self.extensionSideLoad: float | None               = None     # [N] None for Schmucker's estimate
        # The fillets where one body meets another (blends)
        self.blends                                        = 'off'    # 'on' , 'off'
        self.blendStressFactor                             = 2.0      # [-] the most a fillet leaves of its corner's stress concentration
        self.blendRadius: float | None                     = None     # [m] of every fillet, None to size each
        # The bosses pressure taps and thermocouples screw into, each a dict (instrumentPorts.readPorts)
        self.instrumentPorts: list                         = []
        # The mark on the part (partMark): what it is, the face it is on and what it says
        self.partMark                                      = 'off'    # 'off', 'raised' or 'sunk'
        self.markFace                                      = 'shell'  # 'shell', 'injectorFlange' or 'extensionFlange'
        self.markDepth                                     = 0.4e-3   # [m] off the face or into it
        self.markStroke                                    = 0.5e-3   # [m] width of a line, which everything in it scales with
        self.markPosition: float | None                    = None     # [m] of its middle from the throat, None to find a clear place
        self.markClocking: float | None                    = None     # [deg] of its middle about +X from +Y, None to find a clear place
        self.markCode                                      = 'on'     # 'on' , 'off'  its Data Matrix code
        self.markSerial                                    = ''       # the part's serial, nothing for none
        self.markDate: str | None                          = None     # year-month-day, None for the day of the run
        self.markConfiguration: dict | None                = None     # what the run was asked for, whose hash is on the part
        # Factors of safety of the structural margins (structuralMargins)
        self.yieldFOS                                      = 1.10     # [-] on net section yield
        self.ultimateFOS                                   = 1.40     # [-] on net section ultimate
        self.pressureFOS: float | None                     = None     # [-] on ultimate under pressure alone, None by the line's bore
        self.firingCycles: float | None                    = None     # [-] firings the hot wall is to stand, None for no margin on its life

        # Volute Outputs
        self.inletVolute: Any                         = None     # Volute object; set when volute is built
        self.xInletVolute                             = None     # [m]
        self.yInletVolute                             = None     # [m]
        self.zInletVolute                             = None     # [m]
        self.xInletVoluteShell                        = None     # [m]
        self.yInletVoluteShell                        = None     # [m]
        self.zInletVoluteShell                        = None     # [m]
        self.xInletVoluteSupportWall                  = None     # [m]
        self.yInletVoluteSupportWall                  = None     # [m]
        self.zInletVoluteSupportWall                  = None     # [m]
        self.xInletVoluteSupportUpper                 = None     # [m]
        self.yInletVoluteSupportUpper                 = None     # [m]
        self.zInletVoluteSupportUpper                 = None     # [m]
        self.xInletVoluteSupportLower                 = None     # [m]
        self.yInletVoluteSupportLower                 = None     # [m]
        self.zInletVoluteSupportLower                 = None     # [m]

        self.inletLine: Any                           = None     # feedLines.FeedLine, the inlet volute's line
        self.outletLine: Any                          = None     # feedLines.FeedLine, the outlet volute's line
        self.interfaceFlanges: dict                   = {}       # of interfaceFlanges.InterfaceFlange by 'injector' and 'extension'
        self.extensionRingSolution: Any               = None     # extensionRings.ExtensionRings
        self.placedPorts: list                        = []       # of instrumentPorts.InstrumentPort
        self.jointBlends: list                        = []       # of blends.Blend, on the jacket's own bodies
        self.placedMark: Any                          = None     # partMark.PartMark, on the fused part's face
        self.structuralMargins: list | None           = None     # of structuralMargins.Margin, None where nothing is checked
        self.jacketShellNeeded: float | None          = None     # [m] uniform shell at which the jacket's least margin is zero
        self.hotWallLife: Any                         = None     # wallLife.HotWallLife, None where the alloy has no fatigue curve
        self.outletVolute: Any                        = None     # Volute object; set when volute is built
        self.xOutletVolute                            = None     # [m]
        self.yOutletVolute                            = None     # [m]
        self.zOutletVolute                            = None     # [m]
        self.xOutletVoluteShell                       = None     # [m]
        self.yOutletVoluteShell                       = None     # [m]
        self.zOutletVoluteShell                       = None     # [m]
        self.xOutletVoluteSupportWall                 = None     # [m]
        self.yOutletVoluteSupportWall                 = None     # [m]
        self.zOutletVoluteSupportWall                 = None     # [m]
        self.xOutletVoluteSupportUpper                = None     # [m]
        self.yOutletVoluteSupportUpper                = None     # [m]
        self.zOutletVoluteSupportUpper                = None     # [m]
        self.xOutletVoluteSupportLower                = None     # [m]
        self.yOutletVoluteSupportLower                = None     # [m]
        self.zOutletVoluteSupportLower                = None     # [m]

        # -- Heat Transfer Model -- #

        # Inputs
        self.filmCooling                              = 'off'    # [str]
        self.filmCoolant                              = None     # [fluid name]
        self.filmMassFlow                             = None     # [kg/s]
        self.filmInletTemperature                     = None     # [K]
        self.filmInjectionAxialPosition               = None     # [m]
        self.filmSlotHeight                           = None     # [m]
        self.regenSectionFilmDrivingTemperature       = None     # [K]
        self.regenSectionFilmDrivingTemperatureTrimmed = None    # [K]
        self.regenSectionFilmEffectiveness            = None     # [-]
        self.regenSectionFilmPropertyCorrection       = None     # [-]
        self.filmCoolingModel                         = 'hatchPapell' # [str]
        self.filmCoolantMixtureRatio                  = 0.0      # [-]
        self.filmEntrainmentMultiplier                = 3.5      # [-]
        self.regenSectionFilmEntrainmentFlowRatio     = None     # [-]
        self.regenSectionFilmWallMixtureRatio         = None     # [-]
        self.regenSectionFilmEntrainmentMultiplier    = None     # [-]

        # Gas generator and turbine, specified rather than solved; their exhaust can film the
        # extension. Unset mixture ratio means no gas generator.
        self.gasGeneratorMixtureRatio                 = None     # [-]
        self.gasGeneratorPressure                     = None     # [Pa]
        self.turbinePressureRatio                     = None     # [-]
        self.turbineEfficiency                        = None     # [-]
        self.turbineExhaustMassFlow                   = None     # [kg/s]
        self.turbineExhaust                           = None     # [TurbineExhaustState]
        # Films laid on the extension, and the closure that drives it
        self.extensionFilmSlots                       = None     # [list of dict]
        self.extensionFilmModel                       = None     # [str]
        self.extensionFilmSolution                    = None     # [ExtensionFilmResult]
        self.extensionFilmDrivingTemperature          = None     # [K]
        # A coolant circuit of the extension's own (architecture D), from the joint to an area
        # ratio, its outlet returned, dumped as a film or dumped overboard
        self.extensionCircuit                         = 'off'    # [str]
        self.extensionCircuitEndAreaRatio             = None     # [-]
        self.extensionCoolant                         = None     # [fluid name]
        self.extensionCoolantMassFlow                 = None     # [kg/s]
        self.extensionCoolantInitialTemperature       = None     # [K]
        self.extensionCoolantInitialPressure          = None     # [Pa]
        self.extensionChannelCount                    = None     # [-], channels or helical starts
        # The circuit's own channel section and its family's settings; a setting left unset takes
        # the chamber jacket's setting of the same meaning
        self.extensionChannelType                     = None     # [str], circle, rectangular or helical
        self.extensionChannelHelixAngle               = None     # [deg]
        self.extensionChannelAspectRatio              = None     # [-]
        self.extensionMinChannelWidth                 = None     # [m]
        self.extensionChannelCornerRadius             = None     # [m]
        self.extensionMaxChannelAspectRatio           = None     # [-]
        self.extensionCircuitPasses                   = None     # [-], 1 or 2
        self.extensionCircuitDirection                = None     # [str], coflow or counterflow
        self.extensionCircuitOutlet                   = None     # [str], return, film or overboard
        self.extensionCircuitSolution                 = None     # [ExtensionCircuitSolution]

        self.makeRadiativeExtension                   = 'off'    # [str]
        self.extensionMaterial                        = None     # [material name]
        self.extensionThickness                       = None     # [m]
        self.extensionThermalConductivity             = None     # [W/m-K]
        self.extensionInnerEmissivity                 = None     # [-]
        self.extensionOuterEmissivity                 = None     # [-]
        self.extensionOuterViewFactor                 = 1.0      # [-]
        self.extensionSinkTemperature                 = 0.0      # [K]
        self.extensionGasEmissivity                   = 0.0      # [-]
        self.extensionAtmosphere                      = 'inert'  # [str]
        self.extensionJointTemperature                = None     # [K]
        self.radiativeExtensionSolution               = None     # [RadiativeExtensionResult]
        self.extensionWallTemperature                 = None     # [K]
        self.extensionEquilibriumTemperature          = None     # [K]
        self.extensionConvectiveCoefficient           = None     # [W/m^2 K]
        self.extensionConvectiveFlux                  = None     # [W/m^2]
        self.extensionGasRadiativeFlux                = None     # [W/m^2]
        self.extensionEmittedFlux                     = None     # [W/m^2]
        self.extensionConductionFlux                  = None     # [W/m^2]
        self.extensionThroughThicknessDrop            = None     # [K]
        self.extensionPeakWallTemperature             = None     # [K]
        self.extensionTemperatureLimit                = None     # [K]
        self.extensionTemperatureMargin               = None     # [K]
        self.extensionEnergyBalanceResidual           = None     # [-]
        self.filmCoolantVelocity                      = None     # [m/s]
        self.filmSurvivalLength                       = None     # [m]
        self.coolant                                  = None     # [case sensitive string of RefProp fluid name]
        self.coolantInitialTemperature: float | None  = None     # [K]
        self.coolantInitialPressure: float | None     = None     # [Pa]
        self.coolantMassFlow: float | None            = None     # [kg/s]
        self.jacketFlowDirection                      = None     # 'counterflow' or 'coflow'
        self.coolantBypassFraction                    = None     # [-], of the coolant's propellant
        self.maxCoolantTemperature                    = None     # [K], bulk coolant ceiling
        self.maxColdWallTemperature                   = None     # [K], coolant-side wall ceiling
        self.channelSplitAreaRatio                    = None     # [-], where the channels double
        self.coolantCircuit                           = 'singlePass' # [str], A, B or C
        self.coolantInletAreaRatio                    = None     # [-], a B circuit's inlet manifold
        self.inletManifoldVelocity                    = None     # [m/s], its scroll's velocity, 30 unset
        self.xInletPort                               = None     # [m], one down channel's port into it
        self.yInletPort                               = None     # [m]
        self.zInletPort                               = None     # [m]
        self.inletManifoldEndWall                     = None     # [m], metal ahead of a down channel's end
        self.inletCollarOutline                       = None     # [m], (axial, radial) pieces round its ports
        self.inletShroudOutline                       = None     # [m], (axial, radial) pieces round a climb
        self.outletShroudOutline                      = None     # [m]
        self.coolantCircuitSolution                   = None     # [CircuitSolution]
        self.xChannelDown                             = None     # [m], down family's sweep
        self.yChannelDown                             = None     # [m]
        self.zChannelDown                             = None     # [m]
        self.xReturnBend                              = None     # [m], return bend's sweep
        self.yReturnBend                              = None     # [m]
        self.zReturnBend                              = None     # [m]
        self.channelSplitLength                       = None     # [parent pitches]
        self.channelSplitBlend                        = None     # [-], progress through the split
        self.xChannelSplitA                           = None     # [m], first daughter's sweep
        self.yChannelSplitA                           = None     # [m]
        self.zChannelSplitA                           = None     # [m]
        self.xChannelSplitB                           = None     # [m], second daughter's sweep
        self.yChannelSplitB                           = None     # [m]
        self.zChannelSplitB                           = None     # [m]
        self.fuelMassFlow                             = None     # [kg/s], chamber fuel flow
        self.oxidizerMassFlow                         = None     # [kg/s], chamber oxidizer flow
        self.swirlPercent                             = None     # [-]

        # -- Plume -- #

        self.nozzlePlumeStructure: Any                = None     # PlumeStructure, set by plumeStructure()
        self.nozzlePlumeField: Any                    = None     # PlumeField, set by plumeField()

        # -- Program Options -- #

        # Plot Options
        self.plotsEnabled                             = None     # 'on' , 'off'

        # Export Options
        self.export                                   = None     # 'on' , 'off'
        self.fusedPart                                = 'off'    # 'on' , 'off', one part from the bodies, with export
        self.fusedPartReport                          = None     # [dict] its volume, mass and checks (fusedPart)
        self.printOverhangFacets                      = None     # [dict] overhangs that need action, for the 3D view
        # How the fused part is checked for printing (printPreparation)
        self.printTilt                                = 0.0      # [deg] axis from the build direction, 0 = exit on the plate
        self.printClocking                            = 0.0      # [deg] side that turns toward the plate, about +X from +Z
        self.printOverhangAngle                       = 45.0     # [deg] shallowest down-facing angle that prints unsupported
        self.printUnsupportedHole                     = 6.35e-3  # [m] largest horizontal round hole that prints unsupported
        self.printSmallestHole                        = 0.762e-3 # [m] smallest hole the process holds open
        self.printMachiningStock                      = 0.0      # [m] metal on each flat end face, datum and fitting, machined off
        self.inletVoluteSkirt                         = 'off'    # 'on' , 'off', the shell carried down to the jacket to print
        self.outletVoluteSkirt                        = 'off'    # 'on' , 'off'
        # The surfaces the fused part is machined and inspected from (datumFeatures)
        self.printDatums                              = 'off'    # 'on' , 'off', an end face, a band and a flat
        self.datumBandPosition                        = None     # [m] axial, the band's middle; None finds a cylinder
        self.datumBandWidth                           = 10.0e-3  # [m] the band's length along the axis
        self.datumBandHeight                          = 3.0e-3   # [m] how far the finished band stands off the shell
        self.datumFlatClocking                        = None     # [deg] side the flat faces, about +X from +Z; None the volute throat
        self.filename                                 = None     # 'on' , 'off'

        self.dataFolder                               = None
        self.topLevelDirectory                        = None

    # ------------------------------------------------------------------------------------------------------------------------------------- #
    # -- Helper Methods -- #
    # ------------------------------------------------------------------------------------------------------------------------------------- #

    def _getRepositoryRoot(self) -> str:

        '''

        Find the repository root by walking up the directory tree looking for .git folder.
        
        Raises:
            FileNotFoundError: If no .git directory is found up to the filesystem root.

        Returns:
            str: Absolute path to the repository root directory
            
        '''

        current_dir = os.path.dirname(os.path.abspath(__file__))

        # Walk up the directory tree
        while True:
            # Check if .git folder exists in current directory
            if os.path.exists(os.path.join(current_dir, '.git')):
                return current_dir

            # Get parent directory
            parent_dir = os.path.dirname(current_dir)

            # If we've reached the root of the filesystem, stop. NOVA is usable
            # outside a git checkout (unpacked archive, site-packages install),
            # so fall back to the package's parent directory rather than
            # failing the run purely over where outputs should be written.
            if parent_dir == current_dir:
                return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

            current_dir = parent_dir

    def _getOutputRoot(self) -> str:

        '''

        Directory that run outputs are written under. Each run creates
        '<filename>Outputs/' inside it.

        Kept separate from the repository root so that generated artefacts collect in one
        place instead of accumulating beside the source. Callers that manage their own
        output location, such as the GUI and the showcase scripts, override this method.

        Returns:
        --------
        str
            Absolute path to the output root directory.

        '''

        return os.path.join(self._getRepositoryRoot(), 'runs')

    # ------------------------------------------------------------------------------------------------------------------------------------- #
    # -- Public Methods (Methods accessible by users) -- #
    # ------------------------------------------------------------------------------------------------------------------------------------- #

    # -- Input Handling Methods -- #

    def setInputs(self, inputsPath: str | dict) -> None:

        '''

        Read a configuration onto this object and run the thermochemistry for its design point.

        The reader is `config.setInputs`, which handles a JSON path or a dictionary and
        normalizes the difference between them.

        Parameters:
        -----------
        inputsPath : str | dict
            Path to a .json configuration, or the fields already loaded.

        Raises:
        -------
        InvalidInputError
            If the configuration cannot be read, or its design point cannot be closed.

        '''

        readConfiguration(self, inputsPath)

    # -- Method of Characteristics and Nozzle Contour Generation/Optimization Methods -- #

    def truncatedIdealContour(self, targetExitMach: float, lengthFraction: float,
                              truncate: bool = False, assignOutputsToObject: bool = False) -> float:

        '''

        Generate a truncated ideal contour for this nozzle and return its figure of merit.

        The solve itself is `contour.truncatedIdealContour`, which takes a gas, a throat and the
        design numbers and knows nothing about a Nozzle. This method supplies those, and copies
        back whatever the solve produced.

        Parameters:
        -----------
        targetExitMach : float
            Exit Mach number the ideal nozzle is designed to before truncation [-].
        lengthFraction : float
            Truncation length as a fraction of the 15 degree conical reference [-].
        truncate : bool
            True cuts the wall at the requested area ratio and returns the length-fraction
            residual, which is what the design Mach number search drives to zero. False runs the
            wall to the end of the mesh.
        assignOutputsToObject : bool
            True computes and stores the mesh, the near-wall arrays and the derived performance.

        Returns:
        --------
        float
            Length-fraction residual while searching without assignment, thrust coefficient
            otherwise. The full solution is on the object when assignOutputsToObject is set.

        '''

        gas = CharacteristicGas(self.chamberGamma, self.chamberRGasConstant,
                                self.chamberStagnationTemperature)
        throat = ThroatGeometry(self.chamberGamma, self.throatRadiusNonDimensional,
                                self.throatInletCurvatureNonDimensional,
                                self.throatOutletCurvatureNonDimensional,
                                transonicModel = getattr(self, 'transonicModel', 'sauer'))

        solution = ContourSolution(
            gas = gas, throat = throat,
            chamberPressure = self.chamberPressure,
            engineMassFlow = self.engineMassFlow,
            throatGamma = self.throatGamma,
            idealMachNumber = self.idealMachNumber,
            targetExitPressure = self.targetExitPressure,
            numContourPoints = self.numContourPoints,
            requestedAreaRatio = float(self.expansionRatio),
            numCharacteristicsRequested = int(getattr(self, 'numCharacteristicsRequested', 50)),
            idealSpecificImpulse = self.ceaOutput.nozzlePerformance['idealISP[s]'])

        solution = solveTruncatedIdealContour(solution, targetExitMach, lengthFraction,
                                              truncate = truncate,
                                              assignOutputsToObject = assignOutputsToObject)

        # Anything the solve left as None is a branch it did not reach, so it is not copied and a
        # value from an earlier call survives rather than being overwritten with nothing.
        for name in contourSolutionOutputs:
            value = getattr(solution, name)
            if value is not None:
                setattr(self, name, value)

        self.nozzleContourSolution = solution

        if truncate and not assignOutputsToObject:
            # The wall is cut at the requested area ratio, so the length is what is left; the
            # design Mach number search drives this residual to zero.
            return solution.deliveredLengthFraction - lengthFraction
        else:
            return solution.thrustCoef

    def thrustOptimizedParabolicContour(self, lengthFraction: float, wallAngles: tuple = None,
                                        assignOutputsToObject: bool = True) -> float:

        '''

        Build a thrust-optimized parabolic diverging section, the family most flight bells are.

        The solve is `contour.thrustOptimizedParabolicContour`. Unlike the truncated ideal contour
        this needs no design-point iteration: the area ratio and the length are properties of a
        wall drawn before the flow is touched, so both are delivered exactly and there is nothing
        to converge.

        Parameters:
        -----------
        lengthFraction : float
            Length as a fraction of the 15 degree cone of the same area ratio [-].
        wallAngles : tuple
            (thetaInflection, thetaExit) in radians, overriding the Rao chart.
        assignOutputsToObject : bool
            True fills in the mesh, the near-wall arrays and the derived performance.

        Returns:
        --------
        float
            Thrust coefficient. The full solution is on the object.

        '''

        gas = CharacteristicGas(self.chamberGamma, self.chamberRGasConstant,
                                self.chamberStagnationTemperature)
        throat = ThroatGeometry(self.chamberGamma, self.throatRadiusNonDimensional,
                                self.throatInletCurvatureNonDimensional,
                                self.throatOutletCurvatureNonDimensional,
                                transonicModel = getattr(self, 'transonicModel', 'sauer'))

        solution = ContourSolution(
            gas = gas, throat = throat,
            chamberPressure = self.chamberPressure,
            engineMassFlow = self.engineMassFlow,
            throatGamma = self.throatGamma,
            idealMachNumber = self.idealMachNumber,
            targetExitPressure = self.targetExitPressure,
            numContourPoints = self.numContourPoints,
            requestedAreaRatio = float(self.expansionRatio),
            numCharacteristicsRequested = int(getattr(self, 'numCharacteristicsRequested', 50)),
            idealSpecificImpulse = self.ceaOutput.nozzlePerformance['idealISP[s]'])

        solution = solveThrustOptimizedParabolicContour(
            solution, lengthFraction, wallAngles = wallAngles,
            assignOutputsToObject = assignOutputsToObject)

        for name in contourSolutionOutputs:
            value = getattr(solution, name)
            if value is not None:
                setattr(self, name, value)

        self.nozzleContourSolution = solution
        return solution.thrustCoef

    def thrustOptimizedContour(self, lengthFraction: float, designVariables: tuple = None,
                               **optimizerSettings) -> float:

        '''

        Build a thrust-optimized diverging section by searching the cubic-Bezier bell family.

        The search is `contourOptimization.solveThrustOptimizedContour`, which starts from the
        chart parabola and can therefore only improve on it. Passing `designVariables` skips the
        search and solves that one wall, which is what the optimizer's own objective does and what
        a study sweeping the design space wants.

        `searchFamily = 'quadratic'`, forwarded through `optimizerSettings`, confines the search
        to the parabola surface inside the cubic box: the two wall angles are varied and the
        tensions follow from them. Running both families at one design point is what separates
        what the chart reading costs from what the cubic's extra freedom buys, which a search
        against the chart parabola alone cannot do.

        The optimization record is kept on `nozzleContourOptimization`: the noise floor, the
        perturbation margin and the gain over the parabola. An optimizer that stops is not an
        optimum, and those three are what say whether this one is.

        Parameters:
        -----------
        lengthFraction : float
            Length as a fraction of the 15 degree cone of the same area ratio [-].
        designVariables : tuple
            (inflectionAngle, exitAngle, inflectionTension, exitTension). None runs the search.
        optimizerSettings : dict
            Passed through to `contourOptimization.solveThrustOptimizedContour`. Forwarded rather
            than re-declared here, so a setting added to the driver does not have to be added to
            this signature as well and cannot go missing from it.

        Returns:
        --------
        float
            Thrust coefficient. The full solution is on the object.

        '''

        from .contourOptimization import solveThrustOptimizedContour

        if designVariables is None:
            record = solveThrustOptimizedContour(self, lengthFraction, **optimizerSettings)
            designVariables = record['designVariables']
        else:
            record = None

        gas = CharacteristicGas(self.chamberGamma, self.chamberRGasConstant,
                                self.chamberStagnationTemperature)
        throat = ThroatGeometry(self.chamberGamma, self.throatRadiusNonDimensional,
                                self.throatInletCurvatureNonDimensional,
                                self.throatOutletCurvatureNonDimensional,
                                transonicModel = getattr(self, 'transonicModel', 'sauer'))

        solution = ContourSolution(
            gas = gas, throat = throat,
            chamberPressure = self.chamberPressure,
            engineMassFlow = self.engineMassFlow,
            throatGamma = self.throatGamma,
            idealMachNumber = self.idealMachNumber,
            targetExitPressure = self.targetExitPressure,
            numContourPoints = self.numContourPoints,
            requestedAreaRatio = float(self.expansionRatio),
            numCharacteristicsRequested = int(getattr(self, 'numCharacteristicsRequested', 50)),
            idealSpecificImpulse = self.ceaOutput.nozzlePerformance['idealISP[s]'])

        solution = solveThrustOptimizedContourWall(solution, lengthFraction, designVariables,
                                                   assignOutputsToObject = True)

        for name in contourSolutionOutputs:
            value = getattr(solution, name)
            if value is not None:
                setattr(self, name, value)

        self.nozzleContourSolution = solution
        self.nozzleContourOptimization = record
        return solution.thrustCoef

    def solveTruncatedIdealDesignPoint(self, lengthFraction: float | str,
                                       lowerBound: float = 0.65, upperBound: float = 0.9):

        '''

        Solve for the design Mach number that makes the contour deliver its requested design point.

        The solve is `contour.solveDesignPoint`. A truncated ideal contour has two design numbers,
        an area ratio and a length, and one free parameter: the exit Mach number the underlying
        ideal nozzle is designed to. The wall is cut at the requested area ratio, and the solve
        varies the design Mach number until the length is delivered too.

        Parameters:
        -----------
        lengthFraction : float | str
            Requested length as a fraction of the 15 degree cone of the same area ratio. A string
            instead sweeps for the fraction that maximizes the thrust coefficient.
        lowerBound, upperBound : float
            Bounds on the length fraction for that sweep.

        '''

        return solveDesignPoint(self, lengthFraction,
                                lowerBound = lowerBound, upperBound = upperBound)

    def convergingSectionState(self):

        '''

        The chamber state and diverging contour the converging section is built from.

        Returns:
        --------
        ConvergingSectionState
            Inputs seeded, outputs left for the build to fill.

        '''

        state = ConvergingSectionState()
        for name in ConvergingSectionState.__dataclass_fields__:
            setattr(state, name, getattr(self, name, None))

        return state

    def convergingSection(self, convergingSectionAngle: float = 'default',
                          chamberDiameter: float = 'default', inletVolute: bool = 'default',
                          outletVolute: bool = 'default', geometryOnly: bool = False) -> None:

        '''

        Build the combustion chamber and converging section onto the diverging contour.

        The build itself is `chamber.solveConvergingSection`, which takes the chamber state and
        the diverging contour explicitly. This method supplies them and copies the result back.

        Parameters:
        -----------
        convergingSectionAngle : float
            Wall angle at the throat inlet [deg]. 'default' works it out from the contour.
        chamberDiameter : float
            Chamber barrel diameter [m]. 'default' takes the configured value.
        inletVolute, outletVolute : bool
            Whether room is left for each volute. 'default' takes the configured flags.
        geometryOnly : bool
            True draws the wall without solving the flow along it.

        Raises:
        -------
        InvalidInputError
            If the chamber state or the diverging contour is incomplete.
        GeometricConstraintError
            If the wall cannot be closed onto the throat as specified.

        '''

        state = solveConvergingSection(self.convergingSectionState(),
                                       convergingSectionAngle = convergingSectionAngle,
                                       chamberDiameter       = chamberDiameter,
                                       inletVolute           = inletVolute,
                                       outletVolute          = outletVolute,
                                       geometryOnly          = geometryOnly)

        # Anything the build left as None is a branch it did not reach, so it is not copied and a
        # value from an earlier call survives rather than being overwritten with nothing.
        for name in convergingSectionOutputs:
            value = getattr(state, name)
            if value is not None:
                setattr(self, name, value)

        self.convergingSectionSolution = state

    def regenStationState(self):

        '''

        The contour and propellants the regen split is made from.

        Returns:
        --------
        RegenStationState
            Inputs seeded, outputs left for the split to fill.

        '''

        state = RegenStationState()
        for name in RegenStationState.__dataclass_fields__:
            setattr(state, name, getattr(self, name, None))

        return state

    def truncateForRegen(self):

        '''

        Split the contour into the regen section and the extension beyond it, and sample the
        exhaust state at every station of both.

        The split itself is `regenStations.solveRegenStations`, which takes the contour and the
        propellants explicitly. Where the cut falls is set by `regenTruncationType` and
        `regenTruncationValue`.

        Raises:
        -------
        ThermalConstraintError
            If the requested truncation temperature is never reached along the contour.

        '''

        state = solveRegenStations(self.regenStationState())

        # Anything the split left as None is a branch it did not reach, so it is not copied and a
        # value from an earlier call survives rather than being overwritten with nothing.
        for name in regenStationOutputs:
            value = getattr(state, name)
            if value is not None:
                setattr(self, name, value)

        self.regenStationSolution = state

    def conicalNozzle(self, conicalHalfAngle: float = 15) -> None:

        '''

        Generate a straight-walled conical diverging section for this nozzle.

        A cone has no characteristic mesh. The near-wall state comes from the one-dimensional
        area-Mach relation along the wall instead, which is what a conical diverging section is
        conventionally analyzed with and is what the cooling solve reads. The plume march, which
        continues a mesh, still refuses a conical contour and the correlated plume structure
        stands in for it.

        Parameters:
        -----------
        conicalHalfAngle : float
            Cone half angle [deg].

        Author: Cam'ron Valliere
        Date:   11/19/2025

        '''

        gas = CharacteristicGas(self.chamberGamma, self.chamberRGasConstant,
                                self.chamberStagnationTemperature)

        throat = ThroatGeometry(self.chamberGamma, self.throatRadiusNonDimensional,
                                self.throatInletCurvatureNonDimensional,
                                self.throatOutletCurvatureNonDimensional,
                                transonicModel = getattr(self, 'transonicModel', 'sauer'))

        self.nozzleScalingFactor = throatScalingFactor(
            self.engineMassFlow, self.chamberPressure, self.throatGamma,
            self.chamberRGasConstant, self.chamberStagnationTemperature,
            self.throatInletCurvatureNonDimensional)

        solution = ContourSolution(
            gas = gas, throat = throat,
            chamberPressure = self.chamberPressure,
            engineMassFlow = self.engineMassFlow,
            throatGamma = self.throatGamma,
            idealMachNumber = self.idealMachNumber,
            targetExitPressure = self.targetExitPressure,
            numContourPoints = self.numContourPoints,
            requestedAreaRatio = float(self.expansionRatio),
            numCharacteristicsRequested = int(getattr(self, 'numCharacteristicsRequested', 50)),
            idealSpecificImpulse = self.ceaOutput.nozzlePerformance['idealISP[s]'])

        solution = solveConicalContour(solution, conicalHalfAngle = conicalHalfAngle,
                                       assignOutputsToObject = True)

        # Anything the solve left as None is a branch it did not reach, so it is not copied and a
        # value from an earlier call survives rather than being overwritten with nothing.
        for name in contourSolutionOutputs:
            value = getattr(solution, name)
            if value is not None:
                setattr(self, name, value)

        self.nozzleContourSolution = solution

        return solution.thrustCoef

    def plumeContour(self):

        '''

        The characteristics net and gas state a plume is seeded from.

        Returns:
        --------
        PlumeContour
            The nineteen fields the plume solve reads, and nothing else about this nozzle.

        '''

        contour = PlumeContour()
        for name in PlumeContour.__dataclass_fields__:
            setattr(contour, name, getattr(self, name, None))

        return contour

    def plumeStructure(self, ambientPressure: float, plumeLength: float = None,
                       numBoundaryPoints: int = 400):

        '''

        Correlated structure of the exhaust plume at a given ambient pressure.

        The correlations are `plume.solvePlumeStructure`. This method supplies the contour and
        keeps the result, so a later field solve at the same ambient can reuse it.

        Parameters:
        -----------
        ambientPressure : float
            Pressure the plume expands into [Pa].
        plumeLength : float
            Length of plume to describe [m]. None takes several shock cells.
        numBoundaryPoints : int
            Points along the plume boundary.

        Returns:
        --------
        PlumeStructure
            Cell train, Mach disk and boundary, with its own notes on what is and is not modeled.

        '''

        self.nozzlePlumeStructure = solvePlumeStructure(
            self.plumeContour(), ambientPressure = ambientPressure,
            plumeLength = plumeLength, numBoundaryPoints = numBoundaryPoints)

        return self.nozzlePlumeStructure

    def plumeCharacteristicSeed(self) -> dict:

        '''

        The mesh and gas state the plume march starts from.

        Returns:
        --------
        dict
            Exit line, mesh and gas properties, as `plume.plumeCharacteristicSeed` returns them.

        '''

        return plumeCharacteristicSeed(self.plumeContour())

    def plumeField(self, ambientPressure: float, reach: float = plumeFieldDefaultReach,
                   radialPoints: int = plumeFieldRadialPoints,
                   maxStations: int = 200000) -> 'PlumeField':

        '''

        Solve the plume boundary and interior by marching stations downstream of the lip.

        The march is `stationMarch.solveStationField`, which continues the contour's own
        characteristic mesh on planes normal to the axis. This method supplies the contour and
        keeps the result. The boundary it returns is a computed constant-pressure streamline;
        `plumeStructure` holds the correlated alternative and the quantities this cannot produce,
        the jet scale and the Mach disk.

        Parameters:
        -----------
        ambientPressure : float
            Pressure the plume expands into [Pa].
        reach : float
            Axial distance to march, in lip radii. The default is short because that is how far
            the scheme conserves mass; asking for more returns more plume and a larger error, and
            the error comes back either way in `massDriftWorst`.
        radialPoints : int
            Points across each station.
        maxStations : int
            Ceiling on the number of steps.

        Returns:
        --------
        PlumeField
            The solved interior, with `trustworthy` recording whether it conserved mass and
            `notes` saying what was marched and what was approximated.

        '''

        self.nozzlePlumeField = solveStationField(
            self.plumeContour(), ambientPressure = ambientPressure, reach = reach,
            radialPoints = radialPoints, maxStations = maxStations)

        return self.nozzlePlumeField

    def generateRegenChannels(self):

        '''

        Build the regenerative cooling channels and the jacket around them.

        The build itself is `regenChannels.solveRegenChannels`, which takes the contour, the
        coolant and the channel definition explicitly and reaches the geometry, sizing and
        thermal modules directly. This method supplies the state it works on and copies the
        result back.

        The geometry and sizing inputs are derived inside the build rather than passed in,
        because both depend on arrays the build itself produces: the sizing solve works on the
        regen section after the volute interfaces have trimmed it, and the cross-section builder
        reads the wall point cloud as it is filled in.

        Raises:
        -------
        InvalidInputError
            If the channel definition is incomplete or out of range.
        RegenGeometryError
            If the channels cannot be laid out on the contour as specified.

        '''

        state = solveRegenChannels(self.regenChannelState(), self.regenThermalContext())

        # Anything the build left as None is a step it did not reach, so it is not copied and a
        # value from an earlier call survives rather than being overwritten with nothing.
        for name in regenChannelOutputs:
            value = getattr(state, name)
            if value is not None:
                setattr(self, name, value)

        self.regenChannelSolution = state
        self.checkJacket()
        self.checkRibs()
        self.checkBond()
        self.checkHotWall()
        self.checkHotWallLife()

    def keepMargins(self, models: set, margins: list) -> None:

        '''The run's margins with those of the models named replaced by `margins`.'''

        kept = [margin for margin in (self.structuralMargins or []) if margin.model not in models]
        self.structuralMargins = [*kept, *margins] or None

    def checkJacket(self) -> None:

        '''

        The jacket's ring under the gas's and the coolant's pressure, and the uniform shell that would
        bring its least margin to zero (`structuralMargins.checkJacket`).

        '''

        from .structuralMargins import checkJacket

        found = checkJacket(self)
        if found is None:
            return
        margins, self.jacketShellNeeded, summary, warning = found
        self.keepMargins({'jacketMargins'}, margins)
        print(summary)
        if warning is not None:
            warnings.warn(warning, stacklevel = 2)

    def checkVoluteMouths(self) -> None:

        '''The jacket where its channels open into a volute, against the pull across it (`voluteMouths.checkVoluteMouths`).'''

        from .voluteMouths import checkVoluteMouths

        found = checkVoluteMouths(self)
        if found is None:
            return
        margins, summary, warning = found
        self.keepMargins({'mouthMargins'}, margins)
        print(summary)
        if warning is not None:
            warnings.warn(warning, stacklevel = 2)

    def generateInterfaceFlanges(self) -> None:

        '''The flanges to the injector and an extension, with their joints' margins (`interfaceFlanges.checkInterfaceFlanges`).'''

        if self.injectorFlange != 'on' and self.extensionFlange != 'on':
            return
        from .interfaceFlanges import checkInterfaceFlanges

        print('Sizing the interface flanges')
        self.interfaceFlanges = checkInterfaceFlanges(self)
        self.keepMargins({'interfaceFlange'}, [margin for flange in self.interfaceFlanges.values() for margin in flange.margins])

    def generateInstrumentPorts(self) -> None:

        '''The bosses for pressure taps and thermocouples (`instrumentPorts.checkInstrumentPorts`).'''

        from .instrumentPorts import checkInstrumentPorts

        print('Placing the instrument ports')
        self.placedPorts, lines, warning = checkInstrumentPorts(self)
        self.keepMargins({'instrumentPorts'}, [margin for port in self.placedPorts for margin in port.margins])
        print('\n'.join(lines))
        if warning is not None:
            warnings.warn(warning, stacklevel = 2)

    def generatePartMark(self) -> None:

        '''The mark the part carries, and the place on its face that is clear for it (`partMark.checkMark`).'''

        from .partMark import checkMark

        print('Placing the part\'s mark')
        self.placedMark, line, warning = checkMark(self)
        print(line)
        if warning is not None:
            warnings.warn(warning, stacklevel = 2)

    def generateBlends(self) -> None:

        '''The fillets where one of the jacket's bodies meets another (`blends.checkBlends`).'''

        from .blends import checkBlends

        print('Rolling the fillets between the bodies')
        self.jointBlends, margins, summary, warning = checkBlends(self)
        self.keepMargins({'blends'}, margins)
        print(summary)
        if warning is not None:
            warnings.warn(warning, stacklevel = 2)

    def generateExtensionRings(self) -> None:

        '''The rings round the radiation-cooled extension, with their margins (`extensionRings.checkExtensionRings`).'''

        from .extensionRings import checkExtensionRings

        found = checkExtensionRings(self)
        if found is None:
            return
        self.extensionRingSolution, summary, warning = found
        self.keepMargins({'extensionRings'}, self.extensionRingSolution.margins)
        print(summary)
        if warning is not None:
            warnings.warn(warning, stacklevel = 2)

    def checkRibs(self) -> None:

        '''The ribs in tension between the shell and the hot wall (`structuralMargins.checkRibs`).'''

        from .structuralMargins import checkRibs

        found = checkRibs(self)
        if found is None:
            return
        margins, summary, warning = found
        self.keepMargins({'ribMargins'}, margins)
        print(summary)
        if warning is not None:
            warnings.warn(warning, stacklevel = 2)

    def checkBond(self) -> None:

        '''The bond between the liner and a jacket of a second alloy (`bimetalJacket.checkBond`).'''

        from .bimetalJacket import checkBond

        found = checkBond(self)
        if found is None:
            return
        margins, summary, warning = found
        self.keepMargins({'bondMargins'}, margins)
        print(summary)
        if warning is not None:
            warnings.warn(warning, stacklevel = 2)

    def checkHotWall(self) -> None:

        '''The hot wall over a channel, under pressure and under heat (`structuralMargins.checkHotWall`).'''

        from .structuralMargins import checkHotWall

        found = checkHotWall(self)
        if found is None:
            return
        margins, summary, warning = found
        self.keepMargins({'hotWallMargins'}, margins)
        print(summary)
        if warning is not None:
            warnings.warn(warning, stacklevel = 2)

    def checkHotWallLife(self) -> None:

        '''How many firings the hot wall lasts, against `firingCycles` where it is set (`wallLife.checkHotWallLife`).'''

        from .wallLife import checkHotWallLife

        found = checkHotWallLife(self)
        if found is None:
            return
        self.hotWallLife, margins, summary, warning = found
        self.keepMargins({'wallLife'}, margins)
        print(summary)
        if warning is not None:
            warnings.warn(warning, stacklevel = 2)

    def radiativeExtensionInputs(self):

        '''

        The shell an uncooled extension is made of, and the exhaust running past it.

        Returns:
        --------
        tuple
            The `RadiativeShell` and a dict of the solver's remaining arguments.

        '''

        # The joint is adiabatic unless a temperature is given for it. An adiabatic flange lets
        # no heat out, which is the conservative reading of a joint whose conduction path into
        # the jacket is not modeled.
        shell = RadiativeShell(
            thermalConductivity = self.extensionThermalConductivity,
            thickness           = self.extensionThickness,
            innerEmissivity     = self.extensionInnerEmissivity,
            outerEmissivity     = self.extensionOuterEmissivity,
            outerViewFactor     = self.extensionOuterViewFactor,
            sinkTemperature     = self.extensionSinkTemperature,
            gasEmissivity       = self.extensionGasEmissivity,
            upstreamTemperature = self.extensionJointTemperature,
            material            = self.extensionMaterial,
            atmosphere          = self.extensionAtmosphere)

        # A film on the extension drives the wall with its own adiabatic temperature in place of
        # the recovery temperature; the coefficient stays the core gas's
        drive = (self.extensionFilmDrivingTemperature if self.extensionFilmDrivingTemperature is not None
                 else self.extensionNearWallRecoveryTemperature)
        # Past an extension circuit, the shell starts at the circuit's far end
        remainder = radiativeRemainder(self.extensionCircuitSolution, len(self.xExtension))

        return shell, dict(
            axialPosition          = np.asarray(self.xExtension)[remainder],
            radius                 = np.asarray(self.rExtension)[remainder],
            machNumber             = np.asarray(self.extensionNearWallMachNumber)[remainder],
            staticTemperature      = np.asarray(self.extensionNearWallTemperature)[remainder],
            recoveryTemperature    = np.asarray(drive)[remainder],
            chamberPressure        = self.chamberPressure,
            characteristicVelocity = self.theoreticalCharacteristicVelocity,
            exhaustGamma           = np.asarray(self.gammaExtension)[remainder],
            exhaustGasConstant     = np.asarray(self.gasConstantExtension)[remainder],
            exhaustMolecularWeight = np.asarray(self.molecularWeightExtension)[remainder],
            throatRadius           = sizedThroatRadius(self.rNozzleWall, self.nozzleScalingFactor),
            throatRadiusOfCurvature = 0.5 * self.nozzleScalingFactor
                                      * (self.throatInletCurvatureNonDimensional
                                         + self.throatOutletCurvatureNonDimensional))

    def solveTurbineExhaust(self):

        '''

        The gas generator's turbine exhaust, when a gas generator is specified.

        The solve is `turbineExhaust.turbineExhaustState`: an equilibrium gas generator, frozen
        through a turbine of the given pressure ratio and efficiency.

        '''

        if not specified(self, 'gasGeneratorMixtureRatio'):
            return
        required = ('gasGeneratorPressure', 'turbinePressureRatio', 'turbineEfficiency',
                    'turbineExhaustMassFlow')
        missing = [name for name in required if not specified(self, name)]
        if missing:
            raise InvalidInputError(
                message = 'A gas generator is specified by its mixture ratio, and it also needs a '
                          'pressure, a turbine pressure ratio and efficiency, and a flow.',
                parameterName = ', '.join(missing), value = None,
                validRange = 'all of ' + ', '.join(required))
        self.turbineExhaust = turbineExhaustState(
            self.Fuel, self.Oxidizer, float(self.gasGeneratorMixtureRatio),
            float(self.gasGeneratorPressure), float(self.turbinePressureRatio),
            float(self.turbineEfficiency), float(self.turbineExhaustMassFlow),
            fuelInitialTemperature = self.fuelInitialTemperature,
            oxidizerInitialTemperature = self.oxidizerInitialTemperature)
        print(self.turbineExhaust.report())

    def extensionFilmState(self):

        '''

        The wall, the gas and the films the extension film solve reads, seeded by name.

        Returns:
        --------
        ExtensionFilmState

        '''

        state = ExtensionFilmState()
        for name in ExtensionFilmState.__dataclass_fields__:
            setattr(state, name, getattr(self, name, None))

        return state

    def extensionCircuitState(self):

        '''

        The extension and the circuit's definition the extension circuit solve reads, by name.

        Returns:
        --------
        ExtensionCircuitState

        '''

        state = ExtensionCircuitState()
        for name in ExtensionCircuitState.__dataclass_fields__:
            setattr(state, name, getattr(self, name, None))

        return state

    def solveExtensionCircuit(self):

        '''

        The extension's own coolant circuit, when one is asked for.

        The solve is `extensionCircuit.solveExtensionCircuit`, the chamber jacket's sizing march on
        the extension's stations. A circuit dumping its coolant as a film puts that film on the
        extension, so the films are solved again with it before the radiative remainder.

        '''

        if self.extensionCircuit != 'on' or self.xExtension is None or len(self.xExtension) < 4:
            return
        self.extensionCircuitSolution = solveExtensionCircuit(self.extensionCircuitState(),
                                                              self.regenThermalContext())
        print(self.extensionCircuitSolution.report())
        if self.extensionCircuitSolution.outlet == 'film':
            self.solveExtensionFilm()

    def solveExtensionFilm(self):

        '''

        The films over the extension, stacked into the temperature that drives it.

        Runs where the extension has a film to carry: a slot on the extension, or the chamber film
        past the joint when the extension's wall is solved. The solve is
        `extensionFilm.solveExtensionFilm`; this method seeds its state by name and keeps the
        extension's share of the drive.

        '''

        hasExtension = self.xExtension is not None and len(self.xExtension) >= 3
        slotted = isinstance(self.extensionFilmSlots, (list, tuple)) and len(self.extensionFilmSlots) > 0
        carried = self.filmCooling == 'on' and self.makeRadiativeExtension == 'on'
        if not hasExtension or not (slotted or carried):
            return

        self.extensionFilmSolution = solveExtensionFilm(self.extensionFilmState())
        self.extensionFilmDrivingTemperature = self.extensionFilmSolution.extensionDrivingTemperature
        print(self.extensionFilmSolution.report())

    def generateRadiativeExtension(self):

        '''

        Solve the wall temperature of the uncooled extension beyond the jacket.

        The solve itself is `radiativeCooling.radiativeNozzleExtension`, a damped Newton on the
        nonlinear balance between convection in, conduction along the shell, and radiation out.
        This method supplies the shell and the station state and copies the result back.

        The extension arrays come from `truncateForRegen`, so a configuration with no truncation
        has no extension and nothing is solved.

        Raises:
        -------
        InvalidInputError
            If the shell is incompletely specified or radiates nothing.
        ConvergenceFailureError
            If the balance does not settle.

        '''

        if self.xExtension is None or len(self.xExtension) < 3:
            print('Radiative extension skipped: the jacket runs to the exit, so there is no '
                  'extension to solve.')
            return
        remainder = radiativeRemainder(self.extensionCircuitSolution, len(self.xExtension))
        if len(range(*remainder.indices(len(self.xExtension)))) < 3:
            print('Radiative extension skipped: the extension circuit runs to the exit.')
            return

        shell, arguments = self.radiativeExtensionInputs()
        result = radiativeNozzleExtension(shell, **arguments)

        for name in radiativeExtensionOutputs:
            setattr(self, name, getattr(result, name))

        self.radiativeExtensionSolution = result
        print(f'Radiative extension: peak wall {result.extensionPeakWallTemperature:.0f} K, '
              f'{result.extensionTemperatureMargin:+.0f} K of margin to its limit'
              if result.extensionTemperatureMargin is not None
              else f'Radiative extension: peak wall {result.extensionPeakWallTemperature:.0f} K')

    def regenVoluteState(self):

        '''

        The channel ends and volute definition the volute build reads off this object.

        Filled by name rather than one line at a time, as the channel build state is, and for the
        same reason: the state carries eighty fields and a loop cannot fall out of step with them.

        Returns:
        --------
        RegenVoluteState
            Inputs seeded, outputs left for the build to fill.

        '''

        state = RegenVoluteState()
        for name in RegenVoluteState.__dataclass_fields__:
            setattr(state, name, getattr(self, name, None))

        return state

    def generateRegenVolutes(self):

        '''

        Build the inlet and outlet volutes onto the cooling channels.

        The build itself is `volutes.solveRegenVolutes`, which takes the channel ends and the
        volute definition explicitly. This method supplies them and copies the result back.
        `generateRegenChannels` has to have run first, since a volute is grown onto the channel
        ends it collects.

        Raises:
        -------
        InvalidInputError
            If the channels the volutes attach to have not been built.
        VoluteGenerationError
            If a volute cannot be grown on the geometry as specified.

        '''

        state = solveRegenVolutes(self.regenVoluteState())

        # Anything the build left as None is a volute that was not asked for, so it is not copied
        # and a value from an earlier call survives rather than being overwritten with nothing. The
        # margins join those of the other bodies, in place of the ones an earlier build left.
        for name in regenVoluteOutputs:
            value = getattr(state, name)
            if name == 'structuralMargins':
                self.keepMargins({'voluteMargins', 'lineMargins', 'skirtMargins', 'mouthMargins'}, value or [])
            elif value is not None:
                setattr(self, name, value)

        self.regenVoluteSolution = state

    def regenChannelState(self):

        '''

        The contour, coolant and channel definition the jacket build reads off this object.

        The state carries close to a hundred fields, so it is filled by name rather than one line
        at a time. Every field is seeded from the attribute of the same name, and one this object does
        not carry arrives as None, which is what the build treated an absent attribute as when it
        read them directly.

        Returns:
        --------
        RegenChannelState
            Inputs seeded, outputs left for the build to fill.

        '''

        state = RegenChannelState()
        for name in RegenChannelState.__dataclass_fields__:
            setattr(state, name, getattr(self, name, None))

        return state

    def regenThermalContext(self):

        '''

        What the thermal model reads off this object.

        Returns:
        --------
        RegenThermalContext
            The wall alloy.

        '''

        return RegenThermalContext(material = self.material)

    # -- Data Exporting Methods -- #

    def exportData(self, filename: str = 'default'):

        '''

        Write the contours, geometry, channel profile and performance summary to the output directory.

        The writers are in `exports`. Contour and geometry files are written in millimeters,
        which is what a CAD package expects; the object itself is meter-based.

        Parameters:
        -----------
        filename : str
            Base name for the written files. 'default' takes the run's configured name.

        '''

        return writeExportData(self, filename = filename)

    def exportFusedPart(self) -> dict | None:

        '''

        Fuse the cooled nozzle into one part and write it beside the run's other files.

        `fusedPart.exportFusedPart` does the work and raises where the part fails a check. Here that
        is a warning: the run's results and its separate bodies do not depend on the part, so a run
        that cannot fuse one still keeps the rest.

        Returns:
        --------
        dict | None
            The part's report, also kept as `fusedPartReport`; None when no part was written.

        '''

        self.fusedPartReport, self.printOverhangFacets = None, None
        print('Fusing the cooled nozzle into one part')
        stem = os.path.join(self.dataFolder, f'{self.filename}Part')
        try:
            self.fusedPartReport = writeFusedPart(self, stem)
        except FusedPartError as error:
            warnings.warn(f'No fused part was written: {error.message}', stacklevel = 2)
            return self.fusedPartReport
        print(f"  {self.fusedPartReport['mass_kg']:.2f} kg, every check passed")

        # How it prints: what needs a support is said, what will not print is a warning
        self.printOverhangFacets = announcePrintCheck(self.fusedPartReport.get('print'), stem)
        return self.fusedPartReport

    def pickleNozzle(self, filename: str):

        '''

        Pickle this object so a later session can reopen the result without re-solving.

        Parameters:
        -----------
        filename : str
            Destination path. A missing .pkl extension is added.

        '''

        return writePickledNozzle(self, filename)

    # -- Wrapper for running multiple public methods in series -- #

    def solveFrictionLoss(self):

        """

        March the boundary layer along the finished wall and price the drag it costs.

        Every contour NOVA builds is inviscid, so the exit plane reports a thrust the wall has not
        been charged for. The momentum-integral march in `boundaryLayer` returns the drag that
        wall carries, and what is added here is the step from a force to a performance figure:

            xi_f = D_friction / (C_f A_t p_c),      phi_f = 1 - xi_f

        with `C_f A_t p_c` the ideal thrust the inviscid solve delivered. That is the form NASA
        SP-8120's reference practice and RPA both use, and it is a debit on the thrust coefficient
        rather than a change to the contour: the displacement thickness that would move the wall
        is reported alongside and not applied.

        **The drag charged is the diverging section's.** The march covers the whole wall, because
        the thickness arriving at the throat is set by the chamber upstream of it, but friction on
        the subsonic wall does not reduce exit plane momentum and is not a thrust debit. On the
        reference nozzle the chamber and converging section, up to the throat plane, carry a
        further 252 N, which is reported as `chamberDragForce` and left out of the coefficient.

        The wall temperature is the jacket's own solved distribution over the cooled section and
        the extension's solved shell temperature beyond it, each placed by axial position, so a
        cold wall is charged the higher friction a cold wall really carries. Without a jacket
        there is no wall temperature to use and the march is skipped rather than invented.

        Sets `frictionDragForce`, `chamberDragForce`, `frictionLossCoefficient`,
        `frictionCorrectedThrustCoef` and `boundaryLayerDisplacement`. All are None when the
        march did not run.

        """

        self.frictionDragForce = None
        self.chamberDragForce = None
        self.frictionLossCoefficient = None
        self.frictionCorrectedThrustCoef = None
        self.boundaryLayerDisplacement = None

        # Explicit None checks rather than `or`: these are numpy arrays, and the truth value of
        # an array with more than one element is ambiguous.
        wallRadius = getattr(self, 'rNozzleWall', None)
        nearWallMach = getattr(self, 'nozzleNearWallMachNumber', None)
        if wallRadius is None or nearWallMach is None:
            return

        wall = np.asarray(wallRadius, dtype = float)
        mach = np.asarray(nearWallMach, dtype = float)
        if wall.size < 3 or mach.size != wall.size:
            return

        thermalResults = getattr(self, 'channelThermalResults', None)
        if thermalResults is None or getattr(self, 'channelWallTemperature', None) is None:
            return

        # The jacket's and the extension's solved temperatures, placed by axial position
        extensionX, extensionWall = extensionWallProfile(
            getattr(self, 'xExtension', None), self.extensionCircuitSolution,
            getattr(self, 'extensionWallTemperature', None))
        wallTemperature = wallTemperatureProfile(
            self.xNozzleWall, thermalResults['xHotWall3D'],
            thermalResults.get('meanWallTemperature', thermalResults['wallTemperature']),
            extensionX, extensionWall)

        layer = solveBoundaryLayer(
            np.asarray(self.xNozzleWall, dtype = float), wall, mach,
            np.asarray(self.nozzleNearWallTemperature, dtype = float),
            np.asarray(self.nozzleNearWallPressure, dtype = float),
            np.asarray(self.nozzleNearWallVelocity, dtype = float),
            float(self.chamberGamma), float(self.chamberRGasConstant),
            wallTemperature = wallTemperature)

        lossCoefficient, correctedCoefficient = frictionPerformanceDebit(
            layer['divergingDragForce'], self.thrustCoef, self.throatArea, self.chamberPressure)
        if lossCoefficient is None:
            return

        self.frictionDragForce = float(layer['divergingDragForce'])
        self.chamberDragForce = float(layer['chamberDragForce'])
        self.frictionLossCoefficient = lossCoefficient
        self.frictionCorrectedThrustCoef = correctedCoefficient
        self.boundaryLayerDisplacement = np.asarray(layer['displacementThickness'], dtype = float)

        print(f'  friction drag {self.frictionDragForce:.1f} N over the diverging section, '
              f'{self.frictionLossCoefficient:.2%} of ideal thrust')

    def solvePerformance(self):

        '''

        Report what the nozzle was estimated to deliver and what the solved exit plane delivers.

        The estimate is one-dimensional at the area ratio, in CEA's equilibrium gas and in the
        frozen chamber gas the characteristics are solved in. The delivered values are integrated
        over the solved exit plane, and every thrust coefficient and specific impulse is given at
        a named back pressure: vacuum, sea level, the design back pressure the engine was sized
        at, and the plume ambient when one is set. See `performance.summarizePerformance`.

        Sets `performance`, a `PerformanceSummary`.

        '''

        self.performance = summarizePerformance(self)
        print(self.performance.report())

    # -- Pipeline Gates -- #

    # generateNozzle runs a stage only when its gate is open, and progressPlan announces the
    # stages from the same gates, so the plan a front end receives is the run it watches.

    def coolingRequested(self) -> bool:

        '''Whether the configuration asks for regenerative cooling channels.'''

        return self.makeCoolingChannels != 'off'

    def volutesRequested(self) -> bool:

        '''Whether it asks for an inlet or an outlet volute. They are built only with the channels.'''

        return self.makeInletVolute == 'on' or self.makeOutletVolute == 'on'

    def blendsRequested(self) -> bool:

        '''Whether the run rolls fillets into the joints between the jacket's bodies.'''

        return self.blends == 'on' and (self.volutesRequested() or bool(self.instrumentPorts)
                                        or 'on' in (self.injectorFlange, self.extensionFlange))

    def extensionRequested(self) -> bool:

        '''

        Whether any solve past the jacket has its inputs: a gas generator, film slots on the
        extension, an extension circuit or a radiation-cooled extension. Each of those solves
        still checks its own inputs and returns when they are absent.

        '''

        slotted = isinstance(self.extensionFilmSlots, (list, tuple)) and len(self.extensionFilmSlots) > 0
        return bool(specified(self, 'gasGeneratorMixtureRatio') or slotted
                    or self.extensionCircuit == 'on' or self.makeRadiativeExtension == 'on')

    def plumeRequested(self) -> bool:

        '''Whether an ambient pressure is given, which is what asks for the plume.'''

        return not np.isnan(np.float64(self.plumeAmbientPressure if self.plumeAmbientPressure not in ([], None) else np.nan))

    def progressPlan(self) -> list:

        '''

        The top-level stages generateNozzle runs for this configuration, in order.

        Reads the configuration only, so it is known before the first stage starts.

        Returns:
        --------
        list : (key, label) pairs, the keys `progress.stage` reports them under.

        '''

        stages = [('contour', 'Contour')]
        if self.coolingRequested():
            stages.append(('cooling', 'Cooling channels'))
            if self.volutesRequested():
                stages.append(('volutes', 'Volutes'))
            if self.blendsRequested():
                stages.append(('blends', 'Blends'))
        if self.extensionRequested():
            stages.append(('extension', 'Extension'))
        stages.append(('performance', 'Friction and performance'))
        if self.plumeRequested():
            stages.append(('plume', 'Plume'))
        if self.export == 'on':
            stages.append(('outputs', 'Outputs'))

        return stages

    def generateNozzle(self, configPath: str = None):

        '''

        Run the whole pipeline, from a configuration to the exported result.

        The stages run in the order each one's inputs become available: diverging contour,
        converging section and chamber, regen truncation, cooling channels, volutes, the
        radiation-cooled extension, the correlated plume, then the figures and the export. Every
        stage after the contour is gated by its own configuration flag, so a run does as much as
        the configuration asks for and no more.

        Parameters:
        -----------
        configPath : str
            Path to a .json configuration. Left unset, the shipped reference nozzle in
            `assets/NOVANozzle.json` is read.

        Raises:
        -------
        InvalidInputError
            If the configuration cannot be read, or its design point cannot be closed.
        NotImplementedError
            If `divergingSectionType` names a contour family that is not built.

        '''

        import os

        if configPath is None:
            # No configuration given runs the shipped reference nozzle, resolved relative to this
            # module so it works from an installed package as well as from a checkout.
            configPath = os.path.join(os.path.dirname(__file__), 'assets', 'NOVANozzle.json')

        # Read inputs
        self.setInputs(inputsPath = configPath)
        self.structuralMargins, self.jacketShellNeeded, self.hotWallLife = None, None, None
        self.interfaceFlanges, self.extensionRingSolution, self.placedPorts, self.jointBlends = {}, None, [], []
        self.placedMark = None

        # A front end following the run (NOVA.progress) learns its stages before the first starts
        progress.plan(self.progressPlan())

        # -- Nozzle Contour -- #

        with progress.stage('contour', 'Contour'):

            # Generate the diverging section. One resolver decides which family was asked for, so an
            # unrecognized value raises rather than quietly building a truncated ideal contour.
            family = divergingSectionFamily(self.divergingSectionType)
            with progress.stage('diverging', divergingSectionLabels.get(family, 'Diverging section')):
                match family:
                    case 'conical':
                        print(f'Generating a conical nozzle contour to area ratio {self.expansionRatio:.3f}.')
                        self.conicalNozzle()
                    case 'truncatedIdeal':
                        # The contour solve prints its own banner, which names the mode it runs in
                        self.solveTruncatedIdealDesignPoint(self.lengthFraction)
                    case 'thrustOptimizedParabola':
                        print(f'Generating a thrust-optimized parabolic nozzle contour to area ratio '
                              f'{self.expansionRatio:.3f} at a length fraction of {self.lengthFraction}.')
                        self.thrustOptimizedParabolicContour(self.lengthFraction)
                    case 'thrustOptimizedContour':
                        print(f'Generating a thrust-optimized nozzle contour to area ratio {self.expansionRatio:.3f} '
                              f'at a length fraction of {self.lengthFraction}.')
                        # A pinned vector skips the search. Absent, this searches as it always has.
                        self.thrustOptimizedContour(
                            self.lengthFraction,
                            designVariables = getattr(self, 'divergingSectionDesignVariables', None))
                    case _:
                        raise NotImplementedError(
                            f'The {family} diverging section is not built yet. The contour families that '
                            f'run today are the truncated ideal contour and the cone.')

            # Generate the converging section
            with progress.stage('converging', 'Converging section and chamber'):
                self.convergingSection()

            # Truncate the regen section
            with progress.stage('truncation', 'Regen section'):
                self.truncateForRegen()

        # -- Regenerative Cooling Architecture -- #

        if self.coolingRequested():

            # Generate channel(s)
            with progress.stage('cooling', 'Cooling channels'):
                self.generateRegenChannels()

            # Generate volute(s)
            if self.volutesRequested():
                with progress.stage('volutes', 'Volutes'):
                    self.generateRegenVolutes()

            # The flanges stand clear of the volutes and their lines, so they come after both
            self.generateInterfaceFlanges()

            # A flange holds the scroll it touches, so the channels' mouths are checked once the flanges stand
            if self.volutesRequested():
                self.checkVoluteMouths()

            # An instrument's boss stands on any of those bodies and keeps clear of the rest
            if self.instrumentPorts:
                self.generateInstrumentPorts()

            # The fillets are rolled into the corners of every body the jacket carries, so they come last
            if self.blendsRequested():
                with progress.stage('blends', 'Blends'):
                    self.generateBlends()

            # The mark takes what is left clear of the face it is on
            if self.partMark != 'off':
                self.generatePartMark()

        elif self.volutesRequested():
            print('No volute is built: a volute is grown onto the cooling channels, and the channels are off.')

        # -- Turbine Exhaust, the Films Over the Extension and the Radiation-Cooled Extension -- #

        # Each solve returns at once when its own inputs are absent, so the block always runs; it is
        # reported as a stage only when one of them has inputs
        with progress.stage('extension', 'Extension', enabled = self.extensionRequested()):

            self.solveTurbineExhaust()
            self.solveExtensionFilm()
            self.solveExtensionCircuit()

            if self.makeRadiativeExtension == 'on':
                self.generateRadiativeExtension()
                if self.extensionRings == 'on':
                    self.generateExtensionRings()

        with progress.stage('performance', 'Friction and performance'):

            # -- Boundary Layer and the Friction It Costs -- #

            # After the extension, so the wall the layer marches over carries the extension's own
            # solved temperature rather than the jacket's carried past its end
            self.solveFrictionLoss()

            # -- Estimated and Delivered Performance -- #

            self.solvePerformance()

        # -- Exhaust Plume -- #

        # The correlated structure first: it carries the jet scale and the Mach disk, which the
        # march cannot produce, and the march reads it. Then, when a reach is given, the station
        # march solves the boundary and the interior; see plumeField() for its envelope.
        if self.plumeRequested():
            with progress.stage('plume', 'Plume'):
                with progress.stage('structure', 'Correlated structure'):
                    self.plumeStructure(float(self.plumeAmbientPressure))
                if self.plumeFieldReach is not None:
                    with progress.stage('march', 'Plume march'):
                        print(f'Marching the exhaust plume {self.plumeFieldReach:.1f} lip radii past the exit plane.')
                        field = self.plumeField(float(self.plumeAmbientPressure), reach = float(self.plumeFieldReach))
                        if field.solved:
                            print(f'  lip pressure ratio {field.lipPressureRatio:.3f}, worst mass continuity error '
                                  f'{field.massDriftWorst:+.2f} %' + ('' if field.trustworthy else ', past the trusted bound'))
                        else:
                            print(f'  plume march declined: {field.notes[-1] if field.notes else "no reason given"}')

        # -- Export -- #

        if self.export == 'on':

            with progress.stage('outputs', 'Outputs'):

                # Every run of this name writes into one directory under the output root.
                topLevelDirectory = self._getOutputRoot()
                self.dataFolder = os.path.join(topLevelDirectory, f'{self.filename}Outputs')

                os.makedirs(self.dataFolder, exist_ok = True)

                with progress.stage('data', 'Data files and geometry'):
                    self.exportData()

                # One part from those bodies, minutes of work in a process of its own
                if self.fusedPart == 'on' and self.coolingRequested():
                    with progress.stage('fusedPart', 'Fused part'):
                        self.exportFusedPart()

                # The contour, field and near-wall views as PNGs, drawn by the renderer the GUI's
                # static views use
                if self.plotsEnabled == 'on':
                    with progress.stage('figures', 'Figures'):
                        exportStaticFigures(self, self.dataFolder)

                # Interactive plotly companions for the figures Matplotlib just wrote as PNGs, plus
                # the 3D assembly views that have no static twin.
                with progress.stage('interactive', 'Interactive figures'):
                    exportInteractiveFigures(self, self.dataFolder)

                # Inside the outputs directory, named for the run. Passing the directory itself put the
                # pickle beside it as '<filename>Outputs.pkl', which escapes the *Outputs/ ignore rule
                # and leaves a stray several hundred kilobytes in the parent.
                with progress.stage('pickle', 'Nozzle pickle'):
                    self.pickleNozzle(os.path.join(self.dataFolder, self.filename))
