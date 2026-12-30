
# -- NOVA: Regenerative Cooling Channel Build -- #

'''

Assembling a regeneratively cooled jacket from a contour and a coolant.

This is the orchestration of the channel build rather than the physics. The
physics lives in three modules it calls: channelGeometry draws a cross section and sweeps it,
channelSizing converges the radius at each station against a wall temperature, and regenThermal
solves the heat balance those two are converged against.

What happens here is the sequence, and the sequence matters:

    1. Volute interfaces. The jacket runs the whole regen section, from the injector face over
       the chamber barrel to the regen truncation. At each end a fillet turns the channel off the
       wall into a straight flare the volute attaches to: the inlet at the aft end, the outlet at
       the injector face, the one the mirror image of the other. The wall is trimmed back to where
       each fillet leaves it, and everything downstream works on the trimmed section.
    2. Channel radii. The sizing solve, station by station, which also produces the 2D centerline
       the channel follows and the coolant exit condition.
    3. Channel centerline. The 2D centerline is wrapped into three dimensions around the nozzle,
       and the hot wall and shell surfaces are built from it.
    4. Three-dimensional channels. The cross sections are swept along the wrapped centerline into
       the surfaces that get exported, and the cold wall surface is built.
    5. Cooling jacket. Optionally, all channels merged into one volume rather than kept separate.

Every array the build produces is carried on a RegenChannelState rather than being set on an
object as it goes, so what the build reads and what it produces are both stated in one place.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Nothing here computes a physical result, so nothing here is validated.** The build is
geometry: it decides where a channel runs and what surfaces come out of it. The numbers that
carry physical meaning come from the three modules it calls, and each of those carries its own
validation status, which this inherits unchanged.

What the geometry can be held to is consistency, and the tests do that: a channel that fits
between its neighbors, a centerline that stays on the wall it was offset from, and surfaces
that close.

----------------------------------------------------------------------
                        Geometry conventions
----------------------------------------------------------------------

Three-dimensional cooling channel geometry follows the convention of the rest of the tool:

    - X is the direction of the outgoing fluid at the volute interface
    - Y is orthogonal to X in the plane of the volute scroll
    - Z completes the set and is the nozzle axis

All units are mass base SI:
    - Length      [m]
    - Temperature [K]
    - Pressure    [Pa]
    - Angle       [rad] internally, [deg] where a configuration names one

Author: Sean Bowman

'''

from dataclasses import dataclass
from typing import Any

import numpy as np

from .geometryTools import arcSpline, chunkInterpolate, intersection, parallelOffset, throatPoint
from .channelProfile import CHANNELSIZINGMODES, PROFILEKEYS
from .channelSections import (SECTIONFAMILIES, depthLimitedHalfExtent, helicalSpacing,
                              loxodromeWrap, maxHalfExtent, rectangularWidth)
from .channelGeometry import (ChannelGeometryInputs,
                              generateCrossSections as buildCrossSections,
                              getMaxChannelRadius as maxChannelRadius)
from .channelSizing import ChannelSizingState, channelSizingOutputs, channelSplitBlend, solveChannelRadii
from .channelSplit import daughterCenterlines, splitSeparation
from .coolantCircuit import COOLANTCIRCUITS, passStations, solveCoolantCircuit
from .jacketRibs import RIBSIZINGMODES, leanCosine, ribBeside, widestChannel
from .bimetalJacket import checkCloseout
from .jacketShell import SHELLSIZINGMODES, shellAlongJacket
from .materials import availableShellMaterials
from .structuralMargins import safetyFactorsOf
from .turnaround import returnBendSweep, truncateAt, wallCut
from .errors import InvalidInputError
from . import progress
from .validation import (applyRules, arrayRule, choiceRule, integerRule, numericRule,
                         presentRule, read, textRule)

@dataclass
class RegenChannelState:

    '''

    Everything the channel build reads, and everything it produces.

    The fields are grouped by how the build uses them. The first group is the configuration and
    the contour it works from and does not change. The second is worked on in place as the build
    proceeds, so a field there is both an input to a later step and an output of an earlier one.
    The third is produced outright.

    Every field starts as None. One still None after a build is a step that was not reached,
    which is worth keeping rather than hiding behind an empty array.

    '''

    # -- What the build reads -- #
    channelType:                               Any = None
    channelSizingMode:                         Any = None
    manualChannelProfile:                      Any = None
    manualChannelProfileKey:                   Any = None
    gasSideAxialModel:                         Any = None
    # Read by the 'ievlev' gas side, which solves the whole wall from the CEA state
    ceaOutput:                                 Any = None
    OFRatio:                                   Any = None
    coolantGeometryCorrections:                Any = None
    coolantRoughnessModel:                     Any = None
    coolantPropertyCorrection:                 Any = None
    thermalBarrierThickness:                   Any = None
    thermalBarrierConductivity:                Any = None
    channelSurfaceRoughness:                   Any = None
    channelAspectRatio:                        Any = None
    channelCornerRadius:                       Any = None
    channelHelixAngle:                         Any = None
    maxChannelAspectRatio:                     Any = None
    maxChannelDepth:                           Any = None
    minChannelWidth:                           Any = None
    gammaRegenSection:                         Any = None
    gasConstantRegenSection:                   Any = None
    hotWallThickness:                          Any = None
    infillThickness:                           Any = None
    # How the ribs between the channels are set (jacketRibs)
    ribSizing:                                 Any = None
    ribMargin:                                 Any = None
    inletVoluteAxialOffset:                    Any = None
    inletVoluteCrossSection:                   Any = None
    inletVoluteFlareLength:                    Any = None
    inletVoluteFlareRoverD:                    Any = None
    inletVoluteTilt:                           Any = None
    makeCoolingChannels:                       Any = None
    makeInletVolute:                           Any = None
    makeOutletVolute:                          Any = None
    molecularWeightRegenSection:               Any = None
    nChannel:                                  Any = None
    numCSPointsChannel:                        Any = None
    numCrossSections:                          Any = None
    rRegenNozzle:                              Any = None
    regenSectionNearWallMachNumber:            Any = None
    regenSectionNearWallPressure:              Any = None
    regenSectionNearWallRecoveryTemperature:   Any = None
    regenSectionNearWallTemperature:           Any = None
    regenSectionFilmDrivingTemperature:        Any = None
    outletVoluteAxialOffset:                   Any = None
    outletVoluteFlareLength:                      Any = None
    outletVoluteFlareRoverD:                   Any = None
    outletVoluteTilt:                          Any = None
    shellThickness:                            Any = None
    # How the shell's thickness runs along the jacket (jacketShell); a sized shell reads the ring
    # check's factors and the gas's push on an extension past the jacket
    shellSizing:                               Any = None
    shellProfile:                              Any = None
    shellProfileKey:                           Any = None
    shellMargin:                               Any = None
    # A jacket of a second alloy, and the liner's own metal left over the channels under it (bimetalJacket)
    shellMaterial:                             Any = None
    closeoutThickness:                         Any = None
    yieldFOS:                                  Any = None
    ultimateFOS:                               Any = None
    pressureFOS:                               Any = None
    rExtension:                                Any = None
    extensionNearWallPressure:                 Any = None
    xRegenNozzle:                              Any = None

    chamberPressure:                           Any = None
    dcrData:                                   Any = None
    material:                                  Any = None
    maxWallTemperature:                        Any = None
    nozzleScalingFactor:                       Any = None
    theoreticalCharacteristicVelocity:         Any = None
    throatInletCurvatureNonDimensional:        Any = None
    throatOutletCurvatureNonDimensional:       Any = None
    coolant:                                   Any = None
    coolantInitialPressure:                    Any = None
    coolantInitialTemperature:                 Any = None
    coolantMassFlow:                           Any = None
    jacketFlowDirection:                       Any = None
    minCoolantExitPressure:                    Any = None
    minCoolantExitTemperature:                 Any = None
    maxCoolantTemperature:                     Any = None
    maxColdWallTemperature:                    Any = None
    channelSplitAreaRatio:                     Any = None
    channelSplitLength:                        Any = None
    coolantCircuit:                            Any = None
    coolantInletAreaRatio:                     Any = None
    voluteFOS:                                 Any = None
    minVoluteWallThickness:                    Any = None
    minChannelRadius:                          Any = None

    # -- Read and written as the build proceeds -- #
    channelRadius:                             Any = None
    channelRibThickness:                       Any = None
    channelRibRatio:                           Any = None
    channelLean:                               Any = None
    channelWidth:                              Any = None
    channelWallTemperature:                    Any = None
    channelThermalResults:                     Any = None
    channelProfilePoints:                      Any = None
    gammaRegenSectionTrimmed:                  Any = None
    gasConstantRegenSectionTrimmed:            Any = None
    molecularWeightRegenSectionTrimmed:        Any = None
    numInletInterfaceCS:                       Any = None
    numOutletInterfaceCS:                      Any = None
    rChannelCenterline2D:                      Any = None
    rInletInterface:                           Any = None
    rRegenNozzleInterfaced:                    Any = None
    rRegenNozzleTrimmed:                       Any = None
    rOutletInterface:                          Any = None
    regenSectionNearWallMachNumberTrimmed:     Any = None
    regenSectionNearWallPressureTrimmed:       Any = None
    regenSectionNearWallRecoveryTemperatureTrimmed: Any = None
    regenSectionFilmDrivingTemperatureTrimmed: Any = None
    regenSectionNearWallTemperatureTrimmed:    Any = None
    wrapAngles:                                Any = None
    # The 'ievlev' gas side: the coefficient the jacket converged on, one per trimmed station
    # [W/m^2 K], and the largest wall temperature change at each pass of the outer iteration [K]
    gasCoefficientProfile:                     Any = None
    gasSideIterationChanges:                   Any = None
    xChannel:                                  Any = None
    # The two daughters of a split channel, swept from where the split starts; the parent's own
    # sweep, xChannel, ends there
    xChannelSplitA:                            Any = None
    yChannelSplitA:                            Any = None
    zChannelSplitA:                            Any = None
    xChannelSplitB:                            Any = None
    yChannelSplitB:                            Any = None
    zChannelSplitB:                            Any = None
    channelSplitBlend:                         Any = None
    # A multi-pass jacket, solved: both passes and the return bends between them. The up pass is
    # the channel family the rest of the build draws.
    coolantCircuitSolution:                    Any = None
    # The down family of a multi-pass jacket, swept on its own span, and the return bend that
    # turns each down channel into the up channel beside it
    xChannelDown:                              Any = None
    yChannelDown:                              Any = None
    zChannelDown:                              Any = None
    xReturnBend:                               Any = None
    yReturnBend:                               Any = None
    zReturnBend:                               Any = None
    xChannelCenterline2D:                      Any = None
    xChannelCenterline3D:                      Any = None
    xInletInterface:                           Any = None
    xNozzleColdWallMesh:                       Any = None
    xRegenNozzleInterfaced:                    Any = None
    xRegenNozzleTrimmed:                       Any = None
    xOutletInterface:                          Any = None
    yChannel:                                  Any = None
    yChannelCenterline3D:                      Any = None
    yNozzleColdWallMesh:                       Any = None
    zChannel:                                  Any = None
    zChannelCenterline3D:                      Any = None
    zNozzleColdWallMesh:                       Any = None

    # -- Produced by the sizing solve and carried through -- #
    coolantExitPressure:                       Any = None
    coolantExitTemperature:                    Any = None
    wallMaterialResolved:                      Any = None
    tempRangeKelvin:                           Any = None
    wallThermalConductivityData:               Any = None
    wallThermalConductivityInterpolator:       Any = None
    wallCTEInterpolator:                       Any = None
    wallYieldStrengthInterpolator:             Any = None
    wallFractureStrainInterpolator:            Any = None

    # -- Produced by the build -- #
    channelDepth:                              Any = None
    channelDepthTrimmed:                       Any = None
    shellThicknessTrimmed:                     Any = None
    channelSizingSolution:                     Any = None
    rChannelCenterline3D:                      Any = None
    rNozzleShell:                              Any = None
    xNozzleHotWallMesh:                        Any = None
    xNozzleShell:                              Any = None
    xNozzleShellMesh:                          Any = None
    yNozzleHotWallMesh:                        Any = None
    yNozzleShellMesh:                          Any = None
    zNozzleHotWallMesh:                        Any = None
    zNozzleShellMesh:                          Any = None

# The fields a build hands back to a Nozzle. Kept beside the class so that adding a field and
# forgetting to surface it is a one-line fix rather than a silent drop. The sizing solve's own
# outputs are appended rather than restated, because the build copies them onto its state by name
# and a static read of this module cannot see that it does.
_buildOutputs = (
    'channelDepth', 'channelDepthTrimmed', 'channelRadius', 'channelRibThickness', 'channelSplitBlend', 'channelWidth',
    'coolantCircuitSolution', 'shellThicknessTrimmed',
    'channelSizingSolution', 'gammaRegenSectionTrimmed',
    'gasConstantRegenSectionTrimmed', 'molecularWeightRegenSectionTrimmed',
    'numInletInterfaceCS', 'numOutletInterfaceCS', 'rChannelCenterline2D', 'rChannelCenterline3D',
    'rInletInterface', 'rNozzleShell', 'rRegenNozzleInterfaced', 'rRegenNozzleTrimmed',
    'rOutletInterface', 'regenSectionNearWallMachNumberTrimmed',
    'regenSectionNearWallPressureTrimmed', 'regenSectionNearWallTemperatureTrimmed',
    'regenSectionNearWallRecoveryTemperatureTrimmed',
    'regenSectionFilmDrivingTemperatureTrimmed',
    'wrapAngles', 'xChannel', 'xChannelCenterline2D',
    'xChannelCenterline3D', 'xInletInterface', 'xNozzleColdWallMesh',
    'xNozzleHotWallMesh', 'xNozzleShell', 'xNozzleShellMesh', 'xRegenNozzleInterfaced',
    'xRegenNozzleTrimmed', 'xOutletInterface', 'yChannel', 'yChannelCenterline3D',
    'yNozzleColdWallMesh', 'yNozzleHotWallMesh', 'yNozzleShellMesh',
    'zChannel', 'zChannelCenterline3D',
    'zNozzleColdWallMesh', 'zNozzleHotWallMesh', 'zNozzleShellMesh',
    'xChannelSplitA', 'yChannelSplitA', 'zChannelSplitA',
    'xChannelSplitB', 'yChannelSplitB', 'zChannelSplitB',
    'xChannelDown', 'yChannelDown', 'zChannelDown', 'xReturnBend', 'yReturnBend', 'zReturnBend')

regenChannelOutputs = tuple(sorted(set(_buildOutputs) | set(channelSizingOutputs)))

# What a channel definition has to say before the jacket can be laid out. Written as a table
# rather than as branches: see validation.py.
#
# Checked in order, so the table runs from the contour the channels sit on, through the channel
# definition itself and the coolant, to where the volutes leave the wall.

def _isRectangular(source):

    '''True for a rectangular channel.'''

    return read(source, 'channelType') == 'rectangular'

def _isHelical(source):

    '''True for a helical channel.'''

    return read(source, 'channelType') == 'helical'

def _isRectangularFamily(source):

    '''True for a channel drawn as a rounded rectangle: rectangular or helical.'''

    return read(source, 'channelType') in ('rectangular', 'helical')

def _isManualSizing(source):

    '''True when the channel size is read off a profile rather than converged.'''

    return read(source, 'channelSizingMode') == 'manual'

def _makesInletVolute(source):

    '''True when an inlet volute is asked for.'''

    return read(source, 'makeInletVolute') == 'on'

def _makesOutletVolute(source):

    '''True when a outlet volute is asked for.'''

    return read(source, 'makeOutletVolute') == 'on'

# Which way the coolant may run relative to the gas
JACKETFLOWDIRECTIONS = ('counterflow', 'coflow')

regenChannelRules = (

    # -- The regen section the channels run along -- #
    arrayRule('xRegenNozzle', 'Regen section axial coordinate', units = 'm'),
    arrayRule('rRegenNozzle', 'Regen section radius', units = 'm',
              positive = True, sameLengthAs = 'xRegenNozzle'),
    integerRule('numCrossSections', 'Cross sections', minimum = 3, exclusiveMinimum = False),

    # -- The channels themselves -- #
    choiceRule('channelType', 'Channel cross section', choices = SECTIONFAMILIES,
               note = 'Spirally fluted channels are kept in experimental/flutedChannels.py'),
    choiceRule('channelSizingMode', 'Channel sizing mode', choices = CHANNELSIZINGMODES,
               required = False,
               note = 'Absent is the search against the wall temperature limit'),
    choiceRule('coolantCircuit', 'Coolant circuit', choices = COOLANTCIRCUITS, required = False,
               note = 'Absent is a single pass, the coolant up every channel to the injector'),
    choiceRule('jacketFlowDirection', 'Jacket flow direction', choices = JACKETFLOWDIRECTIONS,
               required = False,
               note = 'Absent is counterflow, the coolant entering at the aft end of the jacket'),
    choiceRule('manualChannelProfileKey', 'Manual channel profile key', choices = PROFILEKEYS,
               required = False, when = _isManualSizing),
    presentRule('manualChannelProfile', 'Manual channel profile', when = _isManualSizing,
                note = 'A half-extent [m], a list of [key, half-extent] pairs, or a path to a '
                       'recorded profile'),
    integerRule('nChannel', 'Number of channels', minimum = 10, exclusiveMinimum = False,
                when = lambda source: not _isHelical(source)),
    integerRule('nChannel', 'Number of helical starts', minimum = 1, exclusiveMinimum = False,
                when = _isHelical),
    numericRule('minChannelRadius', 'Minimum channel radius', units = 'm',
                minimum = 0.5e-3, exclusiveMinimum = False),
    numericRule('hotWallThickness', 'Hot wall thickness', units = 'm',
                minimum = 0.5e-3, exclusiveMinimum = False),
    numericRule('infillThickness', 'Rib thickness between channels', units = 'm',
                minimum = 0.5e-3, exclusiveMinimum = False),
    choiceRule('ribSizing', 'Rib sizing', choices = RIBSIZINGMODES, required = False,
               note = 'Absent is infillThickness at every station'),
    numericRule('ribMargin', 'Rib margin', minimum = 0, exclusiveMinimum = False, required = False,
                when = lambda source: read(source, 'ribSizing') == 'sized',
                note = 'The least margin each station of a sized rib is sized to. Absent is zero'),
    numericRule('shellThickness', 'Shell thickness', units = 'm', minimum = 0,
                note = 'The shell at every station, or the thinnest a sized shell may be'),
    choiceRule('shellSizing', 'Shell sizing', choices = SHELLSIZINGMODES, required = False,
               note = 'Absent is a uniform shell'),
    choiceRule('shellProfileKey', 'Shell profile key', choices = PROFILEKEYS, required = False,
               when = lambda source: read(source, 'shellSizing') == 'profile'),
    presentRule('shellProfile', 'Shell profile', when = lambda source: read(source, 'shellSizing') == 'profile',
                note = 'A thickness [m] or a list of [key, thickness] pairs'),
    numericRule('shellMargin', 'Shell margin', minimum = 0, exclusiveMinimum = False, required = False,
                when = lambda source: read(source, 'shellSizing') == 'sized',
                note = 'The least margin each station of a sized shell is sized to. Absent is zero'),
    choiceRule('shellMaterial', 'Jacket alloy', choices = tuple(availableShellMaterials()), required = False,
               note = 'Of the shell outside the closeout. Absent is the liner\'s own'),
    numericRule('closeoutThickness', 'Closeout thickness', units = 'm', minimum = 0.5e-3, exclusiveMinimum = False, required = False,
                when = lambda source: bool(read(source, 'shellMaterial')),
                note = 'The liner\'s metal over the channels, part of the shell\'s thickness'),
    numericRule('maxWallTemperature', 'Maximum hot wall temperature', units = 'K', minimum = 0,
                note = 'One temperature for the whole jacket. The sizing search converges '
                       'against it and a manual profile is reported against it'),

    # -- A rectangle's and a helix's width, aspect ratio and depth limits -- #
    numericRule('minChannelWidth', 'Minimum channel width', units = 'm',
                minimum = 0.5e-3, exclusiveMinimum = False, when = _isRectangularFamily),
    numericRule('channelHelixAngle', 'Channel helix angle', units = 'deg',
                minimum = 0, maximum = 85, exclusiveMaximum = False, when = _isHelical,
                note = 'Measured from the meridian'),
    numericRule('channelAspectRatio', 'Channel aspect ratio',
                minimum = 0, maximum = 20, exclusiveMaximum = False, when = _isHelical),
    numericRule('maxChannelAspectRatio', 'Maximum channel aspect ratio',
                minimum = 0, maximum = 20, exclusiveMaximum = False, when = _isRectangular),
    numericRule('maxChannelDepth', 'Maximum channel depth', units = 'm', minimum = 0,
                required = False,
                note = 'How far a channel may reach out from the wall, a circle\'s diameter '
                       'included. Unset leaves a circle bounded only by its neighbors'),
    numericRule('channelCornerRadius', 'Channel corner radius', units = 'm', minimum = 0,
                exclusiveMinimum = False, when = _isRectangularFamily, required = False),

    # -- The coolant they carry -- #
    textRule('coolant', 'Coolant species',
             note = 'A REFPROP or CoolProp fluid name, such as Hydrogen, O2 or Methane'),
    numericRule('coolantMassFlow', 'Coolant mass flow', units = 'kg/s', minimum = 0),
    numericRule('coolantInitialPressure', 'Coolant inlet pressure', units = 'Pa', minimum = 0),
    numericRule('coolantInitialTemperature', 'Coolant inlet temperature', units = 'K', minimum = 0),
    numericRule('minCoolantExitPressure', 'Minimum coolant exit pressure', units = 'Pa',
                minimum = 0, required = False,
                note = 'Checked once the jacket is solved. Unset is no limit'),
    numericRule('minCoolantExitTemperature', 'Minimum coolant exit temperature', units = 'K',
                minimum = 0, required = False,
                note = 'Checked once the jacket is solved. Unset is no limit'),

    # -- Where each volute leaves the wall -- #
    numericRule('inletVoluteAxialOffset', 'Inlet volute axial offset', units = 'm', minimum = 0,
                when = _makesInletVolute,
                note = 'Measured upstream from the aft end of the regen section'),
    numericRule('outletVoluteAxialOffset', 'Outlet volute axial offset', units = 'm', minimum = 0,
                when = _makesOutletVolute,
                note = 'Measured downstream from the injector face'),
)

def validateRegenChannelInputs(state) -> None:

    '''

    Check that the channel definition can be laid out on the contour it was given.

    The rules are the table above, checked by `validation.applyRules`.

    Parameters:
    -----------
    state : RegenChannelState
        The configuration to check.

    Raises:
    -------
    InvalidInputError
        On the first rule the configuration fails.

    '''

    applyRules(state, regenChannelRules)

    # A multi-pass jacket turns at its aft end in return bends, where a single pass has its inlet
    # scroll, and returns up the channels that reach the injector, counterflow. A
    # one-and-a-half-pass jacket's inlet volute is the ring manifold over its down channels'
    # forward ends; a two-pass jacket would take its coolant in beside the outlet volute's climb at
    # the injector end, where no manifold is built.
    if isinstance(state.coolantCircuit, str) and state.coolantCircuit != 'singlePass':
        if state.makeInletVolute == 'on' and state.coolantCircuit == 'twoPass':
            raise InvalidInputError(
                message = ('A twoPass jacket takes its coolant in at the injector end, beside the '
                           'outlet volute\'s climb, where no inlet manifold is built. Switch '
                           'makeInletVolute off.'),
                parameterName = 'makeInletVolute', value = state.makeInletVolute, validRange = 'off')
        # The manifold stands on the sloped shell with its sections growing square to it, which is
        # drawn for a circle
        section = state.inletVoluteCrossSection
        if state.makeInletVolute == 'on' and isinstance(section, str) and section.lower() != 'circle':
            raise InvalidInputError(
                message = ('A oneAndHalfPass jacket\'s inlet manifold stands on the sloped shell with '
                           'its sections growing square to it, which is drawn for a circular section.'),
                parameterName = 'inletVoluteCrossSection', value = section, validRange = 'circle')
        if jacketFlowDirectionOf(state) != 'counterflow':
            raise InvalidInputError(
                message = 'A multi-pass jacket returns up its channels to the injector, counterflow.',
                parameterName = 'jacketFlowDirection', value = state.jacketFlowDirection,
                validRange = 'counterflow')
        if state.channelType != 'circle':
            raise InvalidInputError(
                message = 'The passes of a multi-pass jacket alternate circular channels.',
                parameterName = 'channelType', value = state.channelType, validRange = 'circle')
        # Two families already share the pitch, and a split's daughters would have to part within
        # the share each family has, which the split as built does not do. A one-and-a-half-pass
        # circuit doubles the count aft of its inlet manifold, which is what a split would do there.
        splitRatio = state.channelSplitAreaRatio
        if splitRatio is not None and not (isinstance(splitRatio, float) and np.isnan(splitRatio)):
            raise InvalidInputError(
                message = (f'A channel split is not built in a {state.coolantCircuit} jacket. A '
                           f'one-and-a-half-pass jacket doubles its channels aft of the inlet manifold.'),
                parameterName = 'channelSplitAreaRatio', value = splitRatio,
                validRange = 'unset in a multi-pass jacket')

def voluteInterfaceCurve(xWall: np.ndarray, rWall: np.ndarray, axialOffset: float,
                         filletRadius: float, flareAngle: float, flareLength: float,
                         numFlarePoints: int = 20) -> tuple:

    '''

    The fillet and flare that turn a channel off the wall and out to its volute.

    Built at the downstream end of the wall as given, the last point of `xWall`. A plane is drawn
    `axialOffset` upstream of that point, normal to the axis, and a fillet of `filletRadius` is
    placed tangent to both the wall and the plane. The channel follows the wall to the fillet,
    turns through it, and leaves along a straight flare of `flareLength` at `flareAngle` from the
    radial, which is where the volute attaches. The wall past the fillet is not jacketed.

    The upstream end is the same construction reflected through a plane normal to the axis; see
    `upstreamVoluteInterfaceCurve`.

    Parameters:
    -----------
    xWall, rWall : np.ndarray
        Hot wall, increasing in x toward the end being interfaced [m].
    axialOffset : float
        Distance from the end of the wall to the plane the flare leaves along [m].
    filletRadius : float
        Radius of the turn off the wall [m].
    flareAngle : float
        Flare direction measured from the outward radial, positive toward the wall's end [rad].
    flareLength : float
        Length of the straight flare [m].
    numFlarePoints : int
        Points along the flare, more than one so later resampling keeps it straight.

    Returns:
    --------
    tuple
        (xInterface, rInterface, keep): the fillet and flare from the tangent point outward [m],
        and a mask selecting the wall points upstream of the tangent point.

    '''

    # Draw the exit plane w/ axial offset
    xExitPlane = np.array([xWall[-1], xWall[-1]]) - axialOffset
    rExitPlane = np.array([0, 2*rWall[-1]])
    xExitPlaneOff = xExitPlane - filletRadius
    rExitPlaneOff = rExitPlane

    # Draw the centerline
    xHotWall, rHotWall = parallelOffset(xWall, rWall, filletRadius)

    # Fillet circle
    filletCenter  = intersection(xHotWall, rHotWall, xExitPlaneOff, rExitPlaneOff)
    xFilletCenter = filletCenter[0][0][0]
    rFilletCenter = filletCenter[1][0][0]
    xFilletCircle = 1.0005*filletRadius * np.cos(np.linspace(0,2*np.pi,300)) + xFilletCenter
    rFilletCircle = 1.0005*filletRadius * np.sin(np.linspace(0,2*np.pi,300)) + rFilletCenter
    # Intersect pathline
    hotWallIntersection  = intersection(xWall, rWall, xFilletCircle, rFilletCircle)
    xHotWallIntersection = hotWallIntersection[0][0][0]
    rHotWallIntersection = hotWallIntersection[1][0][0]
    thetaHotWallIntersection = (3*np.pi/2) + np.arctan((xHotWallIntersection-xFilletCenter)/(rFilletCenter-rHotWallIntersection))
    # Fillet arc
    xFillet = 1.0005*filletRadius * np.cos(np.linspace(thetaHotWallIntersection,(2*np.pi)+flareAngle,300)) + xFilletCenter
    rFillet = 1.0005*filletRadius * np.sin(np.linspace(thetaHotWallIntersection,(2*np.pi)+flareAngle,300)) + rFilletCenter

    # Limit tilt
    xLimitTilt = filletRadius*np.cos(flareAngle) + xFilletCenter
    rLimitTilt = filletRadius*np.sin(flareAngle) + rFilletCenter
    # Find flare end
    xFlareEnd = xLimitTilt - (flareLength)*np.sin(flareAngle)
    rFlareEnd = rLimitTilt + (flareLength)*np.cos(flareAngle)

    # Append the linear flare to the filleted centerline
    # place several points along flare to maintain linearity through later arcSplines
    xFlare = np.concatenate([xFillet,np.linspace(xFillet[-1],xFlareEnd,numFlarePoints+2)[1:]])
    rFlare = np.concatenate([rFillet,np.linspace(rFillet[-1],rFlareEnd,numFlarePoints+2)[1:]])

    return xFlare, rFlare, xWall < xHotWallIntersection

def upstreamVoluteInterfaceCurve(xWall: np.ndarray, rWall: np.ndarray, axialOffset: float,
                                 filletRadius: float, flareAngle: float, flareLength: float,
                                 numFlarePoints: int = 20) -> tuple:

    '''

    The fillet and flare at the upstream end of the wall, the first point of `xWall`.

    This is `voluteInterfaceCurve` built on the wall reflected through a plane normal to the axis
    and reversed, so the upstream end becomes the downstream end it works at, then reflected and
    reversed back. Negation is exact in floating point, so for the same offset, fillet, flare and
    tilt the two ends are exact mirror images. The plane the flare leaves along sits `axialOffset`
    downstream of the first wall point.

    Returns:
    --------
    tuple
        (xInterface, rInterface, keep): the flare and fillet from the flare end in to the tangent
        point [m], the order the interface is prepended to the wall in, and a mask selecting the
        wall points downstream of the tangent point.

    '''

    xMirror, rMirror, keepMirror = voluteInterfaceCurve(-np.flip(xWall), np.flip(rWall),
                                                        axialOffset, filletRadius, flareAngle,
                                                        flareLength, numFlarePoints)

    return -np.flip(xMirror), np.flip(rMirror), np.flip(keepMirror)

def _geometryInputs(state, stations: int | None = None) -> 'ChannelGeometryInputs':

    '''

    The channel definition the cross-section builder reads, taken from the build state.

    `stations` is the number of cross sections to build, `numCrossSections` where it is not given:
    the jacket's own, which a channel that climbs into a volute runs past.

    '''

    return ChannelGeometryInputs(
        numCrossSections     = state.numCrossSections if stations is None else stations,
        numCSPointsChannel   = state.numCSPointsChannel,
        nChannel             = state.nChannel,
        channelType          = state.channelType,
        hotWallThickness     = state.hotWallThickness,
        infillThickness      = state.infillThickness,
        channelCornerRadius  = valueOrDefault(state.channelCornerRadius, 0.0),
        maxChannelAspectRatio = valueOrDefault(state.maxChannelAspectRatio, 8.0),
        maxChannelDepth      = valueOrDefault(state.maxChannelDepth, float('inf')),
        channelHelixAngle    = valueOrDefault(state.channelHelixAngle, 0.0),
        channelAspectRatio   = valueOrDefault(state.channelAspectRatio, 1.0))

def valueOrDefault(value, default: float) -> float:

    '''A configuration value, or the default where it was left unset as None or NaN.'''

    if value is None or (isinstance(value, float) and np.isnan(value)):
        return default

    return float(value)

def jacketFlowDirectionOf(state) -> str:

    '''

    Which way the coolant runs, 'counterflow' where the configuration did not say.

    Counterflow takes the coolant in at the aft end of the jacket, so the inlet volute sits there
    and the outlet volute at the injector face; coflow reverses both.

    '''

    direction = getattr(state, 'jacketFlowDirection', None)
    return direction if isinstance(direction, str) else 'counterflow'

def voluteRolesByEnd(state) -> tuple:

    '''

    Which volute each end of the jacket leads to: ('inlet', 'outlet') for the aft end and the
    injector face of a counterflow jacket, the reverse for coflow.

    '''

    if jacketFlowDirectionOf(state) == 'counterflow':
        return 'inlet', 'outlet'
    return 'outlet', 'inlet'

def voluteRoleFields(state, role: str) -> dict:

    '''

    The settings of the inlet or the outlet volute, whichever end of the jacket it sits at.

    Each field is read by its own name rather than built from the role, so a static read of this
    module sees every field it reaches.

    '''

    if role == 'inlet':
        return dict(make = state.makeInletVolute, interfaceCount = state.numInletInterfaceCS,
                    flareRoverD = state.inletVoluteFlareRoverD, axialOffset = state.inletVoluteAxialOffset,
                    tilt = state.inletVoluteTilt, flareLength = state.inletVoluteFlareLength)
    return dict(make = state.makeOutletVolute, interfaceCount = state.numOutletInterfaceCS,
                flareRoverD = state.outletVoluteFlareRoverD, axialOffset = state.outletVoluteAxialOffset,
                tilt = state.outletVoluteTilt, flareLength = state.outletVoluteFlareLength)

def interfaceCountsByEnd(state) -> tuple:

    '''Interface stations at the injector face and at the aft end, in that order.'''

    aftRole, forwardRole = voluteRolesByEnd(state)
    return (voluteRoleFields(state, forwardRole)['interfaceCount'],
            voluteRoleFields(state, aftRole)['interfaceCount'])

def setInterfaceCountsByEnd(state, forwardCount: int, aftCount: int) -> None:

    '''Write back the interface station counts at the injector face and at the aft end.'''

    aftRole, forwardRole = voluteRolesByEnd(state)
    counts = {forwardRole: forwardCount, aftRole: aftCount}
    state.numInletInterfaceCS, state.numOutletInterfaceCS = counts['inlet'], counts['outlet']

# Fewest stations a volute interface's climb is swept on. A climb turns through a fillet of a few
# jacket depths and runs up the flare, a few centimeters, which the jacket's spacing would give a
# station or two; a cubic fitted along the sweep through that few bows off the fillet by more than
# the hot wall.
interfaceStations = 8

def interfacedStationFractions(jacket) -> tuple:

    '''

    Where the stations of the interfaced line sit, as fractions of its arc length.

    The line runs through the interface to the volute at each end and the jacketed wall between.
    The jacket keeps the stations it is solved on, the throat among them. The gas side and the
    shell are drawn through the same ones, and a curve through stations bows off the wall between
    them: through one set the channels bow with the wall and leave the hot wall its thickness,
    through two they part. Each interface is spaced evenly on its own at the jacket's mean spacing,
    on at least `interfaceStations` stations.

    Parameters:
    -----------
    jacket : array
        Arc length fraction of each station of the jacketed wall, 0 or 1 at an end that has no
        interface.

    Returns:
    --------
    tuple
        (increasing fractions from 0 to 1, stations on the forward interface, stations on the aft
        interface).

    '''

    jacket = np.asarray(jacket, dtype = float)
    wallStart, wallEnd = float(jacket[0]), float(jacket[-1])
    spacing = (wallEnd - wallStart) / (len(jacket) - 1)
    forward = max(int(round(wallStart / spacing)), interfaceStations) if wallStart > 0.0 else 0
    aft = max(int(round((1.0 - wallEnd) / spacing)), interfaceStations) if wallEnd < 1.0 else 0
    return np.concatenate([np.linspace(0.0, wallStart, forward, endpoint = False), jacket,
                           np.linspace(wallEnd, 1.0, aft + 1)[1:]]), forward, aft

def _sizingState(state) -> 'ChannelSizingState':

    '''

    The engine, coolant and regen section the sizing solve reads, taken from the build state.

    Derived at the point of use rather than up front, because the sizing solve works on the
    trimmed regen section, and the trim is done by the volute interface step that runs before it.

    '''

    return ChannelSizingState(
        channelType                        = state.channelType,
        # Names and a profile rather than numbers, so none of the three goes through
        # valueOrDefault. An absent mode is the search, which is what every configuration
        # written before the manual mode existed asked for without saying so.
        channelSizingMode                  = state.channelSizingMode if isinstance(state.channelSizingMode, str) else 'thermal',
        manualChannelProfile               = state.manualChannelProfile,
        manualChannelProfileKey            = state.manualChannelProfileKey if isinstance(state.manualChannelProfileKey, str) else 'areaRatio',
        # A name rather than a number, so it does not go through valueOrDefault
        gasSideAxialModel                  = state.gasSideAxialModel if isinstance(state.gasSideAxialModel, str) else 'uniform',
        coolantGeometryCorrections         = bool(state.coolantGeometryCorrections),
        coolantRoughnessModel              = state.coolantRoughnessModel if isinstance(state.coolantRoughnessModel, str) else 'dippreySabersky',
        coolantPropertyCorrection          = state.coolantPropertyCorrection if isinstance(state.coolantPropertyCorrection, str) else 'none',
        thermalBarrierThickness            = state.thermalBarrierThickness,
        thermalBarrierConductivity         = state.thermalBarrierConductivity,
        channelSurfaceRoughness            = valueOrDefault(state.channelSurfaceRoughness, float('nan')),
        nChannel                           = state.nChannel,
        numCrossSections                   = state.numCrossSections,
        minChannelRadius                   = state.minChannelRadius,
        minChannelWidth                    = valueOrDefault(state.minChannelWidth, 1.0e-3),
        channelCornerRadius                = valueOrDefault(state.channelCornerRadius, 0.0),
        maxChannelAspectRatio              = valueOrDefault(state.maxChannelAspectRatio, 8.0),
        maxChannelDepth                    = valueOrDefault(state.maxChannelDepth, float('inf')),
        channelHelixAngle                  = valueOrDefault(state.channelHelixAngle, float('nan')),
        channelAspectRatio                 = valueOrDefault(state.channelAspectRatio, 1.0),
        maxWallTemperature                 = state.maxWallTemperature,
        # Left as they arrived, because unset is a real value here: no limit to hold the
        # coolant exit condition to, rather than a limit of zero.
        minCoolantExitPressure             = state.minCoolantExitPressure,
        minCoolantExitTemperature          = state.minCoolantExitTemperature,
        maxCoolantTemperature              = state.maxCoolantTemperature,
        maxColdWallTemperature             = state.maxColdWallTemperature,
        channelSplitAreaRatio              = state.channelSplitAreaRatio,
        channelSplitLength                 = state.channelSplitLength,
        # A single pass has the jacket to itself; coolantCircuit sets these for each of its passes
        pitchChannelCount                  = None,
        channelMassFlow                    = None,
        neighborCoolantTemperature         = None,
        neighborCoolantCoefficient         = None,
        neighborChannelRadius              = None,
        ribFaceCount                       = None,
        stationRise                        = None,
        hotWallThickness                   = state.hotWallThickness,
        infillThickness                    = state.infillThickness,
        ribSizing                          = state.ribSizing if isinstance(state.ribSizing, str) else 'uniform',
        ribMargin                          = valueOrDefault(state.ribMargin, 0.0),
        # The rib check takes the coolant at the jacket's inlet, in every pass
        ribPressure                        = float(state.coolantInitialPressure),
        ribFactors                         = safetyFactorsOf(state),
        material                           = state.material,
        coolant                            = state.coolant,
        coolantMassFlow                    = state.coolantMassFlow,
        jacketFlowDirection                = jacketFlowDirectionOf(state),
        coolantInitialTemperature          = state.coolantInitialTemperature,
        coolantInitialPressure             = state.coolantInitialPressure,
        chamberPressure                    = state.chamberPressure,
        theoreticalCharacteristicVelocity  = state.theoreticalCharacteristicVelocity,
        nozzleScalingFactor                = state.nozzleScalingFactor,
        throatInletCurvatureNonDimensional = state.throatInletCurvatureNonDimensional,
        throatOutletCurvatureNonDimensional = state.throatOutletCurvatureNonDimensional,
        xRegenNozzle                       = state.xRegenNozzle,
        rRegenNozzle                       = state.rRegenNozzle,
        xRegenNozzleTrimmed                = state.xRegenNozzleTrimmed,
        rRegenNozzleTrimmed                = state.rRegenNozzleTrimmed,
        gammaRegenSectionTrimmed           = state.gammaRegenSectionTrimmed,
        molecularWeightRegenSectionTrimmed = state.molecularWeightRegenSectionTrimmed,
        gasConstantRegenSectionTrimmed     = state.gasConstantRegenSectionTrimmed,
        regenSectionNearWallTemperatureTrimmed = state.regenSectionNearWallTemperatureTrimmed,
        regenSectionNearWallRecoveryTemperatureTrimmed = state.regenSectionNearWallRecoveryTemperatureTrimmed,
        regenSectionFilmDrivingTemperatureTrimmed = state.regenSectionFilmDrivingTemperatureTrimmed,
        regenSectionNearWallMachNumberTrimmed  = state.regenSectionNearWallMachNumberTrimmed,
        regenSectionNearWallPressureTrimmed    = state.regenSectionNearWallPressureTrimmed,
        gasCoefficientProfile              = state.gasCoefficientProfile,
        dcrData                            = state.dcrData)

# The 'ievlev' gas side's outer iteration: passes, and the wall temperature change that ends it [K]
ievlevMaximumPasses   = 6
ievlevWallTolerance   = 2.0

def generateChannelRadiiIevlev(state, generateChannelRadii) -> None:

    '''

    Size the jacket under Ievlev's gas side, iterating on the wall temperature.

    The gas side depends on the wall temperature all the way upstream, and the coolant marches from
    the other end, so the two cannot be solved in one pass. The flux is solved over the whole wall
    at a guessed wall temperature and handed to the stations as a prescribed coefficient, the
    jacket is sized, and the wall temperature it lands on is the next guess. The coefficient
    depends on the wall only through the defining temperature and the driving enthalpy, so the
    change falls by about an order of magnitude a pass and two or three passes close it.

    The first guess is the wall limit the sizing holds the jacket to, or 700 K without one.

    Parameters:
    -----------
    state : RegenChannelState
        The build state, worked on in place: its coefficient profile and the iteration record are
        written to it.
    generateChannelRadii : callable
        The sizing step, which reads the coefficient profile off the state.

    '''

    from .ievlevHeatTransfer import ievlevGasProperties, ievlevJacketCoefficient

    gas = ievlevGasProperties(state.ceaOutput, float(state.chamberPressure), float(state.OFRatio))
    stations = np.asarray(state.xRegenNozzleTrimmed, dtype = float)
    # Referred to the recovery temperature, so that a film, which the station applies through its
    # own driving temperature, lowers the flux once rather than also inflating the coefficient
    driving = np.asarray(state.regenSectionNearWallRecoveryTemperatureTrimmed, dtype = float)
    limit = state.maxWallTemperature
    guess = float(limit) if limit is not None and np.isfinite(float(limit)) else 700.0
    wall = np.full(stations.size, guess)

    changes = []
    for _ in range(ievlevMaximumPasses):
        state.gasCoefficientProfile = ievlevJacketCoefficient(
            state.xRegenNozzle, state.rRegenNozzle, state.regenSectionNearWallMachNumber,
            state.regenSectionNearWallTemperature, state.regenSectionNearWallPressure,
            state.gammaRegenSection, state.gasConstantRegenSection, gas, stations, wall, driving)
        generateChannelRadii()
        solved = np.asarray(state.channelThermalResults['meanWallTemperature'], dtype = float)
        changes.append(float(np.max(np.abs(solved - wall))))
        wall = solved
        progress.iteration(len(changes), {'change': changes[-1], 'tolerance': ievlevWallTolerance}, name = 'pass')  # [K]
        if changes[-1] < ievlevWallTolerance:
            break

    state.gasSideIterationChanges = changes
    print(f'Ievlev gas side: {len(changes)} jacket passes, largest wall change on the last '
          f'{changes[-1]:.2f} K')

def solveRegenChannels(state, thermal):

    '''

    This method generates the regenerative cooling jacket geometry for the nozzle. The regen section is trimmed at each end
    where a fillet and flare turn the channel out to its volute. A stepwise (marching) convergence then finds the channel
    radius at each station that holds the hot wall at its temperature limit. The resulting 2D centerline is wrapped in three
    dimensions and the channel geometry is swept along it for rendering with plotly, for use in regenHeatTransferModel() to
    predict performance, and for exporting to .stl for CAD.

    Raises:
        InvalidInputError: If input parameters are invalid or missing
        GeometricConstraintError: If geometric constraints cannot be satisfied
        ThermalConstraintError: If thermal requirements cannot be met
        ConvergenceFailureError: If iterative solvers fail to converge
        PressureDropError: If pressure drop exceeds allowable limits
        NumericalInstabilityError: If calculations produce non-finite values

    '''

    # Validate inputs before expensive calculations
    validateRegenChannelInputs(state)

    # ------------------------------------------------------------------------------------------------------------------------------------ #
    # -- Helper Functions -- #
    # ------------------------------------------------------------------------------------------------------------------------------------ #

    # The cross-section geometry lives in channelGeometry.py, which takes the channel
    # definition explicitly and knows nothing about a Nozzle. These two wrappers supply it.

    def generateCrossSections(xChannelCenterline3D, yChannelCenterline3D, zChannelCenterline3D,
                              channelRadius, crossSectionStyle, i: int = None, channelWidth = None,
                              ribThickness = None):

        return buildCrossSections(_geometryInputs(state, stations = len(xChannelCenterline3D)),
                                  xChannelCenterline3D, yChannelCenterline3D, zChannelCenterline3D,
                                  channelRadius, crossSectionStyle, i = i, channelWidth = channelWidth,
                                  ribThickness = ribThickness)

    def getMaxChannelRadius(rNozzle, i, pitchFraction: float = 1.0, ribRatio: float = 0.0, splitBlend: float = 0.0):

        return maxChannelRadius(_geometryInputs(state), rNozzle, i, pitchFraction, ribRatio, splitBlend)

    def halfExtentLimits(ribRatio):

        '''

        The largest half-extent at every station of the interfaced line [m], with the ribs at a thickness over the width
        beside them.

        A rectangle's width, and a helix's pass spacing, is set at the cold wall along the whole line, flares included,
        and the depth may not pass its limits there. A circle answers to the room between its neighbors and to the depth
        limit every family shares, which is the only thing bounding it on a wide bell.

        '''

        geometry = _geometryInputs(state)
        if state.channelType in ('rectangular', 'helical'):
            _, rColdWall = parallelOffset(state.xRegenNozzleInterfaced, state.rRegenNozzleInterfaced, state.hotWallThickness)
            if state.channelType == 'rectangular':
                return maxHalfExtent('rectangular', rectangularWidth(rColdWall, state.nChannel, state.infillThickness, ribRatio),
                                     geometry.maxChannelAspectRatio, geometry.maxChannelDepth)
            spacing = helicalSpacing(rColdWall, state.nChannel, geometry.channelHelixAngle)
            return maxHalfExtent('helical', widestChannel(spacing, state.infillThickness, ribRatio), geometry.channelAspectRatio,
                                 geometry.maxChannelDepth)
        blend, share, deepest = splitBlendOnInterfacedWall(), pitchShareOnInterfacedWall(), depthLimitedHalfExtent(state.maxChannelDepth)
        return np.array([min(getMaxChannelRadius(state.rRegenNozzleInterfaced, i, share[i], ribRatio[i], blend[i]), deepest)
                         for i in range(len(state.rRegenNozzleInterfaced))])

    def splitBlendOnInterfacedWall():

        '''How far through the channel split each station of the interfaced wall is.'''

        return channelSplitBlend(state, state.xRegenNozzleInterfaced, state.rRegenNozzleInterfaced)

    def pitchShareOnInterfacedWall():

        '''

        The share of the parent pitch one up channel has at each station of the interfaced wall.

        One, except where a multi-pass jacket's down channels run beside the up channels, where
        the up channel has its count over the count of both.

        '''

        share = np.ones(len(state.xRegenNozzleInterfaced))
        circuit = state.coolantCircuitSolution
        if circuit is not None:
            downStations, _ = passStations(circuit.circuit, state.xRegenNozzleInterfaced,
                                           state.rRegenNozzleInterfaced, state.nozzleScalingFactor,
                                           state.coolantInletAreaRatio)
            share[downStations] = circuit.up.channelCount / (circuit.up.channelCount + circuit.down.channelCount)
        return share

    # ------------------------------------------------------------------------------------------------------------------------------------ #
    # -- Generate volute interfaces -- #
    # ------------------------------------------------------------------------------------------------------------------------------------ #

    def generateVoluteInterfaces():

        '''

        Trim the regen section at each end and build the fillet and flare to each volute.

        The construction belongs to the end: `voluteInterfaceCurve` at the aft end of the regen
        section, and `upstreamVoluteInterfaceCurve`, the same curve reflected through a plane
        normal to the axis, at the injector face. Which volute each end leads to follows the
        coolant: a counterflow jacket takes it in at the aft end, so the inlet volute and its
        settings sit there and the outlet volute at the injector face; a coflow jacket reverses
        both. `xInletInterface` is always the interface to the inlet volute, wherever that is.

        Author: Isabella Duprey-Churn
        Date:   4/28/2026

        '''

        # ------------------------------------------------------------------------------------------------------------------------------------ #
        # -- Helper Methods -- #
        # ------------------------------------------------------------------------------------------------------------------------------------ #

        def keepStations(keep):

            '''Trim the wall and the gas state on it to the stations the jacket covers.'''

            state.xRegenNozzleTrimmed                    = state.xRegenNozzleTrimmed[keep]
            state.rRegenNozzleTrimmed                    = state.rRegenNozzleTrimmed[keep]
            state.gammaRegenSectionTrimmed               = state.gammaRegenSectionTrimmed[keep]
            state.molecularWeightRegenSectionTrimmed     = state.molecularWeightRegenSectionTrimmed[keep]
            state.gasConstantRegenSectionTrimmed         = state.gasConstantRegenSectionTrimmed[keep]
            state.regenSectionNearWallTemperatureTrimmed = state.regenSectionNearWallTemperatureTrimmed[keep]
            state.regenSectionNearWallRecoveryTemperatureTrimmed = state.regenSectionNearWallRecoveryTemperatureTrimmed[keep]
            if state.regenSectionFilmDrivingTemperatureTrimmed is not None:
                state.regenSectionFilmDrivingTemperatureTrimmed = state.regenSectionFilmDrivingTemperatureTrimmed[keep]
            state.regenSectionNearWallMachNumberTrimmed  = state.regenSectionNearWallMachNumberTrimmed[keep]
            state.regenSectionNearWallPressureTrimmed    = state.regenSectionNearWallPressureTrimmed[keep]

        def filletRadiusAt(flareRoverD, station):

            '''

            The turn is scaled on the jacket's full radial depth at the station it leaves, with the shell
            at `shellThickness`: the turn sets the stations the jacket is solved on, and a sized shell is
            known only once it is solved.

            '''

            maxChannelRadius = getMaxChannelRadius(state.rRegenNozzleTrimmed, station)

            return flareRoverD * (state.shellThickness + maxChannelRadius*2 + state.hotWallThickness)

        def settings(role):

            '''The flare, offset, tilt and flare length of the inlet or the outlet volute.'''

            fields = voluteRoleFields(state, role)
            return fields['flareRoverD'], fields['axialOffset'], fields['tilt'], fields['flareLength']

        def aftInterface(role):

            flareRoverD, axialOffset, tilt, flareLength = settings(role)
            filletRadius = filletRadiusAt(flareRoverD, len(state.xRegenNozzleTrimmed)-1)

            # The volute tilt is the flare angle, which keeps the flare normal to the volute face
            xInterface, rInterface, keep = voluteInterfaceCurve(
                state.xRegenNozzleTrimmed, state.rRegenNozzleTrimmed, axialOffset,
                filletRadius, -np.deg2rad(tilt), flareLength)
            keepStations(keep)

            return xInterface, rInterface

        def forwardInterface(role):

            flareRoverD, axialOffset, tilt, flareLength = settings(role)
            filletRadius = filletRadiusAt(flareRoverD, 0)

            # The mirror image of the aft construction, at the injector face
            xInterface, rInterface, keep = upstreamVoluteInterfaceCurve(
                state.xRegenNozzleTrimmed, state.rRegenNozzleTrimmed, axialOffset,
                filletRadius, -np.deg2rad(tilt), flareLength)
            keepStations(keep)

            return xInterface, rInterface

        # ------------------------------------------------------------------------------------------------------------------------------------ #
        # -- Generate interfaces -- #
        # ------------------------------------------------------------------------------------------------------------------------------------ #

        # Instantiate trimmed arrays
        # Nozzle wall
        state.xRegenNozzleTrimmed = state.xRegenNozzle.copy()
        state.rRegenNozzleTrimmed = state.rRegenNozzle.copy()
        # Exhaust properties
        state.gammaRegenSectionTrimmed               = state.gammaRegenSection.copy()
        state.molecularWeightRegenSectionTrimmed     = state.molecularWeightRegenSection.copy()
        state.gasConstantRegenSectionTrimmed         = state.gasConstantRegenSection.copy()
        state.regenSectionNearWallTemperatureTrimmed = state.regenSectionNearWallTemperature.copy()
        state.regenSectionNearWallRecoveryTemperatureTrimmed = state.regenSectionNearWallRecoveryTemperature.copy()
        if state.regenSectionFilmDrivingTemperature is not None:
            state.regenSectionFilmDrivingTemperatureTrimmed = state.regenSectionFilmDrivingTemperature.copy()
        state.regenSectionNearWallMachNumberTrimmed  = state.regenSectionNearWallMachNumber.copy()
        state.regenSectionNearWallPressureTrimmed    = state.regenSectionNearWallPressure.copy()

        # Call helpers, the aft end first. A multi-pass jacket's inlet volute is its manifold over
        # the down channels' forward ends, which the channels reach through ports, not a flare.
        aftRole, forwardRole = voluteRolesByEnd(state)
        built = {'inlet': ([], []), 'outlet': ([], [])}
        multiPass = isinstance(state.coolantCircuit, str) and state.coolantCircuit != 'singlePass'
        if voluteRoleFields(state, aftRole)['make'] == 'on' and not (multiPass and aftRole == 'inlet'):
            built[aftRole] = aftInterface(aftRole)
        if voluteRoleFields(state, forwardRole)['make'] == 'on':
            built[forwardRole] = forwardInterface(forwardRole)
        state.xInletInterface, state.rInletInterface = built['inlet']
        state.xOutletInterface, state.rOutletInterface = built['outlet']

        # Resize arrays to correct lengths
        if state.makeInletVolute == 'on' or state.makeOutletVolute == 'on':

            xOld = state.xRegenNozzleTrimmed.copy()

            state.xRegenNozzleTrimmed, state.rRegenNozzleTrimmed = \
                arcSpline(state.xRegenNozzleTrimmed, state.rRegenNozzleTrimmed, newNumPoints = state.numCrossSections,
                          through = throatPoint(state.xRegenNozzleTrimmed, state.rRegenNozzleTrimmed))

            state.gammaRegenSectionTrimmed = \
                chunkInterpolate(xOld, state.gammaRegenSectionTrimmed,               state.xRegenNozzleTrimmed)
            state.molecularWeightRegenSectionTrimmed = \
                chunkInterpolate(xOld, state.molecularWeightRegenSectionTrimmed,     state.xRegenNozzleTrimmed)
            state.gasConstantRegenSectionTrimmed = \
                chunkInterpolate(xOld, state.gasConstantRegenSectionTrimmed,         state.xRegenNozzleTrimmed)
            state.regenSectionNearWallTemperatureTrimmed = \
                chunkInterpolate(xOld, state.regenSectionNearWallTemperatureTrimmed, state.xRegenNozzleTrimmed)
            state.regenSectionNearWallRecoveryTemperatureTrimmed = \
                chunkInterpolate(xOld, state.regenSectionNearWallRecoveryTemperatureTrimmed, state.xRegenNozzleTrimmed)
            if state.regenSectionFilmDrivingTemperatureTrimmed is not None:
                state.regenSectionFilmDrivingTemperatureTrimmed = \
                    chunkInterpolate(xOld, state.regenSectionFilmDrivingTemperatureTrimmed, state.xRegenNozzleTrimmed)
            state.regenSectionNearWallMachNumberTrimmed = \
                chunkInterpolate(xOld, state.regenSectionNearWallMachNumberTrimmed,  state.xRegenNozzleTrimmed)
            state.regenSectionNearWallPressureTrimmed = \
                chunkInterpolate(xOld, state.regenSectionNearWallPressureTrimmed,    state.xRegenNozzleTrimmed)

        state.numInletInterfaceCS  = len(state.xInletInterface)
        state.numOutletInterfaceCS = len(state.xOutletInterface)
        # Wall order: the injector face's interface, the jacketed wall, the aft end's interface
        (xForward, rForward), (xAft, rAft) = built[forwardRole], built[aftRole]
        state.xRegenNozzleInterfaced = np.concatenate([xForward, state.xRegenNozzleTrimmed, xAft])
        state.rRegenNozzleInterfaced = np.concatenate([rForward, state.rRegenNozzleTrimmed, rAft])

    with progress.stage('interfaces', 'Volute interfaces'):
        generateVoluteInterfaces()

    # ------------------------------------------------------------------------------------------------------------------------------------ #
    # -- Generate channel radius distribution -- #
    # ------------------------------------------------------------------------------------------------------------------------------------ #

    # Create channel radius distribution and 2D centerline using dynamic channel radii (DCR) algorithm
    def generateChannelRadii():

        # The sizing loop lives in channelSizing.py, which takes the engine, the coolant and
        # the regen section explicitly and reaches the geometry and thermal modules directly. A
        # multi-pass jacket is two of those marches coupled through the rib between them, in
        # coolantCircuit.py; its up pass, the channels that reach the injector, is the family the
        # rest of the build draws.
        circuit = state.coolantCircuit if isinstance(state.coolantCircuit, str) else 'singlePass'
        if circuit == 'singlePass':
            with progress.stage('sizing', 'Channel sizing'):
                sizingSolution = solveChannelRadii(_sizingState(state), _geometryInputs(state), thermal)
        else:
            with progress.stage('circuit', 'Coolant circuit'):
                state.coolantCircuitSolution = solveCoolantCircuit(
                    _sizingState(state), _geometryInputs(state), thermal, circuit,
                    inletAreaRatio          = state.coolantInletAreaRatio,
                    material                = state.material,
                    factorOfSafety          = valueOrDefault(state.voluteFOS, 1.5),
                    minWallThickness        = valueOrDefault(state.minVoluteWallThickness, 0.0))
            print(state.coolantCircuitSolution.report())
            sizingSolution = state.coolantCircuitSolution.up.state

        # Anything the solve left as None is a branch it did not reach, so it is not copied
        # and a value from an earlier step survives rather than being overwritten.
        for name in channelSizingOutputs:
            value = getattr(sizingSolution, name)
            if value is not None:
                setattr(state, name, value)

        state.channelSizingSolution = sizingSolution

    if state.gasSideAxialModel == 'ievlev':
        with progress.stage('ievlev', 'Ievlev gas side'):
            generateChannelRadiiIevlev(state, generateChannelRadii)
    else:
        generateChannelRadii()

    # ------------------------------------------------------------------------------------------------------------------------------------ #
    # -- Generate channel centerline  -- #
    # ------------------------------------------------------------------------------------------------------------------------------------ #

    #  Create 3D channel centerline with volute interfacing
    def generateChannelCenterline():

        # ------------------------------------------------------------------------------------------------------------------------------------ #
        # -- Helper Methods -- #
        # ------------------------------------------------------------------------------------------------------------------------------------ #

        def kineosAlgorithm(xCenterline2D, rCenterline2D, channelRadius, ribRatio):

            '''
                Generates the pathline angles for wrapping cooling channels around a rocket nozzle.

                This function implements Kineo's algorithm to maintain equal spacing between channels
                even with varying nozzle diameters.

                Args:
                    xCenterline2D (array)       : Distance of slices along the nozzle axis.
                    rCenterline2D (array)       : Radial distance of slices from the nozzle axis.
                    channelRadius (array)       : Radii of channel cross sections.
                    ribRatio (array)            : Rib thickness over the width beside it, where that is more than the infill.

                Expected nozzle object properties:
                    nChannel (int)              : Number of cooling channels.
                    infillThickness (float)     : Thickness of the infill material between channels.
                    numCrossSections (int)      : Number of cross-sections along the nozzle.

                Returns:
                    helixPath (array)           : An array of pathline angles in radians.                        

            '''

            # Calculate the distance between slices along the nozzle axis.
            xCenterline2DStep = (np.diff(xCenterline2D))
            # Calculate the radial distance between slices from the nozzle axis.
            rCenterline2DStep = (np.diff(rCenterline2D))

            # Add a zero to the first element of each array to maintain consistent size.
            xCenterline2DStep = np.insert(xCenterline2DStep, 0, 0)
            rCenterline2DStep = np.insert(rCenterline2DStep, 0, 0)

            # Calculate the arc length of the nozzle region allocated to each channel.
            # Through a split the pair has the parent pitch less the separation already spent
            pitch          = 2*np.pi*rCenterline2D/state.nChannel
            separation     = splitSeparation(state.channelSplitBlend, rCenterline2D, state.nChannel)
            nozzleArcSlice = widestChannel(pitch, state.infillThickness, ribRatio, separation)

            # Calculate the diameter of each channel perpendicular to the pathline.
            channelDiameter = 2 * channelRadius

            # Calculate the arc length of the channel.
            channelArcLength = 4* rCenterline2D * np.arccos((2 * rCenterline2D**2 - (channelDiameter/4)**2) / (2 * rCenterline2D**2))

            # Set the projection angles to 0 if the channels overlap
            indeces = np.where(channelArcLength > nozzleArcSlice)[0]
            channelArcLength[indeces] = nozzleArcSlice[indeces]

            # Calculate the projection angle required to make the channel cross-section and the
            # rib beside it equivalent to the region of the nozzle allocated to them.
            projectionAngle = np.where(channelArcLength < nozzleArcSlice,
                                       np.arccos(leanCosine(channelArcLength, pitch, state.infillThickness, ribRatio, separation)), 0.0)

            # Calculate the arc length of channel movement in the x direction projected on the pathline.
            xArc = 2 * rCenterline2D * np.arccos((2*rCenterline2D**2 - ((xCenterline2DStep*np.tan(projectionAngle))/2)**2)/ (2 * rCenterline2D**2))

            # Calculate the arc length of channel movement in the r direction projected on the pathline.
            rArc = 2 * rCenterline2D * np.arccos((2*rCenterline2D**2 - ((rCenterline2DStep/np.tan(np.pi/2-projectionAngle))/2)**2)/ (2 * rCenterline2D**2))

            # Initialize an array to store the helix path angles.
            helixPath = np.zeros(len(xCenterline2D))

            # Calculate the position of each pathline point projected on the nozzle wall in degrees.
            # Project the point from the previous axial slice to the next slice and then add
            # the arc length required to position the channel.
            for n in range(len(xCenterline2D)-1):

                helixPath[n+1] = ((helixPath[n] * rCenterline2D[n+1]) - np.sqrt(xArc[n+1]**2 + rArc[n+1]**2)) / rCenterline2D[n+1]

            return helixPath

        # ------------------------------------------------------------------------------------------------------------------------------------ #
        # -- Define Nozzle Contours -- #
        # ------------------------------------------------------------------------------------------------------------------------------------ #

        # Copies and offsets
        xNozzleHotWall, rNozzleHotWall      = state.xRegenNozzle.copy(), state.rRegenNozzle.copy()
        zNozzleHotWallMesh, yNozzleHotWallMesh, xNozzleHotWallMesh      \
            = [np.zeros((state.numCrossSections, state.numCrossSections)) for _ in range(3)]

        # The shell closes in the larger of the two families where a multi-pass jacket's down channels
        # run beside the up channels
        enclosedRadius = np.array(state.channelRadius, dtype = float)
        if state.coolantCircuitSolution is not None:
            down = state.coolantCircuitSolution.down
            enclosedRadius[down.stations] = np.maximum(enclosedRadius[down.stations],
                                                       np.asarray(down.state.channelRadius, dtype = float))
        state.channelDepthTrimmed = 2.*enclosedRadius
        state.shellThicknessTrimmed = shellAlongJacket(state)
        checkCloseout(state.shellMaterial, state.closeoutThickness, float(np.min(state.shellThicknessTrimmed)))
        shellOffset = state.hotWallThickness + state.channelDepthTrimmed + state.shellThicknessTrimmed
        xNozzleShell, rNozzleShell          = parallelOffset(state.xRegenNozzleTrimmed,state.rRegenNozzleTrimmed,shellOffset)
        zNozzleShellMesh, yNozzleShellMesh, xNozzleShellMesh            \
            = [np.zeros((state.numCrossSections, state.numCrossSections)) for _ in range(3)]

        # Rotate
        contourAngles = np.linspace(0, 2*np.pi, state.numCrossSections)
        for i in range(state.numCrossSections):

            zNozzleHotWallMesh[i,:] = rNozzleHotWall[i]   * np.cos(contourAngles)
            yNozzleHotWallMesh[i,:] = rNozzleHotWall[i]   * np.sin(contourAngles)
            xNozzleHotWallMesh[:,i] = xNozzleHotWall

            zNozzleShellMesh[i,:]    = rNozzleShell[i]    * np.cos(contourAngles)
            yNozzleShellMesh[i,:]    = rNozzleShell[i]    * np.sin(contourAngles)
            xNozzleShellMesh[:,i]    = xNozzleShell

        # Assign things to object for reference
        state.xNozzleShell        = xNozzleShell
        state.rNozzleShell        = rNozzleShell

        state.xNozzleHotWallMesh  = xNozzleHotWallMesh
        state.yNozzleHotWallMesh  = yNozzleHotWallMesh
        state.zNozzleHotWallMesh  = zNozzleHotWallMesh

        state.xNozzleShellMesh    = xNozzleShellMesh
        state.yNozzleShellMesh    = yNozzleShellMesh
        state.zNozzleShellMesh    = zNozzleShellMesh

        # ------------------------------------------------------------------------------------------------------------------------------------ #
        # -- 3D Wrapping -- #
        # ------------------------------------------------------------------------------------------------------------------------------------ #

        # -- Get Centerline -- #
        forwardCount, aftCount = interfaceCountsByEnd(state)
        state.channelRadius = np.concatenate([np.ones(forwardCount)*state.channelRadius[0],
                                             state.channelRadius,
                                             np.ones(aftCount)*state.channelRadius[-1]])
        ribRatio = np.zeros(len(state.xRegenNozzleTrimmed)) if state.channelRibRatio is None else np.asarray(state.channelRibRatio)
        ribRatio = np.concatenate([np.full(forwardCount, ribRatio[0]), ribRatio, np.full(aftCount, ribRatio[-1])])
        state.channelRadius = np.minimum(state.channelRadius, halfExtentLimits(ribRatio))

        # The interfaced line keeps the jacket's stations, and each interface is resampled by arc
        # length onto stations of its own (`interfacedStationFractions`). The radius is carried
        # across by arc length fraction rather than by x, which is not monotonic through a flare.
        xOld, rOld = state.xRegenNozzleInterfaced, state.rRegenNozzleInterfaced
        fractionOld = np.insert(np.cumsum(np.hypot(np.diff(xOld), np.diff(rOld))), 0, 0.0)
        # Over its own last value, which makes the end exactly 1 and tells an end without an
        # interface from one with a very short one
        fractionOld /= fractionOld[-1]
        onJacket = slice(forwardCount, len(xOld) - aftCount)
        fractionNew, forwardCount, aftCount = interfacedStationFractions(fractionOld[onJacket])

        # The line's own arc length runs on the curve and the fractions on its chords, so the
        # jacket's stations are put back where they are
        xLine, rLine = arcSpline(xOld, rOld, fractions = fractionNew)
        inLine = slice(forwardCount, len(xLine) - aftCount)
        xLine[inLine], rLine[inLine] = xOld[onJacket], rOld[onJacket]
        state.xRegenNozzleInterfaced, state.rRegenNozzleInterfaced = xLine, rLine
        state.channelRadius = np.interp(fractionNew, fractionOld, state.channelRadius)

        # The limit is set by the wall's radius, which an interface climbs, so every station is
        # held to its own
        ribRatio = np.interp(fractionNew, fractionOld, ribRatio)
        state.channelRadius = np.minimum(state.channelRadius, halfExtentLimits(ribRatio))
        setInterfaceCountsByEnd(state, forwardCount, aftCount)

        lineCount = len(xLine)
        offset = state.hotWallThickness + state.channelRadius
        state.xChannelCenterline2D,state.rChannelCenterline2D = parallelOffset(state.xRegenNozzleInterfaced, state.rRegenNozzleInterfaced, offset)

        # The width, depth and rib along the whole line. A circle's width and depth are its
        # diameter; a helix's rib is what its pass spacing leaves.
        xColdWall, rColdWall = parallelOffset(state.xRegenNozzleInterfaced, state.rRegenNozzleInterfaced, state.hotWallThickness)
        if state.channelType == 'rectangular':
            state.channelWidth        = rectangularWidth(rColdWall, state.nChannel, state.infillThickness, ribRatio)
            state.channelRibThickness = ribBeside(state.channelWidth, float(state.infillThickness), ribRatio)
        elif state.channelType == 'helical':
            state.channelWidth        = 2*state.channelRadius/valueOrDefault(state.channelAspectRatio, 1.0)
            state.channelRibThickness = helicalSpacing(rColdWall, state.nChannel, state.channelHelixAngle) - state.channelWidth
        else:
            state.channelWidth = 2*state.channelRadius
        state.channelDepth = 2*state.channelRadius

        # -- Get wrap angles -- #
        # A rectangle fills its pitch, so it runs straight. A helix follows its loxodrome over the
        # jacketed wall and runs straight through the volute interfaces.
        if state.channelType == 'rectangular':
            state.wrapAngles = np.zeros(lineCount)
        elif state.channelType == 'helical':
            meridional = np.insert(np.cumsum(np.hypot(np.diff(xColdWall), np.diff(rColdWall))), 0, 0.0)
            onWall = np.ones(lineCount, dtype = bool)
            onWall[:forwardCount] = False
            onWall[lineCount - aftCount:] = False
            state.wrapAngles = loxodromeWrap(meridional, rColdWall, state.channelHelixAngle, active = onWall)
        else:
            state.channelSplitBlend = splitBlendOnInterfacedWall()
            state.wrapAngles = kineosAlgorithm(state.xChannelCenterline2D,state.rChannelCenterline2D,state.channelRadius,ribRatio)
            # The two families of a multi-pass jacket run straight along the meridian side by
            # side; each is held inside its slot of the shared pitch, which a lean would leave
            if state.coolantCircuitSolution is not None:
                state.wrapAngles = np.zeros(lineCount)

        # -- Wrap -- #
        state.xChannelCenterline3D = state.xChannelCenterline2D.copy()
        state.yChannelCenterline3D = state.rChannelCenterline2D * np.cos(state.wrapAngles)
        state.zChannelCenterline3D = state.rChannelCenterline2D * np.sin(state.wrapAngles)
        state.rChannelCenterline3D = np.sqrt(state.yChannelCenterline3D**2 + state.zChannelCenterline3D**2)

    with progress.stage('centerline', 'Channel centerline'):
        generateChannelCenterline()

    # ------------------------------------------------------------------------------------------------------------------------------------ #
    # -- Generate channel cross sections and 3D geometry -- #
    # ------------------------------------------------------------------------------------------------------------------------------------ #

    def generate3DChannels():

        # Cold wall mesh
        xNozzleColdWall, rNozzleColdWall    = parallelOffset(state.xRegenNozzleInterfaced,state.rRegenNozzleInterfaced,state.hotWallThickness)
        zNozzleColdWallMesh, yNozzleColdWallMesh, xNozzleColdWallMesh   \
            = [np.zeros((len(xNozzleColdWall), state.numCrossSections)) for _ in range(3)]
        contourAngles = np.linspace(0, 2*np.pi, state.numCrossSections)
        for i in range(len(xNozzleColdWall)):
            zNozzleColdWallMesh[i,:] = rNozzleColdWall[i] * np.cos(contourAngles)
            yNozzleColdWallMesh[i,:] = rNozzleColdWall[i] * np.sin(contourAngles)
            xNozzleColdWallMesh[i,:] = xNozzleColdWall[i]
        state.xNozzleColdWallMesh = xNozzleColdWallMesh
        state.yNozzleColdWallMesh = yNozzleColdWallMesh
        state.zNozzleColdWallMesh = zNozzleColdWallMesh

        # Sweep the channel
        state.xChannel, state.yChannel, state.zChannel, _ = \
            generateCrossSections(state.xChannelCenterline3D,state.yChannelCenterline3D,state.zChannelCenterline3D,state.channelRadius,state.channelType,
                                  channelWidth = state.channelWidth, ribThickness = state.channelRibThickness)

        # A split channel is the parent up to where the split starts and two daughters from
        # there, each the parent's line turned about the axis. Through the transition the two
        # daughters overlap and their union is the fork; past it they are two channels.
        blend = state.channelSplitBlend
        if blend is not None and np.any(np.asarray(blend) > 0.0):
            start = max(int(np.flatnonzero(np.asarray(blend) > 0.0)[0]) - 1, 0)
            state.xChannel, state.yChannel, state.zChannel = \
                state.xChannel[:, :start+1], state.yChannel[:, :start+1], state.zChannel[:, :start+1]
            sweeps = []
            for xDaughter, yDaughter, zDaughter in daughterCenterlines(
                    state.xChannelCenterline3D, state.yChannelCenterline3D, state.zChannelCenterline3D,
                    blend, state.nChannel):
                xSweep, ySweep, zSweep, _ = generateCrossSections(xDaughter, yDaughter, zDaughter,
                                                                  state.channelRadius, 'circle')
                sweeps.append((xSweep[:, start:], ySweep[:, start:], zSweep[:, start:]))
            (state.xChannelSplitA, state.yChannelSplitA, state.zChannelSplitA), \
                (state.xChannelSplitB, state.yChannelSplitB, state.zChannelSplitB) = sweeps

        # A multi-pass jacket's down family, on its own span of the sized wall, one slot of the
        # shared pitch round from the up channel. Both families stop where the return bend starts,
        # the bend's reach short of the aft face along the wall, and the bend joins each down
        # channel to the up channel beside it on their last sections.
        circuit = state.coolantCircuitSolution
        if circuit is not None:
            bend = circuit.turnaround
            slot = 2*np.pi / (circuit.up.channelCount + circuit.down.channelCount)

            def cutSweep(xWall, rWall, radius, angle):

                '''One family's centerline off its wall, cut where the bend starts, and swept.'''

                xCenter, rCenter = parallelOffset(xWall, rWall, state.hotWallThickness + radius)
                cut = wallCut(xWall, rWall, bend.reach)
                xCut, rCut, radiusCut = (truncateAt(values, cut) for values in (xCenter, rCenter, radius))
                x, y, z, _ = generateCrossSections(xCut, rCut*np.cos(angle), rCut*np.sin(angle), radiusCut, 'circle')
                return x, y, z

            downState = circuit.down.state
            state.xChannel, state.yChannel, state.zChannel = cutSweep(
                state.xRegenNozzleInterfaced, state.rRegenNozzleInterfaced, state.channelRadius, 0.0)
            state.xChannelDown, state.yChannelDown, state.zChannelDown = cutSweep(
                np.asarray(downState.xRegenNozzleTrimmed), np.asarray(downState.rRegenNozzleTrimmed),
                np.asarray(downState.channelRadius), slot)

            def lastSection(x, y, z):

                return np.column_stack([x[:, -1], y[:, -1], z[:, -1]])

            xWall, rWall = np.asarray(downState.xRegenNozzleTrimmed), np.asarray(downState.rRegenNozzleTrimmed)
            state.xReturnBend, state.yReturnBend, state.zReturnBend = returnBendSweep(
                xWall, rWall, wallCut(xWall, rWall, bend.reach), state.hotWallThickness, 0.0, slot,
                lastSection(state.xChannel, state.yChannel, state.zChannel),
                lastSection(state.xChannelDown, state.yChannelDown, state.zChannelDown))

    with progress.stage('geometry', 'Channel geometry'):
        generate3DChannels()

    return state
