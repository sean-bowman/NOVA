
# -- NOVA: Configuration Reader -- #

'''

Turning a configuration into the state a run works from.

A configuration reaches NOVA two ways, which are the same path:

    a JSON file      a path ending in .json, loaded and then read as a dictionary
    a dictionary     the same fields already loaded, which is how the GUI supplies them

The conventions the fields follow are worth stating rather than discovering.

**Unset is NaN, not None.** A null in JSON becomes NaN on the
object. That is the convention every downstream module reads, which is why
`validation.specified` treats NaN and None and absent as the same thing.

**Program flags are strings, not booleans.** Every flag is compared against 'on' and 'off'
throughout the tool, but JSON stores them as booleans, and `False == 'on'` is quietly False
rather than an error. Without the normalization here every plot and every export would be
silently disabled by a configuration that looks correct.

**A literal zero is not the same as unset.** An axial offset of zero is a specified offset. The
readers preserve that distinction and so does everything downstream.

Once the fields are on the object, the thermochemistry is run for the design point, since
almost everything after this needs the chamber state it returns.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Nothing here is a model.** Reading a configuration is bookkeeping, and what it can get wrong
is losing a field, changing its type, or letting the three readers disagree with each other.
Those are what the tests check.

The one place it computes rather than reads is the design point: mass flow from thrust, or
thrust from mass flow, and the CEA call that follows. Those come from `ceaInterface`, which is
validated against CEARun in `tests/testCeaInterface.py`.

All units are mass base SI, as read:
    - Length      [m]
    - Temperature [K]
    - Pressure    [Pa]
    - Mass flow   [kg/s]
    - Thrust      [N]
    - Angle       [deg] as configurations name them

Author: Sean Bowman

'''

import os

import numpy as np

from .bimetalJacket import checkCloseout, readShellMaterial
from .boltedJoint import FLANGESEALS, boltGrades, boltSizes, sealSections
from .errors import InvalidInputError
from .fusedPart import kernelsInstalled
from .channelProfile import CHANNELSIZINGMODES, PROFILEKEYS
from .jacketRibs import RIBSIZINGMODES
from .jacketShell import SHELLSIZINGMODES, readShellProfile
from .materials import shellCurves
from .channelSections import SECTIONFAMILIES
from .voluteSections import SCROLLTYPES, VOLUTEPRINTABILITY, VOLUTESECTIONS
from .ceaInterface import CEA
from .feedLines import LINEFITTINGS
from .flowAccounting import accountForFlows
from . import units
from .contour import divergingSectionFamily
from .contourKernel import nearWallStateModels, transonicModels
from .gasSideHeatTransfer import GASSIDEAXIALMODELS
from .contourOptimization import designVariableBounds, isMonotoneWall
from .gasDynamics import effectiveGamma
from .roofCrown import limitRange
from .regenThermal import (COOLANTPROPERTYCORRECTIONS, COOLANTROUGHNESSMODELS,
                           printedSurfaceRoughness)

def setInputs(nozzle, inputsPath: str | dict) -> None:

    '''

    Configure nozzle design parameters from a configuration file or dictionary.

    This method initializes all nozzle design parameters including contour definition,
    regenerative cooling jacket specifications, volute geometry, and program options.

    Parameters:
    -----------
    inputsPath : str | dict
        Configuration source - can be:
        - str: path to a .json configuration
        - dict: the same keys already loaded, which is what the GUI hands over

    Returns:
    --------
    None : Sets instance attributes directly

    Configuration Categories:
    -------------------------
    Contour Definition:
        - Propellant properties (Fuel, Oxidizer, OFRatio, initial temperatures)
        - Chamber conditions (chamberPressure)
        - Performance constraints (thrust, engineMassFlow, targetExitPressure, expansionRatio)
        - Geometry parameters (lengthFraction, numContourPoints)
        - Diverging section family (divergingSectionType: 'tic', 'top', 'toc' or 'cone')
        - Chamber sizing (Lstar, chamberLength)
        - Regen truncation (regenTruncationType, regenTruncationValue)

    Regenerative Cooling Jacket:
        - Wall dimensions (hotWallThickness, shellThickness)
        - The shell along the jacket (shellSizing, shellProfile, shellProfileKey, shellMargin)
        - A jacket of a second alloy (shellMaterial, closeoutThickness)
        - The ribs between the channels (infillThickness, ribSizing, ribMargin)
        - Channel geometry (channelType, nChannel, numCSPointsChannel, numCrossSections)
        - Thermal constraints (maxWallTemperature, minCoolantExitTemperature)
        - Coolant properties (coolant, coolantChoice, coolantInitialTemperature, etc.)

    Regen Volutes:
        - Inlet volute (makeInletVolute, inletVoluteCrossSection, inletVoluteAlignment, etc.)
        - Outlet volute (makeOutletVolute, outletVoluteCrossSection, outletVoluteAlignment, etc.)
        - The wall under the channels as they climb to a volute (climbWallThickness)
        - Lines and their fittings (inletLineFitting, inletLineSize, inletLineBore, etc.)
        - Flanges to the injector and an extension (injectorFlange, extensionFlange, flangeSeal, etc.)
        - Rings round a radiation-cooled extension (extensionRings, extensionRingCount, etc.)
        - Fillets where one body meets another (blends, blendStressFactor, blendRadius)
        - Bosses for pressure taps and thermocouples (instrumentPorts)
        - The mark on the part (partMark, markFace, markSerial, etc.)
        - Factors of safety for the structural margins (yieldFOS, ultimateFOS, pressureFOS)
        - Firings the hot wall is to stand (firingCycles)

    Program Options:
        - One plotting switch (plotsEnabled)
        - Export settings (export, fusedPart, filename)

    Notes:
    ------
    - None/NaN values in dict input are automatically converted to np.nan for compatibility
    - maxWallTemperature and infillThickness are single values, one per jacket, not per station; ribSizing
      thickens the ribs over infillThickness where their load asks for it

    Raises:
    -------
    InvalidInputError
        If the configuration cannot be read, or its design point cannot be closed.

    '''

    # -- Determine input type -- #

    # A JSON path is loaded and falls through to the dict branch below. The keys are identical
    # to the GUI dict form, so the two readers share every line after this point.
    if isinstance(inputsPath, str) and inputsPath.lower().endswith('.json'):
        import json
        with open(inputsPath, 'r') as configFile:
            inputsPath = json.load(configFile)

    # Inputs from a JSON file or the GUI
    if isinstance(inputsPath, dict):

        # Convert None values to np.nan for compatibility with np.isnan() logic
        # (CSV reader converts None to np.nan, so we do the same for direct dict input)
        for key, value in inputsPath.items():
            if value is None:
                inputsPath[key] = np.nan

        # Program option flags are compared against the strings 'on'/'off'
        # throughout this class, but JSON stores them as booleans, and
        # `False == 'on'` is silently False rather than an error. Without
        # this normalization every plot and export is quietly disabled.
        for key in ('plotsEnabled', 'export', 'fusedPart', 'printDatums',
                    'makeCoolingChannels', 'makeInletVolute', 'makeOutletVolute',
                    'inletVoluteSkirt', 'outletVoluteSkirt',
                    'injectorFlange', 'extensionFlange', 'extensionRings', 'blends', 'markCode',
                    'filmCooling', 'makeRadiativeExtension', 'extensionCircuit'):
            if isinstance(inputsPath.get(key), bool):
                inputsPath[key] = 'on' if inputsPath[key] else 'off'

        # A null reads back as the NaN this reader makes of it, and `value or default` keeps the
        # NaN because NaN is truthy. These two return the default for absent, null and NaN alike:
        # a name is taken only when it arrived as a string, a number only when it is finite.
        def nameOr(key, default):
            value = inputsPath.get(key)
            return value if isinstance(value, str) else default

        def valueOr(name, default):
            value = inputsPath.get(name)
            unset = value is None or (isinstance(value, float) and np.isnan(value))
            return default if unset else float(value)

        # A width that may change round a volute: one number, or a list with one per cross section
        def valuesOr(name, default):
            value = inputsPath.get(name)
            if isinstance(value, (list, tuple, np.ndarray)):
                return [float(entry) for entry in value]
            return valueOr(name, default)

        # A size's name, whose digits a file may carry as a number
        def sizeOr(name):
            value = inputsPath.get(name)
            if value is None or value == '' or (isinstance(value, float) and np.isnan(value)):
                return None
            return f'{value:g}' if isinstance(value, float) else str(value)

        # -- Read dict and assign values -- #

        # -- Contour Definition Inputs -- #

        nozzle.numContourPoints           = inputsPath['numContourPoints']

        # Converging Section. There is one shape, so there is nothing to name; the wall always
        # meets the chamber barrel tangentially, so there is no interface angle to give either.
        nozzle.chamberDiameter                 = inputsPath['chamberDiameter']
        nozzle.convergingSectionAngle     = inputsPath['convergingSectionAngle']
        nozzle.Lstar                      = inputsPath['Lstar']
        nozzle.chamberLength              = inputsPath['chamberLength']
        # Diverging Section
        nozzle.divergingSectionType       = inputsPath['divergingSectionType']
        nozzle.Fuel                       = inputsPath['Fuel']
        nozzle.Oxidizer                   = inputsPath['Oxidizer']
        nozzle.OFRatio                    = inputsPath['OFRatio']
        nozzle.fuelInitialTemperature     = inputsPath['fuelInitialTemperature']
        nozzle.oxidizerInitialTemperature = inputsPath['oxidizerInitialTemperature']
        nozzle.chamberPressure            = inputsPath['chamberPressure']
        nozzle.engineMassFlow             = inputsPath['engineMassFlow']
        nozzle.thrust                     = inputsPath['thrust']
        nozzle.targetExitPressure         = inputsPath['targetExitPressure']
        nozzle.plumeAmbientPressure       = inputsPath['plumeAmbientPressure']
        # Lip radii the plume march is carried past the exit plane. A configuration that does not
        # name one gets the correlated structure alone, as configurations written before the march
        # ran in the pipeline did.
        nozzle.plumeFieldReach            = inputsPath.get('plumeFieldReach')
        nozzle.lengthFraction             = inputsPath['lengthFraction']
        nozzle.expansionRatio             = inputsPath['expansionRatio']
        nozzle.numCharacteristicsRequested = int(valueOr('numCharacteristics', 50))

        # Where the regen section ends, as a type and a value rather than one string carrying
        # both. 'none' ignores the value; 'temp' reads it as a near-wall recovery temperature
        # [K]; 'er' reads it as an area ratio [-]. Validated below, once the design point has
        # somewhere to report a bad value against.
        nozzle.regenTruncationType         = nameOr('regenTruncationType', 'none')
        nozzle.regenTruncationValue        = inputsPath.get('regenTruncationValue')

        # -- Regenerative Cooling Jacket Inputs -- #
        nozzle.makeCoolingChannels            = inputsPath['makeCoolingChannels']
        nozzle.numCrossSections               = inputsPath['numCrossSections']
        nozzle.numCSPointsChannel             = inputsPath['numCSPointsChannel']
        nozzle.hotWallThickness               = inputsPath['hotWallThickness']
        nozzle.shellThickness                 = inputsPath['shellThickness']
        # How the shell runs along the jacket (jacketShell). Absent is 'uniform', shellThickness at every
        # station, which is what every configuration written before the other modes asked for
        nozzle.shellSizing                    = nameOr('shellSizing', 'uniform')
        nozzle.shellProfile                   = inputsPath.get('shellProfile')
        if isinstance(nozzle.shellProfile, float) and np.isnan(nozzle.shellProfile):
            nozzle.shellProfile               = None
        nozzle.shellProfileKey                = nameOr('shellProfileKey', 'areaRatio')
        nozzle.shellMargin                    = valueOr('shellMargin', 0.0)
        # A jacket of a second alloy over the liner's closeout (bimetalJacket). Absent is one alloy throughout
        nozzle.shellMaterial                  = readShellMaterial(inputsPath.get('shellMaterial'), inputsPath['material'])
        nozzle.closeoutThickness              = valueOr('closeoutThickness', 0.001)
        nozzle.infillThickness                = inputsPath['infillThickness']
        # How the ribs between the channels are set (jacketRibs). Absent is 'uniform', infillThickness everywhere
        nozzle.ribSizing                      = nameOr('ribSizing', 'uniform')
        nozzle.ribMargin                      = valueOr('ribMargin', 0.0)
        nozzle.material                       = inputsPath['material']
        nozzle.nChannel                       = inputsPath['nChannel']
        nozzle.channelType                    = inputsPath['channelType']
        # How the channel size is arrived at. Absent or null is 'thermal', the search against
        # the wall temperature limit, which is what every configuration written before the
        # manual mode asked for without saying so. 'manual' reads the size off
        # manualChannelProfile instead: a half-extent [m], a list of [key, half-extent] pairs,
        # or a path to a profile a run recorded. See channelProfile.
        nozzle.channelSizingMode              = nameOr('channelSizingMode', 'thermal')
        nozzle.manualChannelProfileKey        = nameOr('manualChannelProfileKey', 'areaRatio')
        nozzle.manualChannelProfile           = inputsPath.get('manualChannelProfile')
        if isinstance(nozzle.manualChannelProfile, float) and np.isnan(nozzle.manualChannelProfile):
            nozzle.manualChannelProfile       = None
        # How the gas-side correlation constant runs along the wall. Absent or null is 'uniform',
        # which is the single constant Bartz assumes and what every configuration written before
        # the measured distribution existed asked for without saying so.
        nozzle.gasSideAxialModel              = nameOr('gasSideAxialModel', 'uniform')
        # The entrance and curvature corrections a coolant correlation written for a straight
        # developed passage needs where the passage is neither. Absent or null is off.
        nozzle.coolantGeometryCorrections     = inputsPath.get('coolantGeometryCorrections') in (True, 'on')
        # What a rough wall is allowed to do to the coolant-side heat transfer
        nozzle.coolantRoughnessModel          = nameOr('coolantRoughnessModel', 'dippreySabersky')
        nozzle.coolantPropertyCorrection      = nameOr('coolantPropertyCorrection', 'none')
        nozzle.thermalBarrierThickness        = inputsPath.get('thermalBarrierThickness')
        nozzle.thermalBarrierConductivity     = inputsPath.get('thermalBarrierConductivity')

        # A rectangle's width and depth limits and a helix's angle and aspect ratio. Read with
        # defaults, so a configuration written for circular channels needs none of them; a null
        # reads as unset like everywhere else here.

        # The roughness the coolant-side friction factor is built on. Absent is a printed channel.
        nozzle.channelSurfaceRoughness        = valueOr('channelSurfaceRoughness', printedSurfaceRoughness)
        nozzle.minChannelWidth                = valueOr('minChannelWidth', 1.0e-3)
        nozzle.channelCornerRadius            = valueOr('channelCornerRadius', 0.0)
        nozzle.maxChannelAspectRatio          = valueOr('maxChannelAspectRatio', 8.0)
        nozzle.maxChannelDepth                = valueOr('maxChannelDepth', None)
        nozzle.channelHelixAngle              = valueOr('channelHelixAngle', None)
        nozzle.channelAspectRatio             = valueOr('channelAspectRatio', 1.0)
        nozzle.minCoolantExitPressure         = inputsPath['minCoolantExitPressure']
        nozzle.minCoolantExitTemperature      = inputsPath['minCoolantExitTemperature']
        nozzle.maxWallTemperature             = inputsPath['maxWallTemperature']

        # Which gamma the constant-gamma contour solve runs in. 'chamber' is the default and is
        # the value the solve has always used. 'effective' is chosen so the pressure ratio and
        # the area ratio agree with the thermochemistry at the design point, which cuts the
        # pressure error threefold and leaves the temperature error about where it was but
        # negative rather than positive. It is not the default because the thermal model reads
        # its driving temperature off this same solve, and a wall gas biased cold undersizes a
        # jacket. See the gammaModel note in gasDynamics.effectiveGamma.
        nozzle.gammaModel                     = nameOr('gammaModel', 'chamber')

        # -- Film Cooling -- #
        #
        # Optional throughout. A configuration that names none of these describes an engine
        # with no film, which is what every configuration written before this did.
        nozzle.filmCooling                    = nameOr('filmCooling', 'off')
        nozzle.filmCoolant                    = inputsPath.get('filmCoolant')
        nozzle.filmMassFlow                   = inputsPath.get('filmMassFlow')
        nozzle.filmInletTemperature           = inputsPath.get('filmInletTemperature')
        nozzle.filmInjectionAxialPosition     = inputsPath.get('filmInjectionAxialPosition')
        nozzle.filmSlotHeight                 = inputsPath.get('filmSlotHeight')

        # Which closure solves the film. 'hatchPapell' is the correlation with a stated
        # accuracy from its own source; 'sp8124Entrainment' is the model whose empirical
        # multiplier is how NASA SP-8124 accounts for acceleration and flow turning.
        nozzle.filmCoolingModel               = nameOr('filmCoolingModel', 'hatchPapell')
        nozzle.filmCoolantMixtureRatio        = valueOr('filmCoolantMixtureRatio', 0.0)
        nozzle.filmEntrainmentMultiplier      = valueOr('filmEntrainmentMultiplier', 3.5)

        # -- Gas Generator, Turbine and Extension Film -- #
        #
        # A gas generator is specified, not solved, and exists when its mixture ratio is given;
        # its turbine exhaust can then feed a slot on the extension. The slots are a list of
        # dicts (extensionFilm.readFilmSlots), and the extension's closure defaults to the
        # chamber film's.
        nozzle.gasGeneratorMixtureRatio       = valueOr('gasGeneratorMixtureRatio', None)
        nozzle.gasGeneratorPressure           = valueOr('gasGeneratorPressure', None)
        nozzle.turbinePressureRatio           = valueOr('turbinePressureRatio', None)
        nozzle.turbineEfficiency              = valueOr('turbineEfficiency', None)
        nozzle.turbineExhaustMassFlow         = valueOr('turbineExhaustMassFlow', None)
        # A list from a JSON file; JSON text from the GUI's slot field
        slots = inputsPath.get('extensionFilmSlots')
        if isinstance(slots, str):
            import json
            try:
                slots = json.loads(slots) if slots.strip() else []
            except ValueError as error:
                raise InvalidInputError(
                    message = f'The extension film slots are not readable as a JSON list: {error}.',
                    parameterName = 'extensionFilmSlots', value = slots,
                    validRange = 'a JSON list of slot objects') from error
        nozzle.extensionFilmSlots             = slots if isinstance(slots, (list, tuple)) else []
        nozzle.extensionFilmModel             = nameOr('extensionFilmModel', nozzle.filmCoolingModel)

        # A coolant circuit of the extension's own (architecture D)
        nozzle.extensionCircuit               = nameOr('extensionCircuit', 'off')
        nozzle.extensionCircuitEndAreaRatio   = valueOr('extensionCircuitEndAreaRatio', None)
        nozzle.extensionCoolant               = nameOr('extensionCoolant', None)
        nozzle.extensionCoolantMassFlow       = valueOr('extensionCoolantMassFlow', None)
        nozzle.extensionCoolantInitialTemperature = valueOr('extensionCoolantInitialTemperature', None)
        nozzle.extensionCoolantInitialPressure = valueOr('extensionCoolantInitialPressure', None)
        nozzle.extensionChannelCount          = valueOr('extensionChannelCount', None)
        nozzle.extensionChannelType           = nameOr('extensionChannelType', 'circle')
        nozzle.extensionChannelHelixAngle     = valueOr('extensionChannelHelixAngle', None)
        nozzle.extensionChannelAspectRatio    = valueOr('extensionChannelAspectRatio', None)
        nozzle.extensionMinChannelWidth       = valueOr('extensionMinChannelWidth', None)
        nozzle.extensionChannelCornerRadius   = valueOr('extensionChannelCornerRadius', None)
        nozzle.extensionMaxChannelAspectRatio = valueOr('extensionMaxChannelAspectRatio', None)
        nozzle.extensionCircuitPasses         = valueOr('extensionCircuitPasses', None)
        nozzle.extensionCircuitDirection      = nameOr('extensionCircuitDirection', 'coflow')
        nozzle.extensionCircuitOutlet         = nameOr('extensionCircuitOutlet', 'return')

        # -- Radiation-Cooled Extension -- #
        #
        # The conductivity is asked for rather than looked up because the materials store
        # carries curves only for the jacket alloys, and its fallback to GRCop-42 would give
        # a refractory shell eight times the conductivity it has.
        nozzle.makeRadiativeExtension         = nameOr('makeRadiativeExtension', 'off')
        nozzle.extensionMaterial              = inputsPath.get('extensionMaterial')
        nozzle.extensionThickness             = inputsPath.get('extensionThickness')
        nozzle.extensionThermalConductivity   = inputsPath.get(
                                                    'extensionThermalConductivity')
        nozzle.extensionInnerEmissivity       = inputsPath.get('extensionInnerEmissivity')
        nozzle.extensionOuterEmissivity       = inputsPath.get('extensionOuterEmissivity')
        nozzle.extensionOuterViewFactor       = valueOr('extensionOuterViewFactor', 1.0)
        nozzle.extensionSinkTemperature       = valueOr('extensionSinkTemperature', 0.0)
        nozzle.extensionGasEmissivity         = valueOr('extensionGasEmissivity', 0.0)
        nozzle.extensionAtmosphere            = nameOr('extensionAtmosphere', 'inert')
        nozzle.extensionJointTemperature      = inputsPath.get('extensionJointTemperature')
        nozzle.coolantClass                   = inputsPath['coolantClass']
        nozzle.coolant                        = inputsPath['coolant']
        nozzle.coolantInitialTemperature      = inputsPath['coolantInitialTemperature']
        nozzle.coolantInitialPressure         = inputsPath['coolantInitialPressure']
        nozzle.coolantMassFlow                = inputsPath['coolantMassFlow']
        # Which way the coolant runs relative to the gas. Counterflow enters at the aft end of the
        # jacket and leaves at the injector face, which is what every configuration written before
        # the choice existed asked for without saying so; coflow enters at the injector face.
        nozzle.jacketFlowDirection            = nameOr('jacketFlowDirection', 'counterflow')
        # The share of the coolant's propellant sent around the jacket to the injector, read when
        # the jacket flow is left unset, and two ceilings on the coolant: its bulk temperature and
        # the temperature of the wall it washes, which for a hydrocarbon is the coking limit
        nozzle.coolantBypassFraction          = valueOr('coolantBypassFraction', None)
        nozzle.maxCoolantTemperature          = valueOr('maxCoolantTemperature', None)
        nozzle.maxColdWallTemperature         = valueOr('maxColdWallTemperature', None)
        # A channel split doubles the circular channels where the diverging wall reaches an area
        # ratio, over a transition measured in parent pitches
        nozzle.channelSplitAreaRatio          = valueOr('channelSplitAreaRatio', None)
        nozzle.channelSplitLength             = valueOr('channelSplitLength', None)
        # The coolant circuit: singlePass (A), oneAndHalfPass (B, inlet partway down the bell) or
        # twoPass (C, inlet at the injector end). Each down channel of a multi-pass jacket turns
        # into the up channel beside it through a return bend, so the families are equal in
        # number; a configuration asking for another ratio describes a jacket NOVA does not build.
        nozzle.coolantCircuit                 = nameOr('coolantCircuit', 'singlePass')
        nozzle.coolantInletAreaRatio          = valueOr('coolantInletAreaRatio', None)
        # The velocity a one-and-a-half-pass jacket's inlet manifold runs at, which sets its throat
        nozzle.inletManifoldVelocity          = valueOr('inletManifoldVelocity', None)
        passRatio = valueOr('passChannelRatio', 1.0)
        if passRatio != 1.0:
            raise InvalidInputError(
                message = ('Each down channel of a multi-pass jacket turns into the up channel '
                           'beside it through a return bend at the aft end, so the families are '
                           'equal in number. Remove passChannelRatio.'),
                parameterName = 'passChannelRatio', value = passRatio, validRange = '1')

        # -- Regen Volute Inputs -- #
        nozzle.makeInletVolute                = inputsPath['makeInletVolute']
        nozzle.makeOutletVolute               = inputsPath['makeOutletVolute']
        nozzle.numCSVolute                    = inputsPath['numCSVolute']
        nozzle.numCSPointsVolute              = inputsPath['numCSPointsVolute']
        nozzle.voluteRelativeRoll             = inputsPath['voluteRelativeRoll']
        nozzle.voluteScrollType               = nameOr('voluteScrollType', 'ring')
        nozzle.maxVoluteBore                  = valueOr('maxVoluteBore', 0.15)
        nozzle.minVoluteWallThickness         = valueOr('minVoluteWallThickness', 1.0e-3)
        nozzle.voluteFOS                      = valueOr('voluteFOS', 1.5)
        nozzle.voluteRoofWall                 = nameOr('voluteRoofWall', 'uniform')
        nozzle.climbWallThickness             = valueOr('climbWallThickness', None)
        nozzle.inletVoluteCrossSection        = inputsPath['inletVoluteCrossSection']
        nozzle.inletVoluteAlignment           = inputsPath['inletVoluteAlignment']
        nozzle.inletVolutePrintability        = inputsPath['inletVolutePrintability']
        nozzle.inletVoluteSkirt               = nameOr('inletVoluteSkirt', 'off')
        nozzle.inletVoluteSupportThickness    = valuesOr('inletVoluteSupportThickness', 0.75e-3)
        nozzle.inletVoluteTilt                = inputsPath['inletVoluteTilt']
        nozzle.inletVoluteAxialOffset         = inputsPath['inletVoluteAxialOffset']
        nozzle.inletVoluteFlareRoverD         = inputsPath['inletVoluteFlareRoverD']
        nozzle.inletVoluteFlareLength         = inputsPath['inletVoluteFlareLength']
        nozzle.outletVoluteCrossSection       = inputsPath['outletVoluteCrossSection']
        nozzle.outletVoluteAlignment          = inputsPath['outletVoluteAlignment']
        nozzle.outletVolutePrintability       = inputsPath['outletVolutePrintability']
        nozzle.outletVoluteSkirt              = nameOr('outletVoluteSkirt', 'off')
        nozzle.outletVoluteSupportThickness   = valuesOr('outletVoluteSupportThickness', 0.75e-3)
        nozzle.outletVoluteTilt               = inputsPath['outletVoluteTilt']
        nozzle.outletVoluteAxialOffset        = inputsPath['outletVoluteAxialOffset']
        nozzle.outletVoluteFlareRoverD        = inputsPath['outletVoluteFlareRoverD']
        nozzle.outletVoluteFlareLength           = inputsPath['outletVoluteFlareLength']
        # The line from each volute's throat to its fitting. An unset size is the smallest that fits, an
        # unset bore holds the scroll's velocity and an unset lean is the one that prints
        nozzle.inletLineFitting               = nameOr('inletLineFitting', 'off')
        nozzle.inletLineSize                  = sizeOr('inletLineSize')
        nozzle.inletLineBore                  = valueOr('inletLineBore', None)
        nozzle.inletLineLean                  = valueOr('inletLineLean', None)
        nozzle.inletLineTurn                  = valueOr('inletLineTurn', 0.0)
        nozzle.inletLineClocking              = valueOr('inletLineClocking', 0.0)
        nozzle.inletLineLength                = valueOr('inletLineLength', 0.05)
        nozzle.inletLineForce                 = valueOr('inletLineForce', 0.0)
        nozzle.inletLineMoment                = valueOr('inletLineMoment', 0.0)
        nozzle.outletLineFitting              = nameOr('outletLineFitting', 'off')
        nozzle.outletLineSize                 = sizeOr('outletLineSize')
        nozzle.outletLineBore                 = valueOr('outletLineBore', None)
        nozzle.outletLineLean                 = valueOr('outletLineLean', None)
        nozzle.outletLineTurn                 = valueOr('outletLineTurn', 0.0)
        nozzle.outletLineClocking             = valueOr('outletLineClocking', 0.0)
        nozzle.outletLineLength               = valueOr('outletLineLength', 0.05)
        nozzle.outletLineForce                = valueOr('outletLineForce', 0.0)
        nozzle.outletLineMoment               = valueOr('outletLineMoment', 0.0)
        nozzle.lineBendRadius                 = valueOr('lineBendRadius', 1.5)
        # The flanges the jacket bolts to its injector and an extension by (interfaceFlanges). An unset size,
        # count, seal section or thickness is the one that carries the load with the least metal
        nozzle.injectorFlange                 = nameOr('injectorFlange', 'off')
        nozzle.injectorFlangeForce            = valueOr('injectorFlangeForce', 0.0)
        nozzle.injectorFlangeMoment           = valueOr('injectorFlangeMoment', 0.0)
        nozzle.injectorFlangeStandoff         = valueOr('injectorFlangeStandoff', None)
        nozzle.extensionFlange                = nameOr('extensionFlange', 'off')
        nozzle.extensionFlangeForce           = valueOr('extensionFlangeForce', 0.0)
        nozzle.extensionFlangeMoment          = valueOr('extensionFlangeMoment', 0.0)
        nozzle.flangeSeal                     = nameOr('flangeSeal', 'cRing')
        nozzle.flangeSealSection              = sizeOr('flangeSealSection')
        nozzle.flangeBoltGrade                = nameOr('flangeBoltGrade', 'A453 660')
        nozzle.flangeBoltSize                 = sizeOr('flangeBoltSize')
        nozzle.flangeBoltCount                = valueOr('flangeBoltCount', None)
        nozzle.flangeThickness                = valueOr('flangeThickness', None)
        # The rings that hold a radiation-cooled extension round (extensionRings), sized where unset
        nozzle.extensionRings                 = nameOr('extensionRings', 'off')
        nozzle.extensionRingCount             = valueOr('extensionRingCount', None)
        nozzle.extensionRingWidth             = valueOr('extensionRingWidth', None)
        nozzle.extensionRingHeight            = valueOr('extensionRingHeight', None)
        nozzle.extensionStartPressure         = valueOr('extensionStartPressure', 101325.0)
        nozzle.extensionSideLoad              = valueOr('extensionSideLoad', None)
        # The fillets where one body meets another (blends), sized to a stress factor where no radius is set
        nozzle.blends                         = nameOr('blends', 'off')
        nozzle.blendStressFactor              = valueOr('blendStressFactor', 2.0)
        nozzle.blendRadius                    = valueOr('blendRadius', None)
        # The bosses instruments screw into: a list from a JSON file, JSON text from the GUI's field
        from .instrumentPorts import readPorts
        ports = inputsPath.get('instrumentPorts')
        nozzle.instrumentPorts                = readPorts(None if isinstance(ports, float) and np.isnan(ports) else ports)
        # The mark on the part, raised where a switch only says true. The configuration is kept only for a marked part
        from .partMark import canonical, readDate, readSerial
        nozzle.partMark                       = 'raised' if inputsPath.get('partMark') is True else nameOr('partMark', 'off')
        nozzle.markFace                       = nameOr('markFace', 'shell')
        nozzle.markDepth                      = valueOr('markDepth', 0.4e-3)
        nozzle.markStroke                     = valueOr('markStroke', 0.5e-3)
        nozzle.markPosition                   = valueOr('markPosition', None)
        nozzle.markClocking                   = valueOr('markClocking', None)
        nozzle.markCode                       = nameOr('markCode', 'on')
        serial, date = inputsPath.get('markSerial'), nameOr('markDate', None)
        nozzle.markSerial                     = readSerial('' if serial is None or serial != serial else serial)
        nozzle.markDate                       = readDate(date) if date else None
        nozzle.markConfiguration              = None if nozzle.partMark == 'off' else canonical(inputsPath)
        # Factors of safety a structural margin is written with, NASA-STD-5012C's unless set. An unset one
        # on pressure is the standard's for the line's bore
        nozzle.yieldFOS                       = valueOr('yieldFOS', 1.10)
        nozzle.ultimateFOS                    = valueOr('ultimateFOS', 1.40)
        nozzle.pressureFOS                    = valueOr('pressureFOS', None)
        nozzle.firingCycles                   = valueOr('firingCycles', None)

        # -- Program Options -- #
        #
        # One switch for every plot: the contour PNGs, the interactive HTML companions, the
        # advanced 3D channel and jacket views, and the volute assembly. A run either
        # wants to look at what it built or does not; there was never a real reason to want the
        # jacket view without the contour PNG.
        nozzle.plotsEnabled                   = inputsPath['plotsEnabled']
        nozzle.export                         = inputsPath['export']
        # One part fused from the jacket, the volutes and the passages, minutes of work
        nozzle.fusedPart                      = nameOr('fusedPart', 'off')
        # How the fused part is checked for printing: its build orientation and the process's limits
        nozzle.printTilt                      = valueOr('printTilt', 0.0)
        nozzle.printClocking                  = valueOr('printClocking', 0.0)
        nozzle.printOverhangAngle             = valueOr('printOverhangAngle', 45.0)
        nozzle.printUnsupportedHole           = valueOr('printUnsupportedHole', 6.35e-3)
        nozzle.printSmallestHole              = valueOr('printSmallestHole', 0.762e-3)
        nozzle.printMachiningStock            = valueOr('printMachiningStock', 0.0)
        # The surfaces the part is machined and inspected from; a null position or clocking is found
        nozzle.printDatums                    = nameOr('printDatums', 'off')
        nozzle.datumBandPosition              = valueOr('datumBandPosition', None)
        nozzle.datumBandWidth                 = valueOr('datumBandWidth', 10.0e-3)
        nozzle.datumBandHeight                = valueOr('datumBandHeight', 3.0e-3)
        nozzle.datumFlatClocking              = valueOr('datumFlatClocking', None)
        nozzle.filename                       = inputsPath['filename']

    # If exporting is on, make the export directory
    if nozzle.export == 'on':
        # Every run of this name writes into one directory under the output root.
        topLevelDirectory = nozzle._getOutputRoot()

        # Ensure filename is not None or empty
        if not nozzle.filename:
            nozzle.filename = 'nozzle_output'

        nozzle.dataFolder = os.path.join(topLevelDirectory, f'{nozzle.filename}Outputs')

        os.makedirs(nozzle.dataFolder, exist_ok = True)

    # Store the repository root for consistency
    nozzle.topLevelDirectory = nozzle._getRepositoryRoot()

    # Run CEA after all values have been read in
    if not np.isnan(nozzle.targetExitPressure):
        ceaOutput = CEA(fuelName = nozzle.Fuel, fuelInitialTemperature = nozzle.fuelInitialTemperature,
                    oxidizerName = nozzle.Oxidizer, oxidizerInitialTemperature = nozzle.oxidizerInitialTemperature,
                    chamberPressure = nozzle.chamberPressure, nozzleExitPressure = nozzle.targetExitPressure,
                    pressureUnits = 'Pa', OFRatio = nozzle.OFRatio)
    elif not np.isnan(nozzle.expansionRatio):
        ceaOutput = CEA(fuelName = nozzle.Fuel, fuelInitialTemperature = nozzle.fuelInitialTemperature,
                    oxidizerName = nozzle.Oxidizer, oxidizerInitialTemperature = nozzle.oxidizerInitialTemperature,
                    chamberPressure = nozzle.chamberPressure, expansionRatio = nozzle.expansionRatio,
                    pressureUnits = 'Pa', OFRatio = nozzle.OFRatio)

    # Copy all CEA Outputs to the object in case user wants them for some reason
    nozzle.ceaOutput = ceaOutput

    # -- Assign important calculated values to object -- #

    # Reassign OF Ratio based on ISP optimized OF if that was the type the user wanted
    if nozzle.OFRatio == 'maxisp':
        nozzle.OFRatio = ceaOutput.OFRatio

    # Calculate dependent properties in chamber
    # Thrust or Engine Mass Flow
    if not (np.isnan(nozzle.thrust)) and not (np.isnan(nozzle.engineMassFlow)):
        raise ValueError('You cannot specify both thrust and engine mass flow, specify one or the other')
    # Both directions through the same impulse: CEA's matched-expansion value at the area ratio,
    # in standard gravity. Thrust is therefore defined at the design back pressure, the
    # one-dimensional exit pressure, which is where the performance summary compares it.
    if np.isnan(nozzle.thrust):
        nozzle.thrust                   = nozzle.ceaOutput.nozzlePerformance['idealISP[s]'] * units.GRAVITY * nozzle.engineMassFlow
    elif np.isnan(nozzle.engineMassFlow):
        nozzle.engineMassFlow           = nozzle.thrust / (nozzle.ceaOutput.nozzlePerformance['idealISP[s]'] * units.GRAVITY)
    # Where the propellant goes: the chamber's fuel and oxidizer flows, and the jacket's share of
    # its stream, refused where the jacket or the chamber film asks for more than the chamber burns
    cooled = nozzle.makeCoolingChannels == 'on'
    filmed = nozzle.filmCooling == 'on'
    account = accountForFlows(
        nozzle.engineMassFlow, nozzle.OFRatio,
        nozzle.coolantClass if cooled and isinstance(nozzle.coolantClass, str) else 'fuel',
        coolantMassFlow = nozzle.coolantMassFlow if cooled else 0.0,
        coolantBypassFraction = nozzle.coolantBypassFraction if cooled else None,
        filmMassFlow = nozzle.filmMassFlow if filmed else None)
    nozzle.fuelMassFlow, nozzle.oxidizerMassFlow = account.fuelMassFlow, account.oxidizerMassFlow
    # An extension circuit returned to the feed draws on the same propellant as the chamber jacket,
    # so the two together may not ask for more than the chamber burns; a dumped one is a draw beside
    # the chamber, accounted in the performance summary
    if nozzle.extensionCircuit == 'on' and nozzle.extensionCircuitOutlet == 'return' and cooled:
        accountForFlows(nozzle.engineMassFlow, nozzle.OFRatio,
                        nozzle.coolantClass if isinstance(nozzle.coolantClass, str) else 'fuel',
                        coolantMassFlow = account.coolantMassFlow + float(nozzle.extensionCoolantMassFlow or 0.0))
    if cooled:
        nozzle.coolantMassFlow        = account.coolantMassFlow
        nozzle.coolantBypassFraction  = account.coolantBypassFraction

    # Exit Pressure or Expansion Ratio
    if not (np.isnan(nozzle.targetExitPressure)) and not (np.isnan(nozzle.expansionRatio)):
        raise ValueError('You cannot specify both nozzle exit pressure and expansion ratio, specify one or the other')
    if np.isnan(nozzle.targetExitPressure):
        nozzle.targetExitPressure       = nozzle.ceaOutput.ceaResults['exitPressure']
    elif np.isnan(nozzle.expansionRatio):
        nozzle.expansionRatio           = nozzle.ceaOutput.ceaResults['expansionRatio']

    # Where the regen section ends. 'none' needs no value, so an unset one is left alone rather
    # than rejected; 'temp' and 'er' both cut somewhere specific and cannot run without a number
    # to cut at.
    if nozzle.regenTruncationType not in ('none', 'temp', 'er'):
        raise InvalidInputError(
            message = "regenTruncationType must be 'none', 'temp' or 'er'.",
            parameterName = 'regenTruncationType',
            value = nozzle.regenTruncationType,
            validRange = "'none', 'temp' or 'er'")
    if nozzle.regenTruncationType != 'none':
        value = nozzle.regenTruncationValue
        unset = value is None or (isinstance(value, float) and np.isnan(value))
        if unset:
            raise InvalidInputError(
                message = f"regenTruncationType '{nozzle.regenTruncationType}' needs a "
                          f"regenTruncationValue: a near-wall recovery temperature [K] for "
                          f"'temp', an area ratio [-] for 'er'.",
                parameterName = 'regenTruncationValue',
                value = value,
                validRange = 'a finite number')
        nozzle.regenTruncationValue = float(value)

    # The plume march's reach. Unset skips the march; a set value has to be a positive length,
    # because the march has nowhere to go otherwise.
    reach = nozzle.plumeFieldReach
    if reach is None or (isinstance(reach, float) and np.isnan(reach)):
        nozzle.plumeFieldReach = None
    else:
        try:
            reach = float(reach)
        except (TypeError, ValueError):
            reach = float('nan')
        if not reach > 0.0:
            raise InvalidInputError(
                message = 'plumeFieldReach is the distance the plume march is carried past the exit '
                          'plane, in lip radii, and has to be positive. Leave it null to skip the march.',
                parameterName = 'plumeFieldReach',
                value = nozzle.plumeFieldReach,
                validRange = 'a positive number of lip radii, or null')
        nozzle.plumeFieldReach = reach

    # Which cross section the jacket is built from. Checked only when there is a jacket, because a
    # contour-only configuration has no reason to name one.
    if nozzle.makeCoolingChannels == 'on' and nozzle.coolantRoughnessModel not in COOLANTROUGHNESSMODELS:
        raise InvalidInputError(
            message = f"coolantRoughnessModel must be one of {', '.join(COOLANTROUGHNESSMODELS)}.",
            parameterName = 'coolantRoughnessModel',
            value = nozzle.coolantRoughnessModel,
            validRange = ', '.join(COOLANTROUGHNESSMODELS))

    if nozzle.makeCoolingChannels == 'on'        and nozzle.coolantPropertyCorrection not in COOLANTPROPERTYCORRECTIONS:
        raise InvalidInputError(
            message = f"coolantPropertyCorrection must be one of "
                      f"{', '.join(COOLANTPROPERTYCORRECTIONS)}.",
            parameterName = 'coolantPropertyCorrection',
            value = nozzle.coolantPropertyCorrection,
            validRange = ', '.join(COOLANTPROPERTYCORRECTIONS))

    if nozzle.makeCoolingChannels == 'on' and nozzle.gasSideAxialModel not in GASSIDEAXIALMODELS:
        raise InvalidInputError(
            message = 'No gas-side model by that name.',
            parameterName = 'gasSideAxialModel',
            value = nozzle.gasSideAxialModel,
            validRange = ' or '.join(repr(name) for name in GASSIDEAXIALMODELS))

    if nozzle.makeCoolingChannels == 'on' and nozzle.channelType not in SECTIONFAMILIES:
        parked = (' Spirally fluted channels are kept in experimental/flutedChannels.py.'
                  if nozzle.channelType == 'fluted' else '')
        raise InvalidInputError(
            message = f"channelType must be one of {', '.join(SECTIONFAMILIES)}.{parked}",
            parameterName = 'channelType',
            value = nozzle.channelType,
            validRange = ', '.join(SECTIONFAMILIES))

    if nozzle.makeCoolingChannels == 'on' and nozzle.channelSizingMode not in CHANNELSIZINGMODES:
        raise InvalidInputError(
            message = f"channelSizingMode must be one of {', '.join(CHANNELSIZINGMODES)}.",
            parameterName = 'channelSizingMode',
            value = nozzle.channelSizingMode,
            validRange = ', '.join(CHANNELSIZINGMODES))

    # The profile carries the whole channel size distribution, so a manual run without one has
    # nothing to build. Its contents are checked where it is read, in channelProfile.
    if nozzle.makeCoolingChannels == 'on' and nozzle.channelSizingMode == 'manual':
        if nozzle.manualChannelProfileKey not in PROFILEKEYS:
            raise InvalidInputError(
                message = f"manualChannelProfileKey must be one of {', '.join(PROFILEKEYS)}.",
                parameterName = 'manualChannelProfileKey',
                value = nozzle.manualChannelProfileKey,
                validRange = ', '.join(PROFILEKEYS))
        if nozzle.manualChannelProfile is None:
            raise InvalidInputError(
                message = 'A manual channel sizing run reads the channel size off '
                          'manualChannelProfile, which is a half-extent [m], a list of '
                          '[key, half-extent] pairs, or a path to a profile a run recorded.',
                parameterName = 'manualChannelProfile',
                value = None,
                validRange = 'A number, a list of [key, half-extent] pairs, or a file path')

    # The shell is set after the channels are sized, so a run whose shell cannot be set says so first
    if nozzle.makeCoolingChannels == 'on':
        if nozzle.shellSizing not in SHELLSIZINGMODES:
            raise InvalidInputError(
                message = f"shellSizing must be one of {', '.join(SHELLSIZINGMODES)}.",
                parameterName = 'shellSizing', value = nozzle.shellSizing, validRange = ', '.join(SHELLSIZINGMODES))
        if nozzle.shellSizing == 'profile':
            if nozzle.shellProfileKey not in PROFILEKEYS:
                raise InvalidInputError(
                    message = f"shellProfileKey must be one of {', '.join(PROFILEKEYS)}.",
                    parameterName = 'shellProfileKey', value = nozzle.shellProfileKey, validRange = ', '.join(PROFILEKEYS))
            thinnest = float(readShellProfile(nozzle.shellProfile)[:, 1].min())
        else:
            thinnest = nozzle.shellThickness
        checkCloseout(nozzle.shellMaterial, nozzle.closeoutThickness, thinnest)
        if nozzle.ribSizing not in RIBSIZINGMODES:
            raise InvalidInputError(
                message = f"ribSizing must be one of {', '.join(RIBSIZINGMODES)}.",
                parameterName = 'ribSizing', value = nozzle.ribSizing, validRange = ', '.join(RIBSIZINGMODES))
        if nozzle.ribSizing == 'sized' and not nozzle.ribMargin >= 0.0:
            raise InvalidInputError(
                message = 'ribMargin is the least margin a sized rib meets at every station, zero or more.',
                parameterName = 'ribMargin', value = nozzle.ribMargin, validRange = '>= 0 [-]')
        if nozzle.shellSizing == 'sized' and not nozzle.shellMargin >= 0.0:
            raise InvalidInputError(
                message = 'shellMargin is the least margin a sized shell meets at every station, zero or more.',
                parameterName = 'shellMargin', value = nozzle.shellMargin, validRange = '>= 0 [-]')

    # The fused part is the last thing a run does, so a run that cannot make one says so first
    if nozzle.fusedPart == 'on' and nozzle.export == 'on' and nozzle.makeCoolingChannels == 'on' \
            and not kernelsInstalled():
        raise InvalidInputError(
            message = "The fused part needs OpenCASCADE and manifold3d, NOVA's cad extra: pip install "
                      'nova-nozzle[cad]. Switch fusedPart off to run without it.',
            parameterName = 'fusedPart', value = nozzle.fusedPart, validRange = "'off' without the cad extra")
    if nozzle.fusedPart == 'on' and nozzle.export == 'on' and nozzle.voluteScrollType == 'cutwater' \
            and 'on' in (nozzle.makeInletVolute, nozzle.makeOutletVolute):
        raise InvalidInputError(
            message = ('The fused part closes each volute into a ring, and a cutwater scroll stops short of a full turn. '
                       'Switch fusedPart off, or make the scroll a ring.'),
            parameterName = 'voluteScrollType', value = nozzle.voluteScrollType, validRange = "'ring' with a fused part")

    # The print check's orientation and limits, held to ranges where they mean something
    for key, low, high, unit in (('printTilt', 0.0, 180.0, 'deg'), ('printOverhangAngle', 0.0, 90.0, 'deg')):
        value = getattr(nozzle, key)
        inside = low <= value <= high if key == 'printTilt' else low < value < high
        if not inside:
            raise InvalidInputError(
                message = (f'{key} runs from {low:g} to {high:g} degrees: the tilt between the nozzle axis and the '
                           'build direction, 0 with the exit plane on the plate' if key == 'printTilt' else
                           f'{key} is the shallowest angle to the build plate a down-facing surface prints at '
                           'without support, between 0 and 90 degrees.'),
                parameterName = key, value = value, validRange = f'{low:g} to {high:g} [{unit}]')
    for key in ('printUnsupportedHole', 'printSmallestHole'):
        if not getattr(nozzle, key) > 0.0:
            raise InvalidInputError(
                message = f'{key} is a hole diameter [m] and must be positive.',
                parameterName = key, value = getattr(nozzle, key), validRange = '> 0 [m]')
    if not nozzle.printMachiningStock >= 0.0:
        raise InvalidInputError(
            message = 'printMachiningStock is the metal added to each flat end face and datum to be machined off [m], '
                      'zero or more.',
            parameterName = 'printMachiningStock', value = nozzle.printMachiningStock, validRange = '>= 0 [m]')
    for key in ('inletVoluteSkirt', 'outletVoluteSkirt', 'printDatums'):
        if getattr(nozzle, key) not in ('on', 'off'):
            raise InvalidInputError(
                message = f"{key} is 'on' or 'off'.", parameterName = key, value = getattr(nozzle, key),
                validRange = 'on, off')
    for key in ('datumBandWidth', 'datumBandHeight'):
        if not getattr(nozzle, key) > 0.0:
            raise InvalidInputError(
                message = f'{key} is a length [m] and must be positive.',
                parameterName = key, value = getattr(nozzle, key), validRange = '> 0 [m]')
    # The plane the other datums are set from is the end face on the plate, which a part lying on its
    # side or at an angle does not have
    if nozzle.printDatums == 'on' and nozzle.fusedPart == 'on' and nozzle.printTilt not in (0.0, 180.0):
        raise InvalidInputError(
            message = (f'printDatums takes the jacket\'s end face on the plate as its first datum, so the part has to '
                       f'build along the nozzle axis: printTilt 0 or 180, not {nozzle.printTilt:g}.'),
            parameterName = 'printTilt', value = nozzle.printTilt, validRange = '0 or 180 [deg] with datums')

    # A printability shaping is a shape, not a flag: 'thick' and 'thin' draw different supports,
    # 'roof' points the crown at the build direction and 'off' does none, so a boolean cannot select one.
    for flag, key in (('makeInletVolute', 'inletVolutePrintability'),
                      ('makeOutletVolute', 'outletVolutePrintability')):
        if getattr(nozzle, flag) != 'on':
            continue
        if getattr(nozzle, key) not in VOLUTEPRINTABILITY:
            raise InvalidInputError(
                message = f"{key} must be one of {', '.join(VOLUTEPRINTABILITY)}.",
                parameterName = key,
                value = getattr(nozzle, key),
                validRange = ', '.join(VOLUTEPRINTABILITY))
        # A roof and a skirt are drawn in each section's meridional plane, which holds the build
        # direction only when it runs along the axis
        skirt = key.replace('Printability', 'Skirt')
        for shape, asked in ((f"{key} 'roof'", getattr(nozzle, key) == 'roof'),
                             (f"{skirt} 'on'", getattr(nozzle, skirt) == 'on')):
            if asked and nozzle.printTilt not in (0.0, 180.0):
                raise InvalidInputError(
                    message = (f'{shape} shapes each section to the build direction, which it can do for a build '
                               f'along the nozzle axis: printTilt 0 or 180, not {nozzle.printTilt:g}.'),
                    parameterName = 'printTilt', value = nozzle.printTilt,
                    validRange = '0 or 180 [deg] with a roof or a skirt')

    if nozzle.climbWallThickness is not None and not nozzle.climbWallThickness >= nozzle.hotWallThickness:
        raise InvalidInputError(
            message = ('climbWallThickness is what the hot wall thickens to as the channels climb to a volute, so it is at least '
                       'hotWallThickness. Leave it out to keep the hot wall as it is.'),
            parameterName = 'climbWallThickness', value = nozzle.climbWallThickness, validRange = f'>= {nozzle.hotWallThickness:g} [m]')

    # A tapered roof is sized off a finite-element solution tabulated over the overhang limit
    if nozzle.voluteRoofWall not in ('uniform', 'tapered'):
        raise InvalidInputError(
            message = 'voluteRoofWall must be uniform, one wall all round a roofed volute, or tapered, thickening toward the roof\'s apex.',
            parameterName = 'voluteRoofWall', value = nozzle.voluteRoofWall, validRange = 'uniform, tapered')
    shallowest, steepest = limitRange()
    if nozzle.voluteRoofWall == 'tapered' and not shallowest <= nozzle.printOverhangAngle <= steepest:
        raise InvalidInputError(
            message = (f'voluteRoofWall tapered is solved for overhang limits from {shallowest:g} to {steepest:g} degrees, '
                       f'not {nozzle.printOverhangAngle:g}.'),
            parameterName = 'printOverhangAngle', value = nozzle.printOverhangAngle,
            validRange = f'{shallowest:g} to {steepest:g} [deg] with a tapered roof')

    # A drawn support takes its wall's width, one value or one per cross section of its volute
    for flag, key, widthKey in (('makeInletVolute', 'inletVolutePrintability', 'inletVoluteSupportThickness'),
                                ('makeOutletVolute', 'outletVolutePrintability', 'outletVoluteSupportThickness')):
        if getattr(nozzle, flag) != 'on' or getattr(nozzle, key) not in ('thick', 'thin'):
            continue
        width = np.atleast_1d(np.asarray(getattr(nozzle, widthKey), dtype = float))
        sections = getattr(nozzle, 'numCSVolute', None)
        if width.size not in (1, sections) or not np.all(np.isfinite(width)) or np.any(width <= 0.0):
            raise InvalidInputError(
                message = (f'{widthKey} is the print support wall\'s width: one positive value, or '
                           f'one per volute cross section ({sections} of them).'),
                parameterName = widthKey,
                value = getattr(nozzle, widthKey),
                validRange = f'a positive width [m], or {sections} of them')

    if (nozzle.makeInletVolute == 'on' or nozzle.makeOutletVolute == 'on') \
            and nozzle.voluteScrollType not in SCROLLTYPES:
        raise InvalidInputError(
            message = f"voluteScrollType must be one of {', '.join(SCROLLTYPES)}.",
            parameterName = 'voluteScrollType',
            value = nozzle.voluteScrollType,
            validRange = ', '.join(SCROLLTYPES))

    for key in ('yieldFOS', 'ultimateFOS', 'pressureFOS'):
        factor = getattr(nozzle, key)
        if factor is not None and not factor >= 1.0:
            raise InvalidInputError(
                message = f'{key} is a factor of safety: the load a body is checked at, over the load it carries.',
                parameterName = key, value = factor, validRange = '>= 1 [-]' + (', or null' if key == 'pressureFOS' else ''))

    if nozzle.firingCycles is not None and not nozzle.firingCycles >= 1.0:
        raise InvalidInputError(
            message = 'firingCycles is how many firings the hot wall is to stand, or null for no margin on its life.',
            parameterName = 'firingCycles', value = nozzle.firingCycles, validRange = '>= 1 [-], or null')

    # The flanges stand on the jacket the channels run in, sealed and bolted with parts NOVA holds dimensions of
    for end in ('injector', 'extension'):
        key = f'{end}Flange'
        if getattr(nozzle, key) not in ('on', 'off'):
            raise InvalidInputError(
                message = f"{key} is 'on' or 'off'.", parameterName = key, value = getattr(nozzle, key), validRange = 'on, off')
        if getattr(nozzle, key) == 'on' and nozzle.makeCoolingChannels == 'off':
            raise InvalidInputError(
                message = f'{key} joins the cooled jacket to the next part, and the channels are off.',
                parameterName = key, value = 'on', validRange = "'off' without cooling channels")
        for name in (f'{key}Force', f'{key}Moment'):
            if not getattr(nozzle, name) >= 0.0:
                raise InvalidInputError(
                    message = f'{name} is the size of what pulls the joint open besides the gas, zero or more.',
                    parameterName = name, value = getattr(nozzle, name), validRange = '>= 0')
    if nozzle.injectorFlange == 'on' or nozzle.extensionFlange == 'on':
        sections = sealSections(nozzle.flangeSeal) if nozzle.flangeSeal in FLANGESEALS else []
        for key, held in (('flangeSeal', FLANGESEALS), ('flangeSealSection', [None, *sections]),
                          ('flangeBoltGrade', boltGrades()), ('flangeBoltSize', [None, *boltSizes()])):
            if getattr(nozzle, key) not in held:
                names = ', '.join(str(name) for name in held if name is not None)
                raise InvalidInputError(
                    message = f"{key} must be one of {names}{', or null to have it chosen' if None in held else ''}.",
                    parameterName = key, value = getattr(nozzle, key), validRange = names)
        count = nozzle.flangeBoltCount
        if count is not None and not (count >= 4 and float(count).is_integer()):
            raise InvalidInputError(
                message = 'flangeBoltCount is a whole number of bolts, four or more, or null to have it chosen.',
                parameterName = 'flangeBoltCount', value = count, validRange = '>= 4 [-], or null')
        nozzle.flangeBoltCount = None if count is None else int(count)
        for key in ('flangeThickness', 'injectorFlangeStandoff'):
            if getattr(nozzle, key) is not None and not getattr(nozzle, key) > 0.0:
                raise InvalidInputError(
                    message = f'{key} is a length [m] and must be positive, or null.',
                    parameterName = key, value = getattr(nozzle, key), validRange = '> 0 [m], or null')

    if nozzle.instrumentPorts and nozzle.makeCoolingChannels == 'off':
        raise InvalidInputError(
            message = 'instrumentPorts read the coolant of a cooled jacket, and the channels are off.',
            parameterName = 'instrumentPorts', value = len(nozzle.instrumentPorts), validRange = 'no ports without cooling channels')
    from .partMark import FACES as MARKFACES, KINDS as MARKKINDS
    for key, held in (('partMark', MARKKINDS), ('markFace', MARKFACES), ('markCode', ('on', 'off'))):
        if getattr(nozzle, key) not in held:
            raise InvalidInputError(
                message = f'{key} must be one of {", ".join(held)}.', parameterName = key, value = getattr(nozzle, key),
                validRange = ', '.join(held))
    if nozzle.partMark != 'off':
        if nozzle.makeCoolingChannels == 'off':
            raise InvalidInputError(
                message = 'partMark marks the fused part, which is a cooled jacket, and the channels are off.',
                parameterName = 'partMark', value = nozzle.partMark, validRange = "'off' without cooling channels")
        for key, low, high in (('markDepth', 1e-4, 2e-3), ('markStroke', 2e-4, 5e-3)):
            if not low <= getattr(nozzle, key) <= high:
                raise InvalidInputError(
                    message = f'{key} is outside what a mark is drawn at.', parameterName = key, value = getattr(nozzle, key),
                    validRange = f'{low:g} to {high:g} [m]')
    if nozzle.blends not in ('on', 'off'):
        raise InvalidInputError(
            message = "blends is 'on' or 'off'.", parameterName = 'blends', value = nozzle.blends, validRange = 'on, off')
    if not 1.3 <= nozzle.blendStressFactor <= 4.0:
        raise InvalidInputError(
            message = 'blendStressFactor is the most a fillet may leave of its corner\'s stress concentration.',
            parameterName = 'blendStressFactor', value = nozzle.blendStressFactor, validRange = '1.3 to 4 [-]')
    if nozzle.blendRadius is not None and not 0.0005 <= nozzle.blendRadius <= 0.02:
        raise InvalidInputError(
            message = 'blendRadius is one radius for every fillet [m], or null to size each.',
            parameterName = 'blendRadius', value = nozzle.blendRadius, validRange = '0.0005 to 0.02 [m], or null')

    # Rings hold up a radiation-cooled extension whose alloy has its strength on record against temperature
    if nozzle.extensionRings not in ('on', 'off'):
        raise InvalidInputError(
            message = "extensionRings is 'on' or 'off'.", parameterName = 'extensionRings', value = nozzle.extensionRings,
            validRange = 'on, off')
    if nozzle.extensionRings == 'on':
        if nozzle.makeRadiativeExtension != 'on':
            raise InvalidInputError(
                message = 'Rings go round a radiation-cooled extension, which is off. Switch makeRadiativeExtension on.',
                parameterName = 'extensionRings', value = 'on', validRange = "'off' without makeRadiativeExtension")
        try:
            shellCurves(str(nozzle.extensionMaterial))
        except KeyError as missing:
            raise InvalidInputError(
                message = f'The extension\'s rings are sized from its material\'s strength against temperature. {missing.args[0]}',
                parameterName = 'extensionMaterial', value = nozzle.extensionMaterial,
                validRange = 'C103 or a wall alloy, with extensionRings') from missing
        count = nozzle.extensionRingCount
        if count is not None and not (count >= 1 and float(count).is_integer()):
            raise InvalidInputError(
                message = 'extensionRingCount is a whole number of rings, one or more, or null for the fewest that hold.',
                parameterName = 'extensionRingCount', value = count, validRange = '>= 1 [-], or null')
        nozzle.extensionRingCount = None if count is None else int(count)
        for key in ('extensionRingWidth', 'extensionRingHeight'):
            if getattr(nozzle, key) is not None and not getattr(nozzle, key) > 0.0:
                raise InvalidInputError(
                    message = f'{key} is a length [m] and must be positive, or null.',
                    parameterName = key, value = getattr(nozzle, key), validRange = '> 0 [m], or null')
        if not nozzle.extensionStartPressure >= 0.0:
            raise InvalidInputError(
                message = 'extensionStartPressure is what the engine starts and stops in, zero for vacuum.',
                parameterName = 'extensionStartPressure', value = nozzle.extensionStartPressure, validRange = '>= 0 [Pa]')
        if nozzle.extensionSideLoad is not None and not nozzle.extensionSideLoad >= 0.0:
            raise InvalidInputError(
                message = 'extensionSideLoad is a force [N], zero or more, or null for an estimate.',
                parameterName = 'extensionSideLoad', value = nozzle.extensionSideLoad, validRange = '>= 0 [N], or null')

    # A line leaves a volute's throat for one of the fittings NOVA holds dimensions of
    for side in ('inlet', 'outlet'):
        kind = getattr(nozzle, f'{side}LineFitting')
        if kind not in LINEFITTINGS:
            raise InvalidInputError(
                message = f"{side}LineFitting must be one of {', '.join(LINEFITTINGS)}.",
                parameterName = f'{side}LineFitting', value = kind, validRange = ', '.join(LINEFITTINGS))
        if kind == 'off':
            continue
        if getattr(nozzle, f'make{side.capitalize()}Volute') != 'on':
            raise InvalidInputError(
                message = f'The {side} line leaves the {side} volute, which is off. Switch make{side.capitalize()}Volute on.',
                parameterName = f'{side}LineFitting', value = kind, validRange = "'off' without the volute")
        if nozzle.voluteScrollType != 'ring':
            raise InvalidInputError(
                message = ('A line is drawn into the throat of a ring scroll, where the flow splits and runs both ways '
                           'round the axis. A cutwater scroll takes none.'),
                parameterName = 'voluteScrollType', value = nozzle.voluteScrollType, validRange = "'ring' with a line")
        if kind == 'stub' and getattr(nozzle, f'{side}LineSize') is not None:
            raise InvalidInputError(
                message = f'A stub is the plain end of the line and has no size. Leave {side}LineSize null.',
                parameterName = f'{side}LineSize', value = getattr(nozzle, f'{side}LineSize'), validRange = 'null')
        bore, lean = getattr(nozzle, f'{side}LineBore'), getattr(nozzle, f'{side}LineLean')
        for key, value, inside, allowed in (
                ('LineBore', bore, bore is None or bore > 0.0, '> 0 [m], or null'),
                ('LineLean', lean, lean is None or -90.0 <= lean <= 90.0, '-90 to 90 [deg], or null'),
                ('LineTurn', getattr(nozzle, f'{side}LineTurn'), 0.0 <= getattr(nozzle, f'{side}LineTurn') <= 180.0, '0 to 180 [deg]'),
                ('LineLength', getattr(nozzle, f'{side}LineLength'), getattr(nozzle, f'{side}LineLength') > 0.0, '> 0 [m]'),
                ('LineForce', getattr(nozzle, f'{side}LineForce'), getattr(nozzle, f'{side}LineForce') >= 0.0, '>= 0 [N]'),
                ('LineMoment', getattr(nozzle, f'{side}LineMoment'), getattr(nozzle, f'{side}LineMoment') >= 0.0, '>= 0 [N m]')):
            if not inside:
                raise InvalidInputError(message = f'{side}{key} is out of range.', parameterName = f'{side}{key}', value = value,
                                        validRange = allowed)
    if not 1.0 <= nozzle.lineBendRadius <= 3.0:
        raise InvalidInputError(
            message = ('lineBendRadius is a line\'s bend, its centerline radius in bores: from 1, below which the inner '
                       'side of the bend has next to no radius, to 3, where the bend loss stops being tabulated.'),
            parameterName = 'lineBendRadius', value = nozzle.lineBendRadius, validRange = '1 to 3 [-]')

    # Each volute names its own cross section, and either volute can be off, so the check runs
    # per volute rather than once.
    for flag, key in (('makeInletVolute', 'inletVoluteCrossSection'),
                      ('makeOutletVolute', 'outletVoluteCrossSection')):
        if getattr(nozzle, flag) != 'on':
            continue
        section = getattr(nozzle, key)
        if section not in VOLUTESECTIONS:
            parked = (' An egg cross section is kept in experimental/eggVolute.py.'
                      if section == 'egg' else '')
            raise InvalidInputError(
                message = f"{key} must be one of {', '.join(VOLUTESECTIONS)}.{parked}",
                parameterName = key,
                value = section,
                validRange = ', '.join(VOLUTESECTIONS))

    # Which diverging section family was asked for. Resolved here, once, so a spelling that names
    # nothing is rejected while the configuration is still being read rather than reaching the
    # dispatch. The value on the Nozzle is left exactly as it was written: it is a public
    # attribute the regression harness compares as a string, and rewriting it to a canonical form
    # would move a baseline without moving a number.
    divergingSectionFamily(nozzle.divergingSectionType)

    # -- The throat the characteristics are launched from -- #
    #
    # Both arcs were reachable only by editing the class. They are Rao's values by default, and
    # SP-8120 has something to say about each: the entrant ratio must stay above 0.6, and about
    # 1.0 is the best compromise between nozzle efficiency and the throat area exposed near Mach
    # 1, with 1.5 merely the commonly used figure. The exit arc of 0.382 is Rao's own and is the
    # value the thrust-optimized parabola construction assumes, so moving it moves what a
    # published bell would be compared against.
    inletCurvature = inputsPath.get('throatInletCurvature', None)
    if inletCurvature not in (None, [], '') and not np.isnan(np.float64(inletCurvature)):
        nozzle.throatInletCurvatureNonDimensional = float(inletCurvature)
    outletCurvature = inputsPath.get('throatOutletCurvature', None)
    if outletCurvature not in (None, [], '') and not np.isnan(np.float64(outletCurvature)):
        nozzle.throatOutletCurvatureNonDimensional = float(outletCurvature)

    if nozzle.throatInletCurvatureNonDimensional <= 0.6:
        raise InvalidInputError(
            message = 'SP-8120 requires the throat entrant radius ratio to stay above 0.6, and '
                      'recommends about 1.0. Below that the wall turns the flow faster than the '
                      'transonic solution the starting line is drawn from can describe.',
            parameterName = 'throatInletCurvature',
            value = nozzle.throatInletCurvatureNonDimensional,
            validRange = 'greater than 0.6, about 1.0 preferred, 1.5 conventional')
    if nozzle.throatOutletCurvatureNonDimensional <= 0.0:
        raise InvalidInputError(
            message = 'The throat exit arc radius has to be positive.',
            parameterName = 'throatOutletCurvature',
            value = nozzle.throatOutletCurvatureNonDimensional, validRange = 'greater than 0')

    # Which transonic solution the starting line carries. 'sauer' is what NOVA has always used and
    # stays the default, so a configuration that does not mention this cannot move.
    transonicModel = inputsPath.get('transonicModel')
    nozzle.transonicModel = transonicModel if isinstance(transonicModel, str) and transonicModel else 'sauer'
    if nozzle.transonicModel not in transonicModels:
        raise InvalidInputError(
            message = 'No transonic model by that name. Sauer is the first term of the series '
                      'the others carry further; the second-order term is 29 percent as large '
                      'as the first at the conventional throat curvature of 1.5 and 43 percent '
                      'at the 1.0 SP-8120 prefers, so this choice is worth making deliberately.',
            parameterName = 'transonicModel', value = nozzle.transonicModel,
            validRange = ' or '.join(repr(name) for name in transonicModels))

    # Where the converging near-wall state comes from. The default, 'transonic', carries the
    # starting line's own solution over the entrant arc, so the wall goes sonic ahead of the throat
    # as a real one does; against OpenFOAM's converging wall pressure it is twice as close as the
    # one-dimensional state, which puts the sonic point at the geometric throat.
    nearWallStateModel = inputsPath.get('nearWallStateModel')
    nozzle.nearWallStateModel = (nearWallStateModel if isinstance(nearWallStateModel, str) and nearWallStateModel
                                 else 'transonic')
    if nozzle.nearWallStateModel not in nearWallStateModels:
        raise InvalidInputError(
            message = 'No near-wall state model by that name. The one-dimensional state puts the '
                      'sonic point at the geometric throat on every streamline; the transonic '
                      'one moves it ahead of the throat on the wall, about a fifth of a throat '
                      'radius at the conventional curvature.',
            parameterName = 'nearWallStateModel', value = nozzle.nearWallStateModel,
            validRange = ' or '.join(repr(name) for name in nearWallStateModels))

    # A sharp throat under a series written in inverse powers of the curvature is where that
    # series stops behaving, so say so rather than returning its answer.
    if (nozzle.throatInletCurvatureNonDimensional < 1.5
            and nozzle.transonicModel == 'secondOrder'):
        # Printed rather than warned, because NOVA reports its run-time notices by printing them
        # and a notice about a model choice belongs with the rest of the run's output.
        print(f'Note: a throat curvature of {nozzle.throatInletCurvatureNonDimensional} with the '
              f"'secondOrder' transonic model. Kliegel and Quan report that form as favorable "
              f"only above about 1.5; 'smallRadius' is the one that behaves below it.")

    # A pinned wall for the thrust-optimized contour, which otherwise searches for one.
    #
    # Four numbers: the inflection and exit wall angles in DEGREES, then the two control-point
    # tensions. Absent, the family searches exactly as before, so nothing that does not mention
    # this key can move. Present, the search is skipped and that wall is solved, which is what
    # makes a searched contour reachable from a regression case: a gate that re-ran a twenty
    # minute optimization on every invocation would not be run, and a gate that is not run is
    # not a gate.
    # A JSON null reaches here as NaN, because the dict branch above rewrites every None that
    # way. Unset has to mean the same thing whether the key is absent, null, or an empty list,
    # so the scalar NaN is caught alongside them rather than being handed to the loop below.
    designVariables = inputsPath.get('divergingSectionDesignVariables', None)

    if designVariables is None or isinstance(designVariables, str):
        unset = not designVariables
    elif isinstance(designVariables, float) and np.isnan(designVariables):
        unset = True
    else:
        unset = len(designVariables) == 0

    if unset:
        nozzle.divergingSectionDesignVariables = None
    else:
        values = [float(value) for value in designVariables]
        if len(values) != 4:
            raise InvalidInputError(
                message = 'A thrust-optimized contour is fixed by four numbers: the inflection '
                          'and exit wall angles in degrees, then the inflection and exit '
                          'tensions.',
                parameterName = 'divergingSectionDesignVariables',
                value = designVariables, validRange = 'exactly four numbers')

        vector = (np.radians(values[0]), np.radians(values[1]), values[2], values[3])
        names = ('inflection angle', 'exit angle', 'inflection tension', 'exit tension')
        for value, name, (lower, upper) in zip(vector, names, designVariableBounds):
            if not lower <= value <= upper:
                shown = np.degrees(value) if 'angle' in name else value
                limits = ((np.degrees(lower), np.degrees(upper)) if 'angle' in name
                          else (lower, upper))
                raise InvalidInputError(
                    message = f'The {name} is outside the range the search itself is bounded to, '
                              f'so a wall pinned here could not have been found by searching.',
                    parameterName = 'divergingSectionDesignVariables', value = shown,
                    validRange = f'{limits[0]:.4g} to {limits[1]:.4g}')

        # A wall whose tangent angle is not monotone has a wave in it, and the characteristics
        # solve turns a wave into a compression fan that is an artefact of the drawing.
        if not isMonotoneWall(vector):
            raise InvalidInputError(
                message = 'Those four numbers draw a wall whose tangent angle is not monotone '
                          'from the inflection to the exit. The search refuses such a wall '
                          'without solving it, and a pinned one is refused here for the same '
                          'reason.',
                parameterName = 'divergingSectionDesignVariables', value = designVariables,
                validRange = 'a control polygon that turns one way only')

        nozzle.divergingSectionDesignVariables = vector

    # Characteristics launched from the throat arc. Everything the contour delivers converges
    # with this; see docs/NozzleContourValidation.md for how much is left at the default.
    requested = getattr(nozzle, 'numCharacteristicsRequested', None)
    nozzle.numCharacteristicsRequested = 50 if requested in (None, [], '') else int(requested)
    nozzle.chamberRGasConstant          = 8314 / nozzle.ceaOutput.ceaResults['combustionChamberMolecularWeight']
    nozzle.throatGamma                  = nozzle.ceaOutput.ceaResults['throatGamma']

    # -- The one gamma the constant-gamma solve runs in -- #
    #
    # A real exhaust recombines as it expands and its isentropic exponent climbs the whole way,
    # so there is no single right answer and the solve has to pick one. Both candidates are
    # recorded whichever is chosen, because the difference between them is the size of the
    # approximation and a reader should be able to see it without rerunning anything.
    nozzle.combustionChamberGamma       = nozzle.ceaOutput.ceaResults['combustionChamberGamma']
    nozzle.effectiveGamma               = effectiveGamma(
        nozzle.chamberPressure / nozzle.targetExitPressure, nozzle.expansionRatio)
    if nozzle.gammaModel == 'chamber':
        nozzle.chamberGamma             = nozzle.combustionChamberGamma
    elif nozzle.gammaModel == 'effective':
        nozzle.chamberGamma             = nozzle.effectiveGamma
    else:
        raise InvalidInputError(
            message = 'No gamma model by that name. The chamber value is what the solve used '
                      'before the effective one existed and is kept so those results stay '
                      'reachable; it is the hottest and most dissociated gas in the engine and '
                      'the least like the gas doing the expanding.',
            parameterName = 'gammaModel',
            value = nozzle.gammaModel,
            validRange = "'effective' or 'chamber'")
    nozzle.chamberStagnationTemperature = nozzle.ceaOutput.ceaResults['combustionChamberTemperature']
    nozzle.maxAdiabaticVelocity         = np.sqrt(nozzle.chamberGamma * nozzle.chamberRGasConstant) * \
                                        np.sqrt(2 * nozzle.chamberStagnationTemperature / (nozzle.chamberGamma - 1))
    nozzle.exitMachNumber               = nozzle.ceaOutput.ceaResults['exitMach']
    nozzle.idealMachNumber              = np.sqrt(2/(nozzle.chamberGamma - 1) * ((nozzle.chamberPressure / nozzle.targetExitPressure)** \
                                                                                ((nozzle.chamberGamma - 1) / nozzle.chamberGamma) - 1))
