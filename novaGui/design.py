# -- NOVA GUI Design Aids -- #

'''

The Design form's pieces beyond the schema: the cross-field checks, the wall alloy's sampled
properties, the radiative extension material's store entry and the inlet temperature a chosen
propellant starts at.

The browser reaches them through `checks`, `wallSample`, `extensionEntry` and `propellantEntry`. One check is left
to the form itself, that a required selector option has a value, because it reads the selector
rows themselves; the browser's selector row blocks the run on it.

The checks are warnings: a run with problems asks before it starts. A row is flagged when a problem
names its label in quotes, and each flagged row carries the problems that name it, which the browser
writes under the row.

The wall alloy's properties come from `NOVA.materials.sampleWallMaterial`, which falls back to
GRCop-42 for a name it does not carry and says so in the result.

Author: Sean Bowman
Date:   11/17/2026

'''

# Standard library imports
import re
import warnings

# Local imports
from . import backend
from . import configSchema

def _words(name: str) -> str:

    '''

    A material store key as words: oxidisingCoated reads oxidising coated, r512eCoatedOxidised
    reads R512E coated oxidised.

    '''

    spaced = re.sub(r'(?<=[a-z0-9])(?=[A-Z])', ' ', name).lower()

    return re.sub(r'\br(\d+)e\b', lambda match: f'R{match.group(1)}E', spaced)

def extensionLimits(material: str) -> dict:

    '''The material's temperature limits [degC] by atmosphere, empty if the store has no entry.'''

    try:
        return dict(backend.materialsModule().materialProfile(material)['maxUseTemperatureC'])
    except KeyError:
        return {}

def extensionProperties(material: str) -> dict:

    '''

    What the store carries for an extension material, as the fields it fills: (value, the
    condition the value is for) per config key. A property the store does not carry is absent.

    '''

    materials = backend.materialsModule()
    found = {}
    try:
        condition, value = next(iter(materials.materialProperty(material, 'thermalConductivity').items()))
        found['extensionThermalConductivity'] = (value, condition)
    except KeyError:
        pass
    try:
        condition, value = next(iter(materials.surfaceEmissivity(material).items()))
        found['extensionInnerEmissivity'] = (value, condition)
        found['extensionOuterEmissivity'] = (value, condition)
    except KeyError:
        pass

    return found

def extensionStoreText(material: str) -> str:

    '''The note under the material: its limits and what the store fills, or what it does not.'''

    limits = extensionLimits(material)
    if not limits:
        return f'{material} is not in the material store, so no limit or property is known for it.'

    parts = ['Limit ' + ', '.join(f'{value:.0f} °C {_words(name)}' for name, value in limits.items())]
    properties = extensionProperties(material)
    if 'extensionInnerEmissivity' in properties:
        value, condition = properties['extensionInnerEmissivity']
        parts.append(f'emissivity {value:g} ({_words(condition)})')
    if 'extensionThermalConductivity' in properties:
        value, condition = properties['extensionThermalConductivity']
        parts.append(f'conductivity {value:g} W/m-K ({_words(condition)})')
    missing = [name for key, name in (('extensionInnerEmissivity', 'emissivity'),
                                      ('extensionThermalConductivity', 'conductivity'))
               if key not in properties]
    text = '; '.join(parts) + '.'
    if missing:
        text += f' The store carries no {" or ".join(missing)} for it, so the fields below keep their values.'

    return text

def crossFieldProblems(config: dict) -> list:

    '''

    The problems in a config that only show across fields: a non-positive L*, an extension
    material with no limit in its service atmosphere, cooling channels missing a wall or coolant
    value, a helix with no angle, volutes without channels.

    Parameters:
    -----------
    config : dict
        The form's config, in backend values.

    Returns:
    --------
    list : one sentence per problem, quoting the label of each row it names; empty when the
        config is consistent

    '''

    problems = []

    def isSet(key) -> bool:
        return config.get(key) not in (None, '')

    if isSet('Lstar') and float(config['Lstar']) <= 0:
        problems.append("'Characteristic length L*' must be positive.")

    # The margin report reads the material's limit in the service atmosphere, and a material
    # defines limits only for the atmospheres a source covers
    if config.get('makeRadiativeExtension') in (True, 'on') and isSet('extensionMaterial'):
        limits = extensionLimits(config['extensionMaterial'])
        atmosphere = config.get('extensionAtmosphere')
        if limits and atmosphere not in limits:
            problems.append(f"'Service atmosphere' has no limit for {config['extensionMaterial']}, which "
                            f"has one for {', '.join(_words(name) for name in limits)}.")

    if config.get('makeCoolingChannels') in (True, 'on'):
        needed = ['hotWallThickness', 'shellThickness', 'coolantInitialTemperature', 'coolantInitialPressure']
        missing = [k for k in needed if not isSet(k)]
        if missing:
            labels = {spec.key: spec.label for spec in configSchema.allFields()}
            problems.append('Cooling channels need ' + ', '.join(f"'{labels.get(key, key)}'" for key in missing) + '.')
        # A helix has no default angle; the backend rejects the run without one
        if config.get('channelType') == 'helical' and not isSet('channelHelixAngle'):
            problems.append("Helical channels need a 'Channel helix angle'.")

    # The extension circuit's section takes the chamber jacket's settings where it leaves its own
    # blank, a helix angle among them, and its two passes alternate circles
    if config.get('extensionCircuit') in (True, 'on'):
        section = config.get('extensionChannelType')
        if section == 'helical' and not isSet('extensionChannelHelixAngle') and not isSet('channelHelixAngle'):
            problems.append("Helical circuit channels need a 'Circuit helix angle'.")
        if section not in (None, '', 'circle') and str(config.get('extensionCircuitPasses')) == '2':
            problems.append("The passes of a two-pass extension circuit alternate circular channels: "
                            "set 'Circuit channel type' to circular.")

    if config.get('makeInletVolute') in (True, 'on') or config.get('makeOutletVolute') in (True, 'on'):
        if config.get('makeCoolingChannels') not in (True, 'on'):
            problems.append("Volutes need 'Generate cooling channels' on.")

    # A one-and-a-half-pass jacket's inlet volute is its manifold, drawn circular on the sloped
    # shell; a two-pass jacket takes none
    if config.get('makeInletVolute') in (True, 'on') and config.get('makeCoolingChannels') in (True, 'on'):
        if config.get('coolantCircuit') == 'twoPass':
            problems.append("A two-pass jacket takes no inlet volute: switch 'Generate inlet volute' off.")
        if config.get('coolantCircuit') == 'oneAndHalfPass' and config.get('inletVoluteCrossSection') == 'squarc':
            problems.append("A one-and-a-half-pass jacket's inlet manifold is drawn circular: set "
                            "'Inlet cross section' to Circle.")

    # Both of the fused part's kernels are an optional install, and the run would refuse at its start
    if config.get('fusedPart') in (True, 'on') and config.get('makeCoolingChannels') in (True, 'on'):
        from NOVA.fusedPart import kernelsInstalled

        if not kernelsInstalled():
            problems.append("'Fused part' needs OpenCASCADE and manifold3d, NOVA's cad extra: "
                            'pip install nova-nozzle[cad].')

    # A line and the fused part are both drawn for a scroll that closes into a ring
    volutes = [side for side in ('inlet', 'outlet') if config.get(f'make{side.capitalize()}Volute') in (True, 'on')]
    if volutes and config.get('voluteScrollType') == 'cutwater' and config.get('makeCoolingChannels') in (True, 'on'):
        if config.get('fusedPart') in (True, 'on'):
            problems.append("'Fused part' takes ring scrolls only: set 'Scroll type' to Ring.")
        if any(config.get(f'{side}LineFitting') not in (None, 'off') for side in volutes):
            problems.append("A feed or drain line takes a ring scroll only: set 'Scroll type' to Ring.")

    return problems

def _chosenLabel(selector: configSchema.Selector, config: dict) -> str:

    '''

    The option a selector row shows for a config, by the selector row's own rule: the
    first option whose constants the config matches and whose value it sets, then the first whose
    constants it matches, then the row's blank option.

    '''

    def matches(option) -> bool:
        return all(config.get(key) == value for key, value in option.sets.items())

    options = selector.options
    chosen = next((option for option in options
                   if matches(option) and (option.key is None or config.get(option.key) is not None)), None)
    if chosen is None:
        chosen = next((option for option in options if option.sets and matches(option)), None)
    if chosen is None:
        chosen = next((option for option in options if option.label == selector.blank), options[0])

    return chosen.label

def checks(config: dict) -> dict:

    '''

    The cross-field problems of a config, and the rows they name.

    Parameters:
    -----------
    config : dict
        The form's config, in backend values.

    Returns:
    --------
    dict : {'problems': [str], 'flagged': [row ids], 'notes': {row id: [the problems naming it]}};
        ids as novaGui.schemaJson gives them

    '''

    merged = {**configSchema.defaultConfig(), **config}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            problems = crossFieldProblems(merged)
    except Exception as exc:                               # noqa: BLE001 -- report rather than fail the form
        problems = [f'The form checks did not run: {type(exc).__name__}: {exc}']

    # A row is flagged when a problem quotes its label, and carries the problems that do
    notes = {}
    for group in configSchema.groups:
        for item in group.fields:
            if isinstance(item, configSchema.Selector):
                rowId, quoted = 'selector:' + item.name, f"'{_chosenLabel(item, merged).lower()}'"
            elif not item.hidden:
                rowId, quoted = item.key, f"'{item.label.lower()}'"
            else:
                continue
            naming = [problem for problem in problems if quoted in problem.lower()]
            if naming:
                notes[rowId] = naming

    return {'problems': problems, 'flagged': list(notes), 'notes': notes}

def wallSample(name: str, temperatureK: float) -> dict:

    '''

    A wall alloy's properties at one temperature, for the panel under the material row.

    Parameters:
    -----------
    name : str
        The material as the config names it.
    temperatureK : float
        The temperature to sample at [K]. The store clamps it to each property's range.

    Returns:
    --------
    dict : material, temperatureK [K], thermalConductivity [W/m-K], density [kg/m^3],
           elasticModulus [Pa], yieldStrength [Pa], cte [1/K], elongation [%], source, fallback,
           and measured: {property: bool}, False where the value is the room-temperature one

    '''

    with warnings.catch_warnings():
        # An unknown name falls back to GRCop-42 with a warning; the result's 'fallback' says so
        warnings.simplefilter('ignore')
        sample = backend.materialsModule().sampleWallMaterial(name or 'GRCop-42', float(temperatureK))

    keys = ('material', 'temperatureK', 'thermalConductivity', 'density', 'elasticModulus', 'yieldStrength',
            'cte', 'elongation', 'source', 'fallback')
    result = {key: sample[key] for key in keys}
    result['fallback'] = bool(result['fallback'])
    result['measured'] = {key: bool(value) for key, value in dict(sample.get('measured') or {}).items()}

    return result

def propellantEntry(kind: str, name: str) -> dict:

    '''

    The inlet temperature choosing a propellant sets: the temperature its CEA card holds it at.

    A temperature away from the card's moves the card's enthalpy where the propellant has an
    equation of state and warns where it has none, so a newly chosen propellant starts at the
    card's own temperature: CEA's standard result, with no warning.

    Parameters:
    -----------
    kind : str
        'fuel' or 'oxidizer'.
    name : str
        The propellant as the config names it.

    Returns:
    --------
    dict : {'fill': {config key: value}}; the fill is empty for a name CEA does not take

    '''

    temperature = backend.ceaModule().cardTemperature(name, kind)
    key = 'fuelInitialTemperature' if kind == 'fuel' else 'oxidizerInitialTemperature'

    return {'fill': {} if temperature is None else {key: temperature}}

def extensionEntry(name: str) -> dict:

    '''

    What the material store holds for a radiative extension material.

    Parameters:
    -----------
    name : str
        The extension material as the config names it.

    Returns:
    --------
    dict : {'note': str, 'fill': {config key: value}}; the note is the text under the material, and fill holds the shell properties choosing the material sets

    '''

    fill = {key: float(value) for key, (value, _) in extensionProperties(name).items()}

    return {'note': extensionStoreText(name), 'fill': fill}
