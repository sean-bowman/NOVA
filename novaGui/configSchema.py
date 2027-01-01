
# -- NOVA Configuration Schema -- #

'''

Field metadata for the config tab, ordered and grouped to mirror
src/NOVA/assets/NOVANozzle.json. Every key that configuration carries appears
here exactly once so the dictionary the GUI hands to Nozzle.setInputs() is
always complete.

Each field is a Field record:

    key        config-dictionary key, verbatim
    label      human label shown in the form
    kind       'bool' | 'int' | 'float' | 'text' | 'choice' | 'floatText' | 'floatList'
               ('floatText' parses as a float when it can, else stays a string;
               'floatList' is one number, or comma-separated numbers held as a list,
               every one in the unit the row shows)
    choices    for 'choice': a list of (displayLabel, backendValue) pairs. A bare
               string is shorthand for a pair with the same label and value. The
               form shows the labels; get() returns the backend value.
    editable   for 'choice': True lets the user type a value outside the list
    default    backend value pre-filled on a fresh form (None renders blank). The
               shipped NOVANozzle.json overrides it at import, so a fresh form is
               the shipped nozzle; the value written here is the fallback for a
               key that file leaves out.
    unit       short unit string appended to the label, or ''
    help       one-line tooltip
    showWhen   predicate over the current config dict; the row is hidden when it
               returns False
    synthetic  True for a form-only helper that does not map to a config key; the
               config tab drops it on the way out. No field is one at present.
    advanced   True puts the field in its group's Advanced settings fold, which
               opens on demand. Every advanced field defaults to the shipped
               nozzle's value, so a design can be made from the main fields alone.
    fold       the name of another fold inside the group the field sits in, such
               as one volute's settings; None for the group's own rows
    hidden     True keeps the key in every config the form writes, at its loaded
               or default value, without a row: a program flag the GUI sets itself

A Selector is one form row standing for several keys that are alternatives to one
another: thrust or engine mass flow, an area ratio or an exit pressure. Its first
column picks an Option, the second takes that option's value and the third its
unit. Choosing an option writes the value to the option's key, any constants the
option fixes (a truncation mode), and None to every other key the row holds, so
two alternatives cannot both be set. The Fields a Selector holds are its members;
they carry the keys, kinds, help and defaults as any other field does.

Groups carry `collapsed`, `showWhen` (hide the whole section) and `expandWhen`
(auto-open the section when the predicate first becomes true).

Author: Sean Bowman
Date:   08/28/2026

'''

import json
import os
from dataclasses import dataclass, field

# The configuration NOVA ships and `Nozzle().generateNozzle()` builds when given no path
shippedConfigPath = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                 'src', 'NOVA', 'assets', 'NOVANozzle.json')

# The solver's table of line fittings, beside the shipped configuration (NOVA.feedLines)
lineFittingsPath = os.path.join(os.path.dirname(shippedConfigPath), 'lineFittings.json')
flangeJointsPath = os.path.join(os.path.dirname(shippedConfigPath), 'flangeJoints.json')

@dataclass
class Field:

    '''

    One editable configuration parameter.

    '''

    key: str
    label: str
    kind: str
    choices: list = field(default_factory = list)
    default: object = None
    unit: str = ''
    help: str = ''
    editable: bool = False
    showWhen: object = None
    synthetic: bool = False
    advanced: bool = False
    fold: str = None
    hidden: bool = False
    dimension: object = None      # set in __post_init__ from `unit`; drives the unit dropdown
    # For a choice, what each option is for: a dict keyed by the option's backend value, each a
    # dict of 'name', 'circuit', 'viable' and 'heritage' text, shown for the option selected
    optionHelp: dict = field(default_factory = dict)

    def __post_init__(self):

        normalized = []
        for entry in self.choices:
            if isinstance(entry, (tuple, list)):
                normalized.append((str(entry[0]), entry[1]))
            else:
                normalized.append((str(entry), entry))
        self.choices = normalized

        if self.kind in ('float', 'int', 'floatText', 'floatList') and self.unit:
            from .units import dimensionForUnit
            self.dimension = dimensionForUnit(self.unit)

    def valueToLabel(self, value) -> str:

        '''

        Display label for a backend value. An unrecognized value is shown
        verbatim so a loaded config with an off-list value still renders.

        '''

        for label, candidateValue in self.choices:
            if candidateValue == value:
                return label
        return '' if value is None else str(value)

@dataclass
class Option:

    '''

    One choice in a Selector row.

    '''

    label: str                    # what the first column shows
    key: str = None               # config key the entered value is written to; None takes no value
    unit: str = None              # unit of the entered value; None takes the member field's own
    sets: dict = field(default_factory = dict)    # config keys the choice fixes, such as a mode

@dataclass
class Selector:

    '''

    One form row for several alternative config keys: an option dropdown, a value and its unit.

    '''

    name: str                     # what messages call the row
    members: list                 # the Fields the row holds
    options: list                 # Option records, in dropdown order
    help: str = ''
    blank: str = ''               # option shown when a config sets none of the row's values
    required: bool = True         # False lets the chosen option's value stay blank
    advanced: bool = False
    fold: str = None
    showWhen: object = None

    def member(self, key: str) -> Field:

        '''

        The member Field for a config key.

        '''

        for spec in self.members:
            if spec.key == key:
                return spec
        raise KeyError(key)

    def unitFor(self, option: Option) -> str:

        '''

        The unit an option's value is entered in: its own, else its member field's, else none.

        '''

        if option.unit is not None:
            return option.unit
        return self.member(option.key).unit if option.key else ''

    def keys(self) -> list:

        '''

        Every config key the row writes, in member order.

        '''

        return [spec.key for spec in self.members]

advancedFold = 'Advanced settings'

def foldOf(item) -> str:

    '''

    The fold a Field or Selector sits in: its own, the Advanced settings fold, or None for the
    group's own rows.

    '''

    return item.fold or (advancedFold if item.advanced else None)

@dataclass
class Group:

    '''

    A titled, collapsible block of fields in the config tab. `fields` holds Field and Selector
    records in form order; advanced ones go to the group's Advanced settings fold.

    '''

    title: str
    fields: list
    collapsed: bool = False
    note: str = ''
    showWhen: object = None
    expandWhen: object = None

# -- Program option flags forced on for every GUI run -- #

# Every GUI run writes every figure and data file into a staging folder, and an
# export copies the ones chosen to the output folder, so the runner sets these
# and the form has no row for them.
forcedFlags = ('export', 'plotsEnabled')

# -- What each coolant circuit is for -- #

# Architecture A to D: the path the coolant takes, where the circuit is the usual choice, and the
# engines that flew it. The GUI shows the selected option's entry under the circuit choice and in
# its help; docs/regenCoolingArchitectures.md carries the same table with its sources.
coolantCircuitHelp = {
    'singlePass': {
        'name': 'A. Single pass',
        'circuit': 'In at the aft end of the jacket, up every channel to the injector, counterflow '
                   'to the gas. Carried to the exit, the inlet manifold sits at the exit.',
        'viable': 'Small chambers, and any engine whose aft manifold mass and envelope are '
                  'acceptable. The coldest coolant meets the bell and reaches the throat warmed.',
        'heritage': 'SSME nozzle tubes, inlet at the exit; NERVA.'},
    'oneAndHalfPass': {
        'name': 'B. One and a half pass',
        'circuit': 'In at a manifold partway down the bell, down one family of alternating channels '
                   'to the aft end, where each turns into the up channel beside it through a return '
                   'bend, then up the other family to the injector. Forward of the manifold every '
                   'channel runs up.',
        'viable': 'Hydrogen, which wants warming before it reaches the throat; upper stages with '
                  'long bells, where the manifold sits where the bell is narrow.',
        'heritage': 'J-2: 180 tubes down from the manifold, 360 up. RL10.'},
    'twoPass': {
        'name': 'C. Two pass',
        'circuit': 'In at the injector end, down one family of alternating channels to the aft end, '
                   'where each turns into the up channel beside it through a return bend, and back '
                   'up the other.',
        'viable': 'Large tube-wall boosters with dense coolant. Both manifolds sit forward of the '
                  'gimbal, which keeps the moving mass and the natural frequency in hand. It costs '
                  'throat room: both families pass the throat.',
        'heritage': 'F-1: alternating down and up tubes carrying 70 percent of the fuel.'},
}

extensionOutletHelp = {
    'return': {
        'name': 'Returned to the feed',
        'circuit': 'The extension circuit\'s coolant goes back to the cycle with the chamber jacket\'s.',
        'viable': 'Where the coolant is too valuable to dump: staged combustion and expander '
                  'cycles. It is held with the chamber jacket to the chamber\'s flow of the propellant.',
        'heritage': 'SSME nozzle circuit, in parallel with the main chamber circuit.'},
    'film': {
        'name': 'Dumped as a film',
        'circuit': 'The coolant leaves the circuit through a slot at its outlet and films the shell '
                   'beyond. Slot it with an extensionCircuitOutlet entry in the film slots.',
        'viable': 'Gas generator engines with a long extension: the dumped coolant cools the rest of '
                  'the bell before it leaves.',
        'heritage': 'Vulcain 2: upper nozzle hydrogen dumped over the lower nozzle with the turbine '
                    'exhaust.'},
    'overboard': {
        'name': 'Dumped overboard',
        'circuit': 'The coolant leaves the engine at the circuit\'s outlet with no thrust counted.',
        'viable': 'The simplest plumbing, and the costliest in specific impulse.',
        'heritage': 'Development hardware and heat sink tests.'},
}

def optionHelpText(entry: dict) -> str:

    '''One option's help as text: its name, the circuit, where it fits and what flew it.'''

    return (f"{entry['name']}. {entry['circuit']}\n\nViable: {entry['viable']}\n\n"
            f"Heritage: {entry['heritage']}")

# -- Dependency predicates -- #

def _coolingOn(config: dict) -> bool:
    return config.get('makeCoolingChannels') in (True, 'on')

def _fusedPartOn(config: dict) -> bool:
    return _coolingOn(config) and config.get('fusedPart') in (True, 'on')

def _markOn(config: dict) -> bool:
    return _coolingOn(config) and config.get('partMark') in (True, 'raised', 'sunk')

def _datumsOn(config: dict) -> bool:
    return _fusedPartOn(config) and config.get('printDatums') in (True, 'on')

def _rectangularChannels(config: dict) -> bool:
    return _coolingOn(config) and config.get('channelType') == 'rectangular'

def _helicalChannels(config: dict) -> bool:
    return _coolingOn(config) and config.get('channelType') == 'helical'

def _rectangularOrHelicalChannels(config: dict) -> bool:
    return _rectangularChannels(config) or _helicalChannels(config)

def _manualChannelSizing(config: dict) -> bool:
    return _coolingOn(config) and config.get('channelSizingMode') == 'manual'

def _ribsSized(config: dict) -> bool:
    return _coolingOn(config) and config.get('ribSizing') == 'sized'

def _shellProfile(config: dict) -> bool:
    return _coolingOn(config) and config.get('shellSizing') == 'profile'

def _shellSized(config: dict) -> bool:
    return _coolingOn(config) and config.get('shellSizing') == 'sized'

def _secondAlloy(config: dict) -> bool:
    return _coolingOn(config) and bool(config.get('shellMaterial'))

def _anyVolute(config: dict) -> bool:
    return (config.get('makeInletVolute') in (True, 'on')
            or config.get('makeOutletVolute') in (True, 'on'))

def _inletVoluteOn(config: dict) -> bool:
    return config.get('makeInletVolute') in (True, 'on')

def _inletManifoldOn(config: dict) -> bool:
    return _inletVoluteOn(config) and _oneAndHalfPass(config)

def _inletFlareOn(config: dict) -> bool:
    return _inletVoluteOn(config) and not _multiPass(config)

def _outletVoluteOn(config: dict) -> bool:
    return config.get('makeOutletVolute') in (True, 'on')

def _inletLineOn(config: dict) -> bool:
    return _inletVoluteOn(config) and config.get('inletLineFitting') not in (None, 'off')

def _outletLineOn(config: dict) -> bool:
    return _outletVoluteOn(config) and config.get('outletLineFitting') not in (None, 'off')

def _inletSizedLineOn(config: dict) -> bool:
    return _inletLineOn(config) and config.get('inletLineFitting') != 'stub'

def _outletSizedLineOn(config: dict) -> bool:
    return _outletLineOn(config) and config.get('outletLineFitting') != 'stub'

def _anyRoof(config: dict) -> bool:
    return ((_inletVoluteOn(config) and config.get('inletVolutePrintability') == 'roof')
            or (_outletVoluteOn(config) and config.get('outletVolutePrintability') == 'roof'))

def _anyLine(config: dict) -> bool:
    return _inletLineOn(config) or _outletLineOn(config)

def _injectorFlangeOn(config: dict) -> bool:
    return _coolingOn(config) and config.get('injectorFlange') in (True, 'on')

def _extensionFlangeOn(config: dict) -> bool:
    return _coolingOn(config) and config.get('extensionFlange') in (True, 'on')

def _anyFlange(config: dict) -> bool:
    return _injectorFlangeOn(config) or _extensionFlangeOn(config)

def _extensionRingsOn(config: dict) -> bool:
    return _radiativeExtensionOn(config) and config.get('extensionRings') in (True, 'on')

def _portsOn(config: dict) -> bool:
    return _coolingOn(config) and config.get('instrumentPorts') not in (None, '', [], '[]')

def _hasJoints(config: dict) -> bool:
    return _anyVolute(config) or _anyFlange(config) or _extensionRingsOn(config) or _portsOn(config)

def _blendsOn(config: dict) -> bool:
    return _hasJoints(config) and config.get('blends') in (True, 'on')

def _blendsSized(config: dict) -> bool:
    return _blendsOn(config) and config.get('blendRadius') is None

def _factorsRead(config: dict) -> bool:
    return _anyLine(config) or _shellSized(config) or _anyFlange(config) or _extensionRingsOn(config) or _portsOn(config)

def _inletSupportOn(config: dict) -> bool:
    return _inletVoluteOn(config) and config.get('inletVolutePrintability') in ('thick', 'thin')

def _outletSupportOn(config: dict) -> bool:
    return _outletVoluteOn(config) and config.get('outletVolutePrintability') in ('thick', 'thin')

def _radiativeExtensionOn(config: dict) -> bool:
    return config.get('makeRadiativeExtension') in (True, 'on')

def _multiPass(config: dict) -> bool:
    return _coolingOn(config) and config.get('coolantCircuit') in ('oneAndHalfPass', 'twoPass')

def _oneAndHalfPass(config: dict) -> bool:
    return _coolingOn(config) and config.get('coolantCircuit') == 'oneAndHalfPass'

def _singlePassCooling(config: dict) -> bool:
    return _coolingOn(config) and not _multiPass(config)

def _channelSplitOn(config: dict) -> bool:
    return _singlePassCooling(config) and config.get('channelSplitAreaRatio') not in (None, '')

def _circuitOrSplit(config: dict) -> bool:
    return _multiPass(config) or _channelSplitOn(config)

def _extensionCircuitOn(config: dict) -> bool:
    return config.get('extensionCircuit') in (True, 'on')

def _extensionRectangular(config: dict) -> bool:
    return _extensionCircuitOn(config) and config.get('extensionChannelType') == 'rectangular'

def _extensionHelical(config: dict) -> bool:
    return _extensionCircuitOn(config) and config.get('extensionChannelType') == 'helical'

def _extensionRectangularOrHelical(config: dict) -> bool:
    return _extensionRectangular(config) or _extensionHelical(config)

def _gasGeneratorOn(config: dict) -> bool:
    return config.get('gasGeneratorMixtureRatio') not in (None, '')

def _extensionFilmOn(config: dict) -> bool:
    return config.get('extensionFilmSlots') not in (None, '', [], '[]')

def _filmCoolingOn(config: dict) -> bool:
    return config.get('filmCooling') in (True, 'on')

def _entrainmentModelOn(config: dict) -> bool:
    return _filmCoolingOn(config) \
           and config.get('filmCoolingModel') == 'sp8124Entrainment'

def _searchedContour(config: dict) -> bool:
    return config.get('divergingSectionType') in ('top', 'toc')

# -- Propellant choices -- #

# Canonical rocketcea keys, mapped from friendly labels. The field stays
# editable so any exact rocketcea card key or ceaInterface alias also works.
fuelChoices = [
    ('LH2', 'LH2'), ('CH4', 'CH4'), ('RP-1', 'RP_1'), ('Ethanol', 'C2H5OH'),
    ('Methanol', 'CH3OH'), ('HTPB', 'HTPB'), ('HDPE', 'HDPE'), ('GH2', 'GH2'),
    ('GCH4', 'GCH4'), ('MMH', 'MMH'), ('Hydrazine (N2H4)', 'N2H4'), ('UDMH', 'UDMH'),
    ('Aerozine 50', 'A50'), ('Ammonia (NH3)', 'NH3'), ('Propane', 'Propane'),
    ('Propylene', 'Propylene'), ('Jet-A', 'JetA'), ('JP-10', 'JP10'),
]
oxidizerChoices = [
    ('LOX', 'LOX'), ('GOX', 'GOX'), ('N2O', 'N2O'), ('N2O4 / NTO', 'N2O4'),
    ('MON-3', 'MON3'), ('MON-15', 'MON15'), ('MON-25', 'MON25'), ('H2O2 (HTP)', 'H2O2'),
    ('IRFNA', 'IRFNA'), ('HNO3', 'HNO3'), ('Air', 'AIR'), ('F2', 'F2'), ('ClF5', 'CLF5'),
]

# -- Wall alloy choices -- #

# Canonical names must match materials.availableWallMaterials(); the config info panel samples
# k(T), density and modulus from that module for the selected alloy. Copper alloys first.
materialChoices = [
    ('GRCop-42 (Cu-Cr-Nb)', 'GRCop-42'),
    ('CuCrZr (C18150)', 'CuCrZr'),
    ('OFHC copper (C10100)', 'OFHC Copper'),
    ('NARloy-Z (Cu-Ag-Zr)', 'NARloy-Z'),
    ('AlSi10Mg', 'AlSi10Mg'),
    ('Aluminium 6061-T6', 'Al 6061-T6'),
    ('Inconel 718', 'Inconel 718'),
    ('Inconel 625', 'Inconel 625'),
    ('316L stainless', '316L'),
    ('Ti-6Al-4V', 'Ti-6Al-4V'),
]

# What a jacket of a second alloy can be made of. The names must match
# materials.availableShellMaterials(), which tests hold.
shellMaterialChoices = [
    ('The liner\'s own', None),
    ('Inconel 625, deposited', 'Inconel 625 deposited'),
    ('Inconel 718, deposited and aged', 'Inconel 718 deposited'),
    ('Inconel 625, wrought', 'Inconel 625'),
    ('Inconel 718, wrought', 'Inconel 718'),
    ('316L stainless', '316L'),
]

# -- Radiative extension materials -- #

# The hot-structure entries of materials.availableMaterials(): the refractory metal, the ceramic
# matrix and carbon composites, and graphite. The store's polymers, ablatives and thermal barrier
# coating are not radiation-cooled shells. The names must match the store, which tests hold.
extensionMaterialChoices = [
    ('C103 (Nb-10Hf-1Ti)', 'C103'),
    ('Carbon-carbon (2D)', 'Carbon-Carbon (2D)'),
    ('C/SiC', 'C/SiC'),
    ('SiC/SiC', 'SiC/SiC'),
    ('ATJ graphite', 'ATJ Graphite'),
    ('None (no margin report)', None),
]

def _lineSizeChoices() -> list:

    '''

    Every size a line's fitting comes in, under the name of its kind, read from the solver's own
    table beside the shipped configuration.

    '''

    with open(lineFittingsPath, encoding = 'utf-8') as handle:
        table = json.load(handle)
    return [('Smallest that fits', None)] + [
        (f'{title} {row["size"]}', row['size'])
        for kind, title in (('grayloc', 'Grayloc'), ('flared', 'Flared'), ('flange', 'Flange')) for row in table[kind]['sizes']]

lineSizeChoices = _lineSizeChoices()

def _flangeChoices() -> tuple:

    '''

    The seal sections, bolt sizes and bolt grades an interface flange can take, read from the solver's own
    table beside the shipped configuration. The two seals share some sections, and one list holds both's.

    '''

    with open(flangeJointsPath, encoding = 'utf-8') as handle:
        table = json.load(handle)
    sections = {row['section'] for kind in ('cRing', 'oRing') for row in table[kind]['sections']}
    return ([('By bore', None), *((f'{name} in', name) for name in sorted(sections, key = float))],
            [('Least metal', None), *((name, name) for name in table['bolts']['pitch'])],
            [(name, name) for name, row in table['grades'].items() if isinstance(row, dict)])

sealSectionChoices, boltSizeChoices, boltGradeChoices = _flangeChoices()

groups = [

    Group('Contour Definition', [
        Field('divergingSectionType', 'Diverging section type', 'choice',
              choices = [('Truncated ideal contour (tic)', 'tic'),
                         ('Thrust-optimized parabola (top)', 'top'),
                         ('Thrust-optimized contour (toc)', 'toc'),
                         ('Conical (cone)', 'cone')], default = 'tic',
              help = 'tic and top are method-of-characteristics contours evaluated directly; toc '
                     'searches over them for the shortest length at the requested performance. '
                     'cone is a straight 15 degree half-angle cone.'),
        Field('chamberDiameter', 'Chamber diameter', 'float', default = 0.18, unit = 'm',
              help = 'Diameter of the chamber at the converging inlet. Sets the contraction ratio.'),
        Selector('Chamber length', [
            Field('Lstar', 'Characteristic length L*', 'float', default = 1.0, unit = 'm',
                  help = 'Chamber volume over throat area, injector face to throat. Sets the cylindrical '
                         'barrel length after the converging section volume is subtracted. The contour '
                         'is resampled at equal arc length, so a long barrel takes points from the '
                         'diverging section: raise the contour point count to compensate.'),
            Field('chamberLength', 'Chamber barrel length', 'float', default = None, unit = 'm',
                  help = 'Cylindrical barrel length, given directly instead of through L*. Zero or '
                         'blank builds no barrel.'),
            ], options = [
                Option('Characteristic length L*', key = 'Lstar'),
                Option('Chamber barrel length', key = 'chamberLength'),
            ], blank = 'Chamber barrel length', required = False,
            help = 'The cylindrical chamber barrel ahead of the converging section, sized through '
                   'the characteristic length L* or given as a length directly. Blank builds no barrel.'),
        Field('lengthFraction', 'Length fraction', 'floatText', advanced = True, default = 0.8,
              help = 'Truncated ideal contour length as a fraction of a 15 deg conical nozzle of '
                     'the same area ratio, which is how NASA SP-8120 defines percent bell. Any '
                     'text instead of a number, such as optimize, searches for the length fraction '
                     'that maximizes the thrust coefficient.'),
        Field('divergingSectionDesignVariables', 'Design vector', 'text', advanced = True,
              default = None, showWhen = _searchedContour,
              help = 'Pins a thrust-optimized wall instead of searching for one: four numbers, '
                     'the inflection and exit wall angles in degrees then the inflection and '
                     'exit tensions, separated by commas. Blank runs the search.'),
        Field('convergingSectionAngle', 'Converging wall angle at throat', 'float', advanced = True,
              default = 30.0, unit = 'deg',
              help = 'Wall angle of the converging section where it meets the throat.'),
        Field('throatInletCurvature', 'Throat inlet curvature', 'float', advanced = True,
              default = 1.5,
              help = 'Radius of curvature of the throat inlet arc, as a multiple of the throat '
                     'radius. NASA SP-8120 takes this above 0.6.'),
        Field('throatOutletCurvature', 'Throat outlet curvature', 'float', advanced = True,
              default = 0.382,
              help = 'Radius of curvature of the throat outlet arc, as a multiple of the throat '
                     'radius. The default is the Rao value.'),
        Field('numContourPoints', 'Contour points', 'int', advanced = True, default = 100,
              help = 'Number of points in the resampled wall contour.'),
        Field('numCharacteristics', 'Characteristics', 'int', advanced = True, default = 50,
              help = 'Characteristics launched from the throat arc, which sets the mesh resolution '
                     'of the whole solve. At the default the exit wall angle carries about 2 '
                     'percent of mesh error and the thrust coefficient about 1 percent.'),
        Field('transonicModel', 'Transonic model', 'choice', advanced = True,
              choices = [('Sauer', 'sauer'), ('Second order', 'secondOrder'),
                         ('Small radius', 'smallRadius')], default = 'sauer',
              help = 'Which starting line the characteristics net is launched from. Sauer is the '
                     'first-order transonic solution and is the default. The second-order and '
                     'small-radius lines are the ones to reach for at a sharp throat, where the '
                     'Sauer expansion is weakest.'),
        Field('nearWallStateModel', 'Near-wall state', 'choice', advanced = True,
              choices = [('Transonic', 'transonic'), ('One-dimensional', 'oneDimensional')],
              default = 'transonic',
              help = 'Where the converging wall state comes from. Transonic carries the starting '
                     'line\'s own solution over the entrant arc, so the wall goes sonic ahead of the '
                     'throat and the state joins the characteristics net without a jump. '
                     'One-dimensional puts the sonic point at the geometric throat.'),
        Field('gammaModel', 'Ratio of specific heats', 'choice', advanced = True,
              choices = [('Chamber value', 'chamber'),
                         ('Effective, fitted to the design point', 'effective')],
              default = 'chamber',
              help = 'A real exhaust recombines as it expands and has no single ratio of '
                     'specific heats, so the contour solve picks one. The chamber value is '
                     'the default. The effective '
                     'value is fitted so the pressure ratio and the area ratio agree with '
                     'the thermochemistry at the design point: it cuts the pressure error '
                     'threefold and biases the gas temperature cold, which undersizes a '
                     'cooling jacket. Choose it for contour and performance work, not for '
                     'a jacket. Both values are reported either way.'),
    ]),

    Group('Combustion', [
        Field('Fuel', 'Fuel', 'choice', choices = fuelChoices, default = 'LH2', editable = True,
              help = 'CEA fuel. Any exact rocketcea card key or ceaInterface alias can also be typed.'),
        Field('Oxidizer', 'Oxidizer', 'choice', choices = oxidizerChoices, default = 'LOX', editable = True,
              help = 'CEA oxidizer. Any exact rocketcea card key or ceaInterface alias can also be typed.'),
        Field('OFRatio', 'O/F ratio', 'floatText', default = 5.5,
              help = "Oxidizer to fuel mass ratio, or 'maxisp' to let CEA optimize it."),
        Field('chamberPressure', 'Chamber pressure', 'float', default = 6894757.0, unit = 'Pa',
              help = 'Chamber stagnation pressure. 6.895 MPa is 1000 psia.'),
        Selector('Engine size', [
            Field('thrust', 'Thrust', 'float', default = 100000.0, unit = 'N',
                  help = 'Thrust the engine is sized to deliver.'),
            Field('engineMassFlow', 'Engine mass flow', 'float', default = None, unit = 'kg/s',
                  help = 'Total propellant mass flow the engine is sized to pass.'),
            ], options = [
                Option('Thrust', key = 'thrust'),
                Option('Engine mass flow', key = 'engineMassFlow'),
            ], blank = 'Thrust',
            help = 'What sizes the engine: the thrust it delivers or the propellant flow it passes.'),
        Selector('Nozzle expansion', [
            Field('expansionRatio', 'Expansion ratio', 'float', default = 40.0,
                  help = 'One-dimensional CEA area ratio the wall is cut at.'),
            Field('targetExitPressure', 'Target exit pressure', 'float', default = None, unit = 'Pa',
                  help = 'Design exit static pressure. CEA resolves it to the area ratio that '
                         'delivers it, and the wall is cut there.'),
            ], options = [
                Option('Expansion ratio', key = 'expansionRatio'),
                Option('Target exit pressure', key = 'targetExitPressure'),
            ], blank = 'Expansion ratio',
            help = 'Where the nozzle is cut: at a one-dimensional area ratio, or at the area ratio '
                   'that expands to a design exit pressure.'),
        Field('fuelInitialTemperature', 'Fuel inlet temperature', 'float', advanced = True,
              default = 20.27, unit = 'K',
              help = 'Fuel temperature at the injector. CEA takes the fuel at this temperature and '
                     'the chamber pressure. Choosing a fuel sets it to the temperature CEA\'s card '
                     'holds the fuel at. RP-1, Jet-A, the hydrazines and the polymers have no '
                     'equation of state and keep their card\'s temperature.'),
        Field('oxidizerInitialTemperature', 'Oxidizer inlet temperature', 'float', advanced = True,
              default = 90.17, unit = 'K',
              help = 'Oxidizer temperature at the injector. CEA takes the oxidizer at this '
                     'temperature and the chamber pressure. Choosing an oxidizer sets it to the '
                     'temperature CEA\'s card holds the oxidizer at. N2O4, peroxide and nitric acid '
                     'have no equation of state and keep their card\'s temperature.'),
    ]),

    Group('Plume', [
        Field('plumeAmbientPressure', 'Ambient pressure', 'float', default = 101325.0, unit = 'Pa',
              help = 'Ambient static pressure the exhaust plume expands into: the altitude the plume is '
                     'solved at. It sets the lip pressure ratio, and with it how the boundary turns at the '
                     'lip, the shock cell spacing and whether a Mach disk stands. Above about 2.5 times the '
                     'one-dimensional exit pressure the nozzle separates internally (Summerfield) and the '
                     'plume is not solved. Leave blank to skip the plume.'),
        Field('plumeFieldReach', 'March reach', 'float', default = 2.0, unit = 'lip radii',
              help = 'How far past the exit plane the plume boundary and interior are marched, in lip '
                     'radii. Mass continuity holds within 1 percent to about two lip radii, which is the '
                     'trusted reach; past about six the march draws a shape whose numbers are not to be '
                     'used. The error is reported either way. Leave blank to keep only the correlated '
                     'structure.'),
    ]),

    Group('Regenerative Cooling', [
        Field('makeCoolingChannels', 'Generate cooling channels', 'bool', default = False,
              help = 'Build the regenerative cooling jacket and run the heat transfer model.'),
        Selector('Regen truncation', [
            Field('regenTruncationType', 'Regen truncation method', 'choice',
                  choices = [('None (full contour)', 'none'), ('Wall temperature', 'temp'), ('Area ratio', 'er')],
                  default = 'none',
                  help = 'How the regen-cooled section is cut from a radiation-cooled extension: not at '
                         'all, by near-wall recovery temperature, or by area ratio.'),
            Field('regenTruncationValue', 'Truncation value', 'float', default = None,
                  help = 'Near-wall recovery temperature [K] where the regen section ends if the '
                         'method is temperature, or the local area ratio if the method is area '
                         'ratio. Recovery temperature stays near the stagnation temperature along a '
                         'nozzle, so it spans only a few hundred kelvin over the whole bell.'),
            ], options = [
                Option('No truncation (full contour)', sets = {'regenTruncationType': 'none'}),
                Option('Truncate at recovery temperature', key = 'regenTruncationValue', unit = 'K',
                       sets = {'regenTruncationType': 'temp'}),
                Option('Truncate at area ratio', key = 'regenTruncationValue', unit = '',
                       sets = {'regenTruncationType': 'er'}),
            ], blank = 'No truncation (full contour)',
            help = 'Where the regeneratively cooled section ends and a radiation-cooled extension '
                   'takes over: at the full contour, where the near-wall recovery temperature falls '
                   'to a value, or at a local area ratio.'),
        Field('material', 'Wall material', 'choice',
              choices = materialChoices, default = 'GRCop-42', editable = True,
              showWhen = _coolingOn,
              help = 'Hot wall alloy. Drives the temperature-dependent thermal conductivity in the '
                     'heat transfer model; sampled properties are shown below.'),
        Field('channelType', 'Channel type', 'choice',
              choices = [('Circular', 'circle'), ('Rectangular', 'rectangular'), ('Helical', 'helical')],
              default = 'circle', showWhen = _coolingOn,
              help = 'Cooling channel cross-section family. Circular channels are sized by radius; '
                     'rectangular channels fill the pitch less the rib and are sized by depth; '
                     'helical channels run at a fixed angle and aspect ratio and are sized by width.'),
        Field('channelHelixAngle', 'Channel helix angle', 'float', default = None, unit = 'deg',
              showWhen = _helicalChannels,
              help = 'Angle the helical channels run at from the meridian, 0 to 85 degrees. nChannel is the number of starts.'),
        Field('channelSizingMode', 'Channel sizing', 'choice',
              choices = [('Converge on the wall temperature limit', 'thermal'),
                         ('Manual size profile', 'manual')],
              default = 'thermal', showWhen = _coolingOn,
              help = 'Converging runs a search at every station for the largest channel that '
                     'holds the wall at its limit, at about seven passes of the thermal model '
                     'per station. A manual profile fixes the size and marches once, so the '
                     'wall temperature and the pressure drop come out as results. Every run '
                     'prints the profile it built and writes it beside the exported geometry.'),
        Field('manualChannelProfileKey', 'Profile key', 'choice',
              choices = [('Area ratio through the throat', 'areaRatio'),
                         ('Fraction along the jacket', 'jacketFraction')],
              default = 'areaRatio', showWhen = _manualChannelSizing,
              help = 'Coordinate the profile\'s control points are given in. Area ratio is '
                     'negative upstream of the throat, so the throat is -1 on the converging '
                     'side and +1 on the diverging side. It holds one value along a constant '
                     'radius barrel; the jacket fraction, 0 at the injector face and 1 at the '
                     'regen truncation, is the key a recorded profile is written in.'),
        Field('manualChannelProfile', 'Manual size profile', 'text', default = None,
              showWhen = _manualChannelSizing,
              help = 'The radial half-extent to build: a circle\'s radius, half a rectangle\'s '
                     'depth. One number in meters is a constant channel. A list of [key, '
                     'half-extent] pairs, such as [[-2, 0.0015], [1, 0.0015], [3, 0.003]], is '
                     'interpolated between the points and held flat outside them. A path is '
                     'read as a profile a run recorded, such as '
                     'runs/NOVANozzleOutputs/NOVANozzleChannelProfile.json.'),
        Field('nChannel', 'Number of channels', 'int', default = None, showWhen = _coolingOn,
              help = 'Channel count, or starts for a helix. Required. It is reduced at run time if the '
                     'throat cannot hold the smallest channel the process can build, unless a manual '
                     'size profile fixed it, in which case the run stops instead.'),
        Field('hotWallThickness', 'Hot wall thickness', 'float', default = None, unit = 'm',
              showWhen = _coolingOn, help = 'Combustion-side wall thickness.'),
        Field('infillThickness', 'Rib thickness', 'float', default = None, unit = 'm',
              showWhen = _coolingOn,
              help = 'Rib between neighboring channels. Uniform ribs are this thick everywhere; a sized rib is '
                     'never thinner, so it is the thinnest the process prints. A helical channel\'s rib varies '
                     'and never falls below it.'),
        Field('ribSizing', 'Rib sizing', 'choice',
              choices = [('Uniform', 'uniform'), ('Sized to the rib check', 'sized')],
              default = 'uniform', showWhen = _coolingOn,
              help = 'The coolant pushes the shell off the hot wall over the width of a channel, and the rib '
                     'beside it holds the two together. A sized rib is the thinnest at each station whose '
                     'check meets the rib margin, so it is thick beside the wide channels of the bell and the '
                     'least at the throat. The channel gives up the width.'),
        Field('ribMargin', 'Rib margin', 'float', default = 0.0, showWhen = _ribsSized, advanced = True,
              help = 'The least margin of safety the rib check meets at every station of a jacket with sized '
                     'ribs. Zero meets NASA-STD-5012C with the factors of safety in the Volutes group.'),
        Field('shellThickness', 'Shell thickness', 'float', default = None, unit = 'm',
              showWhen = _coolingOn,
              help = 'The closeout over the channels. A uniform shell is this thick everywhere; a sized '
                     'shell is never thinner, so it is the thinnest the process prints.'),
        Field('shellSizing', 'Shell sizing', 'choice',
              choices = [('Uniform', 'uniform'), ('Profile along the jacket', 'profile'),
                         ('Sized to the ring check', 'sized')],
              default = 'uniform', showWhen = _coolingOn,
              help = 'The gas pushes on the chamber at full pressure and on most of the nozzle at a few '
                     'percent of it. A sized shell is the thinnest at each station whose ring check '
                     'meets the shell margin, so it is thick over the chamber and thin where the load '
                     'falls. A profile sets the thickness by hand.'),
        Field('shellProfileKey', 'Shell profile key', 'choice',
              choices = [('Area ratio through the throat', 'areaRatio'),
                         ('Fraction along the jacket', 'jacketFraction')],
              default = 'areaRatio', showWhen = _shellProfile,
              help = 'Coordinate the shell profile\'s points are given in, as for a manual channel '
                     'profile: area ratio is negative upstream of the throat; the fraction runs from 0 '
                     'at the injector face to 1 at the jacket\'s aft end.'),
        Field('shellProfile', 'Shell profile', 'text', default = None, showWhen = _shellProfile,
              help = 'A list of [key, thickness] pairs, such as [[-3, 0.004], [-1.5, 0.002]], '
                     'interpolated between the points and held flat outside them. One number is a '
                     'uniform shell.'),
        Field('shellMargin', 'Shell margin', 'float', default = 0.0, showWhen = _shellSized, advanced = True,
              help = 'The least margin of safety the ring check meets at every station of a sized shell. '
                     'Zero meets NASA-STD-5012C with the factors of safety in the Volutes group. The ring '
                     'check leaves out the hot wall\'s bending between the ribs, so a little above zero '
                     'leaves room for it; the shipped engine takes 0.02.'),
        Field('shellMaterial', 'Jacket alloy', 'choice', choices = shellMaterialChoices, default = None,
              showWhen = _coolingOn,
              help = 'A second, stronger alloy for the shell outside the closeout, and for the volutes, lines, '
                     'flanges and bosses that stand on it. The fused part is then two solids in one STEP file, and the '
                     'print check reads the liner alone. Deposited is laid onto the liner, at the strength measured '
                     'on deposited bars; wrought is a jacket made and heat treated apart. The bond is checked against '
                     'joints measured on GRCop liners.'),
        Field('closeoutThickness', 'Closeout thickness', 'float', default = 0.001, unit = 'm', showWhen = _secondAlloy,
              help = 'The liner\'s own metal left over the channels under the jacket. It is part of the shell '
                     'thickness, so the shell has to be thicker than this everywhere.'),
        Field('maxWallTemperature', 'Max hot wall temperature', 'float', default = None, unit = 'K', showWhen = _coolingOn,
              help = 'Hot wall temperature the jacket is held to, one value for the whole jacket. '
                     'Required whenever the jacket is built: the sizing search converges each station '
                     'against it, and a manual size profile is reported against it.'),
        Field('coolantClass', 'Coolant class', 'choice',
              choices = [('Fuel', 'fuel'), ('Oxidizer', 'oxidizer')], default = 'fuel', showWhen = _coolingOn,
              help = 'Which propellant stream feeds the jacket.'),
        Field('coolant', 'Coolant species', 'text', default = None, showWhen = _coolingOn,
              help = 'REFPROP / CoolProp fluid name. Leave blank to inherit from the coolant class.'),
        Field('coolantInitialTemperature', 'Coolant inlet temperature', 'float', default = None, unit = 'K', showWhen = _coolingOn,
              help = 'Coolant temperature entering the jacket.'),
        Field('coolantInitialPressure', 'Coolant inlet pressure', 'float', default = None, unit = 'Pa', showWhen = _coolingOn,
              help = 'Coolant pressure entering the jacket.'),
        Field('coolantMassFlow', 'Coolant mass flow', 'float', default = None, unit = 'kg/s', showWhen = _coolingOn,
              help = 'Coolant mass flow through the jacket. Leave blank to draw the engine\'s whole '
                     'flow of the coolant\'s propellant, less any bypass.'),
        Field('coolantBypassFraction', 'Coolant bypass fraction', 'float', advanced = True,
              default = None, unit = '-', showWhen = _coolingOn,
              help = 'Share of the coolant\'s propellant sent around the jacket straight to the '
                     'injector, read only when the coolant mass flow is blank. The F-1 bypassed 30 '
                     'percent of its fuel; the SSME meters its chamber coolant with a valve. A run '
                     'naming both the flow and the bypass is refused, since the two say the same '
                     'thing. Blank is no bypass.'),
        Field('jacketFlowDirection', 'Jacket flow direction', 'choice', advanced = True,
              choices = [('Counterflow', 'counterflow'), ('Coflow', 'coflow')],
              default = 'counterflow', showWhen = _coolingOn,
              help = 'Which way the coolant runs relative to the gas. Counterflow enters at the aft '
                     'end of the jacket and leaves at the injector face, so the coldest coolant '
                     'meets the bell and arrives at the throat already warmed; it is the usual '
                     'choice for a chamber and nozzle. Coflow enters at the injector face and '
                     'carries the coolant with the gas, the practice on nozzle extensions (LUMEN), '
                     'and puts the inlet manifold where the feed line already is.'),
        Field('gasSideAxialModel', 'Gas-side axial model', 'choice', advanced = True,
              choices = [('Uniform constant (Bartz)', 'uniform'),
                         ('Measured distribution (TN D-2832)', 'measured'),
                         ('Integral method (Ievlev, as RPA)', 'ievlev')],
              default = 'uniform', showWhen = _coolingOn,
              help = 'Bartz carries one correlation constant along the whole wall. The measured '
                     'distribution scales it by constants measured along a LOX/GH2 chamber, which '
                     'leaves the barrel alone and takes about 40 percent off the throat. It is a '
                     'calibration from one engine and injector, not a universal curve. Ievlev\'s '
                     'method integrates the energy equation along the wall, as RPA does; it '
                     'depends on the wall upstream, so the jacket is solved two or three times.'),
        Field('coolantRoughnessModel', 'Coolant roughness model', 'choice', advanced = True,
              choices = [('Friction only (no heat transfer credit)', 'frictionOnly'),
                         ('Dipprey and Sabersky rough-wall heat transfer', 'dippreySabersky'),
                         ('Full credit (rough friction into Gnielinski)', 'fullCredit')],
              default = 'dippreySabersky', showWhen = _coolingOn,
              help = 'What a rough wall may do to the coolant-side heat transfer. Roughness '
                     'raises the friction factor and the pressure drop under all three. Friction '
                     'only is the treatment the hardware comparisons support; full credit is what '
                     'runs the wall coolest and what no measurement supports.'),
        Field('channelSurfaceRoughness', 'Channel surface roughness', 'float', default = 3.5e-05, advanced = True,
              unit = 'm', showWhen = _coolingOn,
              help = 'Absolute roughness the coolant-side friction factor is built on. The '
                     'default is a printed GRCop-42 channel from the Velo3D datasheet.'),
        Field('coolantPropertyCorrection', 'Coolant property correction', 'choice', advanced = True,
              choices = [('None (every property at the bulk temperature)', 'none'),
                         ('Taylor, surface to bulk temperature ratio', 'taylor')],
              default = 'none', showWhen = _coolingOn,
              help = 'Whether the coolant-side correlation is corrected for the property '
                     'variation between the bulk and the hot wall. Leave it at none. Taylor is '
                     'NASA TN D-4332, fitted on symmetrically heated tubes, and against the '
                     'hardware comparison it puts 0 of 13 measured wall temperatures inside the '
                     'band where none puts 13 of 13. It is kept only so that result can be '
                     'reproduced.'),
        Field('coolantGeometryCorrections', 'Coolant entrance and curvature corrections', 'bool', advanced = True,
              default = False, showWhen = _coolingOn,
              help = 'Enhances the coolant-side coefficient in the developing length after the '
                     'inlet and through the bends, by the entrance fit and Ito curvature factor '
                     'NASA TN D-7207 found a station correlation needs to match measured rates.'),
        Field('channelAspectRatio', 'Channel aspect ratio', 'float', default = 1.0, advanced = True,
              showWhen = _helicalChannels,
              help = 'Depth of a helical channel as a multiple of its width.'),
        Field('minChannelWidth', 'Minimum channel width', 'float', default = 1.0e-3, unit = 'm', advanced = True,
              showWhen = _rectangularOrHelicalChannels,
              help = 'Narrowest channel the process can build. The channel count is reduced to hold it at the throat.'),
        Field('channelCornerRadius', 'Channel corner radius', 'float', default = None, unit = 'm', advanced = True,
              showWhen = _rectangularOrHelicalChannels,
              help = 'Corner radius of a rectangular channel. Blank is a sharp corner; the STEP writer needs it above zero.'),
        Field('maxChannelAspectRatio', 'Maximum aspect ratio', 'float', default = 8.0, advanced = True,
              showWhen = _rectangularChannels,
              help = 'Depth a rectangular channel may reach, as a multiple of its width.'),
        Field('maxChannelDepth', 'Maximum channel depth', 'float', default = None, unit = 'm', advanced = True,
              showWhen = _coolingOn,
              help = 'How far any channel may reach out from the wall, a circle\'s diameter included. Blank '
                     'leaves the aspect ratio, or for a helix the rib, to limit a rectangle, and leaves a '
                     'circle bounded only by the room between its neighbors.'),
        Field('thermalBarrierThickness', 'Thermal barrier thickness', 'float',
              default = None, unit = 'm', advanced = True,
              showWhen = _coolingOn,
              help = 'Ceramic coating over the hot wall. Blank for none. With a coating the wall '
                     'temperature limit applies to the metal behind it, not to the coating surface.'),
        Field('thermalBarrierConductivity', 'Thermal barrier conductivity', 'float', default = None, advanced = True,
              unit = 'W/m-K', showWhen = _coolingOn,
              help = 'Conductivity of the coating. Yttria-stabilized zirconia is about 1.5 W/m-K.'),
        Field('numCrossSections', 'Channel cross sections', 'int',
              default = 100, showWhen = _coolingOn, advanced = True,
              help = 'Stations along the jacket, one of them at the throat. The jacket is solved and drawn '
                     'on them, and a channel that climbs into a volute has more past them.'),
        Field('numCSPointsChannel', 'Points per channel cross section', 'int',
              default = 50, showWhen = _coolingOn, advanced = True,
              help = 'Number of points defining each channel cross section.'),
        Field('minCoolantExitPressure', 'Min coolant exit pressure', 'float',
              default = None, unit = 'Pa', showWhen = _coolingOn, advanced = True,
              help = 'Lower limit on coolant pressure at the jacket exit. Checked once the jacket is '
                     'solved, and the run is refused below it. Blank is no limit.'),
        Field('minCoolantExitTemperature', 'Min coolant exit temperature', 'float',
              default = None, unit = 'K', showWhen = _coolingOn, advanced = True,
              help = 'Lower limit on coolant temperature at the jacket exit, for a cycle that needs the '
                     'enthalpy. Checked once the jacket is solved. Blank is no limit.'),
        Field('maxCoolantTemperature', 'Max bulk coolant temperature', 'float',
              default = None, unit = 'K', showWhen = _coolingOn, advanced = True,
              help = 'Ceiling on the bulk coolant temperature anywhere in the jacket, checked once the '
                     'jacket is solved. No channel size fixes it: the coolant warms by the heat the wall '
                     'passes, which barely depends on the channel. Blank is no limit.'),
        Field('maxColdWallTemperature', 'Max coolant-side wall temperature', 'float',
              default = None, unit = 'K', showWhen = _coolingOn, advanced = True,
              help = 'Ceiling on the wall the coolant touches: the coking limit of a hydrocarbon, about '
                     '560 to 590 K for RP-1. The thermal sizing shrinks the channel wherever the cold wall '
                     'would pass it before the hot wall reaches its own limit; a manual profile is '
                     'checked against it and refused where it is passed. Blank is no limit.'),
    ], collapsed = True, expandWhen = _coolingOn),

    Group('Coolant Circuit', [
        Field('coolantCircuit', 'Coolant circuit', 'choice',
              choices = [('A. Single pass', 'singlePass'), ('B. One and a half pass', 'oneAndHalfPass'),
                         ('C. Two pass', 'twoPass')],
              default = 'singlePass', showWhen = _coolingOn, optionHelp = coolantCircuitHelp,
              help = 'The path the jacket\'s coolant takes. A multi-pass jacket is built of '
                     'circular channels, counterflow in its up family, each down channel turning '
                     'into the up channel beside it through a return bend at the aft end. A '
                     'one-and-a-half-pass jacket\'s inlet volute is its inlet manifold; a two-pass '
                     'jacket takes none. The channel count is the up channels, the ones that reach '
                     'the injector.'),
        Field('coolantInletAreaRatio', 'Inlet manifold area ratio', 'float', default = None,
              showWhen = _oneAndHalfPass,
              help = 'Where a one-and-a-half-pass jacket takes its coolant in, on the diverging wall. '
                     'Forward of it every channel runs up; aft of it the families alternate.'),
        Field('channelSplitAreaRatio', 'Channel split area ratio', 'float', default = None,
              showWhen = _singlePassCooling,
              help = 'Circular channels on a single pass only: where on the diverging wall each '
                     'channel forks into two, so a bell growing several times in circumference keeps '
                     'channels near the size the flux wants. Blank is no split. A multi-pass jacket '
                     'doubles its count with its down family instead. Wadel\'s bifurcated designs, '
                     'SSME, RL10.'),
        Field('channelSplitLength', 'Split transition length', 'float', default = None,
              showWhen = _channelSplitOn, advanced = True,
              help = 'Length of the fork in parent pitches at its start. The daughters part on a '
                     'cosine blend and the section through it is two circles\' union. Blank is 4.'),
    ], collapsed = True, expandWhen = _circuitOrSplit, showWhen = _coolingOn),

    Group('Extension Circuit', [
        Field('extensionCircuit', 'Extension circuit (D)', 'bool', default = False,
              help = 'Cool the extension with a circuit of its own, from the jacket joint to an area '
                     'ratio, with the shell radiation cooled beyond. The chamber jacket keeps its '
                     'coolant for the chamber and the throat. Viable on first stages and long bells '
                     'where the throat must see cold coolant. Heritage: Vulcain 2 (dump-cooled upper '
                     'nozzle), SSME (parallel nozzle circuit), Agena (two-pass aft cone).'),
        Field('extensionCircuitEndAreaRatio', 'Circuit far end area ratio', 'float', default = None,
              showWhen = _extensionCircuitOn,
              help = 'Where the extension circuit ends, on the extension.'),
        Field('extensionCoolant', 'Circuit coolant species', 'text', default = None,
              showWhen = _extensionCircuitOn, help = 'REFPROP or CoolProp fluid name.'),
        Field('extensionCoolantMassFlow', 'Circuit coolant flow', 'float', default = None,
              unit = 'kg/s', showWhen = _extensionCircuitOn, help = 'Coolant through the circuit.'),
        Field('extensionCoolantInitialTemperature', 'Circuit inlet temperature', 'float', default = None,
              unit = 'K', showWhen = _extensionCircuitOn, help = 'Coolant entering the circuit.'),
        Field('extensionCoolantInitialPressure', 'Circuit inlet pressure', 'float', default = None,
              unit = 'Pa', showWhen = _extensionCircuitOn, help = 'Coolant pressure entering the circuit.'),
        Field('extensionChannelCount', 'Circuit channels', 'int', default = None,
              showWhen = _extensionCircuitOn,
              help = 'Channels of the circuit, or helical starts, sized against the hot wall limit '
                     'as the chamber jacket is. At the joint a circle is bounded by its pitch, so '
                     'fewer circles carry more flow.'),
        Field('extensionChannelType', 'Circuit channel type', 'choice',
              choices = [('Circular', 'circle'), ('Rectangular', 'rectangular'), ('Helical', 'helical')],
              default = 'circle', showWhen = _extensionCircuitOn,
              help = 'The circuit\'s own channel section, whatever the chamber jacket\'s. A '
                     'rectangle fills its pitch less the rib, where a circle is bounded by it. A '
                     'two-pass circuit alternates circles. The family\'s settings below take the '
                     'chamber jacket\'s when left blank.'),
        Field('extensionChannelHelixAngle', 'Circuit helix angle', 'float', default = None, unit = 'deg',
              showWhen = _extensionHelical,
              help = 'Angle the circuit\'s helical channels run at from the meridian, 0 to 85 '
                     'degrees. Blank is the chamber jacket\'s.'),
        Field('extensionChannelAspectRatio', 'Circuit channel aspect ratio', 'float', default = None,
              advanced = True, showWhen = _extensionHelical,
              help = 'Depth of a helical channel of the circuit as a multiple of its width. Blank '
                     'is the chamber jacket\'s.'),
        Field('extensionMinChannelWidth', 'Circuit minimum channel width', 'float', default = None,
              unit = 'm', advanced = True, showWhen = _extensionRectangularOrHelical,
              help = 'Narrowest channel the process can build on the extension. The count is '
                     'reduced to hold it at the joint. Blank is the chamber jacket\'s.'),
        Field('extensionChannelCornerRadius', 'Circuit channel corner radius', 'float', default = None,
              unit = 'm', advanced = True, showWhen = _extensionRectangularOrHelical,
              help = 'Corner radius of the circuit\'s rectangular or helical channels. Blank is the '
                     'chamber jacket\'s.'),
        Field('extensionMaxChannelAspectRatio', 'Circuit maximum aspect ratio', 'float', default = None,
              advanced = True, showWhen = _extensionRectangular,
              help = 'Depth a rectangular channel of the circuit may reach, as a multiple of its '
                     'width. Blank is the chamber jacket\'s.'),
        Field('extensionCircuitPasses', 'Circuit passes', 'choice', choices = [('One', 1), ('Two', 2)],
              default = None, showWhen = _extensionCircuitOn,
              help = 'One pass, or two down to the far end and back to the joint (the Agena aft '
                     'cone). Blank is one.'),
        Field('extensionCircuitDirection', 'Circuit direction', 'choice',
              choices = [('Coflow, from the joint', 'coflow'), ('Counterflow, from the far end', 'counterflow')],
              default = 'coflow', showWhen = _extensionCircuitOn,
              help = 'Which way a one-pass circuit runs. Coflow puts the cold coolant at the joint, '
                     'where the extension\'s flux is highest.'),
        Field('extensionCircuitOutlet', 'Circuit outlet', 'choice',
              choices = [('Returned to the feed', 'return'), ('Dumped as a film', 'film'),
                         ('Dumped overboard', 'overboard')],
              default = 'return', showWhen = _extensionCircuitOn, optionHelp = extensionOutletHelp,
              help = 'What happens to the circuit\'s coolant where it leaves.'),
    ], collapsed = True, expandWhen = _extensionCircuitOn),

    Group('Gas Generator and Turbine', [
        Field('gasGeneratorMixtureRatio', 'Gas generator mixture ratio', 'float', default = None,
              help = 'Oxidizer to fuel of a gas generator, which exists when this is given. It is '
                     'specified, not solved: no power balance with the pumps is carried. A fuel-rich '
                     'hydrocarbon gas generator forms graphite at CEA\'s equilibrium and runs hot: '
                     '1252 K against the F-1\'s 1063 K at 0.416.'),
        Field('gasGeneratorPressure', 'Gas generator pressure', 'float', default = None, unit = 'Pa',
              showWhen = _gasGeneratorOn, help = 'Gas generator chamber pressure, the turbine inlet.'),
        Field('turbinePressureRatio', 'Turbine pressure ratio', 'float', default = None,
              showWhen = _gasGeneratorOn,
              help = 'Turbine inlet over exhaust static pressure, at least the gas\'s sonic ratio. Gas '
                     'generator turbines run 5 to 30. The exhaust must exceed the wall pressure '
                     'where it is slotted.'),
        Field('turbineEfficiency', 'Turbine efficiency', 'float', default = None,
              showWhen = _gasGeneratorOn, help = 'Actual over isentropic enthalpy drop, 0 to 1.'),
        Field('turbineExhaustMassFlow', 'Turbine exhaust flow', 'float', default = None, unit = 'kg/s',
              showWhen = _gasGeneratorOn,
              help = 'Turbine flow. Exhaust not slotted onto the extension is counted as dumped with '
                     'no thrust.'),
    ], collapsed = True, expandWhen = _gasGeneratorOn),

    Group('Extension Film', [
        Field('extensionFilmSlots', 'Film slots', 'text', default = None,
              help = 'Slots injecting films onto the extension, as a JSON list. Each is '
                     '{"areaRatio": 10, "slotHeight": 0.004, "source": ...} with source '
                     '"turbineExhaust" (optional "massFlow", default the whole exhaust), "species" '
                     '("species", "massFlow", "temperature") or "extensionCircuitOutlet" (the '
                     'extension circuit supplies the rest). The chamber film carries past the '
                     'joint and every film stacks by Sellers superposition. Blank is no slot.'),
        Field('extensionFilmModel', 'Extension film closure', 'choice',
              choices = [('Same as the chamber film', None), ('Hatch and Papell (TN D-130)', 'hatchPapell'),
                         ('SP-8124 entrainment', 'sp8124Entrainment')],
              default = None,
              help = 'The closure that drives the extension; the other is solved beside it and '
                     'reported. On an extension the two disagree by more than a thousand kelvin a '
                     'meter from the slot, so treat them as a bracket.'),
    ], collapsed = True, expandWhen = _extensionFilmOn),

    Group('Radiative Extension', [
        Field('makeRadiativeExtension', 'Radiation-cooled extension', 'bool', default = False,
              help = 'Solve the wall temperature of the uncooled extension beyond the jacket. '
                     'It needs a truncation, because with none the jacket runs the whole '
                     'contour and there is no extension to solve.'),
        Field('extensionMaterial', 'Extension material', 'choice', choices = extensionMaterialChoices,
              default = 'C103', showWhen = _radiativeExtensionOn,
              help = 'The shell material. Its temperature limit in the service atmosphere sets the '
                     'margin report. Choosing it fills the conductivity and emissivities from '
                     'NOVA\'s material store where the store carries them, and leaves the rest as '
                     'they are. None skips the margin.'),
        Field('extensionAtmosphere', 'Service atmosphere', 'choice',
              choices = [('Inert or vacuum', 'inert'), ('Oxidising', 'oxidising'),
                         ('Oxidising, coated', 'oxidisingCoated')],
              default = 'inert', showWhen = _radiativeExtensionOn,
              help = 'Which of the material\'s limits applies. For C103 the inert and oxidizing '
                     'limits differ by a factor of three, so this is a design choice rather '
                     'than a label.'),
        Field('extensionThickness', 'Shell thickness', 'float', default = 0.0005, unit = 'm',
              showWhen = _radiativeExtensionOn,
              help = 'Sets conduction along the shell and the through-thickness drop the lumped '
                     'treatment neglects. The drop is reported so it can be checked.'),
        Field('extensionThermalConductivity', 'Shell conductivity', 'float', default = 45.0,
              unit = 'W/m-K', showWhen = _radiativeExtensionOn,
              help = 'One value for the whole shell. The material store carries a conductivity '
                     'for ATJ graphite alone, at room temperature, so for the others it is '
                     'supplied here. C103 is near 45 W/m-K.'),
        Field('extensionInnerEmissivity', 'Inner emissivity', 'float', default = 0.7,
              showWhen = _radiativeExtensionOn,
              help = 'Gas-side surface. Sets how much band radiation the wall exchanges with '
                     'the exhaust, which on an extension is usually a loss rather than a gain.'),
        Field('extensionOuterEmissivity', 'Outer emissivity', 'float', default = 0.7,
              showWhen = _radiativeExtensionOn,
              help = 'The one that governs. Wall temperature goes as the inverse fourth root of '
                     'it, so halving it costs about nineteen percent. Only the degraded R512E '
                     'coated value has a source in the store.'),
        Field('extensionOuterViewFactor', 'Outer view factor', 'float', default = 1.0,
              showWhen = _radiativeExtensionOn,
              help = 'Fraction of the outward emission that reaches the sink. One for a surface '
                     'looking at open space, less where it sees vehicle structure.'),
        Field('extensionSinkTemperature', 'Sink temperature', 'float', default = 4.0, unit = 'K',
              showWhen = _radiativeExtensionOn,
              help = 'What the outer surface radiates to. Its fourth power is negligible '
                     'against any wall temperature, so the exact value rarely matters.'),
        Field('extensionGasEmissivity', 'Gas emissivity', 'float', default = 0.0,
              showWhen = _radiativeExtensionOn,
              help = 'Total emissivity of the exhaust over the mean beam length. Zero makes the '
                     'gas transparent and removes the band term exactly.'),
        Field('extensionJointTemperature', 'Joint temperature', 'float', default = None,
              unit = 'K', showWhen = _radiativeExtensionOn,
              help = 'Wall temperature where the shell meets whatever is upstream. Empty makes '
                     'the joint adiabatic, which lets no heat out through the flange and is the '
                     'conservative reading of an unknown one.'),
        Field('extensionRings', 'Stiffening rings', 'bool', default = False, showWhen = _radiativeExtensionOn,
              fold = 'Stiffening rings',
              help = 'Put rings round the shell that keep the air outside from buckling it while the engine '
                     'starts and stops, and write the extension as a solid of its own. The material has to '
                     'have its strength on record against temperature, which C103 has.'),
        Field('extensionRingCount', 'Number of rings', 'int', default = None, showWhen = _extensionRingsOn,
              fold = 'Stiffening rings',
              help = 'Blank takes the fewest that hold, one of them at the exit. The bays between them are as '
                     'long as leaves each the same margin.'),
        Field('extensionRingWidth', 'Ring width', 'float', default = None, unit = 'm', showWhen = _extensionRingsOn,
              fold = 'Stiffening rings', help = 'Along the axis, one for every ring. Blank sizes each.'),
        Field('extensionRingHeight', 'Ring height', 'float', default = None, unit = 'm', showWhen = _extensionRingsOn,
              fold = 'Stiffening rings', help = 'Off the shell, one for every ring. Blank sizes each.'),
        Field('extensionStartPressure', 'Outside pressure at start and stop', 'float', default = 101325.0, unit = 'Pa',
              showWhen = _extensionRingsOn, fold = 'Stiffening rings',
              help = 'What pushes on the shell while the exhaust does not fill it. Sea level by default, which '
                     'covers a test stand with no altitude cell; an engine that only ever starts in vacuum '
                     'takes zero and needs no rings.'),
        Field('extensionSideLoad', 'Side load', 'float', default = None, unit = 'N', showWhen = _extensionRingsOn,
              fold = 'Stiffening rings',
              help = 'The peak force across the axis as the exhaust separates unevenly. Blank takes '
                     'Schmucker\'s estimate from the wall\'s pressure.'),
    ], collapsed = True, expandWhen = _radiativeExtensionOn),

    Group('Film Cooling', [
        Field('filmCooling', 'Film cooling', 'bool', default = False,
              help = 'Inject a sheet of coolant along the wall. It lowers the temperature '
                     'the wall is driven by rather than carrying heat away, and it works '
                     'with a jacket rather than instead of one.'),
        Field('filmCoolingModel', 'Film closure', 'choice',
              choices = [('Hatch and Papell (TN D-130)', 'hatchPapell'),
                         ('SP-8124 entrainment', 'sp8124Entrainment')],
              default = 'hatchPapell', showWhen = _filmCoolingOn,
              help = 'Hatch and Papell states its own accuracy but was fitted in a '
                     'constant-area duct and cannot see acceleration or turning. The '
                     'SP-8124 entrainment model accounts for both through an empirical '
                     'multiplier read off a design chart, so it is calibrated rather than '
                     'validated. On a hydrogen film the two disagree by hundreds of '
                     'kelvin.'),
        Field('filmEntrainmentMultiplier', 'Entrainment multiplier at the slot', 'float',
              default = 3.5, showWhen = _entrainmentModelOn,
              help = 'psi_m where the coolant enters. SP-8124 3.5.2 recommends 3 to 4 and '
                     'does not narrow it further; across that band alone the peak driving '
                     'temperature moves about a hundred kelvin. It is the single largest '
                     'lever in the model.'),
        Field('filmCoolantMixtureRatio', 'Film coolant mixture ratio', 'float',
              default = 0.0, showWhen = _entrainmentModelOn,
              help = 'Oxidiser to fuel ratio of the coolant itself. Zero is a pure fuel '
                     'film, which is the usual case and the one that leaves the wall gas '
                     'fuel-rich.'),
        Field('filmCoolant', 'Film coolant species', 'text', default = None,
              showWhen = _filmCoolingOn,
              help = 'REFPROP or CoolProp fluid name. It has to be a gas at its slot '
                     'conditions: the closure describes a gaseous film.'),
        Field('filmMassFlow', 'Film coolant flow', 'float', default = None, unit = 'kg/s',
              showWhen = _filmCoolingOn,
              help = 'Coolant through the film ring. This is propellant bypassing the '
                     'injector, so it costs performance.'),
        Field('filmInletTemperature', 'Film coolant temperature', 'float', default = None,
              unit = 'K', showWhen = _filmCoolingOn,
              help = 'Coolant temperature leaving the slot.'),
        Field('filmInjectionAxialPosition', 'Injection position', 'float', default = None,
              unit = 'm', showWhen = _filmCoolingOn,
              help = 'Axial position of the slot. One ring only; the correlation is '
                     'written for a single continuous slot.'),
        Field('filmSlotHeight', 'Slot height', 'float', default = None, unit = 'm',
              showWhen = _filmCoolingOn,
              help = 'Radial height of the annular slot. It sets the injection velocity '
                     'through the flow area, and the correlation rewards a narrow slot.'),
    ], collapsed = True, expandWhen = _filmCoolingOn),

    Group('Volutes', [
        Field('numCSVolute', 'Volute cross sections', 'int', default = None, showWhen = _anyVolute,
              help = 'Number of cross sections swept around each volute.'),
        Field('numCSPointsVolute', 'Points per volute cross section', 'int', default = None, showWhen = _anyVolute,
              help = 'Number of points defining each volute cross section.'),
        Field('voluteRelativeRoll', 'Volute relative roll', 'float', default = None, unit = 'deg', showWhen = _anyVolute,
              help = 'Roll offset between the inlet and outlet volutes.'),
        Field('voluteScrollType', 'Scroll type', 'choice',
              choices = [('Ring', 'ring'), ('Cutwater', 'cutwater')], default = 'ring',
              showWhen = _anyVolute,
              help = 'Ring wraps a full turn and is fed from both directions, so its throat is at '
                     'the feed and its tongue half a turn away. Cutwater stops short of a full '
                     'turn and puts a wall between its two ends, with the tongue at one end and '
                     'the throat at the other.'),
        Field('voluteFOS', 'Volute factor of safety', 'float', default = 1.5,
              showWhen = _anyVolute,
              help = 'Factor the alloy yield strength is divided by to size the volute wall. The '
                     'wall is sized on the warmer of the coolant and a room temperature proof '
                     'case, since a copper alloy is weaker warm. A roofed circular wall is sized '
                     'to the same stress in the bending its flats carry. A higher factor also raises the '
                     'margin where the channels open into the scroll.'),
        Field('voluteRoofWall', 'Wall under a roof', 'choice', choices = [('Uniform', 'uniform'), ('Tapered', 'tapered')],
              default = 'uniform', showWhen = _anyRoof,
              help = 'How a roofed circular scroll carries the bending its flats take. Uniform thickens the wall all '
                     'round to what the roof\'s apex needs. Tapered keeps the wall thin round the arc and '
                     'thickens it toward the apex, by drawing the shell\'s roof steeper than the bore\'s: '
                     'about half the metal, and a taller crown. Overhang limits from 30 to 60 degrees.'),
        Field('climbWallThickness', 'Wall under the climb', 'float', default = None, unit = 'm', showWhen = _anyVolute,
              help = 'What the hot wall thickens to where the channels leave it and climb to a volute, reached halfway up. '
                     'The scroll pulls on it across the channels\' mouth, so a thicker one raises that margin. '
                     'The wall under the channels along the jacket stays as it is. Empty keeps the hot wall\'s thickness.'),
        Field('minVoluteWallThickness', 'Minimum volute wall', 'float', default = 1.0e-3,
              unit = 'm', showWhen = _anyVolute,
              help = 'Thinnest wall the process can print, which floors what the hoop stress asks '
                     'for. Published LPBF work on GRCop holds vertical walls at 1 mm.'),
        Field('maxVoluteBore', 'Maximum scroll bore', 'float', default = 0.15, unit = 'm',
              showWhen = _anyVolute,
              help = 'Largest scroll throat the build will accept. The throat follows from the '
                     'channel port and the port count, so a large channel asks for a large '
                     'scroll; past this the build refuses rather than drawing one that will not '
                     'fit.'),
        Field('lineBendRadius', 'Line bend radius', 'float', default = 1.5, showWhen = _anyLine,
              help = 'Centerline radius of a feed or drain line\'s bend, in bores, 1 to 3.'),
        Field('yieldFOS', 'Factor of safety, yield', 'float', default = 1.1, showWhen = _factorsRead,
              help = 'What a structural margin on yield is written with. 1.10 is NASA-STD-5012C\'s minimum for a '
                     'metallic structure. The volute factor sizes the walls; this one judges them.'),
        Field('ultimateFOS', 'Factor of safety, ultimate', 'float', default = 1.4, showWhen = _factorsRead,
              help = 'What a margin on ultimate strength is written with, under pressure and the feed system\'s '
                     'loads together. 1.40 is NASA-STD-5012C\'s minimum.'),
        Field('pressureFOS', 'Factor of safety, burst', 'float', default = None, showWhen = _factorsRead,
              help = 'What a margin on ultimate strength is written with under pressure alone. Blank takes the '
                     'standard\'s by the line\'s bore: 1.5 over 2 in, 2.5 down to 1.5 in and 4.0 under it, and '
                     '1.5 for a volute and the jacket.'),
        Field('firingCycles', 'Firings to stand', 'float', default = None, showWhen = _coolingOn,
              help = 'Firings the engine is to be good for. The hot wall\'s life gets a margin against it, 4 on the '
                     'firings and 1.15 on the strain as NASA-STD-5012C asks. Blank reports the life alone.'),
        Field('makeInletVolute', 'Generate inlet volute', 'bool', default = False, fold = 'Inlet volute',
              help = 'Build the inlet manifold volute that feeds the channels. On a '
                     'one-and-a-half-pass jacket it is a ring scroll of circular section on the '
                     'shell over the down channels\' forward ends, feeding each through a port '
                     'square to the wall; a two-pass jacket takes none.'),
        Field('inletManifoldVelocity', 'Inlet manifold velocity', 'float', default = 30.0, unit = 'm/s',
              showWhen = _inletManifoldOn, fold = 'Inlet volute',
              help = 'Coolant velocity in a one-and-a-half-pass jacket\'s inlet scroll, which sets '
                     'its throat; the area law gives the tongue from it. Its velocity head is '
                     'printed against the circuit\'s pressure drop, the ratio the evenness of the '
                     'split between the down channels follows.'),
        Field('inletVoluteCrossSection', 'Inlet cross section', 'choice', fold = 'Inlet volute',
              choices = [('Circle', 'circle'), ('Squircle', 'squarc')], default = 'circle',
              showWhen = _inletVoluteOn, help = 'Cross-section shape of the inlet volute.'),
        Field('inletVoluteAlignment', 'Inlet alignment', 'choice', fold = 'Inlet volute',
              choices = [('Center', 'c'), ('North', 'n'), ('South', 's'), ('Inner', 'i'), ('Outer', 'o'),
                         ('North-inner', 'ni'), ('South-inner', 'si'), ('North-outer', 'no'), ('South-outer', 'so')],
              default = 'i', showWhen = _inletFlareOn,
              help = 'Which edge of the inlet volute cross section holds still as the scroll '
                     'grows, and so whether the growing sections reach toward the nozzle or away '
                     'from it. Inner grows them outward, clear of the wall.'),
        Field('inletVolutePrintability', 'Inlet printability shaping', 'choice', fold = 'Inlet volute',
              choices = [('Off', 'off'), ('Thick', 'thick'), ('Thin', 'thin'), ('Roof', 'roof')], default = 'off',
              showWhen = _inletVoluteOn,
              help = 'How the inlet scroll is shaped for its overhang. Roof points the crown of the bore and '
                     'its shell at the build direction (Print tilt 0 or 180), so the scroll prints with no '
                     'support inside it. Thick braces the bore inside with a wall and two filleted '
                     'transitions, thin with a wall and a wedge under the crown: circular sections only, '
                     'and not in the fused part.'),
        Field('inletVoluteSkirt', 'Inlet volute skirt', 'bool', default = False, fold = 'Inlet volute',
              showWhen = _inletVoluteOn,
              help = 'Carry the inlet scroll\'s shell down to the jacket at the overhang limit, for a scroll that '
                     'hangs over the part as it prints (Print tilt 0 or 180). The skirt is metal that stays on '
                     'the part, in place of supports that would stand on it and be cut away. A scroll that hangs '
                     'over the plate gets none.'),
        Field('inletVoluteSupportThickness', 'Inlet support thickness', 'floatList', default = 0.75e-3,
              unit = 'm', showWhen = _inletSupportOn, fold = 'Inlet volute',
              help = 'Width of the inlet support\'s wall. One value, or a comma-separated list with '
                     'one per volute cross section to vary it round the scroll. The wall reaches '
                     'its own width into the volute wall to join it, so it must be thinner than '
                     'that wall.'),
        Field('inletVoluteTilt', 'Inlet volute tilt', 'float',
              default = None, unit = 'deg', showWhen = _inletVoluteOn, fold = 'Inlet volute',
              help = 'Tilt of the inlet volute cross section.'),
        Field('inletVoluteAxialOffset', 'Inlet volute axial offset', 'float',
              default = None, unit = 'm', showWhen = _inletFlareOn, fold = 'Inlet volute',
              help = 'Distance upstream of the aft end of the regen section at which the inlet flare leaves the wall.'),
        Field('inletVoluteFlareRoverD', 'Inlet flare R/D', 'float',
              default = None, showWhen = _inletFlareOn, fold = 'Inlet volute',
              help = 'Fillet radius of the turn into the inlet flare, over the jacket depth.'),
        Field('inletVoluteFlareLength', 'Inlet flare length', 'float',
              default = None, unit = 'm', showWhen = _inletFlareOn, fold = 'Inlet volute',
              help = 'Flare extension length for the inlet channel entry.'),
        Field('inletLineFitting', 'Inlet line', 'choice', fold = 'Inlet line',
              choices = [('Off', 'off'), ('Plain stub', 'stub'), ('Grayloc hub', 'grayloc'),
                         ('37 degree flared end (MS33656)', 'flared'), ('Flange (ASME B16.5)', 'flange')],
              default = 'off', showWhen = _inletVoluteOn,
              help = 'Draw the feed to the inlet volute: a line from the scroll\'s throat, and the fitting it '
                     'ends in. Ring scrolls only. The line\'s loss sets the pressure at the fitting, above '
                     'the scroll\'s. Each fitting\'s dimensions come from its own catalog or standard.'),
        Field('inletLineSize', 'Inlet fitting size', 'choice', fold = 'Inlet line', choices = lineSizeChoices,
              default = None, showWhen = _inletSizedLineOn,
              help = 'The fitting\'s size as its source names it: a Grayloc hub by pipe size, schedule and hub, '
                     'a flared end by its dash size, a flange by pipe size and class. Left to NOVA it is the '
                     'smallest whose bore takes the line and whose rating, in its source\'s steel, is at least '
                     'the line\'s pressure.'),
        Field('inletLineBore', 'Inlet line bore', 'float', fold = 'Inlet line', default = None, unit = 'm',
              showWhen = _inletLineOn,
              help = 'Blank holds the scroll\'s velocity, a bore of sqrt(2) times the throat\'s. A hub and a flared '
                     'end have bores of their own, so the line takes the next one up.'),
        Field('inletLineLean', 'Inlet line lean', 'float', fold = 'Inlet line', default = None, unit = 'deg',
              showWhen = _inletLineOn,
              help = 'The way the line leaves the scroll, from straight out (0) toward the forward end (90). '
                     'Blank leans it to the overhang limit toward the build direction, where it prints with '
                     'nothing inside it.'),
        Field('inletLineTurn', 'Inlet line turn', 'float', fold = 'Inlet line', default = 0.0, unit = 'deg',
              showWhen = _inletLineOn,
              help = 'Angle of the line\'s one bend, 0 for a straight line. A line leaned 45 degrees and turned '
                     '45 more runs parallel to the nozzle\'s axis.'),
        Field('inletLineClocking', 'Inlet line turn clocking', 'float', fold = 'Inlet line', default = 0.0, unit = 'deg',
              showWhen = _inletLineOn,
              help = 'Which way the bend turns, about the way the line left: 0 further toward the forward end, '
                     '90 round the nozzle, 180 back toward the aft end.'),
        Field('inletLineLength', 'Inlet line length', 'float', fold = 'Inlet line', default = 0.05, unit = 'm',
              showWhen = _inletLineOn,
              help = 'Straight run from the bend, or from where the line clears the scroll, to the fitting.'),
        Field('inletLineForce', 'Inlet line force', 'float', fold = 'Inlet line', default = 0.0, unit = 'N',
              showWhen = _inletLineOn,
              help = 'What the rest of the feed system pushes or pulls the fitting with, taken to point the worst '
                     'way. It counts in the structural margins and does not size the line.'),
        Field('inletLineMoment', 'Inlet line moment', 'float', fold = 'Inlet line', default = 0.0, unit = 'N m',
              showWhen = _inletLineOn,
              help = 'What it bends the fitting with, taken the same way. The results give the moment the line '
                     'can take.'),
        Field('makeOutletVolute', 'Generate outlet volute', 'bool', default = False, fold = 'Outlet volute',
              help = 'Build the outlet manifold volute that collects the channels.'),
        Field('outletVoluteCrossSection', 'Outlet cross section', 'choice', fold = 'Outlet volute',
              choices = [('Circle', 'circle'), ('Squircle', 'squarc')], default = 'circle',
              showWhen = _outletVoluteOn, help = 'Cross-section shape of the outlet volute.'),
        Field('outletVoluteAlignment', 'Outlet alignment', 'choice', fold = 'Outlet volute',
              choices = [('Center', 'c'), ('North', 'n'), ('South', 's'), ('Inner', 'i'), ('Outer', 'o'),
                         ('North-inner', 'ni'), ('South-inner', 'si'), ('North-outer', 'no'), ('South-outer', 'so')],
              default = 'i', showWhen = _outletVoluteOn,
              help = 'Which edge of the outlet volute cross section holds still as the scroll '
                     'grows, and so whether the growing sections reach toward the nozzle or away '
                     'from it. Inner grows them outward, clear of the wall.'),
        Field('outletVolutePrintability', 'Outlet printability shaping', 'choice', fold = 'Outlet volute',
              choices = [('Off', 'off'), ('Thick', 'thick'), ('Thin', 'thin'), ('Roof', 'roof')], default = 'off',
              showWhen = _outletVoluteOn,
              help = 'How the outlet scroll is shaped for its overhang. Roof points the crown of the bore and '
                     'its shell at the build direction (Print tilt 0 or 180), so the scroll prints with no '
                     'support inside it. Thick braces the bore inside with a wall and two filleted '
                     'transitions, thin with a wall and a wedge under the crown: circular sections only, '
                     'and not in the fused part.'),
        Field('outletVoluteSkirt', 'Outlet volute skirt', 'bool', default = False, fold = 'Outlet volute',
              showWhen = _outletVoluteOn,
              help = 'Carry the outlet scroll\'s shell down to the jacket at the overhang limit, for a scroll that '
                     'hangs over the part as it prints (Print tilt 0 or 180). The skirt is metal that stays on '
                     'the part, in place of supports that would stand on it and be cut away. A scroll that hangs '
                     'over the plate gets none.'),
        Field('outletVoluteSupportThickness', 'Outlet support thickness', 'floatList', default = 0.75e-3,
              unit = 'm', showWhen = _outletSupportOn, fold = 'Outlet volute',
              help = 'Width of the outlet support\'s wall. One value, or a comma-separated list with '
                     'one per volute cross section to vary it round the scroll. The wall reaches '
                     'its own width into the volute wall to join it, so it must be thinner than '
                     'that wall.'),
        Field('outletVoluteTilt', 'Outlet volute tilt', 'float',
              default = None, unit = 'deg', showWhen = _outletVoluteOn, fold = 'Outlet volute',
              help = 'Tilt of the outlet volute cross section.'),
        Field('outletVoluteAxialOffset', 'Outlet volute axial offset', 'float',
              default = None, unit = 'm', showWhen = _outletVoluteOn, fold = 'Outlet volute',
              help = 'Distance downstream of the injector face at which the outlet flare leaves the wall.'),
        Field('outletVoluteFlareRoverD', 'Outlet flare R/D', 'float',
              default = None, showWhen = _outletVoluteOn, fold = 'Outlet volute',
              help = 'Fillet radius of the turn into the outlet flare, over the jacket depth.'),
        Field('outletVoluteFlareLength', 'Outlet flare length', 'float',
              default = None, unit = 'm', showWhen = _outletVoluteOn, fold = 'Outlet volute',
              help = 'Flare extension length for the outlet channel exit.'),
        Field('outletLineFitting', 'Outlet line', 'choice', fold = 'Outlet line',
              choices = [('Off', 'off'), ('Plain stub', 'stub'), ('Grayloc hub', 'grayloc'),
                         ('37 degree flared end (MS33656)', 'flared'), ('Flange (ASME B16.5)', 'flange')],
              default = 'off', showWhen = _outletVoluteOn,
              help = 'Draw the drain from the outlet volute: a line from the scroll\'s throat, and the fitting it '
                     'ends in. Ring scrolls only. The line\'s loss sets the pressure at the fitting, below '
                     'the scroll\'s. Each fitting\'s dimensions come from its own catalog or standard.'),
        Field('outletLineSize', 'Outlet fitting size', 'choice', fold = 'Outlet line', choices = lineSizeChoices,
              default = None, showWhen = _outletSizedLineOn,
              help = 'The fitting\'s size as its source names it: a Grayloc hub by pipe size, schedule and hub, '
                     'a flared end by its dash size, a flange by pipe size and class. Left to NOVA it is the '
                     'smallest whose bore takes the line and whose rating, in its source\'s steel, is at least '
                     'the line\'s pressure.'),
        Field('outletLineBore', 'Outlet line bore', 'float', fold = 'Outlet line', default = None, unit = 'm',
              showWhen = _outletLineOn,
              help = 'Blank holds the scroll\'s velocity, a bore of sqrt(2) times the throat\'s. A hub and a flared '
                     'end have bores of their own, so the line takes the next one up.'),
        Field('outletLineLean', 'Outlet line lean', 'float', fold = 'Outlet line', default = None, unit = 'deg',
              showWhen = _outletLineOn,
              help = 'The way the line leaves the scroll, from straight out (0) toward the forward end (90). '
                     'Blank leans it to the overhang limit toward the build direction, where it prints with '
                     'nothing inside it.'),
        Field('outletLineTurn', 'Outlet line turn', 'float', fold = 'Outlet line', default = 0.0, unit = 'deg',
              showWhen = _outletLineOn,
              help = 'Angle of the line\'s one bend, 0 for a straight line. A line leaned 45 degrees and turned '
                     '45 more runs parallel to the nozzle\'s axis.'),
        Field('outletLineClocking', 'Outlet line turn clocking', 'float', fold = 'Outlet line', default = 0.0, unit = 'deg',
              showWhen = _outletLineOn,
              help = 'Which way the bend turns, about the way the line left: 0 further toward the forward end, '
                     '90 round the nozzle, 180 back toward the aft end.'),
        Field('outletLineLength', 'Outlet line length', 'float', fold = 'Outlet line', default = 0.05, unit = 'm',
              showWhen = _outletLineOn,
              help = 'Straight run from the bend, or from where the line clears the scroll, to the fitting.'),
        Field('outletLineForce', 'Outlet line force', 'float', fold = 'Outlet line', default = 0.0, unit = 'N',
              showWhen = _outletLineOn,
              help = 'What the rest of the feed system pushes or pulls the fitting with, taken to point the worst '
                     'way. It counts in the structural margins and does not size the line.'),
        Field('outletLineMoment', 'Outlet line moment', 'float', fold = 'Outlet line', default = 0.0, unit = 'N m',
              showWhen = _outletLineOn,
              help = 'What it bends the fitting with, taken the same way. The results give the moment the line '
                     'can take.'),
    ], collapsed = True, note = 'Requires cooling channels to be enabled.', expandWhen = _anyVolute),

    Group('Interface Flanges', [
        Field('injectorFlange', 'Injector flange', 'bool', default = False, showWhen = _coolingOn,
              help = 'Give the jacket\'s forward end the flange it bolts to the injector by. Where the channels climb out '
                     'of the jacket into a volute, the gas side runs on as a neck to a face past the volute. Where the '
                     'jacket ends flat, a collar stands round the shell.'),
        Field('injectorFlangeForce', 'Injector joint force', 'float', default = 0.0, unit = 'N', showWhen = _injectorFlangeOn,
              help = 'Force pulling the joint open besides the gas\'s pressure over the seal.'),
        Field('injectorFlangeMoment', 'Injector joint moment', 'float', default = 0.0, unit = 'N m', showWhen = _injectorFlangeOn,
              help = 'Bending moment on the joint, a gimbaled engine\'s for one.'),
        Field('injectorFlangeStandoff', 'Injector face standoff', 'float', default = None, unit = 'm', showWhen = _injectorFlangeOn,
              help = 'How far ahead of the gas side\'s forward end the sealing face stands. Blank puts it at the nearest '
                     'place that clears the volute and keeps the bolt holes off every passage; a value under that has no '
                     'effect.'),
        Field('extensionFlange', 'Extension flange', 'bool', default = False, showWhen = _coolingOn,
              help = 'Give the jacket\'s aft end the flange it bolts to a nozzle extension by, a collar round the shell '
                     'where the end is flat. An end whose volute stands in the way takes none, since a neck past it '
                     'would stand in the gas uncooled.'),
        Field('extensionFlangeForce', 'Extension joint force', 'float', default = 0.0, unit = 'N', showWhen = _extensionFlangeOn,
              help = 'Force pulling the joint open besides the gas\'s pressure over the seal.'),
        Field('extensionFlangeMoment', 'Extension joint moment', 'float', default = 0.0, unit = 'N m', showWhen = _extensionFlangeOn,
              help = 'Bending moment on the joint, a side load\'s on the extension for one.'),
        Field('flangeSeal', 'Seal', 'choice', choices = [('Metal C-ring', 'cRing'), ('O-ring', 'oRing')], default = 'cRing',
              showWhen = _anyFlange,
              help = 'What closes the joint, in a gland cut into the face. A metal C-ring stands the wall\'s temperature. '
                     'An elastomer O-ring needs a cool one.'),
        Field('flangeSealSection', 'Seal section', 'choice', choices = sealSectionChoices, default = None, showWhen = _anyFlange,
              help = 'The seal\'s section in inches, as its catalog names it. Left to NOVA it is the one the catalog holds '
                     'for the bore.'),
        Field('flangeBoltGrade', 'Bolt grade', 'choice', choices = boltGradeChoices,
              default = 'A453 660', showWhen = _anyFlange,
              help = 'A-286 studs and bolts by ASTM A453 Table 5, or another held grade.'),
        Field('flangeBoltSize', 'Bolt size', 'choice', choices = boltSizeChoices, default = None, showWhen = _anyFlange,
              help = 'Metric coarse thread. Left to NOVA it is the size, M6 or over, whose ring takes the least metal.'),
        Field('flangeBoltCount', 'Bolts', 'int', default = None, showWhen = _anyFlange,
              help = 'How many bolts. Blank takes the count that holds the load and clamps the seal with the least metal.'),
        Field('flangeThickness', 'Ring thickness', 'float', default = None, unit = 'm', showWhen = _anyFlange,
              help = 'Blank takes the least that carries the bolts\' moment and keeps the ring from turning under them.'),
    ]),

    Group('Instrument Ports', [
        Field('instrumentPorts', 'Ports', 'text', default = None, showWhen = _coolingOn,
              help = 'Bosses that pressure taps and thermocouples screw into, as a JSON list. Each is {"on": "outletVolute", '
                     '"clocking": 200, "name": "outlet pressure"}, where "on" is inletVolute, outletVolute, inletLine, '
                     'outletLine or channel. "clocking" is in degrees round the nozzle\'s axis, and a channel\'s port has a '
                     '"station", its axial position from the throat in meters. "measures" is "pressure" or "temperature", '
                     '"standard" J1926 or MS33649, "size" the tube dash size, 4 unless given. "bore" sets the hole in meters '
                     'and "lean" the boss\'s angle from radial. Blank is no port.'),
    ], collapsed = True, note = 'Requires cooling channels to be enabled.', expandWhen = _portsOn),

    Group('Blends', [
        Field('blends', 'Blend the joints', 'bool', default = False, showWhen = _hasJoints,
              help = 'Roll a fillet into every corner where one body stands on another: the volutes and flanges on the jacket, '
                     'the lines on the volutes, the fittings on the lines, the instruments\' bosses on any of them and an extension\'s '
                     'rings on its shell. A roofed bore\'s apex is rounded too. It adds about half a minute to a run and 4 s '
                     'for each boss.'),
        Field('blendStressFactor', 'Stress factor', 'float', default = 2.0, showWhen = _blendsSized,
              help = 'The most a fillet may leave of its corner\'s stress concentration. A lower one asks for larger radii. A '
                     'fillet that hangs over the plate stops at half the largest hole that prints unsupported.'),
        Field('blendRadius', 'Radius', 'float', default = None, unit = 'm', showWhen = _blendsOn,
              help = 'One radius for every fillet. Blank sizes each from its walls and the stress factor.'),
    ]),

    Group('Program Options', [
        Field('partMark', 'Part mark', 'choice', choices = [('None', 'off'), ('Raised', 'raised'), ('Sunk', 'sunk')], default = 'off',
              showWhen = _coolingOn, fold = 'Part mark',
              help = 'Mark the fused part with what it was made from: the NOVA mark, a Data Matrix code, the NOVA version, the '
                     'run\'s identity, the date and a serial. The identity is a hash of this configuration, which is written '
                     'beside the part. A sunk mark is left out where it would leave the jacket\'s ring too thin.'),
        Field('markFace', 'Face', 'choice',
              choices = [('Shell', 'shell'), ('Injector flange rim', 'injectorFlange'), ('Extension flange rim', 'extensionFlange')],
              default = 'shell', showWhen = _markOn, fold = 'Part mark', help = 'What the mark is wrapped onto.'),
        Field('markSerial', 'Serial', 'text', default = None, showWhen = _markOn, fold = 'Part mark',
              help = 'The part\'s serial, up to 12 capital letters, digits, dots, dashes and slashes. I and O are refused, '
                     'since on a part they read as 1 and 0. Blank is none.'),
        Field('markDate', 'Date', 'text', default = None, showWhen = _markOn, fold = 'Part mark',
              help = 'Year-month-day, as 2027-03-15. Blank is the day of the run.'),
        Field('markCode', 'Data Matrix code', 'bool', default = True, showWhen = _markOn, fold = 'Part mark',
              help = 'Put the mark\'s text beside it in a code a reader scans.'),
        Field('markStroke', 'Stroke', 'float', default = 0.5e-3, unit = 'm', showWhen = _markOn, fold = 'Part mark',
              help = 'Width of a line. Everything else in the mark scales with it: the whole mark is 37 strokes high and about '
                     '180 long. 0.5 mm is about the least a powder bed holds, which a coupon should confirm.'),
        Field('markDepth', 'Height or depth', 'float', default = 0.4e-3, unit = 'm', showWhen = _markOn, fold = 'Part mark',
              help = 'How far a raised mark stands off its face, or a sunk one goes into it.'),
        Field('markPosition', 'Position', 'float', default = None, unit = 'm', showWhen = _markOn, fold = 'Part mark',
              help = 'Axial position of its middle from the throat, positive toward the exit. Blank finds the middle of the '
                     'largest clear patch of the face.'),
        Field('markClocking', 'Clocking', 'float', default = None, unit = 'deg', showWhen = _markOn, fold = 'Part mark',
              help = 'Angle of its middle about the nozzle\'s axis, on the instrument ports\' convention. Blank finds it with '
                     'the position.'),
        Field('filename', 'Output name', 'text', default = 'novaRun',
              help = 'Base name for the output folder: <name>Outputs/ beside the export location.'),
        Field('plotsEnabled', 'Plots', 'bool', default = True, hidden = True,
              help = 'Write every figure the run generates. Every GUI run writes them.'),
        Field('export', 'Export data files', 'bool', default = True, hidden = True,
              help = 'Write contour text files, STL and STEP geometry and the pickled nozzle. Every GUI run '
                     'writes them, and Export chooses which are kept.'),
        Field('fusedPart', 'Fused part', 'bool', default = False, showWhen = _coolingOn,
              help = 'Join the jacket, the shrouds, the volute shells and their lines into one solid with the coolant '
                     'passages cut through it, written as STEP for CAD and STL for print preparation. '
                     'OpenCASCADE builds it on the exact surfaces and manifold3d checks it: one network of '
                     'passages, no leak through a wall, the same topology and size in both. It adds two to nine '
                     'minutes to a run, about fifteen with the lines, flanges, fillets, ports and mark on, and '
                     'takes two to six gigabytes while it works. A part that fails a check is not written, and '
                     'the run\'s warnings say why.'),
        Field('printTilt', 'Print tilt', 'float', default = 0.0, unit = 'deg', showWhen = _fusedPartOn,
              fold = 'Print check',
              help = 'Angle between the nozzle axis and the build direction the fused part is checked in. 0 '
                     'stands the exit plane on the plate with the forward end up, 180 the forward end on the '
                     'plate, 90 lays the part on its side.'),
        Field('printClocking', 'Print clocking', 'float', default = 0.0, unit = 'deg', showWhen = _fusedPartOn,
              fold = 'Print check',
              help = 'Which side of the part turns toward the plate as it tilts, about the nozzle axis: 0 is the '
                     'export frame\'s +Z side, where the contour files are drawn, turning right-handed about the '
                     'forward axis.'),
        Field('printOverhangAngle', 'Overhang limit', 'float', default = 45.0, unit = 'deg',
              showWhen = _fusedPartOn, fold = 'Print check',
              help = 'The shallowest angle to the build plate a down-facing surface prints at without support. '
                     'The default is the general L-PBF rule (NASA MSFC, 2020); a coupon in the part\'s alloy sets '
                     'the value for a build.'),
        Field('printUnsupportedHole', 'Largest unsupported hole', 'float', default = 6.35e-3, unit = 'm',
              showWhen = _fusedPartOn, fold = 'Print check',
              help = 'Diameter of the largest horizontal round hole that prints without support, 0.250 in by '
                     'the general rule. An overhang no wider than that hole\'s crown prints as drawn; a wider one '
                     'outside needs a support, and on a passage wall the part will not print.'),
        Field('printSmallestHole', 'Smallest hole', 'float', default = 0.762e-3, unit = 'm',
              showWhen = _fusedPartOn, fold = 'Print check',
              help = 'Diameter of the smallest hole the process holds open, 0.030 in by the general rule. A '
                     'passage narrower than that may close as it prints.'),
        Field('printMachiningStock', 'Machining stock', 'float', default = 0.0, unit = 'm',
              showWhen = _fusedPartOn, fold = 'Print check',
              help = 'Metal added to each flat end face of the jacket, the face on the plate among them, to '
                     'the datum band and flat, and to the sealing surfaces of a line\'s fitting, to be machined off '
                     'after the build. Each end face is squared to the '
                     'axis first. No standard sets the allowance, so none is added unless set.'),
        Field('printDatums', 'Datum features', 'bool', default = False, showWhen = _fusedPartOn, fold = 'Datums',
              help = 'Give the fused part the surfaces it is machined and inspected from: A, the jacket\'s end face '
                     'on the plate; B, a band round the shell that is turned to set the axis; C, a flat on the band '
                     'that the volutes\' ports are clocked from. Needs a Print tilt of 0 or 180 and a plain end '
                     'face on the plate.'),
        Field('datumBandPosition', 'Band position', 'float', default = None, unit = 'm', showWhen = _datumsOn,
              fold = 'Datums',
              help = 'Axial position of the middle of the datum band, from the throat, positive toward the exit. '
                     'Blank sets it in the middle of the longest cylinder on the shell clear of the volutes.'),
        Field('datumBandWidth', 'Band width', 'float', default = 10.0e-3, unit = 'm', showWhen = _datumsOn,
              fold = 'Datums', help = 'Length of the datum band\'s turned land along the axis.'),
        Field('datumBandHeight', 'Band height', 'float', default = 3.0e-3, unit = 'm', showWhen = _datumsOn,
              fold = 'Datums',
              help = 'How far the finished datum band stands off the shell. The flat is half of it deep.'),
        Field('datumFlatClocking', 'Flat clocking', 'float', default = None, unit = 'deg', showWhen = _datumsOn,
              fold = 'Datums',
              help = 'The side the datum flat faces, about the nozzle axis on the print clocking\'s convention. '
                     'Blank faces it along the outlet volute\'s throat, the inlet\'s without an outlet volute.'),
    ]),
]

def allFields() -> list:

    '''

    Every Field across all groups, in form order, including synthetic helpers and the members of
    each Selector.

    '''

    flat = []
    for group in groups:
        for item in group.fields:
            flat += item.members if isinstance(item, Selector) else [item]
    return flat

def _applyShippedDefaults() -> None:

    '''

    Make the shipped nozzle the form's default.

    A fresh form, and Reset to example, then build exactly the design the backend builds with no
    configuration given, rather than a second nozzle maintained by hand beside it. A key the file
    leaves out keeps the default written in its Field, and an unreadable file leaves every default
    as written.

    '''

    try:
        with open(shippedConfigPath, encoding = 'utf-8') as handle:
            shipped = json.load(handle)
    except (OSError, ValueError):
        return

    for spec in allFields():
        if not spec.synthetic and spec.key in shipped:
            spec.default = shipped[spec.key]

_applyShippedDefaults()

# Complete configurations of other engines, shipped beside the reference nozzle
examplesFolder = os.path.join(os.path.dirname(shippedConfigPath), 'examples')

def exampleConfigs() -> list:

    '''

    The shipped example engines, as (title, path) pairs in title order. A file's title is its
    `_title` key, or its name where it has none; an unreadable file is left out.

    '''

    examples = []
    if not os.path.isdir(examplesFolder):
        return examples
    for name in sorted(os.listdir(examplesFolder)):
        if not name.endswith('.json'):
            continue
        path = os.path.join(examplesFolder, name)
        try:
            with open(path, encoding = 'utf-8') as handle:
                title = json.load(handle).get('_title') or os.path.splitext(name)[0]
        except (OSError, ValueError):
            continue
        examples.append((title, path))
    return sorted(examples)

def defaultConfig() -> dict:

    '''

    A complete config dictionary with every real key set to its default, which is the shipped
    nozzle's value. Blank numeric and text fields resolve to None, which NOVA reads as 'not
    specified'. Choice fields hold their backend value, not the label. Synthetic form-only
    helpers are excluded.

    '''

    return {f.key: f.default for f in allFields() if not f.synthetic}
