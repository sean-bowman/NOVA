
# -- Renderer-Independent Figure Data -- #

'''

Every plotting concern outside the GUI, in one place: what a figure shows, and how both
backends draw it.

NOVA draws every result figure twice. Matplotlib renders the static image: the PNGs written
beside a run, the feature showcase's documentation figures, and the GUI's static views and Save
PNG. Plotly renders the interactive HTML companion opened in a browser, since it pans, zooms and
reads values off a mesh far better than a static image can. Both are required dependencies. Neither displays anything:
the Matplotlib figures are built without pyplot and saved, and plotly writes its HTML without
opening a browser.

Rather than write each figure twice, the extractors pull the arrays and labels off a Nozzle into
a plain dataclass that neither library appears in, and each backend's renderers draw from that
one description. A figure is described once, and the two renderings cannot drift. The GUI draws
its static contour, near-wall and field views through the Matplotlib renderers here, so a run's
PNGs and the views the GUI shows of the same run are one drawing.

Every figure a run can produce is built here, including the 3D assembly views that have no
Matplotlib counterpart: the volute assembly and the channel mesh and jacket. Those skip the
two-stage extractor-then-renderer split, since there is only one renderer to keep in step with,
and build the plotly figure directly off a Nozzle. The modules that generate the geometry those figures describe call in
here rather than building a figure themselves, so what a module computes and what it draws stay
in two different files.

Author: Sean Bowman
Date:   08/28/2026

'''

import os
from dataclasses import dataclass, field

import numpy as np
from matplotlib.figure import Figure
import plotly.graph_objects as go
from plotly.colors import sample_colorscale
from plotly.offline import plot as _writePlotlyFigure

from . import palette as figurePalette
from .geometryTools import DCM, revolveContour, sizedThroatRadius, throatAxialPosition, throatWall

def _color(name: str) -> str:

    '''

    A color of the mode figures are being drawn in, by its name in `NOVA.palette`. Read at draw
    time rather than bound at import, so a change of mode reaches every figure drawn after it.

    '''

    return figurePalette.colors()[name]

#--------------------------------------------------------------------------------------------------------------------------#
# -- Figure descriptions -- #
#--------------------------------------------------------------------------------------------------------------------------#

@dataclass
class ContourFigure:

    '''

    Axisymmetric wall contour, mirrored about the axis.

    '''

    x: np.ndarray                                                        # [m]
    r: np.ndarray                                                        # [m]
    xRegen: np.ndarray = field(default_factory = lambda: np.array([]))   # [m]
    rRegen: np.ndarray = field(default_factory = lambda: np.array([]))   # [m]
    throatX: float = 0.0                                                 # [m]
    throatRadius: float = 0.0                                            # [m]
    exitRadius: float = 0.0                                              # [m]
    length: float = 0.0                                                  # [m]
    title: str = 'Nozzle contour'

@dataclass
class NearWallFigure:

    '''

    Near-wall exhaust state along the axis: static temperature, static pressure, Mach number.

    '''

    axis: np.ndarray                               # [m]
    temperature: np.ndarray                        # [K]
    pressure: np.ndarray                           # [Pa]
    mach: np.ndarray                               # [-]
    title: str = 'Near-wall exhaust state'

@dataclass
class RevolvedFigure:

    '''

    Surface of revolution of the wall contour, with cooling channel centerlines when a jacket
    was generated.

    '''

    x: np.ndarray                                                          # [m]
    r: np.ndarray                                                          # [m]
    sweepDeg: float = 300.0                                                # [deg]
    channelX: np.ndarray = field(default_factory = lambda: np.array([]))   # [m]
    channelY: np.ndarray = field(default_factory = lambda: np.array([]))   # [m]
    channelZ: np.ndarray = field(default_factory = lambda: np.array([]))   # [m]
    title: str = 'Revolved contour'

@dataclass
class FieldFigure:

    '''

    A scalar field over the method-of-characteristics mesh.

    The mesh is curvilinear and arrives as a list of 2-D blocks with NaN padding, which is why
    the values travel alongside the coordinates rather than on a regular grid.

    '''

    xBlocks: list                                  # [m], list of 2-D arrays
    rBlocks: list                                  # [m]
    valueBlocks: list                              # field units
    wallX: np.ndarray                              # [m]
    wallR: np.ndarray                              # [m]
    label: str = ''
    colorscale: str = 'mach'                       # a NOVA.palette colormap name
    title: str = ''

@dataclass
class PlumeFigure:

    '''

    Exhaust plume structure drawn against the nozzle contour.

    The boundary is the station march's computed constant-pressure streamline when one was
    solved, and the correlated sinusoid when it was not; `boundarySource` says which, because the
    two are different kinds of claim. The plume's Mach field comes with the marched boundary and
    is empty otherwise. The nozzle's own Mach field to the lip, the chamber's one-dimensional
    answer and the characteristic mesh, comes whenever the run kept them, so the plume is drawn as
    the continuation of the flow inside the wall. `machRange` spans the supersonic flow, nozzle and
    plume together, so the chamber sits at the bottom color. The cell spacing and the Mach disk
    are always correlations, since the march is isentropic and describes no shock.

    `massDriftWorst` travels with the field and belongs on the figure whatever its value: it is
    the only thing separating a plume shape worth reading from one that is merely drawn.

    '''

    wallX: np.ndarray                              # [m], nozzle contour
    wallR: np.ndarray                              # [m]
    boundaryX: np.ndarray                          # [m], plume boundary
    boundaryR: np.ndarray                          # [m]
    cellX: np.ndarray                              # [m], shock cell node positions
    machDiskX: float = 0.0                         # [m]
    machDiskDiameter: float = 0.0                  # [m]
    machDiskPresent: bool = False
    jetType: str = ''
    summary: str = ''
    notes: list = field(default_factory = list)
    title: str = 'Exhaust plume structure'

    boundarySource: str = 'correlated'             # 'marched' or 'correlated'
    fieldX: np.ndarray = field(default_factory = lambda: np.array([]))      # [m], station nodes
    fieldR: np.ndarray = field(default_factory = lambda: np.array([]))      # [m]
    fieldMach: np.ndarray = field(default_factory = lambda: np.array([]))   # [-]
    massDriftWorst: float = float('nan')           # [%], flux departure from the exit plane
    trustworthy: bool = False                      # whether that drift is inside tolerance
    reachMarched: float = 0.0                      # [-], lip radii the march covered
    lipX: float = float('nan')                     # [m], where the wall ends and the plume begins
    interiorX: np.ndarray = field(default_factory = lambda: np.array([]))   # [m], chamber and mesh nodes to the lip
    interiorR: np.ndarray = field(default_factory = lambda: np.array([]))   # [m]
    interiorMach: np.ndarray = field(default_factory = lambda: np.array([]))  # [-]
    machRange: tuple = (float('nan'), float('nan'))  # (lowest, highest) [-] of the supersonic flow

@dataclass
class StitchedFieldFigure:

    '''

    One flow quantity from the injector face to the exit plane, the way the solve knows it.

    Upstream of the throat no characteristic is solved: the flow is subsonic and the mesh starts at
    the throat. There the field is the quasi one-dimensional answer, one value per station held
    across the radius, on a structured grid from the axis to the wall. Downstream it is the
    characteristic mesh, clipped to the wall that is built: the mesh of a truncated contour runs on
    to the full ideal exit, past the exit plane of the delivered nozzle. The seam at the throat is
    kept rather than blended, because the two sides are different kinds of answer.

    '''

    upstreamX: np.ndarray                          # [m], 2-D grid, axis to wall, injector face to throat
    upstreamR: np.ndarray                          # [m]
    upstreamValues: np.ndarray                     # field units, on the same grid
    meshX: np.ndarray                              # [m], characteristic nodes, throat to exit plane
    meshR: np.ndarray                              # [m]
    meshValues: np.ndarray                         # field units
    wallX: np.ndarray                              # [m], with a station on the throat plane
    wallR: np.ndarray                              # [m]
    throatX: float = 0.0                           # [m], the throat plane
    exitX: float = 0.0                             # [m]
    label: str = ''
    colorscale: str = 'mach'                       # a NOVA.palette colormap name
    logarithmic: bool = False                      # pressure falls three orders of magnitude
    title: str = ''

@dataclass
class PlumeSceneFigure:

    '''

    The nozzle and its plume as one Mach field: the chamber's one-dimensional answer, the contour's
    characteristic mesh to the exit plane, and the station march past it, with the wall and the
    solved plume boundary that enclose them.

    The three are kept as one set of nodes so they shade as one field; drawn as three they leave a
    hairline of background at the throat and at the exit plane. `machRange` spans the supersonic
    flow either side of the lip, so the plume keeps the whole color scale and the chamber, far below
    it, sits at the bottom color.

    '''

    nodeX: np.ndarray                              # [m]
    nodeR: np.ndarray                              # [m]
    nodeMach: np.ndarray                           # [-]
    machRange: tuple                               # (lowest, highest) [-] of the supersonic flow
    wallX: np.ndarray                              # [m]
    wallR: np.ndarray                              # [m]
    boundaryX: np.ndarray                          # [m], solved plume boundary
    boundaryR: np.ndarray                          # [m]
    lipX: float = 0.0                              # [m]
    lipRadius: float = 0.0                         # [m]
    reach: float = 0.0                             # [-], lip radii the march covered
    lipPressureRatio: float = float('nan')         # [-]
    ambientPressure: float = float('nan')          # [Pa]
    massDriftWorst: float = float('nan')           # [%]
    trustworthy: bool = False
    cellX: np.ndarray = field(default_factory = lambda: np.array([]))   # [m], correlated shock cells
    machDiskX: float = 0.0                         # [m], correlated
    machDiskDiameter: float = 0.0                  # [m]
    machDiskPresent: bool = False

#--------------------------------------------------------------------------------------------------------------------------#
# -- Extractors -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _asArray(value) -> np.ndarray:

    '''

    Coerce a Nozzle attribute to a float array, tolerating the empty-list placeholders the
    class uses before a stage has run.

    '''

    try:
        return np.asarray(value, dtype = float)
    except (TypeError, ValueError):
        return np.array([])

def contourFigure(nozzle):

    '''

    Wall contour description, or None when no contour has been generated.

    '''

    x = _asArray(getattr(nozzle, 'xNozzleWall', []))
    r = _asArray(getattr(nozzle, 'rNozzleWall', []))
    if x.size == 0 or r.size != x.size:
        return None

    xRegen = _asArray(getattr(nozzle, 'xRegenNozzle', []))
    rRegen = _asArray(getattr(nozzle, 'rRegenNozzle', []))
    if xRegen.size == x.size or rRegen.size != xRegen.size:
        # A regen split spanning the whole contour is not a split worth drawing.
        xRegen = rRegen = np.array([])

    # The throat line sits on the throat plane and its label carries the throat the contour was
    # sized to: a resampled wall has no station exactly at the throat, and its smallest station
    # sits several millimeters off the plane and reads about half a percent wide
    return ContourFigure(
        x = x, r = r, xRegen = xRegen, rRegen = rRegen,
        throatX = throatAxialPosition(x, r),
        throatRadius = sizedThroatRadius(r, getattr(nozzle, 'nozzleScalingFactor', None)),
        exitRadius = float(r[-1]), length = float(x[-1] - x[0]),
    )

def nearWallFigure(nozzle):

    '''

    Near-wall exhaust state description, or None when the flow solve did not run.

    '''

    x = _asArray(getattr(nozzle, 'xNozzleWall', []))
    temperature = _asArray(getattr(nozzle, 'nozzleNearWallTemperature', []))
    pressure = _asArray(getattr(nozzle, 'nozzleNearWallPressure', []))
    mach = _asArray(getattr(nozzle, 'nozzleNearWallMachNumber', []))
    if x.size == 0 or temperature.size == 0:
        return None

    axis = np.linspace(x[0], x[-1], temperature.size)
    if pressure.size != temperature.size:
        pressure = np.full(temperature.size, np.nan)
    if mach.size != temperature.size:
        mach = np.full(temperature.size, np.nan)
    return NearWallFigure(axis = axis, temperature = temperature, pressure = pressure, mach = mach)

def revolvedFigure(nozzle, sweepDeg: float = 300.0):

    '''

    Surface-of-revolution description, or None when no contour has been generated.

    '''

    x = _asArray(getattr(nozzle, 'xNozzleWall', []))
    r = _asArray(getattr(nozzle, 'rNozzleWall', []))
    if x.size == 0 or r.size != x.size:
        return None

    channelX = _asArray(getattr(nozzle, 'xChannelCenterline3D', []))
    channelY = _asArray(getattr(nozzle, 'yChannelCenterline3D', []))
    channelZ = _asArray(getattr(nozzle, 'zChannelCenterline3D', []))
    if not (channelX.size and channelX.shape == channelY.shape == channelZ.shape):
        channelX = channelY = channelZ = np.array([])

    return RevolvedFigure(x = x, r = r, sweepDeg = sweepDeg,
                          channelX = channelX, channelY = channelY, channelZ = channelZ)

def plumeFigure(nozzle):

    '''

    Plume structure description, or None when no plume was computed (no ambient pressure was
    given, or the contour is unavailable).

    '''

    structure = getattr(nozzle, 'nozzlePlumeStructure', None)
    if structure is None:
        return None

    wallX = _asArray(getattr(nozzle, 'xNozzleWall', []))
    wallR = _asArray(getattr(nozzle, 'rNozzleWall', []))

    summary = (f"{structure.jetType}   Pe/Pa {structure.exitPressureRatio:.2f}   "
               f"NPR {structure.nozzlePressureRatio:.1f}   Mj {structure.fullyExpandedMach:.2f}   "
               f"cell {structure.shockCellLength * 1e3:.0f} mm")
    notes = list(structure.notes)

    # The marched boundary is preferred wherever one exists, because it is a solved streamline
    # rather than an interpolated shape. Where the march refused, on a conical contour or outside
    # its envelope, the correlated boundary is what there is and the figure says so.
    field = getattr(nozzle, 'nozzlePlumeField', None)
    marched = field is not None and getattr(field, 'solved', False) and field.boundaryX.size > 1

    # The flow inside the wall to the lip, which the plume continues, whichever boundary is drawn
    lipX = float(field.lipX) if marched else float(getattr(structure, 'lipX', 0.0) or 0.0)
    if not lipX and wallX.size:
        lipX = float(np.max(wallX))
    blocks = _nozzleInterior(nozzle, lipX)
    interior = dict(lipX = lipX,
                    interiorX = np.concatenate([x for x, _, _, _ in blocks]) if blocks else np.array([]),
                    interiorR = np.concatenate([r for _, r, _, _ in blocks]) if blocks else np.array([]),
                    interiorMach = np.concatenate([mach for _, _, mach, _ in blocks]) if blocks else np.array([]))
    supersonic = [mach for _, _, mach, isSupersonic in blocks if isSupersonic and mach.size]
    if marched and np.size(field.nodeMach):
        supersonic.append(np.asarray(field.nodeMach, dtype = float))
    if supersonic:
        joined = np.concatenate(supersonic)
        interior['machRange'] = (float(np.nanmin(joined)), float(np.nanmax(joined)))

    if marched:
        reach = ((field.solvedTo - field.lipX) / field.lipRadius
                 if field.lipRadius > 0.0 else 0.0)
        summary += (f"   marched {reach:.1f} lip radii   "
                    f"mass drift {field.massDriftWorst:+.2f} %")
        notes = list(field.notes) + notes
        return PlumeFigure(
            wallX = wallX, wallR = wallR,
            boundaryX = field.boundaryX, boundaryR = field.boundaryR,
            cellX = structure.cellX,
            machDiskX = structure.machDiskX,
            machDiskDiameter = structure.machDiskDiameter,
            machDiskPresent = structure.machDiskPresent,
            jetType = structure.jetType,
            summary = summary,
            notes = notes,
            boundarySource = 'marched',
            fieldX = field.nodeX, fieldR = field.nodeR, fieldMach = field.nodeMach,
            massDriftWorst = field.massDriftWorst,
            trustworthy = bool(field.trustworthy),
            reachMarched = reach,
            **interior,
        )

    if field is not None and field.notes:
        notes = list(field.notes) + notes
    summary += '   boundary correlated, not solved'

    return PlumeFigure(
        wallX = wallX, wallR = wallR,
        boundaryX = structure.boundaryX, boundaryR = structure.boundaryR,
        cellX = structure.cellX,
        machDiskX = structure.machDiskX,
        machDiskDiameter = structure.machDiskDiameter,
        machDiskPresent = structure.machDiskPresent,
        jetType = structure.jetType,
        summary = summary,
        notes = notes,
        **interior,
    )

# Quantity key -> (Nozzle attribute, color bar label, plotly colorscale, figure title)
fieldDefinitions = {
    'mach':        ('allMachNumbers',  'Mach number [-]',  'mach',        'Mach contours'),
    'pressure':    ('allPressures',    'Pressure [Pa]',    'pressure',    'Pressure contours'),
    'temperature': ('allTemperatures', 'Temperature [K]',  'temperature', 'Temperature contours'),
}

def fieldFigure(nozzle, quantity: str):

    '''

    Scalar field over the characteristic mesh, or None when the mesh was not retained (a
    conical diverging section never builds one).

    Parameters:
    -----------
    quantity : str
        One of 'mach', 'pressure', 'temperature'

    '''

    if quantity not in fieldDefinitions:
        raise KeyError(f'fieldFigure has no definition for {quantity!r}. '
                       f'Available: {sorted(fieldDefinitions)}')
    attribute, label, colorscale, title = fieldDefinitions[quantity]

    xPoints = getattr(nozzle, 'allXPoints', None)
    rPoints = getattr(nozzle, 'allRPoints', None)
    values = getattr(nozzle, attribute, None)
    if xPoints is None or rPoints is None or values is None:
        return None

    scale = float(getattr(nozzle, 'nozzleScalingFactor', 1.0) or 1.0)
    xBlocks, rBlocks, valueBlocks = [], [], []
    for index in range(min(len(xPoints), len(rPoints), len(values))):
        blockX = np.asarray(xPoints[index], dtype = float) * scale
        blockR = np.asarray(rPoints[index], dtype = float) * scale
        blockValue = np.asarray(values[index], dtype = float)
        if blockX.size and blockX.shape == blockR.shape == blockValue.shape:
            xBlocks.append(blockX)
            rBlocks.append(blockR)
            valueBlocks.append(blockValue)
    if not xBlocks:
        return None

    return FieldFigure(
        xBlocks = xBlocks, rBlocks = rBlocks, valueBlocks = valueBlocks,
        wallX = _asArray(getattr(nozzle, 'xNozzleWall', [])),
        wallR = _asArray(getattr(nozzle, 'rNozzleWall', [])),
        label = label, colorscale = colorscale, title = title,
    )

def _meshNodes(nozzle, attribute: str):

    '''

    Every finite node of the characteristic mesh as flat arrays, in metres: x, r and the named
    quantity. None when the mesh was not kept.

    '''

    xPoints = getattr(nozzle, 'allXPoints', None)
    rPoints = getattr(nozzle, 'allRPoints', None)
    values = getattr(nozzle, attribute, None)
    if xPoints is None or rPoints is None or values is None:
        return None

    # The mesh is stored in the solve's own normalized coordinates
    scale = float(getattr(nozzle, 'nozzleScalingFactor', 1.0) or 1.0)
    xs, rs, vs = [], [], []
    for xBlock, rBlock, valueBlock in zip(xPoints, rPoints, values):
        xBlock = np.asarray(xBlock, dtype = float).ravel() * scale
        rBlock = np.asarray(rBlock, dtype = float).ravel() * scale
        valueBlock = np.asarray(valueBlock, dtype = float).ravel()
        if not (xBlock.size and xBlock.shape == rBlock.shape == valueBlock.shape):
            continue
        keep = np.isfinite(xBlock) & np.isfinite(rBlock) & np.isfinite(valueBlock)
        xs.append(xBlock[keep])
        rs.append(rBlock[keep])
        vs.append(valueBlock[keep])
    if not xs:
        return None

    return np.concatenate(xs), np.concatenate(rs), np.concatenate(vs)

def _throatWall(nozzle):

    '''

    The run's wall with a station at the throat: (x, r, throat index) in meters, or None when the
    run has no wall.

    The throat station sits on the throat plane at the radius the contour was sized to
    (`geometryTools.throatWall`), so the one-dimensional field ends where the mesh starts.

    '''

    return throatWall(_asArray(getattr(nozzle, 'xNozzleWall', [])), _asArray(getattr(nozzle, 'rNozzleWall', [])),
                      getattr(nozzle, 'nozzleScalingFactor', None))

def _chamberField(nozzle):

    '''

    The quasi one-dimensional field from the injector face to the throat plane, as 2-D grids keyed
    'x', 'r', 'mach', 'pressure' and 'temperature'. None when the chamber state is not available.

    '''

    from .characteristics import CharacteristicGas
    from .contour import quasiOneDimensionalField

    wall = _throatWall(nozzle)
    if wall is None:
        return None
    wallX, wallR, throat = wall
    if throat < 1:
        return None

    try:
        gas = CharacteristicGas(nozzle.chamberGamma, nozzle.chamberRGasConstant,
                                nozzle.chamberStagnationTemperature)
        return quasiOneDimensionalField(wallX[:throat + 1], wallR[:throat + 1], gas, nozzle.chamberPressure,
                                        throatRadius = wallR[throat], branch = 'subsonic')
    except (AttributeError, TypeError, ValueError):
        return None

def _nozzleInterior(nozzle, lipX: float) -> list:

    '''

    The Mach field inside the wall to the lip, the flow a plume continues: the chamber's quasi
    one-dimensional answer to the throat, painted across the radius, and the characteristic mesh
    from the throat to the lip. A list of (x, r, mach, supersonic) blocks in meters, empty when the
    run kept neither.

    '''

    blocks = []
    chamber = _chamberField(nozzle)
    if chamber is not None:
        blocks.append((chamber['x'].ravel(), chamber['r'].ravel(), np.asarray(chamber['mach']).ravel(), False))
    mesh = _meshNodes(nozzle, 'allMachNumbers')
    if mesh is not None:
        meshX, meshR, meshMach = mesh
        keep = meshX <= lipX
        blocks.append((meshX[keep], meshR[keep], meshMach[keep], True))

    return blocks

def stitchedFieldFigure(nozzle, quantity: str):

    '''

    A flow quantity from the injector face to the exit plane: the one-dimensional chamber and
    converging section, then the characteristic mesh clipped to the delivered wall. None when the
    mesh was not kept, which a conical diverging section never does.

    Parameters:
    -----------
    quantity : str
        One of 'mach', 'pressure', 'temperature'

    '''

    if quantity not in fieldDefinitions:
        raise KeyError(f'stitchedFieldFigure has no definition for {quantity!r}. '
                       f'Available: {sorted(fieldDefinitions)}')
    attribute, label, colorscale, title = fieldDefinitions[quantity]

    wall = _throatWall(nozzle)
    nodes = _meshNodes(nozzle, attribute)
    if nodes is None or wall is None:
        return None

    wallX, wallR, throat = wall
    throatX, exitX = float(wallX[throat]), float(wallX[-1])
    meshX, meshR, meshValues = nodes
    inside = (meshX >= throatX) & (meshX <= exitX)

    chamber = _chamberField(nozzle)
    if chamber is not None:
        upstreamX, upstreamR, upstreamValues = chamber['x'], chamber['r'], np.asarray(chamber[quantity], dtype = float)
    else:
        upstreamX = upstreamR = upstreamValues = np.empty((0, 0))

    titles = {'mach': 'Mach number', 'pressure': 'Static pressure', 'temperature': 'Static temperature'}
    return StitchedFieldFigure(
        upstreamX = upstreamX, upstreamR = upstreamR, upstreamValues = upstreamValues,
        meshX = meshX[inside], meshR = meshR[inside], meshValues = meshValues[inside],
        wallX = wallX, wallR = wallR, throatX = throatX, exitX = exitX,
        label = label, colorscale = colorscale, logarithmic = quantity == 'pressure',
        title = f'{titles[quantity]} from the injector face to the exit plane',
    )

def plumeSceneFigure(nozzle):

    '''

    The nozzle and its marched plume as one Mach field, or None when the station march did not
    solve (no reach was asked for, or the operating point was outside its envelope).

    '''

    plume = getattr(nozzle, 'nozzlePlumeField', None)
    if plume is None or not getattr(plume, 'solved', False) or np.size(plume.nodeX) < 4:
        return None

    wallX = _asArray(getattr(nozzle, 'xNozzleWall', []))
    wallR = _asArray(getattr(nozzle, 'rNozzleWall', []))
    if wallX.size < 3 or wallR.size != wallX.size:
        return None

    blocks = _nozzleInterior(nozzle, plume.lipX)
    blocks.append((np.asarray(plume.nodeX, dtype = float), np.asarray(plume.nodeR, dtype = float),
                   np.asarray(plume.nodeMach, dtype = float), True))

    supersonic = np.concatenate([mach for _, _, mach, isSupersonic in blocks if isSupersonic])
    structure = getattr(nozzle, 'nozzlePlumeStructure', None)
    reach = (plume.solvedTo - plume.lipX) / plume.lipRadius if plume.lipRadius > 0.0 else 0.0

    return PlumeSceneFigure(
        nodeX = np.concatenate([x for x, _, _, _ in blocks]),
        nodeR = np.concatenate([r for _, r, _, _ in blocks]),
        nodeMach = np.concatenate([mach for _, _, mach, _ in blocks]),
        machRange = (float(np.nanmin(supersonic)), float(np.nanmax(supersonic))),
        wallX = wallX, wallR = wallR,
        boundaryX = np.asarray(plume.boundaryX, dtype = float), boundaryR = np.asarray(plume.boundaryR, dtype = float),
        lipX = float(plume.lipX), lipRadius = float(plume.lipRadius), reach = float(reach),
        lipPressureRatio = float(plume.lipPressureRatio),
        ambientPressure = float(getattr(nozzle, 'plumeAmbientPressure', float('nan')) or float('nan')),
        massDriftWorst = float(plume.massDriftWorst), trustworthy = bool(plume.trustworthy),
        cellX = _asArray(getattr(structure, 'cellX', [])) if structure is not None else np.array([]),
        machDiskX = float(getattr(structure, 'machDiskX', 0.0) or 0.0) if structure is not None else 0.0,
        machDiskDiameter = float(getattr(structure, 'machDiskDiameter', 0.0) or 0.0) if structure is not None else 0.0,
        machDiskPresent = bool(getattr(structure, 'machDiskPresent', False)) if structure is not None else False,
    )

#--------------------------------------------------------------------------------------------------------------------------#
# -- Plotly renderers -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _baseLayout(title: str, xLabel: str, yLabel: str) -> dict:

    '''

    Layout in the active figure mode, with the color bar laid horizontally under the plot so a
    wide axisymmetric figure keeps the full figure width.

    '''

    return dict(
        title = dict(text = title, font = dict(color = _color('text'), size = 16)),
        paper_bgcolor = _color('surface'),
        plot_bgcolor = _color('bg'),
        font = dict(color = _color('text'), family = 'Segoe UI, Inter, sans-serif'),
        xaxis = dict(title = xLabel, gridcolor = _color('border'), zerolinecolor = _color('border'),
                     linecolor = _color('border')),
        yaxis = dict(title = yLabel, gridcolor = _color('border'), zerolinecolor = _color('border'),
                     linecolor = _color('border')),
        margin = dict(l = 70, r = 30, t = 60, b = 60),
    )

def plotlyContour(data: ContourFigure):

    '''

    Interactive wall contour, or None without plotly.

    '''

    if data is None:
        return None

    figure = go.Figure()
    figure.add_trace(go.Scatter(x = data.x, y = data.r, mode = 'lines', name = 'Wall contour',
                                line = dict(color = _color('accent'), width = 2),
                                hovertemplate = 'x %{x:.4f} m<br>r %{y:.4f} m<extra></extra>'))
    figure.add_trace(go.Scatter(x = data.x, y = -data.r, mode = 'lines', showlegend = False,
                                line = dict(color = _color('accent'), width = 2),
                                hoverinfo = 'skip'))
    if data.xRegen.size:
        figure.add_trace(go.Scatter(x = data.xRegen, y = data.rRegen, mode = 'lines',
                                    name = 'Regen-cooled portion',
                                    line = dict(color = _color('green'), width = 3)))
        figure.add_trace(go.Scatter(x = data.xRegen, y = -data.rRegen, mode = 'lines',
                                    showlegend = False, hoverinfo = 'skip',
                                    line = dict(color = _color('green'), width = 3)))

    figure.add_vline(x = data.throatX, line = dict(color = _color('textMuted'), width = 1, dash = 'dash'))
    figure.add_annotation(x = data.throatX, y = data.throatRadius,
                          text = f'throat r = {data.throatRadius * 1e3:.1f} mm',
                          showarrow = False, yshift = 18, font = dict(color = _color('textMuted'), size = 11))
    figure.add_annotation(x = data.x[-1], y = data.exitRadius,
                          text = f'exit r = {data.exitRadius * 1e3:.1f} mm',
                          showarrow = False, yshift = 18, xanchor = 'right',
                          font = dict(color = _color('textMuted'), size = 11))

    layout = _baseLayout(f'{data.title}   (length {data.length * 1e3:.0f} mm)',
                         'Nozzle axis [m]', 'Radius [m]')
    layout['yaxis']['scaleanchor'] = 'x'
    layout['yaxis']['scaleratio'] = 1
    layout['legend'] = dict(bgcolor = _color('surface'), bordercolor = _color('border'), borderwidth = 1)
    figure.update_layout(**layout)
    return figure

def plotlyNearWall(data: NearWallFigure):

    '''

    Interactive three-panel near-wall state, or None without plotly.

    '''

    if data is None:
        return None

    from plotly.subplots import make_subplots

    figure = make_subplots(rows = 3, cols = 1, shared_xaxes = True, vertical_spacing = 0.05,
                           subplot_titles = ('Static temperature', 'Static pressure', 'Mach number'))
    figure.add_trace(go.Scatter(x = data.axis, y = data.temperature, mode = 'lines', name = 'T',
                                line = dict(color = _color('accent'))), row = 1, col = 1)
    figure.add_trace(go.Scatter(x = data.axis, y = data.pressure / 1e5, mode = 'lines', name = 'P',
                                line = dict(color = _color('blue'))), row = 2, col = 1)
    figure.add_trace(go.Scatter(x = data.axis, y = data.mach, mode = 'lines', name = 'M',
                                line = dict(color = _color('green'))), row = 3, col = 1)

    figure.update_yaxes(title_text = 'T [K]', row = 1, col = 1)
    figure.update_yaxes(title_text = 'P [bar]', row = 2, col = 1)
    figure.update_yaxes(title_text = 'Mach [-]', row = 3, col = 1)
    figure.update_xaxes(title_text = 'Nozzle axis [m]', row = 3, col = 1)
    figure.update_xaxes(gridcolor = _color('border'), linecolor = _color('border'))
    figure.update_yaxes(gridcolor = _color('border'), linecolor = _color('border'))
    figure.update_layout(
        title = dict(text = data.title, font = dict(color = _color('text'), size = 16)),
        paper_bgcolor = _color('surface'), plot_bgcolor = _color('bg'),
        font = dict(color = _color('text'), family = 'Segoe UI, Inter, sans-serif'),
        showlegend = False, margin = dict(l = 70, r = 30, t = 70, b = 60), height = 780,
    )
    for annotation in figure.layout.annotations:
        annotation.font.color = _color('text')
    return figure

def plotlyRevolved(data: RevolvedFigure):

    '''

    Interactive surface of revolution, or None without plotly.

    '''

    if data is None:
        return None

    theta = np.linspace(0.0, np.radians(data.sweepDeg), 80)
    thetaGrid, xGrid = np.meshgrid(theta, data.x)
    rGrid = np.tile(data.r.reshape(-1, 1), (1, theta.size))

    figure = go.Figure()
    figure.add_trace(go.Surface(
        x = xGrid, y = rGrid * np.cos(thetaGrid), z = rGrid * np.sin(thetaGrid),
        surfacecolor = rGrid, colorscale = [[0.0, _color('accent')], [1.0, _color('blue')]],
        showscale = False, opacity = 0.85, name = 'Wall',
        hovertemplate = 'x %{x:.3f} m<extra></extra>',
    ))

    if data.channelX.size:
        lines = data.channelX.reshape(data.channelX.shape[0], -1) if data.channelX.ndim > 1 \
            else data.channelX.reshape(1, -1)
        yLines = data.channelY.reshape(lines.shape)
        zLines = data.channelZ.reshape(lines.shape)
        for index in range(lines.shape[0]):
            figure.add_trace(go.Scatter3d(
                x = lines[index], y = yLines[index], z = zLines[index],
                mode = 'lines', line = dict(color = _color('green'), width = 3),
                showlegend = index == 0, name = 'Channel centerlines',
            ))

    figure.update_layout(
        title = dict(text = data.title, font = dict(color = _color('text'), size = 16)),
        paper_bgcolor = _color('surface'),
        font = dict(color = _color('text'), family = 'Segoe UI, Inter, sans-serif'),
        scene = dict(
            xaxis = dict(title = 'Axis [m]', backgroundcolor = _color('bg'),
                         gridcolor = _color('border'), color = _color('text')),
            yaxis = dict(title = 'Y [m]', backgroundcolor = _color('bg'),
                         gridcolor = _color('border'), color = _color('text')),
            zaxis = dict(title = 'Z [m]', backgroundcolor = _color('bg'),
                         gridcolor = _color('border'), color = _color('text')),
            aspectmode = 'data',
        ),
        margin = dict(l = 0, r = 0, t = 60, b = 0),
    )
    return figure

def _siText(value: float) -> str:

    '''A tick value with an SI prefix, the way plotly writes its own: 20k, 500k, 2M.'''

    for scale, prefix in ((1e9, 'G'), (1e6, 'M'), (1e3, 'k')):
        if abs(value) >= scale:
            return f'{value / scale:g}{prefix}'
    return f'{value:g}'

filledFieldCells = 160000      # [-] grid cells of a filled field, both halves together

def _filledGrid(data: StitchedFieldFigure, upstream, mesh) -> tuple | None:

    '''

    The field shaded onto a regular grid over the nozzle, mirrored about the axis, for a filled
    rendering: (x, r, values), values NaN outside the wall.

    Upstream of the throat the one-dimensional answer holds one value per station, so a cell takes
    its station's value interpolated along the axis. Downstream a cell takes the value interpolated
    linearly inside the triangles of the characteristic nodes, and the nearest node's value in the
    sliver between the outermost nodes and the wall. The cells are square, `filledFieldCells` of
    them, so the grid follows the nozzle's proportions.

    '''

    from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator

    wallX, wallR = np.asarray(data.wallX, dtype = float), np.abs(np.asarray(data.wallR, dtype = float))
    if wallX.size < 3:
        return None
    start, end = float(np.min(wallX)), float(data.exitX)
    span = float(np.max(wallR))
    if not (end > start and span > 0.0):
        return None
    cell = np.sqrt((end - start) * 2.0 * span / filledFieldCells)
    x = np.linspace(start, end, max(int(round((end - start) / cell)), 50))
    r = np.linspace(-span, span, max(int(round(2.0 * span / cell)), 30))
    gridX, gridR = np.meshgrid(x, r)
    radius = np.abs(gridR)
    values = np.full(gridX.shape, np.nan)

    order = np.argsort(wallX)
    inside = radius <= np.interp(gridX, wallX[order], wallR[order])

    if upstream is not None:
        upstreamX, _, upstreamValues = (np.asarray(array, dtype = float) for array in
                                        (data.upstreamX, data.upstreamR, data.upstreamValues))
        if upstreamX.ndim == 2 and upstreamX.shape[0] > 1:
            stations, held = upstreamX[:, 0], upstreamValues[:, 0]
            keep = np.isfinite(stations) & np.isfinite(held)
            stations, held = stations[keep], held[keep]
            if data.logarithmic:
                held = np.log10(np.maximum(held, 1e-300))
            ahead = inside & (gridX < data.throatX)
            if stations.size > 1:
                ranked = np.argsort(stations)
                values[ahead] = np.interp(gridX[ahead], stations[ranked], held[ranked])

    if mesh is not None and mesh[0].size > 3:
        meshX, meshR, meshValues = mesh
        shaded = np.log10(meshValues) if data.logarithmic else meshValues
        points = np.column_stack([meshX, meshR])
        behind = inside & (gridX >= data.throatX)
        query = np.column_stack([gridX[behind], radius[behind]])
        linear = LinearNDInterpolator(points, shaded)(query)
        missing = ~np.isfinite(linear)
        if missing.any():
            linear[missing] = NearestNDInterpolator(points, shaded)(query[missing])
        values[behind] = linear

    if not np.isfinite(values).any():
        return None
    return x, r, values

def plotlyField(data: StitchedFieldFigure, filled: bool = False):

    '''

    Interactive flow field from the injector face to the exit plane, or None when there is no
    field.

    It draws the description the static view draws: the quasi one-dimensional answer upstream of
    the throat, the characteristic mesh from the throat to the exit plane of the wall that is
    built, and the seam between them marked.

    By default both sides are drawn as colored points: plotly's contour trace needs a regular grid,
    which the characteristic mesh is not, and hovering a node reads the value the solve produced
    there rather than an interpolation. `filled` shades the field instead, as the static view does,
    on a regular grid (`_filledGrid`) whose hover reads the interpolated value; the nodes stay as a
    trace the legend shows, hidden until clicked, which hover to the solved values.

    Pressure falls three orders of magnitude, so it is colored by the logarithm, the color bar is
    ticked at decades, and the hover reads the pressure itself.

    '''

    if data is None:
        return None

    # The chamber grid carries every station's one value at dozens of radii, far closer together
    # than the stations themselves, and drawn whole it reads as a comb of solid bars. Every few
    # radii are kept, so its points sit about as far apart radially as axially.
    upstreamX, upstreamR, upstreamValues = (np.asarray(array, dtype = float) for array in
                                            (data.upstreamX, data.upstreamR, data.upstreamValues))
    if upstreamX.ndim == 2 and upstreamX.shape[0] > 1 and upstreamX.shape[1] > 2:
        axialStep = float(np.median(np.abs(np.diff(upstreamX[:, 0]))))
        radialStep = float(np.median(np.abs(np.diff(upstreamR[:, -2:], axis = 1))))
        stride = max(1, int(round(axialStep / radialStep))) if radialStep > 0.0 else 1
        columns = np.unique(np.append(np.arange(0, upstreamX.shape[1], stride), upstreamX.shape[1] - 1))
        upstreamX, upstreamR, upstreamValues = (array[:, columns] for array in
                                                (upstreamX, upstreamR, upstreamValues))

    pieces = []
    for x, r, values in ((upstreamX, upstreamR, upstreamValues),
                         (data.meshX, data.meshR, data.meshValues)):
        x = np.asarray(x, dtype = float).ravel()
        r = np.asarray(r, dtype = float).ravel()
        values = np.asarray(values, dtype = float).ravel()
        if not (x.size and x.shape == r.shape == values.shape):
            pieces.append(None)
            continue
        keep = np.isfinite(x) & np.isfinite(r) & np.isfinite(values)
        if data.logarithmic:
            keep &= values > 0.0
        pieces.append((x[keep], r[keep], values[keep]) if keep.any() else None)
    upstream, mesh = pieces
    pieces = [piece for piece in pieces if piece is not None]
    if not pieces:
        return None

    def shade(values: np.ndarray) -> np.ndarray:
        return np.log10(values) if data.logarithmic else values

    # One color range across both sides, so the seam reads as a change of method, not of scale
    lowest = min(float(shade(values).min()) for _, _, values in pieces)
    highest = max(float(shade(values).max()) for _, _, values in pieces)
    # The bar sits at the foot of the figure, under the axis title, at any figure height: placed on
    # the plot area instead, it climbs into the axis title as the figure grows shorter
    colorbar = dict(title = dict(text = data.label, side = 'bottom'), orientation = 'h', yref = 'container', y = 0.0,
                    yanchor = 'bottom', ypad = 8, thickness = 14, outlinecolor = _color('border'))
    if data.logarithmic:
        # Ticks at 1, 2 and 5 of each decade, written as plotly writes its own SI ticks
        ticks = np.array([mantissa * 10.0 ** decade for decade in range(int(np.floor(lowest)), int(np.ceil(highest)) + 1)
                          for mantissa in (1.0, 2.0, 5.0)])
        ticks = ticks[(np.log10(ticks) >= lowest) & (np.log10(ticks) <= highest)]
        colorbar.update(tickvals = np.log10(ticks), ticktext = [_siText(value) for value in ticks])
    colorscale = figurePalette.plotlyColorscale(data.colorscale)

    figure = go.Figure()
    grid = _filledGrid(data, upstream, mesh) if filled else None
    if grid is not None:
        gridX, gridR, gridValues = grid
        hover = 'x %{x:.4f} m<br>r %{y:.4f} m<br>' + data.label
        heatmap = dict(x = gridX, y = gridR, z = gridValues.astype(np.float32), colorscale = colorscale,
                       zmin = lowest, zmax = highest, colorbar = colorbar, zsmooth = False, hoverongaps = False,
                       name = data.label, showlegend = False)
        if data.logarithmic:
            heatmap.update(customdata = (10.0 ** gridValues).astype(np.float32),
                           hovertemplate = hover + ' %{customdata:.4g}<extra></extra>')
        else:
            heatmap.update(hovertemplate = hover + ' %{z:.4g}<extra></extra>')
        figure.add_trace(go.Heatmap(**heatmap))

        # The solved nodes, for reading the solve's own values: hidden until the legend shows them
        nodeX = np.concatenate([np.concatenate([x, x]) for x, _, _ in pieces])
        nodeR = np.concatenate([np.concatenate([r, -r]) for _, r, _ in pieces])
        nodeValues = np.concatenate([np.concatenate([values, values]) for _, _, values in pieces])
        figure.add_trace(go.Scattergl(
            x = nodeX, y = nodeR, mode = 'markers', customdata = nodeValues, name = 'Solution nodes',
            visible = 'legendonly', marker = dict(size = 3, color = _color('text'), opacity = 0.55),
            hovertemplate = 'x %{x:.4f} m<br>r %{y:.4f} m<br>' + data.label
                            + ' %{customdata:.4g} (solved)<extra></extra>',
        ))
        for sign in (1.0, -1.0):
            figure.add_trace(go.Scatter(x = data.wallX, y = sign * data.wallR, mode = 'lines',
                                        line = dict(color = _color('accent'), width = 2),
                                        hoverinfo = 'skip', showlegend = False))
    else:
        showScale = True
        for x, r, values in pieces:
            for sign in (1.0, -1.0):
                figure.add_trace(go.Scattergl(
                    x = x, y = sign * r, mode = 'markers', customdata = values,
                    marker = dict(size = 3, color = shade(values), colorscale = colorscale, cmin = lowest,
                                  cmax = highest, showscale = showScale, colorbar = colorbar),
                    hovertemplate = 'x %{x:.4f} m<br>r %{y:.4f} m<br>' + data.label
                                    + ' %{customdata:.4g}<extra></extra>',
                    showlegend = False,
                ))
                showScale = False

        # The wall is a WebGL trace as well: plotly draws WebGL above SVG, so an SVG wall would sit
        # under the points whatever the trace order
        if data.wallX.size:
            for sign in (1.0, -1.0):
                figure.add_trace(go.Scattergl(x = data.wallX, y = sign * data.wallR, mode = 'lines',
                                              line = dict(color = _color('accent'), width = 2),
                                              hoverinfo = 'skip', showlegend = False))

    # The seam, marked rather than blended, because the two sides are different kinds of answer
    if upstream is not None and mesh is not None:
        span = float(np.max(np.abs(data.wallR)))
        figure.add_shape(type = 'line', x0 = data.throatX, x1 = data.throatX, y0 = -span, y1 = span,
                         line = dict(color = _color('textMuted'), width = 1, dash = 'dash'))
        for text, anchor, shift in (('one dimensional', 'right', -6), ('characteristics', 'left', 6)):
            figure.add_annotation(x = data.throatX, y = 0.88 * span, text = f'<i>{text}</i>',
                                  xanchor = anchor, xshift = shift, showarrow = False,
                                  font = dict(color = _color('textMuted'), size = 10))

    layout = _baseLayout(data.title, 'Nozzle axis [m]', 'Radius [m]')
    layout['yaxis']['scaleanchor'] = 'x'
    layout['yaxis']['scaleratio'] = 1
    layout['margin']['b'] = 130
    if grid is not None:
        layout['legend'] = dict(bgcolor = _color('surface'), bordercolor = _color('border'), borderwidth = 1,
                                x = 1.0, xanchor = 'right', y = 1.0, yanchor = 'bottom', orientation = 'h')
    figure.update_layout(**layout)
    return figure

def _plumeSceneGrid(data) -> tuple | None:

    '''

    The nozzle's Mach field and the marched plume's as one field on a regular grid, mirrored about
    the axis, for a filled rendering: (x, r, mach), NaN outside the wall up to the lip and outside
    the plume boundary past it. None when there is neither field.

    The nodes are the ones the static drawing shades: the chamber's one-dimensional answer, the
    characteristic mesh to the lip and the march's stations. They are kept as one set, so the field
    has no seam of background at the throat or the lip. A cell takes the value interpolated
    linearly inside their triangles, and the nearest node's value in the sliver between the
    outermost nodes and the wall or the boundary. The cells are square, `filledFieldCells` of them,
    so the grid follows the figure's proportions.

    '''

    from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator

    pieces = []
    for x, r, mach in ((data.interiorX, data.interiorR, data.interiorMach), (data.fieldX, data.fieldR, data.fieldMach)):
        x, r, mach = (np.asarray(array, dtype = float).ravel() for array in (x, r, mach))
        if x.size and x.shape == r.shape == mach.shape:
            keep = np.isfinite(x) & np.isfinite(r) & np.isfinite(mach)
            pieces.append((x[keep], np.abs(r[keep]), mach[keep]))
    if not pieces:
        return None
    nodeX, nodeR, nodeMach = (np.concatenate([piece[index] for piece in pieces]) for index in range(3))
    if nodeX.size < 4:
        return None

    # The outline: the wall to the lip, the solved boundary past it where the plume was marched
    wallX, wallR = np.asarray(data.wallX, dtype = float), np.abs(np.asarray(data.wallR, dtype = float))
    lipX = float(data.lipX) if np.isfinite(data.lipX) else (float(np.max(wallX)) if wallX.size else float(np.max(nodeX)))
    keepWall = wallX <= lipX
    outlineX, outlineR = wallX[keepWall], wallR[keepWall]
    if data.fieldX.size > 3 and np.size(data.boundaryX) > 1:
        boundaryX, boundaryR = np.asarray(data.boundaryX, dtype = float), np.abs(np.asarray(data.boundaryR, dtype = float))
        past = boundaryX > lipX
        outlineX, outlineR = np.concatenate([outlineX, boundaryX[past]]), np.concatenate([outlineR, boundaryR[past]])
    if outlineX.size < 2:
        return None
    order = np.argsort(outlineX)
    outlineX, outlineR = outlineX[order], outlineR[order]

    start, end = float(min(outlineX[0], nodeX.min())), float(nodeX.max())
    span = float(np.max(outlineR[outlineX <= end])) if np.any(outlineX <= end) else float(np.max(outlineR))
    if not (end > start and span > 0.0):
        return None
    cell = np.sqrt((end - start) * 2.0 * span / filledFieldCells)
    x = np.linspace(start, end, max(int(round((end - start) / cell)), 50))
    r = np.linspace(-span, span, max(int(round(2.0 * span / cell)), 30))
    gridX, gridR = np.meshgrid(x, r)
    radius = np.abs(gridR)
    inside = radius <= np.interp(gridX, outlineX, outlineR)

    # The solve is one half plane: the grid's radius is read as its distance from the axis
    points = np.column_stack([nodeX, nodeR])
    query = np.column_stack([gridX[inside], radius[inside]])
    linear = LinearNDInterpolator(points, nodeMach)(query)
    missing = ~np.isfinite(linear)
    if missing.any():
        linear[missing] = NearestNDInterpolator(points, nodeMach)(query[missing])
    values = np.full(gridX.shape, np.nan)
    values[inside] = linear

    return x, r, values

def plotlyPlume(data):

    '''

    Interactive plume structure, or None without plotly.

    '''

    if data is None:
        return None

    figure = go.Figure()

    # The field goes down first so the wall, the boundary and the Mach disk draw over it. Its scale
    # spans the supersonic flow, as the static drawing's does; the chamber sits at the bottom color
    # and its hover reads its own Mach number.
    grid = _plumeSceneGrid(data)
    if grid is not None:
        axialGrid, radialGrid, machGrid = grid
        lowest, highest = data.machRange
        if not (np.isfinite(lowest) and np.isfinite(highest) and highest > lowest):
            lowest, highest = float(np.nanmin(machGrid)), float(np.nanmax(machGrid))
        figure.add_trace(go.Heatmap(
            x = axialGrid, y = radialGrid, z = machGrid.astype(np.float32), zmin = lowest, zmax = highest,
            colorscale = figurePalette.plotlyColorscale('mach'), zsmooth = False, hoverongaps = False,
            colorbar = dict(title = 'Mach', thickness = 14, len = 0.7), name = 'Mach field', showlegend = False,
            hovertemplate = 'x %{x:.3f} m<br>r %{y:.3f} m<br>Mach %{z:.3f}<extra></extra>'))

    if data.wallX.size:
        for sign in (1.0, -1.0):
            figure.add_trace(go.Scatter(x = data.wallX, y = sign * data.wallR, mode = 'lines',
                                        line = dict(color = _color('accent'), width = 2),
                                        name = 'Nozzle wall', showlegend = sign > 0,
                                        hoverinfo = 'skip'))

    solved = data.boundarySource == 'marched'
    boundaryName = 'Plume boundary, solved' if solved else 'Plume boundary, correlated'
    for sign in (1.0, -1.0):
        figure.add_trace(go.Scatter(
            x = data.boundaryX, y = sign * data.boundaryR, mode = 'lines',
            line = dict(color = _color('purple'), width = 2,
                        dash = 'solid' if solved else 'dot'),
            name = boundaryName, showlegend = sign > 0,
            hovertemplate = 'x %{x:.3f} m<br>r %{y:.3f} m<extra></extra>'))

    for index, cellPosition in enumerate(np.asarray(data.cellX, dtype = float)):
        # Only the first line is labelled. Any annotation argument makes plotly add an annotation,
        # and one without text draws as plotly.js's placeholder, 'new text'.
        label = dict(annotation_text = 'shock cells',
                     annotation_font = dict(color = _color('textMuted'), size = 10)) if index == 0 else {}
        figure.add_vline(x = float(cellPosition),
                         line = dict(color = _color('textMuted'), width = 1, dash = 'dash'), **label)

    if data.machDiskPresent and data.machDiskDiameter > 0.0:
        halfHeight = data.machDiskDiameter / 2.0
        figure.add_trace(go.Scatter(
            x = [data.machDiskX, data.machDiskX], y = [-halfHeight, halfHeight],
            mode = 'lines', line = dict(color = _color('orange'), width = 6),
            name = f'Mach disk ({data.machDiskDiameter * 1e3:.0f} mm)',
            hovertemplate = 'Mach disk<br>x %{x:.3f} m<extra></extra>'))

    layout = _baseLayout(f'{data.title}   --   {data.summary}', 'Nozzle axis [m]', 'Radius [m]')
    layout['yaxis']['scaleanchor'] = 'x'
    layout['yaxis']['scaleratio'] = 1
    layout['legend'] = dict(bgcolor = _color('surface'), bordercolor = _color('border'), borderwidth = 1)
    figure.update_layout(**layout)

    # The drift goes on the figure whatever it is, in the colour that says whether to believe the
    # shape. A plume drawn without it is a picture that reads like a result.
    if data.boundarySource == 'marched' and np.isfinite(data.massDriftWorst):
        verdict = ('conserves mass over this reach' if data.trustworthy
                   else 'does not conserve mass over this reach; shorten it')
        figure.add_annotation(
            text = (f'mass continuity error {data.massDriftWorst:+.2f} % of exit mass flow over '
                    f'{data.reachMarched:.1f} lip radii  --  {verdict}'),
            xref = 'paper', yref = 'paper', x = 0.0, y = 1.06, showarrow = False,
            align = 'left', xanchor = 'left',
            font = dict(color = _color('green') if data.trustworthy else _color('yellow'),
                        size = 11))

    if data.notes:
        figure.add_annotation(
            text = '<br>'.join(f'- {note}' for note in data.notes),
            xref = 'paper', yref = 'paper', x = 0.0, y = -0.30, showarrow = False,
            align = 'left', xanchor = 'left', font = dict(color = _color('textMuted'), size = 10))
        figure.update_layout(margin = dict(l = 70, r = 30, t = 80, b = 230))

    return figure

#--------------------------------------------------------------------------------------------------------------------------#
# -- Matplotlib renderers -- #
#--------------------------------------------------------------------------------------------------------------------------#

# One renderer draws each of these views, wherever it is shown: the PNGs a run writes, the
# feature showcase's documentation figures and the GUI's static views and Save PNG. A renderer
# draws into the matplotlib.figure.Figure it is given, so the GUI passes the figure of its pane,
# and builds one of its own otherwise. It is built directly rather than through pyplot, so it has
# no window and stays out of pyplot's registry of open figures: it draws when it is saved and is
# freed when the caller lets it go, whatever backend the process has selected.
#
# The colors are NOVA.palette's in the mode asked for, the active figure mode by default. The rest
# of the styling is Matplotlib's default style with the view style over it, in force for the length
# of the drawing only, so a script's own rcParams neither reach the figure nor are changed by it.
# Each artist takes its properties when it is made, so the figure saves the same under any
# rcParams beyond the settings of the save itself.

_viewFontSize = 9.0                        # [pt] the view's base font, and its tick labels'

def _viewStyle(mode: str = None) -> dict:

    '''

    The rcParams a view is drawn under: the GUI's static view style in a palette mode, kept
    equal to `novaGui.themeColors.matplotlibRcParams` by tests/testViewFigures.py.

    '''

    from cycler import cycler

    named = figurePalette.colors(mode)

    return {
        'figure.facecolor':  named['surface'],
        'figure.edgecolor':  named['surface'],
        'savefig.facecolor': named['surface'],
        'axes.facecolor':    named['bg'],
        'axes.edgecolor':    named['border'],
        'axes.labelcolor':   named['text'],
        'axes.titlecolor':   named['text'],
        'axes.grid':         True,
        'grid.color':        named['border'],
        'grid.alpha':        0.6,
        'grid.linewidth':    0.6,
        'text.color':        named['text'],
        'xtick.color':       named['textMuted'],
        'ytick.color':       named['textMuted'],
        'legend.facecolor':  named['surface2'],
        'legend.edgecolor':  named['border'],
        'figure.autolayout': False,
        'axes.prop_cycle':   cycler(color = [named[name] for name in ('green', 'accent', 'red', 'yellow', 'blue',
                                                                     'orange', 'purple', 'cyan')]),
        'font.size':         _viewFontSize,
    }

def _viewContext(mode: str = None):

    '''Matplotlib's default style with the view style over it, for the length of a `with` block.'''

    import matplotlib.style

    return matplotlib.style.context(['default', _viewStyle(mode)])

def _styleAxes(axes, named: dict) -> None:

    '''

    Color one Axes to the mode. The tick label size is set on the axis rather than left to
    rcParams, since the tick locator reads it to space the ticks when the figure is saved.

    '''

    axes.set_facecolor(named['bg'])
    for spine in axes.spines.values():
        spine.set_color(named['border'])
    axes.tick_params(which = 'both', colors = named['textMuted'], labelsize = _viewFontSize)
    axes.xaxis.label.set_color(named['text'])
    axes.yaxis.label.set_color(named['text'])
    axes.title.set_color(named['text'])
    axes.grid(True, color = named['border'], alpha = 0.6, linewidth = 0.6)

def _canvas(figure, size: tuple, named: dict):

    '''The figure to draw into, cleared, on a constrained layout; a new one of `size` inches if none is given.'''

    if figure is None:
        figure = Figure(figsize = size)
    figure.clear()
    figure.set_layout_engine('constrained')
    figure.patch.set_facecolor(named['surface'])

    return figure

def _singleAxes(figure, named: dict):

    axes = figure.add_subplot(111)
    _styleAxes(axes, named)

    return axes

def _wallOutline(wallX, wallR) -> np.ndarray:

    '''The closed outline of an axisymmetric wall, upper side then lower, as (x, y) vertices.'''

    wallX, wallR = np.asarray(wallX, dtype = float), np.asarray(wallR, dtype = float)

    return np.column_stack([np.concatenate([wallX, wallX[::-1]]), np.concatenate([wallR, -wallR[::-1]])])

def _clipToOutline(axes, artist, vertices) -> None:

    '''Clip a filled contour to a closed outline, so a triangulation cannot spill past a wall.'''

    from matplotlib.patches import Polygon

    clip = Polygon(vertices, closed = True, transform = axes.transData, facecolor = 'none', edgecolor = 'none')
    axes.add_patch(clip)
    artist.set_clip_path(clip)

def _mirroredGrid(x, r, values) -> tuple:

    '''A structured half field mirrored about the axis, keeping the radial coordinate monotone.'''

    return (np.concatenate([x[:, ::-1], x], axis = 1), np.concatenate([-r[:, ::-1], r], axis = 1),
            np.concatenate([values[:, ::-1], values], axis = 1))

def drawContourFigure(nozzle, figure = None, mode: str = None):

    '''

    Full nozzle contour: converging section, throat, diverging wall, and the regen / extension
    split when the contour was truncated. Mirrored about the axis with key radii and the overall
    length annotated.

    Parameters:
    -----------
    nozzle : Nozzle
        The run
    figure : matplotlib.figure.Figure, optional
        The figure to draw into; a new 9.6 x 5.4 in figure by default
    mode : str, optional
        'dark' or 'light'; the active figure mode by default

    Returns:
    --------
    matplotlib.figure.Figure or None
        None, with `figure` untouched, when the run has no contour to draw.

    '''

    data = contourFigure(nozzle)
    if data is None:
        return None

    named = figurePalette.colors(mode)
    with _viewContext(mode):
        figure = _canvas(figure, (9.6, 5.4), named)
        axes = _singleAxes(figure, named)

        axes.plot(data.x, data.r, color = named['accent'], linewidth = 1.8, label = 'Wall contour')
        axes.plot(data.x, -data.r, color = named['accent'], linewidth = 1.8)
        axes.fill_between(data.x, data.r, -data.r, color = named['accent'], alpha = 0.06)

        if data.xRegen.size:
            axes.plot(data.xRegen, data.rRegen, color = named['blue'], linewidth = 2.2, label = 'Regen-cooled portion')
            axes.plot(data.xRegen, -data.rRegen, color = named['blue'], linewidth = 2.2)

        axes.axvline(data.throatX, color = named['textDim'], linewidth = 0.8, linestyle = '--')
        axes.annotate(f'throat r = {data.throatRadius * 1e3:.1f} mm', xy = (data.throatX, data.throatRadius),
                      xytext = (10, 16), textcoords = 'offset points', color = named['textMuted'], fontsize = 8)
        axes.annotate(f'exit r = {data.exitRadius * 1e3:.1f} mm', xy = (data.x[-1], data.exitRadius),
                      xytext = (-40, 12), textcoords = 'offset points', color = named['textMuted'], fontsize = 8)

        axes.set_title(f'{data.title}   (length {data.length * 1e3:.0f} mm)', color = named['text'])
        axes.set_xlabel('Nozzle axis [m]')
        axes.set_ylabel('Radius [m]')
        axes.set_aspect('equal', adjustable = 'datalim')
        axes.legend(facecolor = named['surface2'], edgecolor = named['border'], labelcolor = named['text'], fontsize = 8)

    return figure

def drawNearWallFigure(nozzle, figure = None, mode: str = None):

    '''

    Near-wall exhaust state along the axis: static temperature, static pressure and Mach number
    on a shared axis.

    Parameters:
    -----------
    nozzle : Nozzle
        The run
    figure : matplotlib.figure.Figure, optional
        The figure to draw into; a new 9 x 7 in figure by default
    mode : str, optional
        'dark' or 'light'; the active figure mode by default

    Returns:
    --------
    matplotlib.figure.Figure or None
        None, with `figure` untouched, when the flow solve did not run.

    '''

    data = nearWallFigure(nozzle)
    if data is None:
        return None

    named = figurePalette.colors(mode)
    with _viewContext(mode):
        figure = _canvas(figure, (9, 7), named)
        grid = figure.add_gridspec(3, 1, hspace = 0.06)
        axesT = figure.add_subplot(grid[0])
        axesP = figure.add_subplot(grid[1], sharex = axesT)
        axesM = figure.add_subplot(grid[2], sharex = axesT)
        for axes in (axesT, axesP, axesM):
            _styleAxes(axes, named)

        axesT.plot(data.axis, data.temperature, color = named['accent'])
        axesT.set_ylabel('T [K]')
        axesT.set_title(data.title, color = named['text'])

        axesP.plot(data.axis, data.pressure / 1e5, color = named['blue'])
        axesP.set_ylabel('P [bar]')

        axesM.plot(data.axis, data.mach, color = named['cyan'])
        axesM.set_ylabel('Mach [-]')
        axesM.set_xlabel('Nozzle axis [m]')

        for axes in (axesT, axesP):
            axes.tick_params(labelbottom = False)

    return figure

def drawFieldFigure(nozzle, quantity: str, figure = None, mode: str = None):

    '''

    A flow field from the injector face to the exit plane, mirrored about the axis: the quasi
    one-dimensional answer upstream of the throat, the characteristic mesh from the throat to the
    exit plane of the wall that is built, and the seam between them marked, because the two are
    different kinds of answer. Pressure falls three orders of magnitude, so its scale is logarithmic.

    Parameters:
    -----------
    quantity : str
        One of 'mach', 'pressure', 'temperature'
    figure : matplotlib.figure.Figure, optional
        The figure to draw into; a new 9.6 x 5.4 in figure by default
    mode : str, optional
        'dark' or 'light'; the active figure mode by default

    Returns:
    --------
    matplotlib.figure.Figure or None
        None, with `figure` untouched, when the run kept no characteristic mesh (a conical
        diverging section never builds one).

    '''

    from matplotlib.colors import LogNorm
    from matplotlib.ticker import MaxNLocator

    data = stitchedFieldFigure(nozzle, quantity)
    if data is None:
        return None

    scale, label = {'mach': (1.0, 'Mach number [-]'), 'pressure': (1e-5, 'Static pressure [bar], logarithmic'),
                    'temperature': (1.0, 'Static temperature [K]')}[quantity]
    upstream = np.asarray(data.upstreamValues, dtype = float) * scale
    mesh = np.asarray(data.meshValues, dtype = float) * scale
    pieces = [mesh] + ([upstream.ravel()] if upstream.size else [])
    lowest = min(float(np.nanmin(piece)) for piece in pieces)
    highest = max(float(np.nanmax(piece)) for piece in pieces)
    if data.logarithmic:
        levels = np.geomspace(max(lowest, highest * 1e-4), highest, 80)
        norm = LogNorm(vmin = levels[0], vmax = levels[-1])
    else:
        levels, norm = np.linspace(lowest, highest, 80), None
    colormap = figurePalette.colormap(data.colorscale, mode)

    named = figurePalette.colors(mode)
    with _viewContext(mode):
        figure = _canvas(figure, (9.6, 5.4), named)
        axes = _singleAxes(figure, named)
        axes.grid(False)
        outline = _wallOutline(data.wallX, data.wallR)
        shading = None
        if upstream.size:
            shading = axes.contourf(*_mirroredGrid(data.upstreamX, data.upstreamR, upstream), levels = levels,
                                    cmap = colormap, norm = norm, extend = 'both')
            _clipToOutline(axes, shading, outline)
        if mesh.size > 3:
            shading = axes.tricontourf(np.concatenate([data.meshX, data.meshX]),
                                       np.concatenate([data.meshR, -data.meshR]), np.concatenate([mesh, mesh]),
                                       levels = levels, cmap = colormap, norm = norm, extend = 'both')
            _clipToOutline(axes, shading, outline)

        for sign in (1.0, -1.0):
            axes.plot(data.wallX, sign * np.asarray(data.wallR), color = named['accent'], linewidth = 1.6)

        # The seam, marked rather than blended. Each side's label runs up the seam from the top of the
        # plot, so it takes a line's height either side of it and fits however short the chamber is.
        span = float(np.max(data.wallR))
        axes.axvline(data.throatX, color = named['text'], linewidth = 0.9, linestyle = '--', alpha = 0.6)
        for text, side, align in (('one dimensional', -1.0, 'right'), ('characteristics', 1.0, 'left')):
            axes.annotate(text, xy = (data.throatX, 1.0), xycoords = ('data', 'axes fraction'),
                          xytext = (4.0 * side, -6.0), textcoords = 'offset points', rotation = 90,
                          ha = align, va = 'top', color = named['textMuted'], fontsize = 8, style = 'italic')

        axes.set_xlim(float(np.min(data.wallX)), data.exitX)
        axes.set_ylim(-1.08 * span, 1.08 * span)
        axes.set_title(data.title, color = named['text'])
        axes.set_xlabel('Nozzle axis [m]')
        axes.set_ylabel('Radius [m]')
        axes.set_aspect('equal', adjustable = 'box')
        if shading is not None:
            bar = figure.colorbar(shading, ax = axes, orientation = 'horizontal', fraction = 0.05, pad = 0.10)
            bar.set_label(label, color = named['text'])
            bar.outline.set_edgecolor(named['border'])
            bar.ax.tick_params(which = 'both', colors = named['textMuted'], labelsize = _viewFontSize)
            if data.logarithmic:
                # Decade ticks; the level values themselves read as six-figure mantissas
                decades = 10.0 ** np.arange(np.floor(np.log10(levels[0])), np.ceil(np.log10(levels[-1])) + 1)
                decades = decades[(decades >= levels[0]) & (decades <= levels[-1])]
                bar.set_ticks(decades)
                bar.set_ticklabels([f'{value:g}' for value in decades])
            else:
                ticks = MaxNLocator(7).tick_values(levels[0], levels[-1])
                bar.set_ticks(ticks[(ticks >= levels[0]) & (ticks <= levels[-1])])

    return figure

#--------------------------------------------------------------------------------------------------------------------------#
# -- 3D assembly renderers, plotly only -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _solid(color: str) -> list:

    '''A one-color plotly colorscale, for a surface drawn flat.'''

    return [[0, color], [1, color]]

def _sceneLayout() -> dict:

    '''

    Layout for a 3D plotly scene in the active figure mode: page and font colors, and each axis
    box filled with the panel color and ruled in the border color.

    '''

    named = figurePalette.colors()
    axis = dict(backgroundcolor = named['surface'], gridcolor = named['border'],
                zerolinecolor = named['border'], color = named['textMuted'])

    return dict(paper_bgcolor = named['bg'], font = dict(color = named['text']),
                scene = dict(xaxis = axis, yaxis = dict(axis), zaxis = dict(axis)))

def _stationColors(count: int) -> list:

    '''

    Per-station wireframe colors, stepping along the steel ramp from the first station to the
    last, so a station's color says where along the part it sits.

    '''

    positions = list(np.linspace(0.0, 1.0, max(int(count), 2)))

    return sample_colorscale(figurePalette.plotlyColorscale('mach'), positions)

def _addVoluteBranch(figure, nozzle, arrayPrefix: str, voluteName: str, colors) -> None:

    '''

    One volute branch: its surface and wireframe, then its shell and print supports if the
    branch built them.

    Parameters:
    -----------
    arrayPrefix : str
        'Inlet' or 'Outlet', matching the x{arrayPrefix}Volute-style attribute names.
    voluteName : str
        'inletVolute' or 'outletVolute', the Volute instance carrying wallThickness and
        circlePrintability.

    '''

    numCS = nozzle.numCSVolute
    volute = getattr(nozzle, voluteName)

    def addSurface(part: str, color: str, opacity: float) -> None:

        x = getattr(nozzle, f'x{arrayPrefix}Volute{part}')
        y = getattr(nozzle, f'y{arrayPrefix}Volute{part}')
        z = getattr(nozzle, f'z{arrayPrefix}Volute{part}')
        figure.add_trace(go.Surface(x = x, y = y, z = z, colorscale = [[0, color], [1, color]],
                                    opacity = opacity, showscale = False))
        for i in range(numCS):
            figure.add_trace(go.Scatter3d(x = x[i, :], y = y[i, :], z = z[i, :], mode = 'lines',
                                          line = dict(color = colors[i], width = 5)))

    addSurface('', _color('cyan'), 0.8)

    if volute.wallThickness is not None:
        addSurface('Shell', _color('yellow'), 0.35)

    if volute.circlePrintability in ('thin', 'thick'):
        addSurface('SupportWall', _color('purple'), 0.35)
        addSurface('SupportUpper', _color('purple'), 0.35)
    if volute.circlePrintability == 'thick':
        addSurface('SupportLower', _color('purple'), 0.35)

def volutesFigure(nozzle):

    '''

    The nozzle wall and shell, the print bed, both volutes with their shells, print supports and
    lines, the flanges at the jacket's ends, the instrument ports, the fillets between them, the part's mark and the ringed
    extension past the jacket, in one 3D assembly. A jacket of a second alloy shows the surface it meets its liner on.

    A representative channel is highlighted in the accent so the outlet volute's smallest
    cross section can be checked by eye against the channel flare it attaches to.

    Returns:
    --------
    plotly.graph_objects.Figure or None
        None when no volute, flange, instrument port, mark or ringed extension was built.

    '''

    # A volute is built only onto the cooling channels; the flags ask for one, the objects say it was built
    inlet, outlet = getattr(nozzle, 'inletVolute', None), getattr(nozzle, 'outletVolute', None)
    flanges = getattr(nozzle, 'interfaceFlanges', None) or {}
    ringed = getattr(nozzle, 'extensionRingSolution', None)
    ports, mark = getattr(nozzle, 'placedPorts', None) or [], getattr(nozzle, 'placedMark', None)
    bare = inlet is None and outlet is None and not flanges and not ports and mark is None and ringed is None
    if bare or getattr(nozzle, 'xChannel', None) is None:
        return None

    # The representative channel, rolled a quarter turn to the orientation the outlet volute's
    # narrowest cross section is checked against. This is a display aid only; nothing downstream
    # reads it.
    numCSPointsChannel, numStations = nozzle.numCSPointsChannel, len(nozzle.xChannel[0, :])
    channelX, channelY, channelZ = [np.zeros((numCSPointsChannel, numStations)) for _ in range(3)]
    for i in range(numStations):
        valueMatrix = [nozzle.xChannel[:, i], nozzle.yChannel[:, i], nozzle.zChannel[:, i]]
        channelX[:, i], channelY[:, i], channelZ[:, i] = DCM(
            [np.pi / 2, 0, 0], valueMatrix, transpose = False, rotationOrder = 'xyz')

    printX, printY, printZ = revolveContour(
        [min(nozzle.xRegenNozzle), max(nozzle.xRegenNozzle)],
        [0.5 * nozzle.chamberDiameter, 0.5 * nozzle.chamberDiameter])

    figure = go.Figure()
    grey = _solid(_color('textDim'))
    figure.add_trace(go.Surface(x = printZ, y = printX, z = printY, colorscale = grey,
                                opacity = 0.15, showscale = False))
    figure.add_trace(go.Surface(x = nozzle.xNozzleHotWallMesh, y = nozzle.yNozzleHotWallMesh,
                                z = nozzle.zNozzleHotWallMesh, colorscale = grey, opacity = 0.7,
                                showscale = False))
    figure.add_trace(go.Surface(x = nozzle.xNozzleShellMesh, y = nozzle.yNozzleShellMesh,
                                z = nozzle.zNozzleShellMesh, colorscale = grey, opacity = 0.7,
                                showscale = False))
    figure.add_trace(go.Surface(x = channelX, y = channelY, z = channelZ,
                                colorscale = _solid(_color('accent')), opacity = 1,
                                showscale = False))

    # Where the liner ends under a jacket of a second alloy
    if getattr(nozzle, 'shellMaterial', None):
        from .bimetalJacket import interfaceCurve
        axial, radius = interfaceCurve(nozzle)
        around = np.linspace(0.0, 2.0 * np.pi, 121)
        figure.add_trace(go.Surface(x = np.tile(axial[:, None], len(around)), y = np.outer(radius, np.sin(around)),
                                    z = np.outer(radius, np.cos(around)), colorscale = _solid(_color('accentDim')), opacity = 0.6,
                                    showscale = False, name = f'{nozzle.material} liner under {nozzle.shellMaterial}', hoverinfo = 'name'))

    colors = [] if inlet is None and outlet is None else _stationColors(nozzle.numCSVolute)
    if inlet is not None:
        _addVoluteBranch(figure, nozzle, 'Inlet', 'inletVolute', colors)
    if outlet is not None:
        _addVoluteBranch(figure, nozzle, 'Outlet', 'outletVolute', colors)

    # The shroud carrying the jacket along each flare's climb, and a multi-pass jacket's port from
    # one down channel into its inlet manifold with the collar round the ports
    from .nozzleVolutes import outlineSurface
    for key in ('inletShroudOutline', 'outletShroudOutline', 'inletCollarOutline'):
        outline = getattr(nozzle, key, None)
        if outline is not None:
            x, y, z = outlineSurface(outline)
            figure.add_trace(go.Surface(x = x, y = y, z = z, colorscale = grey, opacity = 0.5,
                                        showscale = False))
    # Each volute's line, its wall over its bore, and the fitting it ends in
    for line in (getattr(nozzle, 'inletLine', None), getattr(nozzle, 'outletLine', None)):
        if line is None:
            continue
        for surface, color, opacity in ((line.passage, 'cyan', 0.8), (line.shell, 'yellow', 0.35), (line.surface, 'yellow', 0.6)):
            if surface is not None:
                x, y, z = surface
                figure.add_trace(go.Surface(x = x, y = y, z = z, colorscale = _solid(_color(color)), opacity = opacity,
                                            showscale = False))
    # Each flange as printed, and the holes its bolts take, shown in the face as rings
    for flange in flanges.values():
        x, y, z = outlineSurface(flange.outline)
        figure.add_trace(go.Surface(x = x, y = y, z = z, colorscale = _solid(_color('orange')), opacity = 0.6, showscale = False))
        rims = [np.column_stack([np.array(axis)[:, -1] for axis in hole]) for hole in flange.boltHoles()]
        rims = np.vstack([np.vstack([rim, np.full((1, 3), np.nan)]) for rim in rims])
        figure.add_trace(go.Scatter3d(x = np.where(np.isfinite(rims[:, 0]), flange.printedFace, np.nan), y = rims[:, 1], z = rims[:, 2],
                                      mode = 'lines', line = dict(color = _color('text'), width = 3), hoverinfo = 'skip'))
    # Each instrument's boss with its port, and the fillets where one body meets another, out of the export frame they
    # are drawn in
    drawn = [(port.surface(), 'orange', port.name) for port in ports]
    drawn += [(blend.face(), 'green', None) for blend in getattr(nozzle, 'jointBlends', None) or []]
    for face, color, label in drawn:
        if face is not None:
            x, y, z = -1e-3 * face[..., 0], -1e-3 * face[..., 1], 1e-3 * face[..., 2]
            figure.add_trace(go.Surface(x = x, y = y, z = z, colorscale = _solid(_color(color)), opacity = 1, showscale = False,
                                        name = label, hoverinfo = None if label is None else 'name'))
    if mark is not None:
        points, corners = mark.facets()
        figure.add_trace(go.Mesh3d(x = -1e-3 * points[:, 0], y = -1e-3 * points[:, 1], z = 1e-3 * points[:, 2],
                                   i = corners[:, 0], j = corners[:, 1], k = corners[:, 2], color = _color('text'), opacity = 1.0,
                                   flatshading = True, name = ' / '.join(mark.lines), hoverinfo = 'name'))
    if ringed is not None:
        x, y, z = outlineSurface(ringed.outline)
        figure.add_trace(go.Surface(x = x, y = y, z = z, colorscale = _solid(_color('orange')), opacity = 0.6, showscale = False))
    if getattr(nozzle, 'xInletPort', None) is not None:
        figure.add_trace(go.Surface(x = nozzle.xInletPort, y = nozzle.yInletPort, z = nozzle.zInletPort,
                                    colorscale = _solid(_color('accent')), opacity = 1, showscale = False))

    figure.update_layout(
        scene = dict(xaxis_title = 'Nozzle Radius [m]', yaxis_title = 'Nozzle Axis [m]',
                    zaxis_title = 'Nozzle Radius [m]'),
        title = {'text': 'Volutes', 'x': 0.5, 'xanchor': 'center', 'y': 0.9, 'yanchor': 'top'},
        scene_aspectmode = 'data', showlegend = False)
    figure.update_layout(**_sceneLayout())
    return figure

def printOverhangsFigure(nozzle):

    '''

    The cooled nozzle standing on the build plate in the fused part's print orientation, with the
    overhangs that need action: on the outside, where an external support goes, drawn with the
    envelope of the supports under it; on a passage wall, where the part will not print as drawn.
    A part with datums shows each one as printed (`datumFeatures`).

    The jacket's hot wall and shell are revolved from their contours; the overhangs are the facets
    the print check wrote (`printPreparation.readOverhangs`), thinned evenly for the view where
    there are many. Lengths are millimeters, the build height upward from the plate.

    Returns:
    --------
    plotly.graph_objects.Figure or None
        None when the run fused no part or checked none.

    '''

    from .printPreparation import uprightRotation

    report = (getattr(nozzle, 'fusedPartReport', None) or {}).get('print')
    if report is None:
        return None
    rotation = uprightRotation(np.asarray(report['buildDirection']))
    plate = float(report['plateHeight_mm'])

    def upright(points: np.ndarray) -> np.ndarray:

        standing = np.asarray(points, dtype = float) @ rotation.T
        standing[..., 2] -= plate
        return standing

    # The hot wall and the shell in the export frame: the axis on X, NOVA's axial direction reversed
    figure = go.Figure()
    grey = _solid(_color('textDim'))
    turn = np.linspace(0.0, 2.0 * np.pi, 73)
    reach = 0.0
    for axial, radial in ((nozzle.xRegenNozzleTrimmed, nozzle.rRegenNozzleTrimmed),
                          (nozzle.xNozzleShell, nozzle.rNozzleShell)):
        axial, radial = 1e3 * np.asarray(axial, dtype = float), 1e3 * np.asarray(radial, dtype = float)
        points = np.stack([-axial[:, None] * np.ones_like(turn), -radial[:, None] * np.sin(turn),
                           radial[:, None] * np.cos(turn)], axis = -1)
        standing = upright(points)
        reach = max(reach, float(np.abs(standing[..., :2]).max()))
        figure.add_trace(go.Surface(x = standing[..., 0], y = standing[..., 1], z = standing[..., 2], colorscale = grey,
                                    opacity = 0.25, showscale = False, hoverinfo = 'skip'))

    # The plate, under the part
    side = np.array([-1.2 * reach, 1.2 * reach])
    figure.add_trace(go.Surface(x = np.tile(side, (2, 1)), y = np.tile(side[:, None], (1, 2)), z = np.zeros((2, 2)),
                                colorscale = grey, opacity = 0.15, showscale = False, hoverinfo = 'skip'))

    facets = getattr(nozzle, 'printOverhangFacets', None)
    columns = (facets or {}).get('supports')
    if columns is not None and len(columns):
        standing = upright(np.asarray(columns, dtype = float).reshape(-1, 3))
        index = np.arange(len(standing)).reshape(-1, 3)
        figure.add_trace(go.Mesh3d(x = standing[:, 0], y = standing[:, 1], z = standing[:, 2], i = index[:, 0],
                                   j = index[:, 1], k = index[:, 2], color = _color('textMuted'), opacity = 0.35,
                                   name = 'Support envelope', showlegend = True, flatshading = True,
                                   hoverinfo = 'name'))
    if facets is not None and len(facets['corners']):
        for passage, name, color in ((False, 'Outside: support from outside', _color('accent')),
                                     (True, 'Passage wall: will not print', _color('red'))):
            chosen = facets['corners'][facets['passage'] == passage]
            if not len(chosen):
                continue
            standing = upright(chosen.reshape(-1, 3))
            index = np.arange(len(standing)).reshape(-1, 3)
            figure.add_trace(go.Mesh3d(x = standing[:, 0], y = standing[:, 1], z = standing[:, 2], i = index[:, 0],
                                       j = index[:, 1], k = index[:, 2], color = color, opacity = 1.0, name = name,
                                       showlegend = True, flatshading = True, hoverinfo = 'name'))

    datums = nozzle.fusedPartReport.get('datums')
    if datums is not None:
        for (key, surface), color in zip(_datumSurfaces(datums).items(), ('blue', 'green', 'yellow')):
            standing = upright(surface)
            figure.add_trace(go.Surface(x = standing[..., 0], y = standing[..., 1], z = standing[..., 2],
                                        colorscale = _solid(_color(color)), showscale = False, showlegend = True,
                                        name = f"Datum {key}, {datums[key]['feature']}", hoverinfo = 'name'))

    verdict = 'prints' if report['prints'] else 'will not print as drawn'
    figure.update_layout(
        scene = dict(xaxis_title = 'Across the plate [mm]', yaxis_title = 'Across the plate [mm]',
                     zaxis_title = 'Build height [mm]'),
        title = {'text': f"Print overhangs at a tilt of {report['tilt_deg']:g} degrees: {verdict}", 'x': 0.5,
                 'xanchor': 'center', 'y': 0.9, 'yanchor': 'top'},
        scene_aspectmode = 'data', showlegend = True)
    figure.update_layout(**_sceneLayout())
    return figure

def _datumSurfaces(datums: dict) -> dict:

    '''

    The three datums of a fused part as printed, each a grid of points in the export frame [mm]: the
    end face an annulus, the band's land a cylinder with the flat's side of it left out, and the flat
    across the land.

    '''

    plane, band, flat = datums['A'], datums['B'], datums['C']
    axial = -np.asarray(band['printedAxial_mm'])
    half = np.arccos(flat['printedDistance_mm'] / band['printedRadius_mm'])
    middle = np.radians(flat['clocking_deg'])

    def ring(x, radius, clocking) -> np.ndarray:

        x, radius, clocking = np.broadcast_arrays(x, radius, clocking)
        return np.stack([x, -radius * np.sin(clocking), radius * np.cos(clocking)], axis = -1)

    around = np.linspace(0.0, 2.0 * np.pi, 121)
    beside = middle + np.linspace(half, 2.0 * np.pi - half, 121)
    edges = middle + np.array([-half, half])
    return {'A': ring(-plane['printedAxial_mm'], np.array([[plane['innerRadius_mm']], [plane['outerRadius_mm']]]), around),
            'B': ring(axial[:, None], band['printedRadius_mm'], beside),
            'C': ring(axial[:, None], band['printedRadius_mm'], edges)}

def _printBedTrace(nozzle):

    '''The build volume's print bed as a flat disc at the chamber radius, spanning the regen section.'''

    x, y, z = revolveContour([min(nozzle.xRegenNozzle), max(nozzle.xRegenNozzle)],
                             [0.5 * nozzle.chamberDiameter, 0.5 * nozzle.chamberDiameter])
    return go.Surface(x = y, y = z, z = x, colorscale = _solid(_color('textDim')),
                      opacity = 0.3, showscale = False)

def channelMeshFigure(nozzle):

    '''

    Three adjacent channels swept against the nozzle wall, with the centerline and every
    cross-section wireframe called out on the middle one.

    The neighbors are the middle channel rotated by plus and minus one channel pitch about the
    nozzle axis, which is what the jacket pattern does, so the rib between them is drawn to
    scale without an array of every channel being built to draw it.

    Returns:
    --------
    plotly.graph_objects.Figure or None
        None when no channel was generated.

    '''

    # A run without a jacket leaves the channel as an empty array rather than None
    channel = getattr(nozzle, 'xChannel', None)
    if channel is None or np.ndim(channel) < 2 or np.size(channel) == 0:
        return None

    colors = _stationColors(nozzle.numCrossSections)
    figure = go.Figure()
    figure.add_trace(_printBedTrace(nozzle))
    figure.add_trace(go.Surface(x = nozzle.zNozzleColdWallMesh, y = nozzle.xNozzleColdWallMesh,
                                z = nozzle.yNozzleColdWallMesh,
                                colorscale = _solid(_color('textDim')), opacity = 0.8,
                                showscale = False))

    pitch = 2*np.pi / nozzle.nChannel
    for rollAngle, color in ((-pitch, _color('blue')), (pitch, _color('purple'))):
        yNeighbor = nozzle.yChannel*np.cos(rollAngle) - nozzle.zChannel*np.sin(rollAngle)
        zNeighbor = nozzle.yChannel*np.sin(rollAngle) + nozzle.zChannel*np.cos(rollAngle)
        figure.add_trace(go.Surface(x = zNeighbor, y = nozzle.xChannel, z = yNeighbor,
                                    colorscale = _solid(color), opacity = 1,
                                    showscale = False))
    figure.add_trace(go.Surface(x = nozzle.zChannel, y = nozzle.xChannel, z = nozzle.yChannel,
                                colorscale = _solid(_color('accent')), opacity = 0.975,
                                showscale = False))
    # A multi-pass jacket's down channel, one slot round, and the return bend joining it to the
    # middle channel at the aft end
    if getattr(nozzle, 'xChannelDown', None) is not None:
        for body, color in (('ChannelDown', _color('green')), ('ReturnBend', _color('yellow'))):
            figure.add_trace(go.Surface(x = getattr(nozzle, f'z{body}'), y = getattr(nozzle, f'x{body}'),
                                        z = getattr(nozzle, f'y{body}'), colorscale = _solid(color),
                                        opacity = 0.975, showscale = False))
    # A split channel's daughters, which carry on where the parent's sweep ends
    if getattr(nozzle, 'xChannelSplitA', None) is not None:
        for daughter in ((nozzle.xChannelSplitA, nozzle.yChannelSplitA, nozzle.zChannelSplitA),
                         (nozzle.xChannelSplitB, nozzle.yChannelSplitB, nozzle.zChannelSplitB)):
            figure.add_trace(go.Surface(x = daughter[2], y = daughter[0], z = daughter[1],
                                        colorscale = _solid(_color('accent')), opacity = 0.975,
                                        showscale = False))
    figure.add_trace(go.Scatter3d(x = nozzle.zChannelCenterline3D, y = nozzle.xChannelCenterline3D,
                                  z = nozzle.yChannelCenterline3D, mode = 'lines',
                                  line = dict(color = _color('yellow'), width = 10)))
    for i in range(np.shape(nozzle.xChannel)[1]):
        figure.add_trace(go.Scatter3d(x = nozzle.zChannel[:, i], y = nozzle.xChannel[:, i],
                                      z = nozzle.yChannel[:, i], mode = 'lines', opacity = 0.8,
                                      line = dict(color = colors[i], width = 10), name = f'CS {i}'))

    figure.update_layout(
        scene = dict(xaxis_title = 'Nozzle Radius [m]', yaxis_title = 'Nozzle Axis [m]',
                    zaxis_title = 'Nozzle Radius [m]'),
        title = {'text': 'Channel Mesh View', 'x': 0.5, 'xanchor': 'center', 'y': 0.9,
                'yanchor': 'top'},
        scene_aspectmode = 'data', showlegend = False)
    figure.update_layout(**_sceneLayout())
    return figure

#--------------------------------------------------------------------------------------------------------------------------#
# -- Export -- #
#--------------------------------------------------------------------------------------------------------------------------#

def writeInteractiveFigure(figure, path: str) -> str:

    '''

    Write a plotly figure to a standalone HTML file without opening a browser tab.

    Returns the path written, or None when there was no figure to write.

    '''

    if figure is None:
        return None
    # 'directory' drops one shared plotly.min.js beside the HTML instead of inlining a 4.5 MB
    # copy into every file, which turns a six-figure export from ~30 MB into ~5 MB and still
    # views offline. The files are only portable as a folder, which is how a run is written.
    _writePlotlyFigure(figure, filename = path, auto_open = False, include_plotlyjs = 'directory')
    return path

# Output file name -> builder taking a Nozzle and returning a plotly figure or None.
interactiveFigureBuilders = {
    'contourInteractive.html':      lambda nozzle: plotlyContour(contourFigure(nozzle)),
    'nearWallInteractive.html':     lambda nozzle: plotlyNearWall(nearWallFigure(nozzle)),
    'revolvedContourView.html':     lambda nozzle: plotlyRevolved(revolvedFigure(nozzle)),
    'machFieldInteractive.html':    lambda nozzle: plotlyField(stitchedFieldFigure(nozzle, 'mach')),
    'pressureFieldInteractive.html': lambda nozzle: plotlyField(stitchedFieldFigure(nozzle, 'pressure')),
    'temperatureFieldInteractive.html': lambda nozzle: plotlyField(stitchedFieldFigure(nozzle, 'temperature')),
    'plumeStructureInteractive.html': lambda nozzle: plotlyPlume(plumeFigure(nozzle)),
    'VoluteView.html':               lambda nozzle: volutesFigure(nozzle),
    'PrintOverhangsView.html':       lambda nozzle: printOverhangsFigure(nozzle),
    'threeChannelMeshViewInterfaced.html': lambda nozzle: channelMeshFigure(nozzle),
}

staticFigureFiles = {
    'contourSegmentsVisualization.png': lambda nozzle: drawContourFigure(nozzle),
    'machContours.png':                 lambda nozzle: drawFieldFigure(nozzle, 'mach'),
    'pressureContours.png':             lambda nozzle: drawFieldFigure(nozzle, 'pressure'),
    'temperatureContours.png':          lambda nozzle: drawFieldFigure(nozzle, 'temperature'),
    'nearWallProperties.png':           lambda nozzle: drawNearWallFigure(nozzle),
}

def exportStaticFigures(nozzle, folder: str) -> list:

    '''

    Write the PNG of every static view the run has data for, in the active figure mode.

    Parameters:
    -----------
    nozzle : Nozzle
        A generated nozzle
    folder : str
        Destination directory, created if absent

    Returns:
    --------
    list : absolute paths of the files written

    '''

    os.makedirs(folder, exist_ok = True)
    written = []
    for name, draw in staticFigureFiles.items():
        figure = draw(nozzle)
        if figure is None:
            continue
        path = os.path.join(folder, name)
        figure.savefig(path, dpi = 160, bbox_inches = 'tight', facecolor = figure.get_facecolor())
        written.append(path)
    if written:
        print(f'Saving {len(written)} figure(s) to .png')
    return written

def exportInteractiveFigures(nozzle, folder: str) -> list:

    '''

    Write the interactive HTML companion for every result figure that has data.

    A builder that raises is skipped with a note rather than sinking the export.

    Parameters:
    -----------
    nozzle : Nozzle
        A generated nozzle
    folder : str
        Destination directory, created if absent

    Returns:
    --------
    list : absolute paths of the files written

    '''

    os.makedirs(folder, exist_ok = True)
    written = []
    for name, builder in interactiveFigureBuilders.items():
        try:
            figure = builder(nozzle)
        except Exception as error:                  # noqa: BLE001 -- one bad figure must not sink the export
            print(f'Skipping interactive view {name}: {type(error).__name__}: {error}')
            continue
        path = writeInteractiveFigure(figure, os.path.join(folder, name))
        if path is not None:
            written.append(path)
    if written:
        print(f'Saving {len(written)} interactive figure(s) to .html')
    return written
