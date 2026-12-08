# -- NOVA: The GUI's View Figures -- #

'''

The figure descriptions behind the GUI's flow, plume and cooling views, and the views themselves.

A flow field runs from the injector face to the exit plane: the quasi one-dimensional chamber
upstream of the throat, the characteristic mesh from the throat to the exit plane of the wall that
is built, never the mesh a truncated contour carries past it. The plume scene is one Mach field
from the chamber through the nozzle and into the march, on a scale set by the supersonic flow, and
the interactive plume shades the same field, the nozzle's alone where the march did not solve. The
cooling views draw from the jacket's station arrays, the film arrays and the extension solution.

The descriptions are checked on a synthetic nozzle, which is all they read; the views are drawn on
one carrying every array a cooled, film-cooled run with an extension keeps.

Author: Sean Bowman

'''

import os
import sys
import types

import numpy as np
import pytest

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for path in (root, os.path.join(root, 'src')):
    if path not in sys.path:
        sys.path.insert(0, path)

from NOVA.figures import PlumeFigure, plotlyField, plotlyPlume, plumeFigure, plumeSceneFigure, stitchedFieldFigure

def _syntheticNozzle(**extra):

    '''

    A converging-diverging wall in meters, a chamber state, and a characteristic mesh stored the way
    the contour solve stores it: normalized blocks that run on past the wall's exit plane, as a
    truncated contour's mesh does.

    '''

    chamber = np.linspace(-0.30, -0.10, 20)
    converging = np.linspace(-0.10, 0.0, 20)[1:]
    diverging = np.linspace(0.0, 0.60, 40)[1:]
    wallX = np.concatenate([chamber, converging, diverging])
    wallR = np.concatenate([np.full(chamber.size, 0.09), 0.05 + 0.04 * (converging / -0.10) ** 2,
                            0.05 + 0.40 * np.sqrt(diverging) * 0.4])

    # The mesh, in throat radii: it starts at the throat and reaches past the 0.60 m exit plane
    scale = 0.05
    meshX = np.linspace(0.0, 0.80, 30)[:, None] * np.ones((1, 8)) / scale
    meshR = np.linspace(0.0, 1.0, 8)[None, :] * (0.05 + 0.16 * np.sqrt(meshX * scale))[:, :1] / scale
    mach = 1.0 + 3.0 * np.sqrt(meshX * scale / 0.8)

    nozzle = types.SimpleNamespace(
        xNozzleWall = wallX, rNozzleWall = wallR, nozzleScalingFactor = scale,
        allXPoints = [meshX], allRPoints = [meshR], allMachNumbers = [mach],
        allPressures = [7e6 / mach ** 6], allTemperatures = [3400.0 / (1.0 + 0.1 * mach ** 2)],
        chamberGamma = 1.2, chamberRGasConstant = 600.0, chamberStagnationTemperature = 3400.0,
        chamberPressure = 7.0e6)
    for key, value in extra.items():
        setattr(nozzle, key, value)

    return nozzle

#--------------------------------------------------------------------------------------------------------------------------#
# -- The descriptions -- #
#--------------------------------------------------------------------------------------------------------------------------#

@pytest.mark.parametrize('quantity', ['mach', 'pressure', 'temperature'])
def testAFieldRunsFromTheInjectorFaceToTheExitPlaneAndNoFurther(quantity):
    nozzle = _syntheticNozzle()
    data = stitchedFieldFigure(nozzle, quantity)
    throatX = nozzle.xNozzleWall[int(np.argmin(nozzle.rNozzleWall))]

    # The characteristic mesh is clipped to the wall that is built
    assert data.meshX.size and data.meshX.min() >= throatX and data.meshX.max() <= nozzle.xNozzleWall[-1]
    # Upstream is the one-dimensional answer, from the injector face to the throat
    assert data.upstreamX.min() == pytest.approx(nozzle.xNozzleWall[0])
    assert data.upstreamX.max() == pytest.approx(throatX)
    assert data.logarithmic == (quantity == 'pressure')

def testTheChamberIsSubsonicAndEveryCrossSectionHoldsOneValue():
    data = stitchedFieldFigure(_syntheticNozzle(), 'mach')
    assert data.upstreamValues.max() <= 1.0 + 1e-9
    assert np.allclose(data.upstreamValues, data.upstreamValues[:, :1])

def testNoMeshMeansNoField():
    assert stitchedFieldFigure(_syntheticNozzle(allXPoints = None), 'mach') is None

def _offPlaneNozzle():

    '''

    The synthetic nozzle with its station on the throat plane removed, as a wall resampled along
    its arc length leaves it: the smallest station sits 5.3 mm upstream of the plane and 0.2
    percent wider than the throat.

    '''

    nozzle = _syntheticNozzle()
    keep = nozzle.xNozzleWall != 0.0
    nozzle.xNozzleWall, nozzle.rNozzleWall = nozzle.xNozzleWall[keep], nozzle.rNozzleWall[keep]
    return nozzle

def testTheSeamIsTheThroatPlaneWhereverTheWallIsSampled():
    nozzle = _offPlaneNozzle()
    assert nozzle.xNozzleWall[int(np.argmin(nozzle.rNozzleWall))] < -0.005
    data = stitchedFieldFigure(nozzle, 'mach')

    # The one-dimensional answer runs to the throat plane and goes sonic there, where the mesh starts
    assert data.throatX == 0.0
    assert data.upstreamX.max() == 0.0 and data.upstreamValues[-1, 0] == pytest.approx(1.0, abs = 1e-6)
    assert data.meshX.min() == 0.0
    # The wall carries the throat the contour was sized to
    throat = int(np.flatnonzero(data.wallX == 0.0)[0])
    assert data.wallR[throat] == nozzle.nozzleScalingFactor

def testEveryThroatMarkerIsOnThePlaneWhereverTheWallIsSampled():
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    from NOVA.figures import contourFigure
    from novaGui import coolingFigures, thermalPlots, worker
    nozzle = _offPlaneNozzle()

    # The contour's throat line, the jacket and cooling views' marker, and the circuit view's
    # marker while the run goes on, against a smallest station 5.3 mm upstream of the plane
    assert contourFigure(nozzle).throatX == 0.0
    assert thermalPlots.throatPosition(nozzle) == 0.0
    assert thermalPlots.throatOnPass(nozzle, np.linspace(-0.2, 0.3, 11)) == 0.0
    # Plotly draws a line only on a panel that carries a trace
    figure = make_subplots(rows = 1, cols = 1)
    figure.add_trace(go.Scatter(x = [-0.2, 0.3], y = [0.0, 1.0]), row = 1, col = 1)
    coolingFigures._throat(figure, nozzle, [(1, 1)], {'textDim': '#808080'})
    assert [shape.x0 for shape in figure.layout.shapes] == [0.0]
    assert worker._throatX(nozzle) == 0.0

def _plume(solved = True):
    x = np.linspace(0.60, 0.90, 12)[:, None] * np.ones((1, 6))
    r = np.linspace(0.0, 1.0, 6)[None, :] * np.linspace(0.31, 0.40, 12)[:, None]
    return types.SimpleNamespace(
        solved = solved, nodeX = x.ravel(), nodeR = r.ravel(), nodeMach = np.full(x.size, 4.6),
        boundaryX = x[:, -1], boundaryR = r[:, -1], lipX = 0.60, lipRadius = 0.31, solvedTo = 0.90,
        lipPressureRatio = 1.4, massDriftWorst = -0.3, trustworthy = True, notes = [])

def testThePlumeSceneIsOneFieldFromTheChamberThroughTheMarch():
    nozzle = _syntheticNozzle(nozzlePlumeField = _plume(), plumeAmbientPressure = 20000.0, nozzlePlumeStructure = None)
    scene = plumeSceneFigure(nozzle)
    assert scene.nodeX.min() == pytest.approx(nozzle.xNozzleWall[0])
    assert scene.nodeX.max() == pytest.approx(0.90)
    # The interior stops at the lip, where the march takes over
    interior = (scene.nodeX > 0.0) & (scene.nodeX < 0.60)
    assert interior.any()
    # The scale spans the supersonic flow; the subsonic chamber sits below it
    assert scene.machRange[0] >= 1.0 and scene.machRange[1] == pytest.approx(4.6)
    assert scene.reach == pytest.approx((0.90 - 0.60) / 0.31)

def testAPlumeThatDidNotMarchHasNoScene():
    nozzle = _syntheticNozzle(nozzlePlumeField = _plume(solved = False))
    assert plumeSceneFigure(nozzle) is None

def _structure():

    '''The correlated plume structure the plume figure reads, its boundary leaving the 0.60 m lip.'''

    x = np.linspace(0.60, 2.0, 30)
    return types.SimpleNamespace(
        jetType = 'underexpanded', exitPressureRatio = 1.4, nozzlePressureRatio = 350.0, fullyExpandedMach = 4.3,
        shockCellLength = 0.9, notes = [], cellX = np.array([0.60, 1.5]), machDiskX = 0.0, machDiskDiameter = 0.0,
        machDiskPresent = False, boundaryX = x, boundaryR = 0.31 + 0.05 * np.sin(np.pi * (x - 0.60) / 0.9) ** 2,
        lipX = 0.60)

def testThePlumeFigureCarriesTheFlowInsideTheWallToTheLip():
    nozzle = _syntheticNozzle(nozzlePlumeField = _plume(), nozzlePlumeStructure = _structure())
    data = plumeFigure(nozzle)
    assert data.boundarySource == 'marched' and data.lipX == pytest.approx(0.60)
    # The chamber's one-dimensional answer from the injector face, the mesh to the lip and no further
    assert data.interiorX.min() == pytest.approx(nozzle.xNozzleWall[0]) and data.interiorX.max() <= 0.60
    # The scale spans the supersonic flow either side of the lip; the subsonic chamber sits below it
    assert data.interiorMach.min() < 1.0
    assert data.machRange[0] >= 1.0 and data.machRange[1] == pytest.approx(4.6)

def testAPlumeThatDidNotMarchStillCarriesTheNozzlesFlow():
    nozzle = _syntheticNozzle(nozzlePlumeField = _plume(solved = False), nozzlePlumeStructure = _structure())
    data = plumeFigure(nozzle)
    assert data.boundarySource == 'correlated' and data.fieldX.size == 0
    assert data.interiorX.size and data.interiorX.max() <= 0.60
    supersonic = data.interiorMach[data.interiorMach >= 1.0]
    assert data.machRange[1] == pytest.approx(float(supersonic.max()))

#--------------------------------------------------------------------------------------------------------------------------#
# -- The interactive renderings -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _markerTraces(figure):
    return [trace for trace in figure.data if trace.mode == 'markers']

@pytest.mark.parametrize('quantity', ['mach', 'pressure', 'temperature'])
def testTheInteractiveFieldSpansTheInjectorFaceToTheExitPlane(quantity):
    nozzle = _syntheticNozzle()
    figure = plotlyField(stitchedFieldFigure(nozzle, quantity))
    x = np.concatenate([np.asarray(trace.x) for trace in _markerTraces(figure)])
    throatX = nozzle.xNozzleWall[int(np.argmin(nozzle.rNozzleWall))]

    # The synthetic mesh runs on to 0.80 m; the built wall ends at 0.60 m
    assert x.min() == pytest.approx(nozzle.xNozzleWall[0])
    assert x.max() <= nozzle.xNozzleWall[-1]
    # The seam is marked at the throat, and every label carries text
    assert any(shape.x0 == pytest.approx(throatX) and shape.x1 == pytest.approx(throatX) for shape in figure.layout.shapes)
    assert all(annotation.text for annotation in figure.layout.annotations)

def testTheInteractivePressureIsShadedOnALogarithmicScale():
    data = stitchedFieldFigure(_syntheticNozzle(), 'pressure')
    traces = _markerTraces(plotlyField(data))
    shaded = np.concatenate([np.asarray(trace.marker.color) for trace in traces])
    read = np.concatenate([np.asarray(trace.customdata) for trace in traces])
    # The color is the logarithm of the value the hover reads, and the bar is ticked at 1, 2 and 5
    # of each decade
    assert np.allclose(shaded, np.log10(read))
    bar = next(trace.marker.colorbar for trace in traces if trace.marker.showscale)
    ticks = 10.0 ** np.asarray(bar.tickvals)
    mantissas = ticks / 10.0 ** np.floor(np.log10(ticks) + 1e-9)
    assert ticks.size >= 3 and np.all(np.isclose(mantissas[:, None], [1.0, 2.0, 5.0]).any(axis = 1))

def _heatmap(figure):
    [field] = [trace for trace in figure.data if trace.type == 'heatmap']
    return np.asarray(field.x), np.asarray(field.y), np.asarray(field.z, dtype = float), field

def testTheInteractivePlumeShadesTheNozzleAndTheMarchAsOneField():
    nozzle = _syntheticNozzle(nozzlePlumeField = _plume(), nozzlePlumeStructure = _structure())
    data = plumeFigure(nozzle)
    x, r, mach, field = _heatmap(plotlyPlume(data))
    # From the injector face to the end of the march, on the scale of the supersonic flow
    assert x[0] == pytest.approx(nozzle.xNozzleWall[0]) and x[-1] == pytest.approx(0.90)
    assert field.zmin == pytest.approx(data.machRange[0]) and field.zmax == pytest.approx(4.6)
    axis = int(np.argmin(np.abs(r)))
    chamber, plume = x < -0.12, x > 0.63
    # The chamber reads its own subsonic Mach number, and the plume the march's
    assert np.all(mach[axis, chamber] < 1.0)
    assert np.allclose(mach[axis, plume], 4.6, atol = 1e-6)
    # Nothing is shaded outside the wall: in the chamber, past its 0.09 m radius
    assert np.all(np.isnan(mach[np.ix_(np.abs(r) > 0.095, chamber)]))

def testTheInteractivePlumeOfARunThatDidNotMarchShadesTheNozzle():
    nozzle = _syntheticNozzle(nozzlePlumeField = _plume(solved = False), nozzlePlumeStructure = _structure())
    x, _, mach, _ = _heatmap(plotlyPlume(plumeFigure(nozzle)))
    assert x[0] == pytest.approx(nozzle.xNozzleWall[0]) and x[-1] <= 0.60 + 1e-9
    assert np.isfinite(mach).any()

def testOnlyTheFirstShockCellIsLabelled():
    data = PlumeFigure(wallX = np.array([0.0, 0.6]), wallR = np.array([0.05, 0.3]),
                       boundaryX = np.array([0.6, 0.9]), boundaryR = np.array([0.3, 0.4]),
                       cellX = np.array([0.9, 1.5, 2.1]))
    figure = plotlyPlume(data)
    texts = [annotation.text for annotation in figure.layout.annotations]
    # An annotation without text draws as plotly.js's placeholder, 'new text'
    assert all(texts)
    assert texts.count('shock cells') == 1
    assert len([shape for shape in figure.layout.shapes if shape.type == 'line']) == 3

#--------------------------------------------------------------------------------------------------------------------------#
# -- The views -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _cooledNozzle():

    '''Everything a jacketed, film-cooled run with a radiative extension keeps for the views.'''

    nozzle = _syntheticNozzle()
    stations = 30
    x = np.linspace(-0.28, 0.05, stations)
    r = np.interp(x, nozzle.xNozzleWall, nozzle.rNozzleWall)
    ramp = np.linspace(0.0, 1.0, stations)
    nozzle.channelThermalResults = {
        'xHotWall3D': x, 'rHotWall3D': r, 'temperature': 40.0 + 120.0 * ramp[::-1],
        'pressure': 12.0e6 - 1e5 * ramp[::-1], 'wallTemperature': 500.0 + 250.0 * np.sin(np.pi * ramp),
        'velocity': 100.0 + 50.0 * ramp, 'machNumber': 0.1 + 0.1 * ramp, 'heatTransfer': 1000.0 + 1500.0 * ramp,
        'heatFlux': 1e7 + 6e7 * ramp, 'density': 70.0 - 50.0 * ramp, 'viscosity': 1e-5 * (1.0 + ramp),
        'specificHeat': 1.4e4 + 1e3 * ramp, 'nusseltNumber': 2000.0 + 3000.0 * ramp,
        'exhaustConvectiveHeatTransferCoef': 1e4 + 2e4 * ramp, 'coolantConvectiveHeatTransferCoef': 3e4 + 9e4 * ramp,
        'reynoldsNumber': 1e6 + 1e6 * ramp, 'radiativeHeatTransfer': 50.0 * ramp,
        'drivingTemperature': 3000.0 + 300.0 * ramp}
    nozzle.maxWallTemperature, nozzle.nChannel, nozzle.coolant = 800.0, 60, 'Hydrogen'

    nozzle.xRegenNozzle, nozzle.rRegenNozzle = x, r
    effectiveness = np.exp(-ramp * 8.0)
    nozzle.regenSectionFilmEffectiveness = effectiveness
    nozzle.regenSectionNearWallRecoveryTemperature = np.full(stations, 3400.0)
    nozzle.regenSectionFilmDrivingTemperature = 3400.0 - effectiveness * 3100.0
    nozzle.regenSectionFilmEntrainmentFlowRatio = 20.0 * ramp
    nozzle.regenSectionFilmWallMixtureRatio = 4.0 * ramp
    nozzle.filmCooling, nozzle.filmCoolingModel, nozzle.filmCoolant = 'on', 'sp8124Entrainment', 'Hydrogen'
    nozzle.filmMassFlow, nozzle.filmSlotHeight, nozzle.filmSurvivalLength = 0.3, 0.0015, 0.05

    extensionX = np.linspace(0.05, 0.60, 25)
    nozzle.extensionWallTemperature = 2700.0 - 800.0 * np.linspace(0.0, 1.0, 25)
    nozzle.radiativeExtensionSolution = types.SimpleNamespace(
        axialPosition = extensionX, radius = np.interp(extensionX, nozzle.xNozzleWall, nozzle.rNozzleWall),
        extensionWallTemperature = nozzle.extensionWallTemperature,
        extensionEquilibriumTemperature = nozzle.extensionWallTemperature + 3.0,
        extensionConvectiveFlux = np.linspace(2e6, 5e5, 25), extensionGasRadiativeFlux = np.zeros(25),
        extensionEmittedFlux = np.linspace(2e6, 5e5, 25), extensionConductionFlux = np.zeros(25),
        extensionPeakWallTemperature = 2700.0, extensionTemperatureLimit = 1673.15,
        extensionTemperatureMargin = 1673.15 - 2700.0, extensionEnergyBalanceResidual = 1e-12)
    nozzle.extensionMaterial, nozzle.extensionAtmosphere = 'C103', 'inert'

    return nozzle

def _drawn(draw, nozzle, *arguments, mode: str = 'dark'):

    '''

    A drawer's figure on the pane the static renderer draws into (novaGui.views.HeadlessPane), in
    a palette mode, drawn through to pixels. The mode is put back to dark after.

    '''

    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from novaGui import themeColors, views

    themeColors.bindPalette(mode)
    try:
        pane = views.HeadlessPane(750, 500, 1.0)
        draw(pane, nozzle, *arguments)
        FigureCanvasAgg(pane.figure).draw()
    finally:
        themeColors.bindPalette('dark')
    return pane

@pytest.mark.parametrize('name', ['drawWallMap', 'drawJacketTemperatures', 'drawCoolantFlow', 'drawCoolantProperties',
                                  'drawHeatFlux', 'drawFilm', 'drawExtension'])
def testEveryCoolingViewDrawsInBothModes(name):
    from novaGui import thermalPlots

    nozzle = _cooledNozzle()
    for mode in ('dark', 'light'):
        pane = _drawn(getattr(thermalPlots, name), nozzle, mode = mode)
        assert pane.messageText is None and len(pane.figure.get_axes()) >= 2

def testUnderABarrierTheMetalIsDrawnAgainstTheLimit():
    from novaGui import thermalPlots

    nozzle = _cooledNozzle()
    results = nozzle.channelThermalResults
    results['metalWallTemperature'] = np.asarray(results['wallTemperature']) - 300.0
    pane = _drawn(thermalPlots.drawJacketTemperatures, nozzle)
    lines = {line.get_label(): line for line in pane.figure.get_axes()[0].get_lines()}

    assert np.array_equal(lines['Hot wall'].get_ydata(), results['metalWallTemperature'])
    assert np.array_equal(lines['Coating surface'].get_ydata(), results['wallTemperature'])

@pytest.mark.parametrize('name', ['drawWallMap', 'drawFilm', 'drawExtension'])
def testACoolingViewWithNothingToDrawSaysSo(name):
    from novaGui import thermalPlots

    assert _drawn(getattr(thermalPlots, name), _syntheticNozzle()).messageText

def testTheStaticPlumeOfARunThatDidNotMarchShadesTheNozzle():
    from novaGui.plotting import drawPlume

    nozzle = _syntheticNozzle(nozzlePlumeField = _plume(solved = False), nozzlePlumeStructure = _structure())
    for mode in ('dark', 'light'):
        pane = _drawn(drawPlume, nozzle, mode = mode)
        # The shading and its color bar beside the plot
        assert pane.messageText is None and len(pane.figure.get_axes()) >= 2
        assert pane.figure.get_axes()[0].collections

@pytest.mark.parametrize('quantity', ['mach', 'pressure', 'temperature'])
def testTheFieldViewDraws(quantity):
    from novaGui.plotting import drawField

    pane = _drawn(drawField, _syntheticNozzle(), quantity)
    assert pane.messageText is None and pane.figure.get_axes()

def _nearWallNozzle(**extra):

    '''The synthetic nozzle with the near-wall exhaust state the flow solve samples.'''

    stations = 40
    mach = np.linspace(0.2, 3.8, stations)
    return _syntheticNozzle(nozzleNearWallTemperature = 3400.0 / (1.0 + 0.1 * mach ** 2),
                            nozzleNearWallPressure = 7e6 / (1.0 + 0.1 * mach ** 2) ** 6,
                            nozzleNearWallMachNumber = mach, **extra)

def _pngBytes(figure) -> bytes:

    import io

    buffer = io.BytesIO()
    figure.savefig(buffer, format = 'png', dpi = 100, facecolor = figure.get_facecolor())
    return buffer.getvalue()

_staticViews = {'contour':     ('drawContour', 'drawContourFigure', ()),
                'nearWall':    ('drawNearWall', 'drawNearWallFigure', ()),
                'mach':        ('drawField', 'drawFieldFigure', ('mach',)),
                'pressure':    ('drawField', 'drawFieldFigure', ('pressure',)),
                'temperature': ('drawField', 'drawFieldFigure', ('temperature',))}

@pytest.mark.parametrize('key', sorted(_staticViews))
def testTheGuisStaticViewIsTheDrawingARunWrites(key):

    '''The GUI's static contour, near-wall and field views are NOVA.figures' drawing of the same run, pixel for pixel.'''

    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    from NOVA import figures
    from novaGui import plotting

    guiName, novaName, arguments = _staticViews[key]
    nozzle = _nearWallNozzle()
    for mode in ('dark', 'light'):
        pane = _drawn(getattr(plotting, guiName), nozzle, *arguments, mode = mode)
        drawn = getattr(figures, novaName)(nozzle, *arguments, figure = Figure(figsize = (7.5, 5.0)), mode = mode)
        # Drawn through to pixels once, as the pane was: a constrained layout settles a little further each draw
        FigureCanvasAgg(drawn).draw()
        assert pane.messageText is None
        assert _pngBytes(pane.figure) == _pngBytes(drawn)

def testTheSeamLabelsStayInsideTheFieldHoweverShortTheChamber():
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    from NOVA import figures

    # A chamber a twentieth of the field's length, too short for either label to lie across it
    nozzle = _syntheticNozzle()
    keep = nozzle.xNozzleWall >= -0.03
    nozzle.xNozzleWall, nozzle.rNozzleWall = nozzle.xNozzleWall[keep], nozzle.rNozzleWall[keep]
    figure = figures.drawFieldFigure(nozzle, 'mach')
    canvas = FigureCanvasAgg(figure)
    canvas.draw()
    renderer = canvas.get_renderer()

    axes = figure.axes[0]
    plot = axes.get_window_extent(renderer)
    labels = [text for text in axes.texts if text.get_text() in ('one dimensional', 'characteristics')]
    assert len(labels) == 2
    for label in labels:
        extent = label.get_window_extent(renderer)
        assert plot.x0 <= extent.x0 and extent.x1 <= plot.x1 and plot.y0 <= extent.y0 and extent.y1 <= plot.y1

def testTheFieldIsShadedAcrossTheSeamWhereverTheWallIsSampled():
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    from NOVA import figures

    figure = figures.drawFieldFigure(_offPlaneNozzle(), 'mach')
    figure.set_dpi(200.0)
    canvas = FigureCanvasAgg(figure)
    canvas.draw()
    pixels = np.asarray(canvas.buffer_rgba())
    axes = figure.axes[0]

    def color(x: float, r: float) -> np.ndarray:
        column, row = axes.transData.transform((x, r))
        return pixels[pixels.shape[0] - 1 - int(round(row)), int(round(column)), :3].astype(int)

    # Outside the wall the axes show through. Either side of the throat plane, on the axis and
    # halfway to the wall, the field is shaded, including the 5.3 mm between the smallest station
    # and the plane.
    background = color(-0.0026, -0.12)
    for x in (-0.0026, 0.0026):
        for r in (0.0, 0.025):
            assert np.abs(color(x, r) - background).max() > 8, f'unshaded at x = {x} m, r = {r} m'

def testTheViewStyleIsTheGuisInEveryMode():

    from NOVA import figures
    from novaGui import themeColors

    try:
        for mode in ('dark', 'light'):
            themeColors.bindPalette(mode)
            assert figures._viewStyle(mode) == themeColors.matplotlibRcParams()
    finally:
        themeColors.bindPalette('dark')

def testADrawingIsTheSameWhateverRcParamsAreInForce():

    '''

    A view takes its style for the length of the drawing and gives the rcParams back, so a script's
    own settings neither change the figure nor are changed by it.

    '''

    import matplotlib

    from NOVA import figures

    nozzle = _nearWallNozzle()
    foreign = {'font.size': 20, 'text.color': 'red', 'axes.facecolor': 'red', 'figure.facecolor': 'red',
               'xtick.color': 'red', 'ytick.color': 'red', 'xtick.labelsize': 30, 'axes.titlesize': 30,
               'grid.color': 'red', 'legend.fontsize': 30}
    for draw in (lambda: figures.drawContourFigure(nozzle), lambda: figures.drawNearWallFigure(nozzle),
                 lambda: figures.drawFieldFigure(nozzle, 'pressure')):
        plain = _pngBytes(draw())
        with matplotlib.rc_context(foreign):
            assert _pngBytes(draw()) == plain
            assert matplotlib.rcParams['font.size'] == 20

def testARunWritesTheStaticViewsItHasDataFor(tmp_path):

    from NOVA import figures

    written = figures.exportStaticFigures(_nearWallNozzle(), str(tmp_path / 'full'))
    assert sorted(os.path.basename(path) for path in written) == sorted(figures.staticFigureFiles)
    assert all(open(path, 'rb').read(8) == b'\x89PNG\r\n\x1a\n' for path in written)

    # No characteristic mesh: the contour and the near-wall state alone
    written = figures.exportStaticFigures(_nearWallNozzle(allXPoints = None), str(tmp_path / 'noMesh'))
    assert sorted(os.path.basename(path) for path in written) == ['contourSegmentsVisualization.png',
                                                                   'nearWallProperties.png']

def _multiPassNozzle():

    '''A jacketed run whose coolant goes down one family and back up the other.'''

    nozzle = _cooledNozzle()
    results = nozzle.channelThermalResults
    stations = len(results['xHotWall3D'])
    down = np.arange(12, stations)

    def passOf(name, picked, count):
        passResults = {'xHotWall3D': np.asarray(results['xHotWall3D'])[picked],
                       'temperature': np.linspace(40.0, 160.0, len(picked)),
                       'wallTemperature': np.linspace(500.0, 700.0, len(picked))}
        return types.SimpleNamespace(name = name, stations = picked, channelCount = count, results = passResults)

    nozzle.coolantCircuit = 'oneAndHalfPass'
    nozzle.coolantCircuitSolution = types.SimpleNamespace(
        circuit = 'oneAndHalfPass', down = passOf('down', down, 30), up = passOf('up', np.arange(stations), 30))
    return nozzle

@pytest.mark.parametrize('build', [_cooledNozzle, _multiPassNozzle])
def testTheCircuitViewDrawsInBothModes(build):
    from novaGui import thermalPlots

    nozzle = build()
    for mode in ('dark', 'light'):
        assert len(_drawn(thermalPlots.drawCircuit, nozzle, mode = mode).figure.get_axes()) == 1

def testThePassesViewDrawsBothFamilies():
    from novaGui import thermalPlots

    pane = _drawn(thermalPlots.drawPasses, _multiPassNozzle())
    coolantAxes = pane.figure.get_axes()[0]
    # The two families; the throat marker carries no label
    assert len([line for line in coolantAxes.get_lines() if not line.get_label().startswith('_')]) == 2

def testThePassesViewIsOfferedOnlyForAMultiPassOrExtensionCircuit():
    from novaGui.viewCatalog import availableViews

    assert 'passes' not in availableViews(_cooledNozzle())
    assert 'passes' in availableViews(_multiPassNozzle())
    assert 'circuit' in availableViews(_cooledNozzle())

#--------------------------------------------------------------------------------------------------------------------------#
# -- Each pass of the coolant in the jacket views -- #
#--------------------------------------------------------------------------------------------------------------------------#

jacketDrawers = {'wallMap': 'drawWallMap', 'jacketTemperatures': 'drawJacketTemperatures', 'coolantFlow': 'drawCoolantFlow',
                 'coolantProperties': 'drawCoolantProperties', 'heatFlux': 'drawHeatFlux'}

def _passResults(results: dict, picked, offset: float) -> dict:

    '''The jacket's station arrays on the stations a pass covers, its coolant `offset` K warmer.'''

    passResults = {name: np.asarray(values, dtype = float)[picked] for name, values in results.items()}
    passResults['temperature'] = passResults['temperature'] + offset
    return passResults

def _passNozzle(extensionPasses: int = 2):

    '''

    A one-and-a-half-pass jacket, its up pass the jacket's own arrays, and an extension circuit of
    one or two passes over stations past the throat, each pass with every array the jacket views read.

    '''

    nozzle = _multiPassNozzle()
    results = nozzle.channelThermalResults
    stations = len(results['xHotWall3D'])
    # The inlet manifold sits aft of the throat, at x = 0
    down = np.flatnonzero(np.asarray(results['xHotWall3D']) > 0.01)
    nozzle.coolantCircuitSolution.down.results = _passResults(results, down, -20.0)
    nozzle.coolantCircuitSolution.up.results = results

    # The extension circuit runs past the jacket, on its own coolant and channels
    extension = dict(results)
    extension['xHotWall3D'] = np.linspace(0.1, 0.5, stations)
    extension['rHotWall3D'] = np.interp(extension['xHotWall3D'], nozzle.xNozzleWall, nozzle.rNozzleWall)
    everyStation = np.arange(stations)
    sizing = types.SimpleNamespace(channelThermalResults = _passResults(extension, everyStation, 30.0), nChannel = 90,
                                   maxWallTemperature = 850.0)
    circuit = None
    if extensionPasses == 2:
        circuit = types.SimpleNamespace(
            down = types.SimpleNamespace(name = 'down', channelCount = 90, results = _passResults(extension, everyStation, 10.0)),
            up = types.SimpleNamespace(name = 'up', channelCount = 90, results = sizing.channelThermalResults))
    nozzle.extensionCircuitSolution = types.SimpleNamespace(sizing = sizing, circuit = circuit, coolant = 'Methane')
    return nozzle

def testTheJacketViewsListEveryPassAndDrawTheJacketsOwnUnlessAnotherIsPicked():
    from novaGui import thermalPlots

    assert [entry.key for entry in thermalPlots.coolantPasses(_cooledNozzle())] == ['jacket']
    assert [entry.key for entry in thermalPlots.coolantPasses(_passNozzle(1))] == ['jacketDown', 'jacketUp', 'extension']
    nozzle = _passNozzle()
    passes = thermalPlots.coolantPasses(nozzle)
    assert [(entry.key, entry.label) for entry in passes] == [
        ('jacketDown', 'Jacket, down pass'), ('jacketUp', 'Jacket, up pass'),
        ('extensionDown', 'Extension circuit, down pass'), ('extensionUp', 'Extension circuit, up pass')]

    # The up pass is the jacket's own arrays; an extension pass carries its own coolant, channels and limit
    assert thermalPlots.coolantPass(nozzle).results is nozzle.channelThermalResults
    assert thermalPlots.coolantPass(nozzle, 'noSuchPass').key == 'jacketUp'
    chosen = thermalPlots.coolantPass(nozzle, 'extensionDown')
    assert (chosen.coolant, chosen.channelCount, chosen.wallLimit) == ('Methane', 90, 850.0)
    assert thermalPlots.coolantPass(_syntheticNozzle()) is None

@pytest.mark.parametrize('key', sorted(jacketDrawers))
def testEveryJacketViewDrawsEveryPassInBothRenderers(key):
    import json

    from novaGui import thermalPlots, views

    nozzle = _passNozzle()
    for entry in thermalPlots.coolantPasses(nozzle):
        pane = _drawn(getattr(thermalPlots, jacketDrawers[key]), nozzle, entry.key)
        assert pane.messageText is None and pane.figure.get_axes()
        figure = json.loads(views.interactiveFigure(nozzle, key, 'dark', passKey = entry.key))
        assert entry.name.lower() in figure['layout']['title']['text'].lower()

def testAPassIsDrawnFromItsOwnArraysAndTheThroatOnlyWhereThePassCoversIt():
    import json

    from novaGui import thermalPlots, views

    nozzle = _passNozzle()
    pane = _drawn(thermalPlots.drawJacketTemperatures, nozzle, 'jacketDown')
    coolantAxes = pane.figure.get_axes()[1]
    drawn = next(line for line in coolantAxes.get_lines() if line.get_linewidth() == 1.8)
    assert np.array_equal(drawn.get_ydata(), nozzle.coolantCircuitSolution.down.results['temperature'])

    def throatLines(passKey):
        figure = json.loads(views.interactiveFigure(nozzle, 'heatFlux', 'dark', passKey = passKey))
        return len([shape for shape in figure['layout'].get('shapes', []) if shape.get('type') == 'line'])

    # The up pass runs the whole jacket past the throat; the down pass starts aft of it, the extension further aft
    assert (throatLines('jacketUp'), throatLines('jacketDown'), throatLines('extensionUp')) == (3, 0, 0)

def testASinglePassJacketKeepsItsTitles():
    import json

    from novaGui import views

    figure = json.loads(views.interactiveFigure(_cooledNozzle(), 'jacketTemperatures', 'dark'))
    assert figure['layout']['title']['text'] == 'Wall and coolant temperatures'

def testTheJacketsOwnPassIsDrawnOverTheComparedRunsOwnAndAnotherOverTheSamePassOrNotAtAll():
    import json

    from novaGui import views

    def compared(nozzle, other, passKey):
        figure = json.loads(views.interactiveFigure(nozzle, 'coolantFlow', 'dark', compare = other, passKey = passKey,
                                                    labels = ('this run', 'that run')))
        return any((trace.get('name') or '').endswith('that run') for trace in figure['data'])

    assert compared(_passNozzle(), _passNozzle(), 'jacketDown')
    assert not compared(_passNozzle(), _cooledNozzle(), 'jacketDown')
    # The pass each jacket reports, named or not, drawn over the other's
    assert compared(_passNozzle(), _cooledNozzle(), None) and compared(_passNozzle(), _cooledNozzle(), 'jacketUp')
