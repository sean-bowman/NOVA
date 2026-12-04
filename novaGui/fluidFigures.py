# -- NOVA GUI Fluid Figures -- #

'''

The Fluids workspace's plots, table and CSV, from what novaGui.fluids solved.

`figures` gives one plotly figure a property, as plain dicts in the palette of a mode: a line for one
range, a contour map or a 3D surface for two. `table` gives the rows of a single state. `csvText` gives
every state drawn. All three are in the display units asked for, {code: unit}, a quantity without one in
its default.

A map is one hue from dark to light, so what is drawn over it reads by ink: the saturation line and the
critical point in the text color, the pseudo-critical line dashed, and a run's coolant in the accent. The
passes of the coolant share that color and differ by dash, each named where it comes in. Every line over a
map has a casing in the background color, so it holds over the light and dark ends alike.

A quantity that spans more than a factor of thirty over a map, as density does across the dome, is colored
by its logarithm.

Author: Sean Bowman
Date:   12/03/2026

'''

# Standard library imports
import csv
import io
import math

# Third-party imports
import numpy as np

# Local imports
from . import themeColors

logColorSpan = 30.0       # a map that spans more than this, all above zero, is colored by its logarithm
logLineSpan = 300.0       # a line that spans more than this has a logarithmic axis
passDashes = ('solid', 'dash', 'dot', 'dashdot')

#--------------------------------------------------------------------------------------------------------------------------#
# -- Numbers and names -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _states():

    # Here rather than at the top: the server starts without importing the solver
    from NOVA import fluidStates

    return fluidStates

def unitOf(code: str, units: dict) -> str:

    '''The unit a quantity is shown in: the one asked for, or its default.'''

    offered = [shown for shown, _ in _states().QUANTITIES[code].units]
    asked = (units or {}).get(code)

    return asked if asked in offered else offered[0]

def _shown(code: str, values, units: dict) -> np.ndarray:

    return _states().shownIn(code, values, unitOf(code, units))

def _named(code: str, units: dict) -> str:

    '''A quantity with its unit: 'Pressure [MPa]'.'''

    unit = unitOf(code, units)
    label = _states().QUANTITIES[code].label

    return label if unit == '-' else f'{label} [{unit}]'

def _drawn(text: str) -> str:

    '''Text as plotly sets it, with powers raised.'''

    return text.replace('^3', '<sup>3</sup>')

def _reading(code: str, value: float, units: dict) -> str:

    '''A quantity's value in words: '10 MPa'.'''

    unit = unitOf(code, units)
    number = f'{float(_shown(code, value, units)):.5g}'

    return number if unit == '-' else f'{number} {unit}'

def _plain(values) -> list:

    '''An array as JSON takes it, to six figures, None where there is no value.'''

    values = np.asarray(values, dtype = float)
    if values.ndim > 1:
        return [_plain(row) for row in values]

    return [float(f'{value:.6g}') if math.isfinite(value) else None for value in values]

def _wide(values, span: float) -> bool:

    '''Whether positive values spread over more than a factor of `span`.'''

    values = np.asarray(values, dtype = float)
    values = values[np.isfinite(values)]

    return bool(values.size) and float(values.min()) > 0.0 and float(values.max()) > span * float(values.min())

#--------------------------------------------------------------------------------------------------------------------------#
# -- Figures -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _layout(title: str, palette: dict, **changes) -> dict:

    return {'title': {'text': title, 'font': {'color': palette['text'], 'size': 15}, 'x': 0.02, 'xanchor': 'left'},
            'font': {'color': palette['text'], 'family': 'Segoe UI, Inter, sans-serif'},
            'paper_bgcolor': palette['surface'], 'plot_bgcolor': palette['bg'],
            'margin': {'l': 70, 'r': 24, 't': 56, 'b': 60}, 'showlegend': False, 'hovermode': 'closest', **changes}

def _legendBelow() -> dict:

    '''A legend along the figure's bottom edge, where it can wrap clear of the titles at any size.'''

    return {'orientation': 'h', 'x': 0.02, 'y': 0.01, 'yref': 'container', 'yanchor': 'bottom', 'bgcolor': 'rgba(0,0,0,0)', 'font': {'size': 11}}

def _axisStyle(palette: dict) -> dict:

    return {'gridcolor': palette['border'], 'linecolor': palette['border'], 'zeroline': False, 'automargin': True}

def _lineFigure(result: dict, code: str, units: dict, palette: dict) -> dict:

    '''One property against the input that varies.'''

    axis, held = result['axis'], result['held']
    x, y = _shown(axis['code'], axis['values'], units), _shown(code, result['values'][code], units)
    unit = unitOf(code, units)
    label = _states().QUANTITIES[code].label
    data = [{'type': 'scatter', 'mode': 'lines', 'x': _plain(x), 'y': _plain(y), 'connectgaps': False,
             'line': {'color': palette['blue'], 'width': 2}, 'name': label,
             'hovertemplate': (f'{_named(axis["code"], units)} %{{x:.5g}}<br>{label} %{{y:.5g}}{"" if unit == "-" else " " + unit}'
                               '<extra></extra>')}]
    shapes, annotations = [], []
    if result['saturation'] is not None:
        place = float(_shown(axis['code'], result['saturation'], units))
        # A logarithmic axis places a shape by value and an annotation by exponent
        shapes = [{'type': 'line', 'xref': 'x', 'yref': 'paper', 'x0': place, 'x1': place, 'y0': 0.0, 'y1': 1.0,
                   'line': {'color': palette['textMuted'], 'width': 1, 'dash': 'dot'}}]
        annotations = [{'x': math.log10(place) if axis['log'] else place, 'y': 1.0, 'xref': 'x', 'yref': 'paper', 'xanchor': 'left',
                        'yanchor': 'bottom', 'showarrow': False, 'font': {'color': palette['textMuted'], 'size': 11},
                        'text': f'saturation, {_reading(axis["code"], result["saturation"], units)}'}]
    style = _axisStyle(palette)
    layout = _layout(f'{label} of {result["fluid"]} at {_reading(held["code"], held["value"], units)}', palette,
                     xaxis = {**style, 'title': {'text': _drawn(_named(axis['code'], units))}, 'type': 'log' if axis['log'] else 'linear'},
                     yaxis = {**style, 'title': {'text': '' if unit == '-' else _drawn(unit)}, 'type': 'log' if _wide(y, logLineSpan) else 'linear'},
                     hovermode = 'x', shapes = shapes, annotations = annotations)

    return {'data': data, 'layout': layout}

def _colorAxis(z: np.ndarray, code: str, units: dict) -> tuple:

    '''A map's colored values and its color bar, by logarithm where the quantity spans decades.'''

    title = {'text': _drawn(unitOf(code, units)) if unitOf(code, units) != '-' else '', 'side': 'right'}
    if not _wide(z, logColorSpan):
        return z, {'title': title, 'thickness': 14, 'outlinewidth': 0}
    colored = np.log10(z)
    low, high = float(np.nanmin(colored)), float(np.nanmax(colored))
    ticks = [exponent + math.log10(lead) for exponent in range(math.floor(low), math.ceil(high) + 1) for lead in (1, 2, 5)]
    ticks = [tick for tick in ticks if low <= tick <= high]
    if len(ticks) > 9:
        ticks = [tick for tick in ticks if abs(tick - round(tick)) < 1e-9]

    return colored, {'title': title, 'thickness': 14, 'outlinewidth': 0, 'tickvals': ticks,
                     'ticktext': [f'{float(f"{10.0**tick:.3g}"):g}' for tick in ticks]}

def _over(x, y, palette: dict, name: str, color: str, hover: str, width: float = 2.0, dash: str = 'solid') -> list:

    '''A line over a map, on its casing.'''

    x, y = _plain(x), _plain(y)

    return [{'type': 'scatter', 'mode': 'lines', 'x': x, 'y': y, 'line': {'color': palette['bg'], 'width': width + 3.0},
             'hoverinfo': 'skip', 'showlegend': False},
            {'type': 'scatter', 'mode': 'lines', 'x': x, 'y': y, 'line': {'color': color, 'width': width, 'dash': dash},
             'name': name, 'hovertemplate': hover + '<extra></extra>', 'showlegend': True}]

def _span(axis: dict, shown: np.ndarray, paths: list) -> list:

    '''An axis range that holds the map and every coolant path, as plotly takes it.'''

    every = np.concatenate([np.ravel(values) for values in (shown, *paths)])
    every = every[np.isfinite(every)]
    low, high = float(every.min()), float(every.max())
    if axis['log']:
        return [math.log10(low), math.log10(high)]

    return [low, high]

def _mapFigure(result: dict, code: str, units: dict, palette: dict, colorscale: list) -> dict:

    '''One property over two inputs, as a contour map.'''

    across, up = result['axes']
    x, y = _shown(across['code'], across['values'], units), _shown(up['code'], up['values'], units)
    z = _shown(code, result['values'][code], units)
    colored, bar = _colorAxis(z, code, units)
    unit, label = unitOf(code, units), _states().QUANTITIES[code].label
    reading = (f'{_named(across["code"], units)} %{{x:.5g}}<br>{_named(up["code"], units)} %{{y:.5g}}<br>'
               f'{label} %{{customdata:.5g}}{"" if unit == "-" else " " + unit}<extra></extra>')
    data = [{'type': 'contour', 'x': _plain(x), 'y': _plain(y), 'z': _plain(colored), 'customdata': _plain(z), 'colorscale': colorscale,
             'connectgaps': False, 'ncontours': 16, 'line': {'color': palette['bg'], 'width': 0.7}, 'colorbar': bar,
             'contours': {'coloring': 'heatmap'}, 'hovertemplate': reading, 'hoverongaps': False, 'showlegend': False}]

    def along(line: dict) -> tuple:
        return _shown(across['code'], line[across['code']], units), _shown(up['code'], line[up['code']], units)

    hover = f'{_named(across["code"], units)} %{{x:.5g}}<br>{_named(up["code"], units)} %{{y:.5g}}'
    if 'Q' not in (across['code'], up['code']):
        saturation = result['saturation']
        data += _over(*along(saturation), palette, 'saturation', palette['text'], f'saturation<br>{hover}')
        if len(result['pseudocritical'][across['code']]) > 1:
            data += _over(*along(result['pseudocritical']), palette, 'pseudo-critical', palette['text'],
                          f'pseudo-critical: the greatest specific heat along an isobar<br>{hover}', width = 1.5, dash = 'dash')
        point = along({key: [value] for key, value in result['critical'].items()})
        data.append({'type': 'scatter', 'mode': 'markers', 'x': _plain(point[0]), 'y': _plain(point[1]), 'name': 'critical point',
                     'marker': {'color': palette['text'], 'size': 9, 'line': {'color': palette['bg'], 'width': 2}},
                     'hovertemplate': f'critical point<br>{hover}<extra></extra>', 'showlegend': True})

    annotations, reachX, reachY = [], [], []
    for order, entry in enumerate(result['passes']):
        pathX, pathY = along(entry['values'])
        known = np.flatnonzero(np.isfinite(pathX) & np.isfinite(pathY))
        if not len(known):
            continue
        reachX.append(pathX)
        reachY.append(pathY)
        data += _over(pathX, pathY, palette, entry['label'], palette['accent'], f'{entry["label"]}<br>{hover}', width = 2.5,
                      dash = passDashes[order % len(passDashes)])
        start = known[0]
        data.append({'type': 'scatter', 'mode': 'markers', 'x': _plain(pathX[[start]]), 'y': _plain(pathY[[start]]), 'showlegend': False,
                     'marker': {'color': palette['accent'], 'size': 9, 'line': {'color': palette['bg'], 'width': 2}}, 'hoverinfo': 'skip'})
        # The label stands to the side with room for it
        rightward = float(np.interp(pathX[start], [np.nanmin(x), np.nanmax(x)], [0.0, 1.0])) < 0.6
        annotations.append({'x': math.log10(pathX[start]) if across['log'] else float(pathX[start]),
                            'y': math.log10(pathY[start]) if up['log'] else float(pathY[start]), 'text': f'{entry["label"]}, in',
                            'showarrow': True, 'arrowhead': 0, 'arrowwidth': 1, 'arrowcolor': palette['textMuted'],
                            'ax': 34 if rightward else -34, 'xanchor': 'left' if rightward else 'right', 'ay': 24 + 19 * order,
                            'font': {'color': palette['text'], 'size': 11}, 'bgcolor': palette['surface'], 'borderpad': 2})

    style = {**_axisStyle(palette), 'showgrid': False}
    layout = _layout(f'{label} of {result["fluid"]}', palette,
                     xaxis = {**style, 'title': {'text': _drawn(_named(across['code'], units)), 'standoff': 6}, 'type': 'log' if across['log'] else 'linear',
                              'range': _span(across, x, reachX)},
                     yaxis = {**style, 'title': {'text': _drawn(_named(up['code'], units))}, 'type': 'log' if up['log'] else 'linear',
                              'range': _span(up, y, reachY)},
                     showlegend = True, annotations = annotations, legend = _legendBelow())
    layout['margin'] = {**layout['margin'], 'b': 100}

    return {'data': data, 'layout': layout}

def _surfaceFigure(result: dict, code: str, units: dict, palette: dict, colorscale: list) -> dict:

    '''One property over two inputs, as a surface standing over them.'''

    across, up = result['axes']
    x, y = _shown(across['code'], across['values'], units), _shown(up['code'], up['values'], units)
    z = _shown(code, result['values'][code], units)
    colored, bar = _colorAxis(z, code, units)
    tall = _wide(z, logColorSpan)
    unit, label = unitOf(code, units), _states().QUANTITIES[code].label
    hover = (f'{_named(across["code"], units)} %{{x:.5g}}<br>{_named(up["code"], units)} %{{y:.5g}}<br>'
             f'{label} %{{z:.5g}}{"" if unit == "-" else " " + unit}')
    data = [{'type': 'surface', 'x': _plain(x), 'y': _plain(y), 'z': _plain(z), 'surfacecolor': _plain(colored), 'colorscale': colorscale,
             'colorbar': bar, 'connectgaps': False, 'hovertemplate': hover + '<extra></extra>'}]

    lines = [] if 'Q' in (across['code'], up['code']) else [('saturation', result['saturation'], palette['text'], 'solid')]
    lines += [(entry['label'], entry['values'], palette['accent'], passDashes[order % len(passDashes)])
              for order, entry in enumerate(result['passes'])]
    for name, line, color, dash in lines:
        data.append({'type': 'scatter3d', 'mode': 'lines', 'x': _plain(_shown(across['code'], line[across['code']], units)),
                     'y': _plain(_shown(up['code'], line[up['code']], units)), 'z': _plain(_shown(code, line[code], units)),
                     'line': {'color': color, 'width': 6, 'dash': dash}, 'name': name, 'hovertemplate': f'{name}<br>{hover}<extra></extra>'})

    def sceneAxis(named: str, log: bool, **changes) -> dict:
        return {'title': {'text': _named(named, units)}, 'type': 'log' if log else 'linear', **({'dtick': 1} if log else {}),
                'gridcolor': palette['border'], 'backgroundcolor': palette['bg'], 'showbackground': True, 'zerolinecolor': palette['border'],
                **changes}

    layout = _layout(f'{label} of {result["fluid"]}', palette, showlegend = True, scene = {
        'xaxis': sceneAxis(across['code'], across['log'], range = _span(across, x, [])),
        'yaxis': sceneAxis(up['code'], up['log'], range = _span(up, y, [])), 'zaxis': sceneAxis(code, tall),
        'aspectmode': 'manual', 'aspectratio': {'x': 1.2, 'y': 1.2, 'z': 0.8},
        'camera': {'eye': {'x': -1.55, 'y': -1.65, 'z': 0.95}, 'center': {'x': 0.0, 'y': 0.0, 'z': -0.12}}})
    layout['margin'] = {'l': 0, 'r': 0, 't': 56, 'b': 24}
    layout['legend'] = _legendBelow()

    return {'data': data, 'layout': layout}

def figures(result: dict, units: dict, mode: str, surface: bool = False) -> list:

    '''

    The figures of a solved request, one a property.

    Returns:
    --------
    list : [{'key': code, 'data', 'layout'}]; empty for a single state

    '''

    if result['kind'] == 'point':
        return []
    palette = themeColors.palettes[mode]
    if result['kind'] == 'line':
        return [{'key': code, **_lineFigure(result, code, units, palette)} for code in result['values']]

    from NOVA.palette import plotlyColorscale

    build = _surfaceFigure if surface else _mapFigure

    return [{'key': code, **build(result, code, units, palette, plotlyColorscale('mach', mode))} for code in result['values']]

#--------------------------------------------------------------------------------------------------------------------------#
# -- Table, notes and CSV -- #
#--------------------------------------------------------------------------------------------------------------------------#

def table(result: dict, units: dict) -> list:

    '''A single state's quantities: [{'code', 'label', 'value' or None, 'unit'}]; empty for a plot.'''

    if result['kind'] != 'point':
        return []

    return [{'code': code, 'label': _states().QUANTITIES[code].label, 'unit': unitOf(code, units),
             'value': float(f'{float(_shown(code, value, units)):.7g}') if math.isfinite(value) else None}
            for code, value in result['values'].items()]

def validationModels(result: dict) -> list:

    '''The validation records (docs/validationStatus.json) behind the quantities a result shows.'''

    transport = result['backend'] == 'CoolProp' and {'VIS', 'TCX', 'PRANDTL'} & set(result['values'])

    return ['fluidStates', 'fluidTransport'] if transport else ['fluidStates']

def notes(result: dict) -> list:

    '''What a reader should know of the states drawn: those left blank, and why.'''

    said = []
    if result['missing'] and result['kind'] == 'point':
        said.append('The fluid has no such state: it is frozen there, or past the range of its equation of state.')
    elif result['missing']:
        said.append(f'{result["missing"]} of {result["states"]} states are blank: the fluid is frozen there, or past the range of '
                    f'its equation of state.')
    for entry in result.get('passes', []):
        if entry['missing']:
            said.append(f'{entry["label"]}: {entry["missing"]} stations are past the range of the fluid\'s equation of state.')

    return said

def csvText(result: dict, units: dict) -> str:

    '''Every state of a solved request as CSV: its inputs, each property and its phase, a row a state.'''

    phases = _states().PHASES
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator = '\n')
    writer.writerow([f'{result["fluid"]}, {result["backend"]}'])
    if result['kind'] == 'point':
        writer.writerow(['Quantity', 'Value', 'Unit'])
        writer.writerows([row['label'], '' if row['value'] is None else row['value'], row['unit']] for row in table(result, units))
        writer.writerow(['Phase', result['phase'], ''])
        return buffer.getvalue()

    if result['kind'] == 'line':
        axis, held = result['axis'], result['held']
        inputs = [(axis['code'], np.asarray(axis['values'])), (held['code'], np.full(len(axis['values']), held['value']))]
    else:
        across, up = result['axes']
        gridX, gridY = np.meshgrid(across['values'], up['values'])
        inputs = [(across['code'], gridX.ravel()), (up['code'], gridY.ravel())]
    outputs = [(code, np.ravel(column)) for code, column in result['values'].items() if code not in dict(inputs)]
    columns = [(code, _shown(code, column, units)) for code, column in inputs + outputs]
    writer.writerow([_named(code, units) for code, _ in columns] + ['Phase'])
    for index, phase in enumerate(np.ravel(result['phases'])):
        # The gap put in where a line crosses the saturation line is not a state
        if phase == 0 and result['kind'] == 'line' and all(not math.isfinite(column[index]) for _, column in columns[2:]) \
                and result['saturation'] is not None and columns[0][1][index] == _shown(columns[0][0], result['saturation'], units):
            continue
        writer.writerow([f'{column[index]:.8g}' if math.isfinite(column[index]) else '' for _, column in columns] + [phases[int(phase)]])

    return buffer.getvalue()
