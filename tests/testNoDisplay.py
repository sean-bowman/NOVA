# -- NOVA: No Figure Is Displayed -- #

'''

That a run writes its figures and displays none of them.

A figure that opens a window or a browser tab costs nothing the first time and buries a developer
on the twentieth, and nothing fails when it happens. NOVA keeps clear of it by construction. The
Matplotlib renderers in `figures.py` build `matplotlib.figure.Figure` objects without pyplot, so
there is no window to open whatever backend the process has selected, and every plotly write
passes `auto_open = False`.

The checks are structural, so they fail on the line that would bring a display back rather than on
a symptom somewhere downstream. The last one runs in a fresh interpreter, since anything else in
the session may have imported pyplot already.

Author: Sean Bowman

'''

import ast
import io
import os
import subprocess
import sys

repositoryRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
packageDirectory = os.path.join(repositoryRoot, 'src', 'NOVA')

def packageModules():

    '''Every module in the package, as a name and its parsed source.'''

    for name in sorted(os.listdir(packageDirectory)):
        if name.endswith('.py'):
            path = os.path.join(packageDirectory, name)
            yield name, ast.parse(io.open(path, encoding = 'utf-8').read())

def testNoModuleImportsPyplot():

    offenders = []
    for name, tree in packageModules():
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                modules = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom):
                modules = [node.module or ''] + [f'{node.module}.{alias.name}' for alias in node.names]
            else:
                continue
            if any(module in ('matplotlib.pyplot', 'pylab') for module in modules):
                offenders.append(f'{name}:{node.lineno}')

    assert offenders == [], 'these import pyplot, whose figures can open a window: ' + ', '.join(offenders)

def testNothingCallsShow():

    # `show` on a plotly figure starts a local server and opens a browser tab; on a pyplot figure
    # it opens a window.
    offenders = [f'{name}:{node.lineno}' for name, tree in packageModules() for node in ast.walk(tree)
                 if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                 and node.func.attr == 'show']

    assert offenders == [], 'these display a figure: ' + ', '.join(offenders)

def testEveryPlotlyWriteKeepsTheBrowserClosed():

    # plotly.offline.plot opens a browser tab unless told not to, and the package calls it under
    # an alias, so the names it is bound to are read off the imports first.
    offenders = []
    writes = 0
    for name, tree in packageModules():
        aliases = {alias.asname or alias.name for node in ast.walk(tree)
                   if isinstance(node, ast.ImportFrom) and node.module == 'plotly.offline'
                   for alias in node.names if alias.name == 'plot'}
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in aliases:
                writes += 1
                closed = any(keyword.arg == 'auto_open' and isinstance(keyword.value, ast.Constant)
                             and keyword.value.value is False for keyword in node.keywords)
                if not closed:
                    offenders.append(f'{name}:{node.lineno}')

    assert writes > 0, 'no plotly write was found, so this check has gone blind'
    assert offenders == [], 'these write a plotly figure without auto_open = False: ' + ', '.join(offenders)

def testImportingNovaLeavesPyplotUnloaded():

    script = ('import sys\n'
              'import NOVA\n'
              'from NOVA import figures, regenStations\n'
              'print(\'matplotlib.pyplot\' in sys.modules)\n')
    result = subprocess.run([sys.executable, '-c', script], cwd = repositoryRoot, capture_output = True,
                            text = True, timeout = 300)

    assert result.returncode == 0, result.stderr
    assert result.stdout.strip().splitlines()[-1] == 'False'
