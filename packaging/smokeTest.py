# -- NOVA: Smoke Test of the Standalone Build -- #

'''

Runs the built NOVA.exe from a working folder outside the checkout and drives it through its API,
as the window would:

    the server starts (--api, on a free port) and its views are ready
    it names what runs, the standalone build at the checkout's version, in its health route and as
    the first line of its log
    its update check reaches GitHub, so the frozen TLS stack works; this check needs the network
    the build carries every data file NOVA reads, as the checkout has it
    the Design form's schema loads, with the shipped configuration behind it
    a small part fuses in the geometry kernels the build carries, NOVA.exe started again on it
    the same part in two alloys comes out as two solids, each named for its alloy in the STEP file
    every validation model's passages, read from the bundled records, match the checkout's
    the shipped nozzle runs to the end in a worker process (NOVA.exe started again by spawn)
    the finished run draws an interactive (plotly) and a static (Matplotlib) figure
    the run's report renders
    a plume sweep over the run solves in a worker process of its own, one ambient solved and one,
    sea level, refused because the nozzle separates there
    exports default to a folder outside the build, the user's Documents

Usage:

    python packaging/smokeTest.py [path to NOVA.exe]    (default dist/NOVA/NOVA.exe)

Exits 0 when every check passes. The exe keeps its runs in a run store of its own, in a temporary
folder removed after (NOVA_RUN_STORE), so the user's stored runs are left alone. The exe's output
is in <temp>/NOVA/novaGui.log.

Author: Sean Bowman
Date:   11/21/2026

'''

# Standard library imports
import filecmp
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, root)

import novaGui
from novaGui import validationStatus

runTimeoutSec = 900.0
plumeTimeoutSec = 180.0

def _freePort() -> int:

    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe:
        probe.bind(('127.0.0.1', 0))
        return probe.getsockname()[1]

class Client:

    '''Requests to the exe's API on 127.0.0.1.'''

    def __init__(self, port: int):

        self.base = f'http://127.0.0.1:{port}/api'

    def get(self, path: str, timeoutSec: float = 120.0) -> tuple:

        '''(content type, body bytes) of a GET.'''

        with urllib.request.urlopen(self.base + path, timeout = timeoutSec) as response:
            return response.headers.get('Content-Type', ''), response.read()

    def json(self, path: str, body: dict | None = None) -> dict:

        data = None if body is None else json.dumps(body).encode('utf-8')
        request = urllib.request.Request(self.base + path, data = data, method = 'GET' if body is None else 'POST',
                                         headers = {'Content-Type': 'application/json'})
        with urllib.request.urlopen(request, timeout = 120) as response:
            return json.loads(response.read())

def _check(condition: bool, message: str) -> None:

    '''Print the check; on a failure, print the end of the exe's log, where its traceback is, and stop.'''

    print(('ok    ' if condition else 'FAIL  ') + message, flush = True)
    if not condition:
        log = os.path.join(tempfile.gettempdir(), 'NOVA', 'novaGui.log')
        if os.path.isfile(log):
            with open(log, encoding = 'utf-8', errors = 'replace') as handle:
                print(f'--- end of {log} ---', *handle.readlines()[-40:], sep = '', flush = True)
        raise SystemExit(1)

def _firstLogLine() -> str:

    log = os.path.join(tempfile.gettempdir(), 'NOVA', 'novaGui.log')
    if not os.path.isfile(log):
        return ''
    with open(log, encoding = 'utf-8', errors = 'replace') as handle:
        return handle.readline().rstrip('\n')

def _waitForServer(client: Client, process: subprocess.Popen, timeoutSec: float = 180.0) -> dict:

    deadline = time.monotonic() + timeoutSec
    while time.monotonic() < deadline:
        if process.poll() is not None:
            break
        try:
            health = client.json('/health')
            if health.get('viewsReady'):
                return health
        except OSError:
            pass
        time.sleep(0.5)
    return {}

def _assetsAmiss(exe: str) -> list:

    '''

    The files of NOVA's assets folder that the build lacks or carries with other contents. The shipped
    nozzle reads only some of them: a flange's bolts, a port's thread or a mark's letters are first read
    by the user who asks for one.

    '''

    source = os.path.join(root, 'src', 'NOVA', 'assets')
    built = os.path.join(os.path.dirname(exe), '_internal', 'NOVA', 'assets')
    amiss = []
    for folder, _, names in os.walk(source):
        for name in names:
            relative = os.path.relpath(os.path.join(folder, name), source)
            copy = os.path.join(built, relative)
            if not os.path.isfile(copy) or not filecmp.cmp(os.path.join(source, relative), copy, shallow = False):
                amiss.append(relative.replace(os.sep, '/'))
    return amiss

def _runShippedNozzle(client: Client) -> dict:

    with open(os.path.join(root, 'src', 'NOVA', 'assets', 'NOVANozzle.json'), encoding = 'utf-8') as handle:
        config = json.load(handle)
    submitted = client.json('/runs', {'config': config, 'mode': 'dark'})
    started = time.monotonic()
    while time.monotonic() - started < runTimeoutSec:
        result = client.json('/runs/state').get('result') or {}
        if result.get('runId') == submitted['runId']:
            return {**result, 'wallSec': time.monotonic() - started}
        time.sleep(2.0)
    return {'runId': submitted['runId'], 'ok': False, 'error': f'no result in {runTimeoutSec:.0f} s'}

def _figures(client: Client, runId: int) -> tuple:

    '''The first available view that draws interactively, and the first that draws as a PNG.'''

    available = client.json(f'/views?run={runId}')['available']
    interactive = static = None
    for key in available:
        if interactive is None:
            try:
                kind, body = client.get(f'/views/{key}/interactive?run={runId}')
                if 'json' in kind and 'data' in json.loads(body):
                    interactive = key
            except urllib.error.HTTPError:
                pass
        if static is None:
            kind, body = client.get(f'/views/{key}/static?run={runId}')
            if kind.startswith('image/png') and body[:8] == b'\x89PNG\r\n\x1a\n':
                static = key
        if interactive and static:
            break
    return available, interactive, static

def _plumeSweep(client: Client, runId: int) -> tuple:

    '''

    A plume sweep over a finished run: one ambient past the lip pressure, which the march solves,
    and sea level, where the shipped nozzle separates and the march refuses. Returns the points'
    states, and why there are none.

    '''

    lip = client.json(f'/runs/{runId}/plume-lip')
    if not lip.get('pressure'):
        return [], lip.get('reason', 'no lip pressure')
    client.json(f'/runs/{runId}/plume-sweeps', {'ambients': [lip['pressure'] / 1.5, 101325.0], 'unit': 'kPa'})
    started = time.monotonic()
    while time.monotonic() - started < plumeTimeoutSec:
        points = client.json(f'/runs/{runId}/plume-sweeps')['sweeps'][0]['points']
        if not any(point['state'] in ('queued', 'running') for point in points):
            return [point['state'] for point in points], ''
        time.sleep(1.0)
    return [], f'not solved in {plumeTimeoutSec:.0f} s'

def _fluidState(client: Client) -> tuple:

    '''

    Nitrogen at 300 K and 10 MPa from the Fluids workspace, solved in its own worker process: the density
    [kg/m^3], which the NIST WebBook gives as 111.7254, and the backend it came from.

    '''

    offered = client.json('/fluids')
    fluid = next(entry['name'] for entry in offered['fluids'] if entry['label'].lower() == 'nitrogen')
    state = client.json('/fluids/states', {'fluid': fluid, 'inputs': [{'quantity': 'T', 'value': 300.0}, {'quantity': 'P', 'value': 1.0e7}]})
    density = next(row['value'] for row in state['table'] if row['code'] == 'D')

    return density, offered['backend']

def _fusedPart(exe: str, folder: str, twoAlloys: bool = False) -> tuple:

    '''

    A small part fused by the exe's own kernels, as a run's fused part is: the exe started again on a
    job folder. The part is a ring with six channels through it, and in two alloys it is divided on a
    cylinder outside them, so every volume is a closed form.

    Returns its report and how far each solid's volume is from its closed form [-], infinite for one it lacks.

    '''

    import math
    import pickle

    import numpy as np

    sys.path.insert(0, os.path.join(root, 'src'))
    from NOVA import fusedPart

    def turned(name: str, corners: list) -> fusedPart.Revolved:

        return fusedPart.Revolved(name, [(np.array([a[0], b[0]]), np.array([a[1], b[1]])) for a, b in zip(corners, corners[1:] + corners[:1])])

    ring = turned('ring', [(0.0, 40.0), (80.0, 40.0), (80.0, 60.0), (0.0, 60.0)])
    angle = np.linspace(0.0, 2.0 * np.pi, 41)[:, None]
    stations = np.linspace(0.0, 80.0, 5)[None, :]
    grid = np.stack([stations * np.ones_like(angle), 50.0 + 3.0 * np.cos(angle) * np.ones_like(stations),
                     3.0 * np.sin(angle) * np.ones_like(stations)], axis = -1)
    grid[-1] = grid[0]
    bodies = fusedPart.PartBodies('smoke', [ring], [fusedPart.Swept('channel', grid, openEnds = (0, 1))], copies = 6)
    if twoAlloys:
        # The bond's own line first, from past one end of the ring to past the other
        bodies.bond = turned('bond', [(-5.0, 55.0), (0.0, 55.0), (80.0, 55.0), (85.0, 55.0), (85.0, 20.0), (-5.0, 20.0)])
        bodies.alloys = (('GRCop-42', 8756.0), ('Inconel 718 deposited', 8190.0))

    os.makedirs(folder, exist_ok = True)
    with open(os.path.join(folder, 'bodies.pkl'), 'wb') as handle:
        pickle.dump(bodies, handle)
    # Its input stays open while it works: the child ends when the pipe does
    child = subprocess.Popen([exe, fusedPart.childFlag, folder], stdin = subprocess.PIPE)
    try:
        child.wait(timeout = 300)
    finally:
        child.kill()
    path, result = os.path.join(folder, 'result.json'), {'message': f'no result, exit code {child.returncode}'}
    if os.path.isfile(path):
        with open(path, encoding = 'utf-8') as handle:
            result = json.load(handle)

    def annulus(inside: float, outside: float) -> float:

        return math.pi * (outside**2 - inside**2) * 80.0

    channels = 6.0 * math.pi * 9.0 * 80.0
    if not twoAlloys:
        forms, found = [annulus(40.0, 60.0) - channels], [result]
    else:
        forms, found = [annulus(40.0, 55.0) - channels, annulus(55.0, 60.0)], (result.get('alloys') or {}).get('solids', [])
    volumes = [solid.get('volume_mm3', math.inf) for solid in found] or [math.inf]
    return result, [volume / form - 1.0 for volume, form in zip(volumes, forms)]

def _solidNames(path: str) -> list:

    '''The products a STEP file names, in the order it holds them.'''

    if not os.path.isfile(path):
        return []
    with open(path, encoding = 'utf-8') as handle:
        return re.findall(r"PRODUCT\('([^']*)'", re.sub(r'\s+', ' ', handle.read()))

def main(argv: list) -> int:

    exe = os.path.abspath(argv[0] if argv else os.path.join(root, 'dist', 'NOVA', 'NOVA.exe'))
    _check(os.path.isfile(exe), f'the build is at {exe}')
    amiss = _assetsAmiss(exe)
    _check(amiss == [], f'the build carries every data file NOVA reads {amiss or ""}')
    port = _freePort()
    client = Client(port)
    store = tempfile.mkdtemp(prefix = 'novaSmokeStore')
    process = subprocess.Popen([exe, '--api', '--port', str(port)], cwd = tempfile.gettempdir(),
                               env = {**os.environ, 'NOVA_RUN_STORE': store})
    try:
        started = time.monotonic()
        health = _waitForServer(client, process)
        _check(bool(health), f'the server starts ({time.monotonic() - started:.1f} s)')

        named = (health.get('build') == 'standalone' and health.get('version') == novaGui.__version__
                 and _firstLogLine() == health.get('label'))
        _check(named, f'the exe names what runs, in its health route and first log line: {health.get("label")}')

        # Any answer from GitHub, its hourly limit included, shows the frozen TLS stack works
        update = client.json('/updates')
        status = update.get('status', 'unreachable')
        _check(status != 'unreachable', f'the update check reaches GitHub ({status}) {update.get("detail", "")}')

        schema = client.json('/schema')
        _check(bool(schema), 'the Design form schema loads')

        part, (off,) = _fusedPart(exe, os.path.join(store, 'fusedPart'))
        _check(abs(off) < 1e-5, f'a part fuses in the kernels it carries ({1e6 * off:+.1f} ppm of its closed form) '
                                f'{part.get("message", "")}')

        folder = os.path.join(store, 'twoAlloys')
        part, offs = _fusedPart(exe, folder, twoAlloys = True)
        names = _solidNames(os.path.join(folder, 'part.step'))
        parted = len(offs) == 2 and max(map(abs, offs)) < 1e-5 and names == ['smoke liner, GRCop-42', 'smoke jacket, Inconel 718 deposited']
        _check(parted, f'a part of two alloys comes out as two named solids ({", ".join(f"{1e6 * off:+.1f}" for off in offs)} ppm of their '
                       f'closed forms) {part.get("message", "") or names * (not parted) or ""}')

        density, backend = _fluidState(client)
        _check(abs(density - 111.7254) < 0.002, f'the Fluids workspace solves a state in a worker of its own ({backend}: {density} kg/m^3)')

        summary = validationStatus.load()
        models = list(summary['models'])
        mismatched = [model for model in models
                      if client.json(f'/validation/{model}')['passages'] != validationStatus.passages(model, summary)]
        _check(mismatched == [], f'the {len(models)} validation models read their records as the checkout does '
                                 f'{mismatched or ""}')

        result = _runShippedNozzle(client)
        runId, wallSec, error = result['runId'], result.get('wallSec', 0.0), result.get('error') or ''
        _check(bool(result.get('ok')), f'the shipped nozzle runs ({wallSec:.0f} s) {error}')

        available, interactive, static = _figures(client, runId)
        _check(interactive is not None, f'an interactive figure draws ({interactive}; {len(available)} views)')
        _check(static is not None, f'a static figure draws ({static})')

        kind, page = client.get(f'/report?run={runId}', timeoutSec = 300.0)
        _check('html' in kind and len(page) > 10000, f'the report renders ({len(page) / 1e6:.1f} MB)')

        states, reason = _plumeSweep(client, runId)
        _check(states == ['done', 'refused'], f'a plume sweep solves in a worker of its own ({", ".join(states) or reason})')

        exports = os.path.normcase(client.json(f'/export?run={runId}')['defaultBaseDir'])
        inside = exports.startswith(os.path.normcase(os.path.dirname(exe)) + os.sep)
        _check(not inside and os.path.basename(exports) == 'nova', f'exports go to {exports}')
    finally:
        # The worker processes are the exe's children: take the whole tree down
        subprocess.run(['taskkill', '/T', '/F', '/PID', str(process.pid)], capture_output = True)
        process.wait(timeout = 30)
        shutil.rmtree(store, ignore_errors = True)
    print('smoke test passed')
    return 0

if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
