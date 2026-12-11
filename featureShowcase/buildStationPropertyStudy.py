# -- The station gas property study -- #

'''

What it costs the jacket solve to read its gas properties at each station's area ratio.

The jacket solve takes the near-wall Mach number, pressure and temperature from the solved field,
but its gas properties (ratio of specific heats, gas constant, molecular weight, specific heat,
viscosity, conductivity and Prandtl number) from CEA at each station's own area ratio, in
`regenStations.stationGasProperties`. Near the throat the two disagree: the wall reaches a Mach
number the one-dimensional flow reaches only at an area ratio half again as large. This script
runs the shipped nozzle and the five examples twice: as shipped, and with each station's
properties read instead at the area ratio where a one-dimensional flow at the chamber's ratio of
specific heats, the gas the field is solved in, reaches the wall's Mach number. It prints what
moves.

Neither choice is validated; this is the cost of one against the other. The figures the
"Transport properties for cooling" row of docs/NozzleContourValidation.md and the
`regenStations` module docstring quote come from here.

Each run takes one to two minutes and is cached under `runs/stationPropertyStudy/` as JSON; delete
that folder to rebuild them.

Usage, from the NOVA root:

    python featureShowcase/buildStationPropertyStudy.py

Author: Sean Bowman

'''

import json
import os
import sys
import tempfile

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
sys.path.insert(0, os.path.join(root, 'src'))

from NOVA import Nozzle
import NOVA.regenStations as regenStations

cacheFolder = os.path.join(root, 'runs', 'stationPropertyStudy')
assets = os.path.join(root, 'src', 'NOVA', 'assets')
cases = {'NOVANozzle': os.path.join(assets, 'NOVANozzle.json')}
for exampleName in ('novaSinglePass', 'methaloxBooster', 'keroloxF1', 'hydroloxVulcain', 'ssmeNozzle'):
    cases[exampleName] = os.path.join(assets, 'examples', exampleName + '.json')

# A wall Mach number this close to one reads the throat's properties
sonicTolerance = 1e-4

def areaRatioOfMach(mach: float, gamma: float) -> float:

    '''

    One-dimensional area over throat area at a Mach number, on either branch.

    '''

    return (1.0 / mach) * ((2.0 / (gamma + 1.0)) * (1.0 + 0.5 * (gamma - 1.0) * mach**2)) \
           **((gamma + 1.0) / (2.0 * (gamma - 1.0)))

def nearWallLookup(nozzle, lookups: list):

    '''

    A stand-in for `regenStations.stationGasProperties` that reads each station at the area ratio
    matching its near-wall Mach number.

    The solve hands the station function one slice of the wall at a time (the converging stations,
    the diverging ones, the extension), so each slice is found again in the wall's own area ratios
    to recover its stations' Mach numbers. A wall station upstream of the throat plane that is
    already supersonic, as the transonic near-wall state makes the last one or two, reads
    supersonic gas.

    Parameters:
    -----------
    nozzle : NOVA.Nozzle
        The nozzle being solved, for its chamber ratio of specific heats once CEA has set it.
    lookups : list
        Collects, per station, the section, the station and matched area ratios and the Mach number.

    Returns:
    --------
    callable : with the signature of `stationGasProperties`

    '''

    original = regenStations.stationGasProperties

    def lookup(state, areaRatios, section: str) -> tuple:

        areaRatios = np.asarray(areaRatios, dtype = float)
        count = len(areaRatios)
        if count == 0:
            return original(state, areaRatios, section)

        wallRatios = regenStations.stationAreaRatios(state.rNozzleWall, state.nozzleScalingFactor)
        starts = [start for start in range(len(wallRatios) - count + 1)
                  if np.array_equal(wallRatios[start:start + count], areaRatios)]
        if len(starts) != 1:
            raise RuntimeError(f'the {section} stations match the wall at {len(starts)} places')
        start = starts[0]
        machNumbers = np.asarray(state.nozzleNearWallMachNumber, dtype = float)[start:start + count]
        gamma = float(nozzle.chamberGamma)

        properties = [np.zeros(count) for _ in range(7)]
        for index, mach in enumerate(machNumbers):
            if abs(mach - 1.0) < sonicTolerance:
                ratio, side = 1.0, 'diverging'
            else:
                ratio = areaRatioOfMach(float(mach), gamma)
                side = 'converging' if mach < 1.0 else 'diverging'
            values = original(state, [ratio], side)
            for slot, value in zip(properties, values):
                slot[index] = value[0]
            lookups.append({'section': section, 'station': start + index, 'mach': float(mach),
                            'stationRatio': float(areaRatios[index]), 'matchedRatio': float(ratio)})

        return tuple(properties)

    return lookup

def runCase(name: str, configPath: str, variant: str) -> dict:

    '''

    One configuration under one property lookup, 'station' or 'nearWall', from the cache when it
    is there.

    '''

    path = os.path.join(cacheFolder, f'{name}_{variant}.json')
    if os.path.exists(path):
        with open(path, encoding = 'utf-8') as handle:
            return json.load(handle)

    with open(configPath, encoding = 'utf-8') as handle:
        config = json.load(handle)
    config.update({'plotsEnabled': False, 'export': False, 'plumeAmbientPressure': None,
                   'filename': f'stationPropertyStudy_{name}_{variant}'})
    outputFolder = tempfile.mkdtemp(prefix = 'stationPropertyStudy')
    runPath = os.path.join(outputFolder, 'config.json')
    with open(runPath, 'w', encoding = 'utf-8') as handle:
        json.dump(config, handle, indent = 2)

    lookups = []
    originalRoot = Nozzle._getOutputRoot
    originalLookup = regenStations.stationGasProperties
    Nozzle._getOutputRoot = lambda self, _base = outputFolder: _base
    try:
        nozzle = Nozzle()
        if variant == 'nearWall':
            regenStations.stationGasProperties = nearWallLookup(nozzle, lookups)
        nozzle.generateNozzle(configPath = runPath)
    finally:
        Nozzle._getOutputRoot = originalRoot
        regenStations.stationGasProperties = originalLookup

    results = nozzle.channelThermalResults
    record = {
        'heatFlux':               np.asarray(results['heatFlux'], dtype = float).tolist(),            # [W/m^2]
        'wallTemperature':        np.asarray(results['wallTemperature'], dtype = float).tolist(),     # [K]
        'coolantExitTemperature': float(nozzle.coolantExitTemperature),                               # [K]
        'pressureDrop':           float(nozzle.coolantInitialPressure) - float(nozzle.coolantExitPressure),  # [Pa]
        'lookups':                lookups,
    }
    if nozzle.extensionPeakWallTemperature is not None:
        record['extensionPeakWallTemperature'] = float(nozzle.extensionPeakWallTemperature)       # [K]

    os.makedirs(cacheFolder, exist_ok = True)
    with open(path, 'w', encoding = 'utf-8') as handle:
        json.dump(record, handle)

    return record

def compare(name: str, station: dict, nearWall: dict) -> dict:

    '''

    What moves from the station lookup to the near-wall one, printed and returned.

    '''

    stationFlux, nearWallFlux = np.asarray(station['heatFlux']), np.asarray(nearWall['heatFlux'])
    fluxChange = nearWallFlux / stationFlux - 1.0
    wallChange = np.asarray(nearWall['wallTemperature']) - np.asarray(station['wallTemperature'])
    shifts = np.array([entry['matchedRatio'] / entry['stationRatio'] - 1.0 for entry in nearWall['lookups']])

    summary = {
        'largestLookupShift':  float(shifts.max()),
        'smallestLookupShift': float(shifts.min()),
        'peakFlux':            float(nearWallFlux.max() / stationFlux.max() - 1.0),
        'stationFlux':         float(fluxChange[np.argmax(np.abs(fluxChange))]),
        'wall':                float(wallChange[np.argmax(np.abs(wallChange))]),
        'coolantExit':         nearWall['coolantExitTemperature'] - station['coolantExitTemperature'],
        'pressureDrop':        nearWall['pressureDrop'] / station['pressureDrop'] - 1.0,
    }
    if 'extensionPeakWallTemperature' in station:
        summary['extensionShell'] = nearWall['extensionPeakWallTemperature'] - station['extensionPeakWallTemperature']

    print(f'  {name}')
    print(f'    lookup area ratio over the station\'s: {100*summary["smallestLookupShift"]:+.1f} to '
          f'{100*summary["largestLookupShift"]:+.1f} %')
    print(f'    peak heat flux {stationFlux.max()/1e6:.3f} to {nearWallFlux.max()/1e6:.3f} MW/m^2 '
          f'({100*summary["peakFlux"]:+.2f} %), largest station change {100*summary["stationFlux"]:+.2f} %')
    print(f'    largest gas-side wall change {summary["wall"]:+.1f} K, peak {np.max(station["wallTemperature"]):.1f} to '
          f'{np.max(nearWall["wallTemperature"]):.1f} K')
    print(f'    coolant exit {summary["coolantExit"]:+.2f} K, pressure drop {station["pressureDrop"]/1e6:.3f} to '
          f'{nearWall["pressureDrop"]/1e6:.3f} MPa ({100*summary["pressureDrop"]:+.2f} %)')
    if 'extensionShell' in summary:
        print(f'    extension shell peak {station["extensionPeakWallTemperature"]:.1f} to '
              f'{nearWall["extensionPeakWallTemperature"]:.1f} K')

    return summary

def main() -> None:

    print('Station gas properties: at the station\'s area ratio (as shipped) against at the area ratio '
          'matching the near-wall Mach number')
    summaries = {}
    for name, configPath in cases.items():
        station = runCase(name, configPath, 'station')
        nearWall = runCase(name, configPath, 'nearWall')
        summaries[name] = compare(name, station, nearWall)

    peak = [abs(s['peakFlux']) for s in summaries.values()]
    local = [abs(s['stationFlux']) for s in summaries.values()]
    wall = [abs(s['wall']) for s in summaries.values()]
    print(f'\n  Over the six: peak heat flux {100*min(peak):.1f} to {100*max(peak):.1f} %, a station\'s flux up to '
          f'{100*max(local):.1f} %, its wall up to {max(wall):.0f} K')

if __name__ == '__main__':
    main()
