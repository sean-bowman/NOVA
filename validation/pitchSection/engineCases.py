# -- An Engine's Sections for the Finite Elements -- #

'''

What `jacket.py` solves, read off a run: at each station and for each pass of channels, half a pitch's shape, its films, its
pressures and what NOVA's closed forms say of it.

The passes are taken one at a time, each with its neighbors like itself, as the closed forms take them. The section stands square
to the channel at the station's own radius, on the pitch the channel has there: one that leans round the wall has less than its
share of the circumference. The film's coolant is the coolant that enters the station, which NOVA solves the wall on. The pressure
is the jacket's at its inlet, the ring check's load. The force along the axis is the gas's push on the walls downstream, the
ring check's too.

An engine whose jacket is a second alloy carries that alloy too, the closeout under it and what the bond's check says of the
station, for `bimetal.py`.

Run in NOVA's environment:

    python engineCases.py <run>.pkl [name]

Writes results/engineCases.json, or results/<name>.json.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import pickle
import sys

# Third-party imports
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', '..', 'src'))

# Local imports
from NOVA.bimetalJacket import bondMargins, interfaceCurve                  # noqa: E402
from NOVA.materials import fatigueLife, thermalStrain, ultimateStrength, wallMaterialCurves          # noqa: E402
from NOVA.structuralMargins import (bendingCredit, channelRibs, jacketStresses, ligamentRatio, ringLoads, strengths,       # noqa: E402
                                    wallFamilies)
from NOVA.wallLife import hotWallLife                                       # noqa: E402

reads = {'gasFilm': 'exhaustConvectiveHeatTransferCoef', 'gasDrives': 'drivingTemperature',
         'coolantFilm': 'coolantConvectiveHeatTransferCoef', 'coolant': 'enteringTemperature'}

def engineCases(nozzle) -> dict:

    '''The metal, and a case a station and pass.'''

    loads, life = ringLoads(nozzle), hotWallLife(nozzle)
    shell = np.broadcast_to(np.asarray(nozzle.shellThicknessTrimmed, dtype = float), len(loads['axial']))
    hoop, along, radial = jacketStresses(loads['axial'], loads['gasRadius'], loads['gasPressure'], loads['channelDepth'], loads['hotWall'],
                                         shell, loads['coolantPressure'], loads['beyond'])
    curves, material, wall = wallMaterialCurves(loads['material']), loads['material'], loads['hotWall']
    second, left = loads['shellMaterial'], loads['closeout'] if loads['shellMaterial'] else 0.0
    bond = interfaceCurve(nozzle)[1] if second else None
    circuit = getattr(nozzle, 'coolantCircuitSolution', None)
    results = [nozzle.channelThermalResults] if circuit is None else [circuit.up.results, circuit.down.results]
    cases = []
    for number, (family, ribs, solved) in enumerate(zip(wallFamilies(nozzle), channelRibs(nozzle), results)):
        for j, k in enumerate(family['stations']):
            radius, width = float(loads['gasRadius'][k]), float(family['width'][j])
            # How many such pitches, square to the channel round the cold wall, would go round
            count = 2.0 * math.pi * (radius + wall) / float(family['pitch'][j])
            # A circle is as deep as it is wide; the ring check's depth is the deeper pass's
            depth = width if nozzle.channelType == 'circle' else float(loads['channelDepth'][k])
            corner = float(family['corner'][j])
            hot, cold = float(family['gasSide'][j]), float(family['coolantSide'][j])
            hotYield, coldYield = strengths(material, hot)[0], strengths(material, loads['shellTemperature'])[0]
            jacketYield = strengths(second or material, loads['shellTemperature'])[0]
            net, gas = wall + float(shell[k]), float(loads['gasPressure'][k])
            carried = (hotYield * wall + coldYield * left + jacketYield * (float(shell[k]) - left)) / net
            bending, shear = ligamentRatio(width / wall, corner / wall)
            stresses = [float(values[k]) for values in (hoop, along, radial)]
            wallStress = max(bending / bendingCredit, 2.0 * shear) * abs(loads['coolantPressure'] - gas)
            ribStress = loads['coolantPressure'] * float(ribs['opened'][j]) / float(ribs['rib'][j])
            read = {name: float(np.asarray(solved[key])[j]) for name, key in reads.items()}
            mean = float(np.asarray(solved['meanWallTemperature'])[j])
            two = {}
            if second:
                checked = bondMargins([loads['axial'][k]], [bond[k]], [0.0], [ribs['opened'][j]], [ribs['rib'][j]], [depth],
                                      loads['coolantPressure'], [max(float(nozzle.coolantInitialTemperature), 293.15)],
                                      loads['shellTemperature'], wall, left, material, second, loads['factors'])
                two = {'closeout': left, 'bond': [{key: getattr(margin, key) for key in ('mode', 'check', 'stress', 'strength')}
                                                  for margin in checked]}
            cases.append({
                'pass': number, 'station': int(k), 'axial': float(loads['axial'][k]), 'radius': radius, 'wall': wall, 'width': width,
                'depth': depth, 'corner': corner, 'shell': float(shell[k]), 'count': count, 'round': nozzle.channelType == 'circle',
                **read, **two, 'heatFlux': read['gasFilm'] * (read['gasDrives'] - mean),
                'gasPressure': gas, 'coolantPressure': loads['coolantPressure'], 'inlet': float(nozzle.coolantInitialTemperature),
                # On half a pitch: the ring check's axial stress on the area it is spread over
                'force': stresses[1] * 2.0 * math.pi * (radius + wall + 0.5 * depth) * net / (2.0 * count),
                'nova': {'gasSide': hot, 'gasSideMean': mean, 'coolantSide': cold, 'hoop': stresses[0],
                         'ringStress': max(stresses) - min(stresses), 'wallStress': wallStress, 'shellYield': coldYield,
                         'ringLimit': carried / (max(stresses) - min(stresses)),
                         'wallLimit': hotYield / wallStress, 'rib': float(ribs['rib'][j]), 'ribStress': ribStress,
                         'ribLimit': strengths(material, float(ribs['temperature'][j]))[0] / ribStress,
                         'freeStrain': 2.0 * float(np.max(curves['cte'])) * (hot - float(nozzle.coolantInitialTemperature)),
                         'cycles': float(life.stationCycles[k])}})
    grid = [float(value) for value in curves['temperatureK']]
    metal = {'name': material, 'temperature': grid, 'yieldStrength': [float(v) for v in curves['yieldStrength']],
             'ultimate': [float(ultimateStrength(material, value)) for value in grid], 'modulus': float(np.max(curves['elasticModulus'])),
             'conductivity': [float(v) for v in curves['thermalConductivity']], 'expansion': [float(v) for v in curves['cte']],
             'density': float(curves['density'])}
    if second:
        # Both alloys' change of length and the jacket's own properties, on one set of temperatures
        there, outer = [20.0, *(value for value in grid if value > 21.0)], wallMaterialCurves(second)
        spread = lambda name: np.broadcast_to(outer[name], len(outer['temperatureK']))
        at = lambda name: [float(np.interp(value, outer['temperatureK'], spread(name))) for value in there]
        metal['second'] = {'name': second, 'temperature': there, 'linerStrain': [float(thermalStrain(material, value)) for value in there],
                           'strain': [float(thermalStrain(second, value)) for value in there], 'yieldStrength': at('yieldStrength'),
                           'conductivity': at('thermalConductivity'), 'modulus': float(np.max(outer['elasticModulus'])),
                           'density': float(outer['density'])}
    # The alloy's life at a strain range, as `wallLife` reads it, at hot faces the engine has
    hottest = [400.0, 600.0, 700.0, 800.0, 900.0]
    strains = [0.002, 0.004, 0.006, 0.01, 0.015, 0.02, 0.03, 0.05, 0.08]
    inlet = float(nozzle.coolantInitialTemperature)
    metal['fatigue'] = {'hot': hottest, 'strain': strains,
                        'cycles': [[float(fatigueLife(material, e, inlet, T)) for e in strains] for T in hottest]}
    return {'metal': metal, 'cases': cases}

if __name__ == '__main__':
    with open(sys.argv[1], 'rb') as handle:
        found = engineCases(pickle.load(handle))
    name = sys.argv[2] if len(sys.argv) > 2 else 'engineCases'
    with open(os.path.join(here, 'results', f'{name}.json'), 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(found, handle, indent = 1)
        handle.write('\n')
    print(len(found['cases']), 'sections')
