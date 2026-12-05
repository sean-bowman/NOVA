
[Home](../../README.md) > CEA Interface

# CEA Interface

`ceaInterface.py` supplies NOVA's combustion thermochemistry. It replaces the
legacy f2py `CEAWrapper` and is backed by the pip-installable
[`rocketcea`](https://rocketcea.readthedocs.io/) package.

## Contents

- [Why it was replaced](#why-it-was-replaced)
- [Usage](#usage)
- [Input modes](#input-modes)
- [Result keys and units](#result-keys-and-units)
- [Propellant names](#propellant-names)
- [Two corrected bugs](#two-corrected-bugs)
- [Performance and laziness](#performance-and-laziness)
- [Thread safety](#thread-safety)
- [Validation](#validation)

## Why it was replaced

The previous wrapper bound the NASA CEA FORTRAN source directly through f2py.
It could not run in a fresh checkout for two independent reasons:

1. No compiled `py_cea.pyd` was committed, only `.f`, `.pyf` and `.inc` sources.
   Building it required MinGW-w64 through `runSetup.bat`.
2. It called `import win32api` at module scope, so it also required `pywin32`.

`rocketcea` publishes prebuilt `win_amd64` wheels for CPython 3.7 to 3.14, so
`pip install rocketcea` is the entire setup on Windows. It is actively maintained, exposes a
purpose-built rocket API, and runs in-process rather than shelling out to
`FCEA2.exe`.

Alternatives considered: NASA's own `cea` 3.2.1 is the long-term successor and
is Apache-2.0 rather than GPLv3. It requires Python 3.11 or later, which NOVA's
Python 3.14 meets; moving to it would mean re-validating every chamber and
exhaust state against the `rocketcea` results it replaces. `CEA_Wrap` is
thread-safe but roughly an order of magnitude slower per point. `cantera` has no rocket nozzle API and would not be CEA-traceable.

## Usage

```python
from ceaInterface import CEA

case = CEA(fuelName          = 'LH2',
           oxidizerName      = 'LOX',
           chamberPressure   = 6894757.0,   # Pa
           expansionRatio    = 40.0,
           OFRatio           = 5.5,
           pressureUnits     = 'Pa')

results = case.ceaResults
print(results['combustionChamberTemperature'])   # 3398.4 K
print(results['characteristicVelocity'])         # 2339.9 m/s
print(case.nozzlePerformance['vacuumISP[s]'])    # 453.8 s
```

`OFRatio` accepts a number or the string `'maxisp'`, which runs a bounded
search for the peak-Isp mixture ratio.

## Input modes

Exactly one input normally drives a case.

| Input | Meaning | Exit keys produced |
|---|---|---|
| `expansionRatio` | Supersonic station at the given area ratio | Yes |
| `nozzleExitPressure` | Area ratio solved to hit the given exit pressure | Yes |
| `contractionRatio` | Subsonic finite-area-combustor station | No |

The contraction-ratio mode maps onto CEA's finite area combustor. In that mode
CEA treats the supplied `chamberPressure` as the **injector face** pressure and
the chamber station sits a few percent lower; both are reported separately.
`contractionRatio <= 1.0` falls back to an infinite-area chamber with a
warning, since the finite area combustor is degenerate there.

An `expansionRatio` of exactly 1.0 is clamped to `1 + 1e-6`, because the
supersonic branch is undefined at the throat. `Nozzle.py` substitutes true
throat-station values at that point anyway, but its NaN guard runs first, so
the returned numbers must be real rather than NaN.

## Result keys and units

Everything is SI. The key names and the `nozzlePerformance` sub-dictionary are
the legacy wrapper's.

| Quantity | Unit | Stations |
|---|---|---|
| Temperature | K | combustionChamber, throat, exit |
| Pressure | Pa | injection, combustionChamber, throat, exit |
| MolecularWeight | g/mol | combustionChamber, throat, exit |
| GasConstant | J/kg-K | combustionChamber, throat, exit |
| Gamma | -- | combustionChamber, throat, exit |
| HeatCapacity | J/kg-K | combustionChamber, throat, exit |
| ThermalConductivity | W/m-K | combustionChamber, throat, exit |
| Viscosity | Pa-s | combustionChamber, throat, exit |
| PrandtlNumber | -- | combustionChamber, throat, exit |
| Enthalpy | J/kg | combustionChamber, throat, exit |
| Entropy | J/kg-K | combustionChamber, throat, exit |
| Density | kg/m3 | combustionChamber, throat, exit |
| SonicVelocity | m/s | combustionChamber, throat, exit |

Scalars: `characteristicVelocity` (m/s), `exitVelocity` (m/s), `exitMach`,
`throatMach` (always 1.0 by construction), `expansionRatio`,
`contractionRatio`, `'O/F Ratio'`, plus `massFractions`, `molFractions` and
`molWeights`, each keyed by species and then by station.

`nozzlePerformance` carries `seaLevelISP[s]`, `ambientISP[s]`, `idealISP[s]`,
`vacuumISP[s]`, the four matching thrust coefficients, and `mode`
(`Ideal` / `UnderExpanded` / `OverExpanded` / `Separated`).

### Unit conversion note

`rocketcea` runs CEA in calorie mode and returns English/CGS units, whereas the
legacy wrapper ran `output siunits` and read SI directly. Every value therefore
passes through a conversion constant defined at the top of the module.

The trap worth knowing: `BTU/(lbm-degR)` and `cal/(g-K)` are numerically
identical at 4184, but `BTU/lbm` is 2326 while `cal/g` is 4184, a factor of
1.8 apart. Enthalpies are BTU-based; heat capacities and entropies are
cal-based. If a validation number is off by a factor near 1.8, 4.184 or 9.81,
suspect a conversion constant rather than physics.

## Propellant names

Names are normalized case- and punctuation-insensitively, so `RP-1`, `rp 1` and
`RP_1` all resolve. This matters because `rocketcea`'s own card keys are case
sensitive and not always guessable: it uses `RP_1`, and a hyphenated `RP-1` is
not a valid key.

Recognized aliases cover LOX/GOX, LH2/GH2, CH4/GCH4, RP-1, N2O, N2O4/NTO, MON,
H2O2, MMH, N2H4, UDMH, A50, NH3, ethanol, methanol, propane, HTPB and HDPE. Any
exact `rocketcea` card key also passes straight through. An unrecognized name
raises `ValueError` listing the accepted alternatives.

**HDPE** is not in `rocketcea`'s built-in set and is registered from a card
lifted verbatim from the legacy wrapper:

```
fuel HDPE  C 2.0 H 4.0  wt%=100.00  h,cal=-13409.4  t(k)=1010  rho.kg/m^3=980
```

The `t(k)=1010` is deliberate: it is the HDPE pyrolysis surface temperature
used for hybrid grain analysis, not a typo for the 298.15 K standard state. Do
not "correct" it.

Custom cards are registered once per process, because `add_new_fuel` mutates
`rocketcea`'s global tables and invalidates its run cache.

### Inlet temperatures

`fuelInitialTemperature` and `oxidizerInitialTemperature` are the propellant temperatures at the injector. A CEA card fixes its propellant at one temperature: LOX at 90.18 K, LH2 at 20.27 K, CH4 at 111.66 K, N2O and RP-1 at 298.15 K. To take a propellant at another temperature, `_resolveInletCard` registers a copy of its card at that temperature, with the card's enthalpy moved by the property backend's enthalpy difference (REFPROP, or CoolProp where REFPROP is not installed) between the card's state and the inlet state:

```
h_inlet = h_card + M * [h(T_inlet, Pc) - h(card state)]        [J/mol]
```

- The inlet state is the inlet temperature at chamber pressure, so its phase follows the two. N2O at 280 K is a vapor at 3 MPa and a liquid at 5 MPa. NOVA has no injector pressure, so a propellant that is liquid in the feed line but vapor at chamber conditions enters as vapor, carrying its latent heat above the liquid's enthalpy.
- A liquid card's state is the liquid at its temperature and chamber pressure, which keeps CEA's convention that a liquid's enthalpy does not depend on pressure. A liquid within 0.5 K of its card's temperature uses the card unchanged, so LOX at 90.17 K, LH2 at 20.27 K and CH4 at 111.7 K give CEA's standard result; the shift skipped is under 30 J/mol.
- A gas card's state is the ideal gas at its temperature, CEA's standard state. The shift carries the gas's departure from the ideal gas at chamber pressure and applies at every temperature, the card's own included: N2O at 298.15 K and 3 MPa sits 1.5 kJ/mol below its card and gives a c* 0.15 percent lower.

| Card | Property fluid | Card state |
| --- | --- | --- |
| `LOX` | oxygen | liquid at 90.18 K |
| `GOX` | oxygen | ideal gas at 298.15 K |
| `N2O` | nitrous oxide | ideal gas at 298.15 K |
| `LH2` | para-hydrogen | liquid at 20.27 K |
| `GH2` | normal hydrogen | ideal gas at 298.15 K |
| `CH4` | methane | liquid at 111.66 K |
| `GCH4` | methane | ideal gas at 298.15 K |
| `Propane` | propane | liquid at 231.08 K |
| `C2H5OH` | ethanol | liquid at 298.15 K |

The other cards (RP-1, Jet-A, the hydrazines, N2O4 and the MON blends, peroxide, nitric acid, HTPB and HDPE) have no equation of state in either backend. A temperature more than 0.5 K from such a card's warns, and the card runs unchanged; so does a temperature at which the backend has no state, such as methane at 20.27 K.

Each shifted card is registered once per process, under a key naming the propellant, temperature and chamber pressure (`LOX_T100.000_P7000000`). Registering a name a second time empties `rocketcea`'s run cache, and every solver object built before it then fails its next solve.

## Two corrected bugs

The replacement fixes two defects in the legacy wrapper. Both change numbers
relative to historical NOVA output, so they are called out explicitly.

### Station index off-by-one

`CEAWrapper.py` lines 830, 831, 841, 842, 844 and 845 hardcoded COMMON block
indices `0` and `1` where every neighboring key used `self.chamberIndex` and
`self.throatIndex`. When a contraction ratio was supplied those indices shift,
so `combustionChamberThermalConductivity`, `combustionChamberViscosity` and
`combustionChamberPrandtlNumber` returned **injector-face** values, and the
`throat*` equivalents returned chamber values.

That is exactly the path NOVA's converging-section sweep uses, so converging
transport properties were pinned at stagnation values and barely varied with
contraction ratio. They now vary correctly, which shifts the converging-section
Bartz inputs.

### Exit pressure read in bar, compared against Pa

`CEAWrapper.py` line 937 read the exit pressure out of a COMMON block in bar
while `chamberPressure` and `ambientPressure` were in Pa. Two consequences:
`idealThrustCoef` collapsed onto `vacuumThrustCoef` because the subtracted term
was ~1e5 too small, and `separationPressure` collapsed so `mode` reported
`UnderExpanded` for essentially every case.

Because `Nozzle.py` sizes `engineMassFlow = thrust / (idealISP[s] * 9.81)`,
correcting `idealISP` downward raises the computed mass flow and every
downstream size. The effect is a few percent at sea-level area ratios and
smaller for high-expansion upper stages.

There is no numerical "before" to diff against: the legacy wrapper could not
execute in this checkout at all, for the two reasons listed at the top.

## Performance and laziness

Every `rocketcea` getter unconditionally re-runs the CEA FORTRAN solve; there is
no "cards unchanged, skip it" path. Any getter that requests transport
properties additionally forces `makeOutput=True`, so CEA writes and re-reads an
output file, costing roughly 26 ms against 1.7 ms for a plain solve.

Assembling all ~50 keys eagerly therefore cost about 140 ms per station, and
`Nozzle.py` calls CEA once per contour station. Two measures bring that down to
about 14 ms:

1. **One transport solve serves all three stations.** A single run fills the
   `trpts` COMMON arrays at every station, so the other two are read directly by
   index. This was verified bit-identical to calling the three separate getters.
2. **Results are grouped and computed on first access.** `ceaResults` is a
   `LazyResults` mapping. NOVA's sweeps read only transport and molecular-weight
   keys, so they never pay for thermodynamic state, species concentrations or
   performance.

`LazyResults` behaves like an ordinary dict: `in`, `.get()`, `.keys()`,
`.items()`, iteration and `len()` all work, with enumeration materializing
everything first so a partially populated result is never observable.

Solver objects are cached with `functools.lru_cache` keyed on the `CEA_Obj`
constructor arguments only. Chamber pressure, mixture ratio and area ratio are
per-call and handled by `rocketcea`'s own run cache.

## Thread safety

**`rocketcea` is not thread-safe.** It carries module-level state
(`_last_called`, `_CacheObjDict`) and reads results out of process-global
FORTRAN COMMON blocks. Two threads interleaving calls silently return each
other's numbers with no exception raised: the dangerous failure mode is a wrong
answer, not a crash.

**It is not process-safe either.** Separate processes do not share the COMMON blocks, but every process writes its CEA input and reads its output through the same files in the user's RocketCEA directory (`f.inp`, `f.out`, `temp.dat`). Two processes solving at once read each other's half-written files and the FORTRAN reader fails with `Fortran runtime error: End of file`.

Every solve in this module is therefore serialized behind one lock, held across threads in the process and, through a lock file (`nova.lock`) in the RocketCEA directory, across processes on the machine. Parallel work that calls CEA, whether in threads or processes, runs at the speed of one solver.

### PATH sanitization

`rocketcea`'s `find_mingw_lib.add_mingw_lib()` walks `PATH` and calls
`os.add_dll_directory()` on every entry matching `*mingw64*bin`, with no
existence check. A single stale or misspelled `PATH` entry therefore raises
`FileNotFoundError` at import time. This module drops non-existent `PATH`
entries before importing `rocketcea`.

## Validation

`tests/testCeaInterface.py` covers the module in 50 tests, running in about two
seconds:

```bash
python -m pytest tests/testCeaInterface.py -v
```

The reference case is LOX/LH2 at Pc = 1000 psia, MR = 5.5, eps = 40, shifting
equilibrium, infinite-area chamber, cross-checkable against the NASA CEARun web
tool.

| Quantity | Computed | Expected |
|---|---|---|
| Chamber temperature | 3398.4 K | ~3400 K |
| Chamber molecular weight | 12.662 g/mol | ~12.7 g/mol |
| Chamber gamma | 1.1475 | ~1.14 |
| Characteristic velocity | 2339.9 m/s | ~2330 m/s |
| Vacuum Isp | 453.77 s | ~450 s |
| Chamber Prandtl | 0.5190 | ~0.5 |
| Exit Mach | 4.223 | -- |

Two checks in the suite are independent of any external reference and are the
strongest evidence the unit conversions are right:

- Recomputing Prandtl as `Cp * mu / k` reproduces CEA's own reported Prandtl
  number exactly, at every station. This validates the heat capacity, viscosity
  and thermal conductivity conversions simultaneously.
- `rho * R * T` at the chamber station recovers the input chamber pressure
  exactly, validating density, molecular weight and temperature together.

### Inlet temperature validation

`tests/testInletTemperature.py` holds the shifted cards against references the shift does not use.

| Check | Reference | Result |
| --- | --- | --- |
| The LOX card rewritten in J/mol at its own temperature | The built-in card | Identical c* and chamber temperature |
| Gas enthalpy shift from 298.15 K in the ideal-gas limit: O2, H2 and CH4 at 200, 400 and 600 K; N2O at 250, 400 and 600 K | CEA's thermo.lib, the NASA Glenn polynomials (McBride, Zehe and Gordon, NASA/TP-2002-211556) | Within 0.18 percent and 17 J/mol |
| Each liquid card less its gas at 298.15 K | REFPROP's saturated liquid at the card's temperature | LOX 0.24, LH2 as para-hydrogen 0.97, CH4 1.9, ethanol 0.63 percent |

The largest gas difference is H2 at 200 K, where thermo.lib's equilibrium ortho-para mixture and REFPROP's normal hydrogen part. Normal hydrogen misses the LH2 card by 13.7 percent, which is why LH2 maps to para-hydrogen. The propane card misses REFPROP's saturated liquid at 231.08 K by 4.7 percent (1.1 kJ/mol); the offset is the card's, and the shift, measured from the card's temperature, carries it unchanged. The departure from the ideal gas at chamber pressure comes from REFPROP's equations of state and has no separate reference here.
