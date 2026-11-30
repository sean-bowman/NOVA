# Backend Trim List

Code in NOVA's backend (`src/NOVA`) and the GUI's Python side (`novaGui`) that nothing in the product reaches, or that newer code has replaced: what each item is, the evidence, what goes with it and how to check its removal. Items keep their number when others close, as the [GUI roadmap](guiRoadmap.md)'s do.

The product is what a user runs: the GUI (`novaGui`), the desktop app (`packaging/`), the examples and the `Nozzle` facade. Code reached only from `tests/`, `featureShowcase/`, `validation/` or `experimental/` is marked so; removing it means removing or moving those callers with it.

---

## Items

| Item | What | Lines in `src/NOVA` | Action | Depends on |
| --- | --- | --- | --- | --- |
| [T2](#t2-fluid-property-viewer) | `fluidView`, the Streamlit-era property viewer | 541 | Remove | |
| [T3](#t3-pandas-sympy-and-joblib) | The pandas, sympy and joblib dependencies | about 150 | Remove and replace | T2 |
| [T4](#t4-figure-display-at-run-time) | Figure display at run time, `NOVA_HEADLESS` | about 75, and 15 files that set the variable | Decide | |
| [T5](#t5-plume-solvers-off-the-product-path) | Plume solvers off the product path | 1,621 of `plume.py`'s 2,872; 38 in `stationMarch.py` | Remove one; decide the rest | |
| [T6](#t6-re-exports-in-nozzlepy) | Re-exports in `Nozzle.py` | about 30 | Point importers at the home modules | T5 |
| [T7](#t7-configuration-fields-no-solver-reads) | Configuration fields no solver reads | about 10, and 45 JSON files | Remove four; decide one | |
| [T8](#t8-definitions-with-no-caller-anywhere) | Definitions with no caller anywhere | about 300 | Remove | |
| [T9](#t9-cea-wrapper-compatibility-layer) | The CEA wrapper's compatibility layer | about 45 | Remove | |
| [T11](#t11-two-matplotlib-renderers) | Two Matplotlib renderers of the same five views | about 150 | Decide | T4 |
| [T12](#t12-commented-out-code) | Commented-out code and editor scaffolding | 93 | Remove | |
| [T13](#t13-repository-leftovers) | `dependencies.txt`; local build output | | Remove | T3 |
| [T14](#t14-helpers-only-tests-reach) | Helpers only tests reach | about 380 | Leave unless touched | |

A new item takes the next number, T15.

### T2. Fluid property viewer

`fluidProperties.fluidView` (lines 503 to 1043) builds carpet plots, phase diagrams, single-range plots and property CSVs for the `propulsionDesign` Streamlit app, with session ids and a two-user core allocator. Nothing in NOVA calls it; `propulsionDesign` keeps its own copy in its `utils.py`. It is the only user of joblib and one of three users of pandas. What goes: the class, its export from `NOVA/__init__.py`, and the sentence about it in the module docstring. `fluidProps`, `refWrap`, `coolWrap` and `checkREFPROPResult` stay.

### T3. pandas, sympy and joblib

Each dependency hangs on vestigial code once T2 is done:

- **pandas.** `regenThermal.regenHeatTransferModel` defines `dumpDebugInfo` (141 lines), which writes every local variable to `timeout_debug_regenHeatTransferModel_<time>.csv` when a station's wall solve raises, to a `timeout_debug_output` folder in the working directory when the run has no data folder, with a Windows-only separator in the path. The error it re-raises already names the station and channel. `chamber.solveConvergingSection` imports `read_csv` and never calls it, and imports `fsolve` and `brentq` a second time.
- **sympy.** `characteristics.axisymmetricMethodOfCharacteristics` builds a `sympy.Matrix` and calls `rref()` to solve one 2-by-2 linear system for the flow angle and velocity at a point on the axis. Cramer's rule in floats replaces it.
- **joblib.** `fluidView` alone (T2).

`figures.py` imports `sample_colorscale` from `plotly.express.colors`; `plotly.colors` carries the same function without loading plotly express. After the changes, `pyproject.toml` and `packaging/constraints.txt` drop pandas, sympy and joblib. Installed, sympy is 77 MB (and mpmath 4.9 MB), pandas 71 MB and joblib 2.5 MB; in a local build of the desktop app pandas holds 16 MB of the 238 MB folder, and sympy goes into the archive as bytecode. A release build measures the saving.

Check: the sympy replacement is the one change on this list that can move a number. `python tests/regressionHarness.py --compare` must stay bit-identical; if the closed form differs in the last bits, the harness reports by how much.

### T4. Figure display at run time

The only display left in the backend is `regenStations.solveRegenStations` showing its five Matplotlib figures (contour, Mach, pressure and temperature fields, near-wall state) when a script runs with `plotsEnabled` on. The GUI sets `NOVA_HEADLESS` for every run, as do the test suite, the regression harness, the showcase and validation scripts and the plume sweep worker, 15 files in all. The decision is whether a script run should still open windows. If not, the five figures draw on Matplotlib's object interface (`matplotlib.figure.Figure` with the Agg canvas), which never opens a window, and these go: `figures.headlessPlots`, `figures.showFigure`, the Agg switch at the top of `figures.py`, `tests/testPlotSuppression.py`, the variable in `tests/conftest.py` and the other 14 files, and the README section on running headless.

### T5. Plume solvers off the product path

The product's plume is `Nozzle.plumeStructure` (correlations, `solvePlumeStructure`) and `Nozzle.plumeField` (`stationMarch.solveStationField`). `stationMarch` imports `PlumeField`, `PlumeFlow`, `PlumePoint`, `_reciprocalVelocitySlope`, `obliqueShockState`, `plumeCharacteristicSeed`, `plumeExitLine`, `solvePlumeStructure` and three constants from `plume.py`; `Nozzle` adds `PlumeContour` and `throttledContour`. From those roots, 1,621 of the module's 2,872 lines are reached by nothing:

| Layer | Lines | Reached by |
| --- | --- | --- |
| `solvePlumeFront` | 2265 to 2339 (75) | nothing. Its docstring marks it not usable and superseded by the station march |
| The characteristic march: `solvePlumeMarch`, `advancePlumeFront`, the `plume*Point` functions, `plumeShockCrossing`, `plumeMassFlux`, `plumeMachDisk`, `plumeCornerFan`, `_resamplePlumeLine`, `_refinePlumeLine` and two centerline tolerances | about 880 | `tests/testPlumeMarch.py`, `featureShowcase/buildPlumeMarch.py`, `experimental/convergeMarch.py`. `experimental/plumeDevelopmentState.md` records it as retained as a primitive and no longer anything's product face |
| The TN D-2327 free-jet lattice: `PlumeGas`, `PlumeNode`, the `freeJet*` functions, `solveFreeJetNet` and its helpers | 527 to 1192 (666) | `tests/testPlumeField.py`, which validates it against the report on its own; `experimental/tnd2327.py`; `featureShowcase/buildPlumeMarch.py` |
| `machDiskLocation` and its coefficient, Ashkenas and Sherman's sonic-exit disk | 18 | `tests/testPlume.py`. `solvePlumeStructure` uses the supersonic correlation |

In `stationMarch.py`, `conicalStation` (29 lines) is reached only from `experimental/`, and `uniformStation` (9 lines) from `experimental/` and one test.

`solvePlumeFront` can go now, with its line in `Nozzle.py`'s import; why a front stalls is already written in `stationMarch`'s docstring and `experimental/README.md`. The march and the lattice are a decision: both are validated against references (the lattice against TN D-2327), and neither validates anything the product computes. Moving them to `experimental/` with their tests keeps the transcriptions and takes about 1,550 lines out of the package and the desktop app; deleting them leaves them in git history.

### T6. Re-exports in `Nozzle.py`

`Nozzle.py` imports 57 names from `plume`, `gasDynamics` and `stationMarch` that its own code never uses, so that the plume tests, the showcase scripts and the studies in `experimental/` can import them through `NOVA.Nozzle`, a leftover of the module decomposition. Eight have no importer at all: `PlumeField`, `plumeFieldDriftTolerance`, `plumeShockCrossing`, `separationPressureRatio`, `solvePlumeFront`, `solveStationMarch`, `stationFromLine` and `supersonicMachDiskCoefficient`. The importers move to `NOVA.plume`, `NOVA.gasDynamics` and `NOVA.stationMarch`, and the blocks shrink to the names `Nozzle` uses. Done after T5, fewer importers move. The same check finds smaller cases: `chamber.py` imports `GeometricConstraintError` and `parallelOffset`, `nozzleVolutes.py` imports `InvalidInputError` and `sectionHydraulicDiameter`, `regenChannels.py` imports `DCM`, and `Volute.py` imports `SCROLLTYPES`, none of them used.

### T7. Configuration fields no solver reads

- `maxWallTempUpperBound`, `maxWallTempLowerBound`, `nChannelUpperBound`, `nChannelLowerBound`: bounds for searches that do not exist. `config.py` copies them onto the nozzle, the GUI carries four advanced rows for them, and the README and the GUI's help both say no solver reads them. They go from `config.py`, `novaGui/configSchema.py`, the README's table, the shipped `NOVANozzle.json`, the five examples and about 40 showcase and validation configurations. `config.py` does not check for keys it does not read, so an old configuration that still carries them loads.
- `fuelInitialTemperature`: read onto the nozzle and never used. Both CEA calls in `config.py` have `fuelTemperature = nozzle.fuelInitialTemperature` commented out, while the oxidizer's inlet temperature does reach CEA. The GUI labels it "Fuel inlet temperature", with the help "Fuel temperature at the injector" and a default of 20.27 K, so a user who changes it changes nothing. The decision is to wire it into the fuel card as the oxidizer's is, or remove it.

The regression harness walks every public attribute of the nozzle, so `--compare` reports these attributes missing; once that is the only difference, record the baselines again.

### T8. Definitions with no caller anywhere

| Definition | Lines | Note |
| --- | --- | --- |
| `directCharacteristics.captureShock` | 62 | |
| `exports.exportExhaustPropertiesFEA` and `Nozzle.exportExhaustPropertiesFEA` | 51 | marked as a placeholder in its own body |
| `Nozzle.regenHeatTransferModel` | 30 | the module function it wraps is called directly |
| `Nozzle.throttledPlumeField` | 50 | documented in `docs/plumeThrottleModel.md`; the GUI's throttle sweeps call `plume.throttledContour` directly. Remove with its paragraph, or keep as API |
| `Nozzle.channelSizingState`, `Nozzle.channelGeometryInputs` | 48 | the solve builds both states in `regenChannels`; `tests/testFacade.py` reaches the first through `getattr` |
| `palette.figureMode`, `palette.plotlyLayout` | 25 | |
| `errors.RegenGeometryError.getContext` | 10 | |
| `extensionCircuit.ExtensionCircuitSolution.dumpedMassFlow`, `extensionFilm.ExtensionFilmResult.extraMassFlow` | 12 | properties nothing reads |
| `validation.booleanRule` | 5 | |
| `boundaryLayer.FRICTIONCLOSURES` | 1 | |
| `regenThermal.taylorTemperatureRatioRange`, `taylorReynoldsRange`, `taylorHeatFluxRange` | 3 | the comment above them says the range is for the report, and nothing reports it. Report it or delete it |

### T9. CEA wrapper compatibility layer

`ceaInterface.CEA` was written as a drop-in for an older f2py wrapper, and three parts of that remain:

- `**legacyKwargs` accepts and ignores any keyword the constructor does not name. No call site passes one, so its only effect is that a misspelled keyword is dropped without an error. Removed, a wrong keyword raises `TypeError`.
- `universalGasConstant`, a legacy attribute nothing reads.
- The `injector` result group (`_computeInjector`, 35 lines, which also keeps the old wrapper's misspelled `injectonGamma` key), read only by `tests/testCeaInterface.py`. It is solved lazily and costs nothing unless asked for; remove it with its tests, or keep it and fix the key.

### T11. Two Matplotlib renderers

`figures.drawContourFigure`, `drawNearWallFigure` and `drawFieldFigure` (about 150 lines) draw the five PNGs a run writes, and `featureShowcase/buildShowcase.py` draws the documentation figures with them. `novaGui.plotting.drawContour`, `drawNearWall` and `drawField` draw the same figure descriptions (`figures.contourFigure` and the rest) for the GUI's static views and Save PNG, styled differently. Both read one description, so their data cannot drift; their styling can, and a fix to one is not a fix to the other. The decision is which renderer owns the static drawing: the GUI's drawers could write the run's PNGs and the showcase's, or the GUI could draw through the backend's. Settle it after T4, which decides whether the backend draws for display at all.

### T12. Commented-out code

93 lines of commented-out code: 61 in `Volute.py` (seven debug plot blocks), 15 in `geometryTools.fillet` (its test plot), 8 in `fluidProperties.py` (goes with T2), 4 in `contour.py`, 3 in `chamber.py` (a disabled branch of the chamber diameter) and one each in `channelSizing.py` and `exports.py`. Two `if True:` blocks exist only to fold code in the editor: `channelSizing.py` line 1251 and `regenThermal.py` line 1388; dedent them.

### T13. Repository leftovers

- `dependencies.txt` repeats `pyproject.toml`'s dependency list, which says it mirrors the file. It still names `utils.py`, a module that no longer exists, and the README installs from `pyproject.toml`. It goes, with the comment that points at it.
- Local, untracked and ignored: `build/` (8.3 MB of setuptools output holding an old copy of `novaGui`, which shows up in searches of the checkout) and `dist/` (a 0.1.0 desktop build and its zip, 238 MB). Delete them.

### T14. Helpers only tests reach

These are called by tests and nothing in the product. Some are verification oracles that test a production path against an independent one; leave them unless the module is being reworked: `geometryTools.fillet` (about 100 lines), `equilibriumExpansion.EquilibriumGas` (also used by the model comparison showcase), `wallGeometry.LineSegment` and `SampledSegment`, `voluteSections.constantVelocityTongueArea` and `scrollVelocityRatio`, `ablative.CharringMaterial.decompositionRate`, `characteristics.CharacteristicGas.localVelocity`, `contourKernel.wallPoints`, `validation.fieldsCovered`, `boundaryLayer.offsetWall` and `channelSections.finEfficiency`.

---

## Done

| Item | What went |
| --- | --- |
| T1 | The plotly heat transfer dashboard: `figures.regenHeatTransferModelPlots`, `channelSizing.drawSizingFigure`, the per-pass draws of the coolant and extension circuits and their figure names, `Nozzle.regenHeatTransferModelPlots`, and the `heatTransferModelOutput*.html` files, about 1 s and 4.7 MB a pass. With nothing left to draw, `regenThermal.regenHeatTransferModel` always returns its results, and `RegenThermalContext` carries the wall alloy and the data folder alone, so the copies of the context made to switch the figure off go too. The GUI's jacket views draw the same station arrays from `channelThermalResults`, and the model comparison showcase reads them there |
| T10 | `novaGui.runner.findOutputs`, `figureFiles` and `htmlFiles`; `viewCatalog.ViewSpec.htmlKey` and the unread `outputs` argument of `viewCatalog.availableViews`; `configSchema.Field.choiceLabels` and `labelToValue`, the Tkinter form's combobox helpers |

---

## Defect found

`examples/novaNozzle.py` does not parse: at lines 126 and 127 a `'\n'` in `print('\n'.join(...))` is a literal line break, which ends the string. Python raises `SyntaxError` before the example runs. The suite never imports the examples, so nothing catches it; a test that compiles every file under `examples/` would.

---

## Checking a removal

Every item: the full suite (the Tests workflow on its pull request) and `python tests/regressionHarness.py --compare`, which holds the nozzle's public state at exact equality. T3, T5 and T6 change what the desktop app bundles, and their pull request runs the release build and smoke test because it touches `pyproject.toml` or the bundled modules.

## Method

The candidates come from three passes, each checked by hand against the source:

1. vulture 2.16 at 60 percent confidence over `src/NOVA`, with `novaGui`, `tests`, `validation`, `featureShowcase`, `examples` and `packaging` as callers, then again without `tests` to find what only tests reach.
2. A name-based reachability pass from the product's roots: every module of `novaGui`, `packaging` and `examples`, the `Nozzle` class, and the module-level code of `src/NOVA`. A name counts as used wherever it occurs in code (docstrings excluded), following import aliases, so the pass over-counts uses and what it reports unreached is reached under no spelling.
3. Searches for compatibility shims (legacy, alias, ignored keywords), commented-out code, configuration keys against their readers, and dependencies against their imports.

Neither tool sees dispatch by name: `ceaInterface.CEA.materialize` calls its `_compute<Group>` methods through `getattr`, FastAPI calls the routes in `novaGui/server.py`, and pywebview calls the window API in `novaGui/__main__.py`. Those are in use.
