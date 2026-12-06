# Backend Trim List

Code in NOVA's backend (`src/NOVA`) and the GUI's Python side (`novaGui`) that nothing in the product reaches, or that newer code has replaced: what each item is, the evidence, what goes with it and how to check its removal. Items keep their number when others close, as the [GUI roadmap](guiRoadmap.md)'s do.

The product is what a user runs: the GUI (`novaGui`), the desktop app (`packaging/`), the examples and the `Nozzle` facade. Code reached only from `tests/`, `featureShowcase/`, `validation/` or `experimental/` is marked so; removing it means removing or moving those callers with it.

---

## Items

| Item | What | Lines in `src/NOVA` | Action | Depends on |
| --- | --- | --- | --- | --- |
| [T4](#t4-figure-display-at-run-time) | Figure display at run time, `NOVA_HEADLESS` | about 75, and 15 files that set the variable | Draw without a window; remove the variable | |
| [T6](#t6-re-exports-in-nozzlepy) | Re-exports in `Nozzle.py` | about 15 | Point importers at the home modules | |
| [T11](#t11-two-matplotlib-renderers) | Two Matplotlib renderers of the same five views | about 150 | Decide | T4 |
| [T14](#t14-helpers-only-tests-reach) | Helpers only tests reach | about 380 | Leave unless touched | |

A new item takes the next number, T15.

### T4. Figure display at run time

The only display left in the backend is `regenStations.solveRegenStations` showing its five Matplotlib figures (contour, Mach, pressure and temperature fields, near-wall state) when a script runs with `plotsEnabled` on. The GUI sets `NOVA_HEADLESS` for every run, as do the test suite, the regression harness, the showcase and validation scripts and the plume sweep worker, 15 files in all. Script runs stop opening windows; a script gets the PNGs the run writes, as the GUI does. The five figures draw on Matplotlib's object interface (`matplotlib.figure.Figure` with the Agg canvas), which never opens a window, and these go: `figures.headlessPlots`, `figures.showFigure`, the Agg switch at the top of `figures.py`, `tests/testPlotSuppression.py`, the variable in `tests/conftest.py` and the other 14 files, and the README section on running headless.

### T6. Re-exports in `Nozzle.py`

`Nozzle.py` imports 32 names from `plume` and `stationMarch` that its own code never uses, so that the plume tests, the showcase scripts and the studies in `experimental/` can import them through `NOVA.Nozzle`, a leftover of the module decomposition. Six have no importer at all: `PlumeField`, `plumeFieldDriftTolerance`, `separationPressureRatio`, `solveStationMarch`, `stationFromLine` and `supersonicMachDiskCoefficient`. The importers move to `NOVA.plume`, `NOVA.gasDynamics` and `NOVA.stationMarch`, and the blocks shrink to the names `Nozzle` uses. The same check finds smaller cases: `chamber.py` imports `GeometricConstraintError` and `parallelOffset`, `nozzleVolutes.py` imports `InvalidInputError` and `sectionHydraulicDiameter`, `regenChannels.py` imports `DCM`, and `Volute.py` imports `SCROLLTYPES`, none of them used.

### T11. Two Matplotlib renderers

`figures.drawContourFigure`, `drawNearWallFigure` and `drawFieldFigure` (about 150 lines) draw the five PNGs a run writes, and `featureShowcase/buildShowcase.py` draws the documentation figures with them. `novaGui.plotting.drawContour`, `drawNearWall` and `drawField` draw the same figure descriptions (`figures.contourFigure` and the rest) for the GUI's static views and Save PNG, styled differently. Both read one description, so their data cannot drift; their styling can, and a fix to one is not a fix to the other. The decision is which renderer owns the static drawing: the GUI's drawers could write the run's PNGs and the showcase's, or the GUI could draw through the backend's. Settle it after T4, which takes display out of the backend.

### T14. Helpers only tests reach

These are called by tests and nothing in the product. Some are verification oracles that test a production path against an independent one; leave them unless the module is being reworked: `geometryTools.fillet` (about 100 lines), `equilibriumExpansion.EquilibriumGas` (also used by the model comparison showcase), `wallGeometry.LineSegment` and `SampledSegment`, `voluteSections.constantVelocityTongueArea` and `scrollVelocityRatio`, `ablative.CharringMaterial.decompositionRate`, `characteristics.CharacteristicGas.localVelocity`, `contourKernel.wallPoints`, `validation.fieldsCovered`, `boundaryLayer.offsetWall` and `channelSections.finEfficiency`.

---

## Done

| Item | What went |
| --- | --- |
| T1 | The plotly heat transfer dashboard: `figures.regenHeatTransferModelPlots`, `channelSizing.drawSizingFigure`, the per-pass draws of the coolant and extension circuits and their figure names, `Nozzle.regenHeatTransferModelPlots`, and the `heatTransferModelOutput*.html` files, about 1 s and 4.7 MB a pass. With nothing left to draw, `regenThermal.regenHeatTransferModel` always returns its results, and `RegenThermalContext` carries no figure settings, so the copies of the context made to switch the figure off go too. The GUI's jacket views draw the same station arrays from `channelThermalResults`, and the model comparison showcase reads them there |
| T2 | `fluidProperties.fluidView`, the property viewer of a Streamlit app, and joblib, which it alone used. The GUI's Fluids workspace replaces it ([guiRoadmap.md](guiRoadmap.md), G27) |
| T3 | The pandas and sympy dependencies. `dumpDebugInfo` in `regenThermal.regenHeatTransferModel`, which wrote a failed station's local variables to a CSV, and `RegenThermalContext.dataFolder`, which it alone read; the error still names the station and channel. `characteristics.axisymmetricMethodOfCharacteristics` solves the point next to the axis by elimination in floats, to the same bits as `sympy.Matrix.rref`, and `tests/testCharacteristics.py` holds that point to exact source flow. The unused pandas and scipy imports of `chamber.py` |
| T5 | The plume solvers off the product path, 1,603 lines of `plume.py`. `solvePlumeFront`, unusable and superseded by the station march, is deleted. The TN D-2327 free-jet lattice is `experimental/tnd2327.py`, under its own names and the short names the studies use; the characteristic march, its boundary, axis, corner and same-family points, mass flux and Mach disk, is `experimental/plumeMarch.py`. Their tests are in `experimental/tests/` (`python -m pytest experimental/tests`), outside the Tests workflow, and the studies and `featureShowcase/buildPlumeMarch.py` import from there. `plumeInteriorPoint` stays: `tests/testCharacteristics.py` holds the nozzle solver against it and the station march's docstring states its relations as that point's. `machDiskLocation` stays, in `NOVA`'s public names. `stationMarch.conicalStation`, which nothing imported, is deleted; `uniformStation` stays for the tests of the lip shock check |
| T7 | `maxWallTempUpperBound`, `maxWallTempLowerBound`, `nChannelUpperBound` and `nChannelLowerBound`, bounds for searches that do not exist: from `config.py`, the GUI's four advanced rows, the README's table, `NOVANozzle.json`, the five examples and the six showcase configurations in the repository. `config.setInputs` reads only the keys it knows, so a file saved with them still loads, which `tests/testGuiSchema.py` checks. The regression baselines are recorded again without the four attributes |
| T8 | Definitions nothing called: `directCharacteristics.captureShock`, which `shockFromWallEnvelope` replaced; `exports.exportExhaustPropertiesFEA` and its `Nozzle` wrapper, a placeholder; `Nozzle.regenHeatTransferModel`, `throttledPlumeField`, `channelSizingState` and `channelGeometryInputs`; `palette.figureMode` and `plotlyLayout`; `errors.RegenGeometryError.getContext`; `ExtensionCircuitSolution.dumpedMassFlow` and `ExtensionFilmResult.extraMassFlow`; `validation.booleanRule`; `boundaryLayer.FRICTIONCLOSURES`; and three of `regenThermal`'s four Taylor fit ranges, whose values the comment on the fourth carries. A throttle sweep, in the GUI or `featureShowcase/buildPlumeThrottle.py`, solves each power level through `plume.throttledContour` |
| T9 | The CEA wrapper's compatibility layer: `**legacyKwargs`, so a keyword `CEA` does not name raises `TypeError`, which `tests/testCeaInterface.py` checks; the `universalGasConstant` attribute; and the `injector` result group with the infinite-area solver object it alone read |
| T10 | `novaGui.runner.findOutputs`, `figureFiles` and `htmlFiles`; `viewCatalog.ViewSpec.htmlKey` and the unread `outputs` argument of `viewCatalog.availableViews`; `configSchema.Field.choiceLabels` and `labelToValue`, the Tkinter form's combobox helpers |
| T12 | Commented-out code: seven debug plot blocks and a diffuser step in `Volute.py`, the test plot in `geometryTools.fillet`, four progress prints in `contour.py`, a disabled branch of the chamber diameter in `chamber.py` and an array size in `exports.py`. The `if True:` blocks that folded code in the editor, in `channelSizing.solveChannelRadii` and `regenThermal.regenHeatTransferModel`, are dedented |
| T13 | `dependencies.txt`, which repeated `pyproject.toml`'s dependency list and named a module that no longer exists, and the comment in `pyproject.toml` that pointed at it; the local `build/` and `dist/` output |

---

## Checking a removal

Every item: the full suite (the Tests workflow on its pull request) and `python tests/regressionHarness.py --compare`, which holds the nozzle's public state at exact equality. A removal from `src/NOVA` changes what the desktop app bundles. The release build and smoke test run on a pull request that touches `pyproject.toml` or `packaging/`.

## Method

The candidates come from three passes, each checked by hand against the source:

1. vulture 2.16 at 60 percent confidence over `src/NOVA`, with `novaGui`, `tests`, `validation`, `featureShowcase`, `examples` and `packaging` as callers, then again without `tests` to find what only tests reach.
2. A name-based reachability pass from the product's roots: every module of `novaGui`, `packaging` and `examples`, the `Nozzle` class, and the module-level code of `src/NOVA`. A name counts as used wherever it occurs in code (docstrings excluded), following import aliases, so the pass over-counts uses and what it reports unreached is reached under no spelling.
3. Searches for compatibility shims (legacy, alias, ignored keywords), commented-out code, configuration keys against their readers, and dependencies against their imports.

Neither tool sees dispatch by name: `ceaInterface.CEA.materialize` calls its `_compute<Group>` methods through `getattr`, FastAPI calls the routes in `novaGui/server.py`, and pywebview calls the window API in `novaGui/__main__.py`. Those are in use.
