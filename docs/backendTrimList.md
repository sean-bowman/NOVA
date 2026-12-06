# Backend Trim List

Code in NOVA's backend (`src/NOVA`) and the GUI's Python side (`novaGui`) that nothing in the product reaches, or that newer code has replaced: what each item is, the evidence, what goes with it and how to check its removal. Items keep their number when others close, as the [GUI roadmap](guiRoadmap.md)'s do.

The product is what a user runs: the GUI (`novaGui`), the desktop app (`packaging/`), the examples and the `Nozzle` facade. Code reached only from `tests/`, `featureShowcase/`, `validation/` or `experimental/` is marked so; removing it means removing or moving those callers with it.

---

## Items

| Item | What | Lines in `src/NOVA` | Action | Depends on |
| --- | --- | --- | --- | --- |
| [T14](#t14-helpers-only-tests-reach) | Helpers only tests reach | about 380 | Leave unless touched | |

A new item takes the next number, T16.

### T14. Helpers only tests reach

These are called by tests and nothing in the product. Some are verification oracles that test a production path against an independent one; leave them unless the module is being reworked: `geometryTools.fillet` (about 100 lines), `equilibriumExpansion.EquilibriumGas` (also used by the model comparison showcase), `wallGeometry.LineSegment` and `SampledSegment`, `voluteSections.constantVelocityTongueArea` and `scrollVelocityRatio`, `ablative.CharringMaterial.decompositionRate`, `characteristics.CharacteristicGas.localVelocity`, `contourKernel.wallPoints`, `validation.fieldsCovered`, `boundaryLayer.offsetWall` and `channelSections.finEfficiency`.

---

## Done

| Item | What went |
| --- | --- |
| T1 | The plotly heat transfer dashboard: `figures.regenHeatTransferModelPlots`, `channelSizing.drawSizingFigure`, the per-pass draws of the coolant and extension circuits and their figure names, `Nozzle.regenHeatTransferModelPlots`, and the `heatTransferModelOutput*.html` files, about 1 s and 4.7 MB a pass. With nothing left to draw, `regenThermal.regenHeatTransferModel` always returns its results, and `RegenThermalContext` carries no figure settings, so the copies of the context made to switch the figure off go too. The GUI's jacket views draw the same station arrays from `channelThermalResults`, and the model comparison showcase reads them there |
| T2 | `fluidProperties.fluidView`, the property viewer of a Streamlit app, and joblib, which it alone used. The GUI's Fluids workspace replaces it ([guiRoadmap.md](guiRoadmap.md), G27) |
| T3 | The pandas and sympy dependencies. `dumpDebugInfo` in `regenThermal.regenHeatTransferModel`, which wrote a failed station's local variables to a CSV, and `RegenThermalContext.dataFolder`, which it alone read; the error still names the station and channel. `characteristics.axisymmetricMethodOfCharacteristics` solves the point next to the axis by elimination in floats, to the same bits as `sympy.Matrix.rref`, and `tests/testCharacteristics.py` holds that point to exact source flow. The unused pandas and scipy imports of `chamber.py` |
| T4 | Figure display at run time. The five figures a run writes (contour, Mach, pressure and temperature fields, near-wall state) draw on `matplotlib.figure.Figure` without pyplot, byte for byte the PNGs pyplot drew, and only when the run exports. Nothing in the package imports pyplot, so no run opens a window whatever backend is selected. `NOVA_HEADLESS` goes, with `figures.headlessPlots`, `figures.showFigure`, the Agg switch in `figures.py`, `tests/conftest.py`, `tests/testPlotSuppression.py`, the variable in the GUI, the regression harness and the showcase and validation scripts, and the README section on running headless. `tests/testNoDisplay.py` holds the package to it: no module imports pyplot or calls `show`, every plotly write passes `auto_open = False`, and importing NOVA loads no pyplot |
| T5 | The plume solvers off the product path, 1,603 lines of `plume.py`. `solvePlumeFront`, unusable and superseded by the station march, is deleted. The TN D-2327 free-jet lattice is `experimental/tnd2327.py`, under its own names and the short names the studies use; the characteristic march, its boundary, axis, corner and same-family points, mass flux and Mach disk, is `experimental/plumeMarch.py`. Their tests are in `experimental/tests/` (`python -m pytest experimental/tests`), outside the Tests workflow, and the studies and `featureShowcase/buildPlumeMarch.py` import from there. `plumeInteriorPoint` stays: `tests/testCharacteristics.py` holds the nozzle solver against it and the station march's docstring states its relations as that point's. `machDiskLocation` stays, in `NOVA`'s public names. `stationMarch.conicalStation`, which nothing imported, is deleted; `uniformStation` stays for the tests of the lip shock check |
| T6 | The re-exports in `Nozzle.py`: 44 names from `plume`, `stationMarch`, `gasDynamics` and `contour` that its own code never used. Their importers, three test modules, `featureShowcase/buildPlumeMarch.py` and `experimental/convergeMarch.py`, import from the home modules, and `Nozzle.py` imports only what it uses. The smaller cases went with them: `parallelOffset` and `GeometricConstraintError` in `chamber.py`; `InvalidInputError`, `sectionHydraulicDiameter` and an inner `CubicSpline` in `nozzleVolutes.py`; `DCM` in `regenChannels.py`; `SCROLLTYPES` and `VOLUTESECTIONS` in `Volute.py`, whose one importer, `tests/testVolute.py`, reads `VOLUTESECTIONS` from `voluteSections` |
| T7 | `maxWallTempUpperBound`, `maxWallTempLowerBound`, `nChannelUpperBound` and `nChannelLowerBound`, bounds for searches that do not exist: from `config.py`, the GUI's four advanced rows, the README's table, `NOVANozzle.json`, the five examples and the six showcase configurations in the repository. `config.setInputs` reads only the keys it knows, so a file saved with them still loads, which `tests/testGuiSchema.py` checks. The regression baselines are recorded again without the four attributes |
| T8 | Definitions nothing called: `directCharacteristics.captureShock`, which `shockFromWallEnvelope` replaced; `exports.exportExhaustPropertiesFEA` and its `Nozzle` wrapper, a placeholder; `Nozzle.regenHeatTransferModel`, `throttledPlumeField`, `channelSizingState` and `channelGeometryInputs`; `palette.figureMode` and `plotlyLayout`; `errors.RegenGeometryError.getContext`; `ExtensionCircuitSolution.dumpedMassFlow` and `ExtensionFilmResult.extraMassFlow`; `validation.booleanRule`; `boundaryLayer.FRICTIONCLOSURES`; and three of `regenThermal`'s four Taylor fit ranges, whose values the comment on the fourth carries. A throttle sweep, in the GUI or `featureShowcase/buildPlumeThrottle.py`, solves each power level through `plume.throttledContour` |
| T9 | The CEA wrapper's compatibility layer: `**legacyKwargs`, so a keyword `CEA` does not name raises `TypeError`, which `tests/testCeaInterface.py` checks; the `universalGasConstant` attribute; and the `injector` result group with the infinite-area solver object it alone read |
| T10 | `novaGui.runner.findOutputs`, `figureFiles` and `htmlFiles`; `viewCatalog.ViewSpec.htmlKey` and the unread `outputs` argument of `viewCatalog.availableViews`; `configSchema.Field.choiceLabels` and `labelToValue`, the Tkinter form's combobox helpers |
| T11 | The second Matplotlib renderer of the contour, near-wall and field views. `NOVA.figures` draws them once, with the GUI's content: the field stitched from the one-dimensional chamber and the characteristic mesh with the seam marked and pressure on a logarithmic scale, the near-wall state as temperature, pressure and Mach number, the contour in meters with the throat and exit radii and its length. A renderer draws into the figure it is given in a palette mode, so the GUI passes its pane's figure and its static views are byte for byte what they were; `novaGui.plotting`'s three drawers are wrappers. The run writes the five PNGs from the `Nozzle` in its Outputs stage (`figures.exportStaticFigures`), so `regenStations` draws nothing, and its state loses the eight fields only the figures read. A view draws under Matplotlib's default style with the view style over it and pins its tick label size, so a script's rcParams do not change it. The near-wall description drops its velocity, which no renderer drew. `tests/testViewFigures.py` holds the GUI's view to the drawing a run writes, the view style to the GUI's and the drawing to any rcParams |
| T12 | Commented-out code: seven debug plot blocks and a diffuser step in `Volute.py`, the test plot in `geometryTools.fillet`, four progress prints in `contour.py`, a disabled branch of the chamber diameter in `chamber.py` and an array size in `exports.py`. The `if True:` blocks that folded code in the editor, in `channelSizing.solveChannelRadii` and `regenThermal.regenHeatTransferModel`, are dedented |
| T13 | `dependencies.txt`, which repeated `pyproject.toml`'s dependency list and named a module that no longer exists, and the comment in `pyproject.toml` that pointed at it; the local `build/` and `dist/` output |
| T15 | `divergingSectionType`, `idealMachNumber` and `targetExitPressure` from `RegenStationState`: the station split never read them, and `tests/testFacade.py` checks only that every field read is declared |

---

## Checking a removal

Every item: the full suite (the Tests workflow on its pull request) and `python tests/regressionHarness.py --compare`, which holds the nozzle's public state at exact equality. A removal from `src/NOVA` changes what the desktop app bundles. The release build and smoke test run on a pull request that touches `pyproject.toml` or `packaging/`.

## Method

The candidates come from three passes, each checked by hand against the source:

1. vulture 2.16 at 60 percent confidence over `src/NOVA`, with `novaGui`, `tests`, `validation`, `featureShowcase`, `examples` and `packaging` as callers, then again without `tests` to find what only tests reach.
2. A name-based reachability pass from the product's roots: every module of `novaGui`, `packaging` and `examples`, the `Nozzle` class, and the module-level code of `src/NOVA`. A name counts as used wherever it occurs in code (docstrings excluded), following import aliases, so the pass over-counts uses and what it reports unreached is reached under no spelling.
3. Searches for compatibility shims (legacy, alias, ignored keywords), commented-out code, configuration keys against their readers, and dependencies against their imports.

Neither tool sees dispatch by name: `ceaInterface.CEA.materialize` calls its `_compute<Group>` methods through `getattr`, FastAPI calls the routes in `novaGui/server.py`, and pywebview calls the window API in `novaGui/__main__.py`. Those are in use.
