/* ========================================
   FLUID FORM
   The left side of the Fluids workspace: the fluid, a diagram to start from, the two inputs of the
   state, the properties to draw and a run whose coolant is drawn over a map.
   Sean Bowman [12/03/2026]
   ======================================== */

import { asBool, unitsFor } from '../design/units';
import type { FluidCatalog, RunEntry } from '../types';
import { diagramOf, diagrams, paired, rangedCount, withInput, withUnit } from './fluidModel';
import type { FluidsView } from './useFluids';

interface UnitSelectProps {
    catalog: FluidCatalog;
    code: string;
    unit: string;
    label: string;
    onChange: (unit: string) => void;
}

function UnitSelect({ catalog, code, unit, label, onChange }: UnitSelectProps) {
    const offered = unitsFor(catalog.units, code);
    if (offered.length < 2) {
        return <span className="unit-static">{unit === '-' ? '' : unit}</span>;
    }
    return (
        <select className="input input-unit" value={unit} aria-label={`${label} unit`} onChange={(event) => onChange(event.target.value)}>
            {offered.map((candidate) => <option key={candidate}>{candidate}</option>)}
        </select>
    );
}

export function FluidForm({ fluids, runs }: { fluids: FluidsView; runs: RunEntry[] }) {
    const { catalog, info, form, problem, error } = fluids;
    if (!catalog || !info || !form) {
        return <div className="empty">{error || <><span className="spinner" /> Starting the property backend</>}</div>;
    }

    const label = (code: string) => catalog.quantities.find((quantity) => quantity.code === code)?.label ?? code;
    const offered = catalog.quantities.filter((quantity) => quantity.input);
    const diagram = diagramOf(form);
    const ranged = rangedCount(form);
    const cooled = runs.filter((entry) => asBool(entry.config?.makeCoolingChannels ?? null));
    const setUnit = (code: string, unit: string) => fluids.change(withUnit(form, catalog, code, unit));

    const toggleOutput = (code: string) => {
        const outputs = form.outputs.includes(code) ? form.outputs.filter((entry) => entry !== code) : [...form.outputs, code];
        fluids.change({ ...form, outputs });
    };

    return (
        <div className="design-form fluid-form">
            <div className="toolbar form-toolbar">
                <select className="input toolbar-select" aria-label="Fluid" value={form.fluid}
                        onChange={(event) => fluids.chooseFluid(event.target.value)}>
                    <optgroup label="Propellants and pressurants">
                        {catalog.fluids.filter((fluid) => fluid.common)
                            .map((fluid) => <option key={fluid.name} value={fluid.name}>{fluid.label}</option>)}
                    </optgroup>
                    <optgroup label="Other fluids">
                        {catalog.fluids.filter((fluid) => !fluid.common)
                            .map((fluid) => <option key={fluid.name} value={fluid.name}>{fluid.label}</option>)}
                    </optgroup>
                </select>
                <span className="muted fluid-backend">from {catalog.backend}</span>
                <span className="toolbar-break" />
                <div className="segmented" role="group" aria-label="Diagram">
                    {diagrams.map((entry) => (
                        <button key={entry.key} type="button" title={entry.title} aria-pressed={diagram?.key === entry.key}
                                className={diagram?.key === entry.key ? 'is-selected' : ''} onClick={() => fluids.chooseDiagram(entry)}>
                            {entry.label}
                        </button>
                    ))}
                </div>
            </div>
            <div className="pane-scroll">
                <div className="pane-column">
                    {([0, 1] as const).map((at) => {
                        const input = form.inputs[at];
                        const other = form.inputs[1 - at].quantity;
                        const name = label(input.quantity);
                        const change = (patch: Parameters<typeof withInput>[2]) => fluids.change(withInput(form, at, patch, catalog, info));
                        return (
                            <section key={at} className="card fluid-card" aria-label={`Input ${at + 1}`}>
                                <div className="fluid-card-head">
                                    <select className="input" aria-label={`Input ${at + 1} quantity`} value={input.quantity}
                                            onChange={(event) => change({ quantity: event.target.value, log: event.target.value === 'P' && ranged === 2 })}>
                                        {offered.filter((quantity) => quantity.code === input.quantity || paired(catalog, quantity.code, other))
                                            .map((quantity) => <option key={quantity.code} value={quantity.code}>{quantity.label}</option>)}
                                    </select>
                                    <div className="segmented" role="group" aria-label={`${name} is`}>
                                        <button type="button" aria-pressed={!input.ranged} className={input.ranged ? '' : 'is-selected'}
                                                onClick={() => change({ ranged: false })}>Value</button>
                                        <button type="button" aria-pressed={input.ranged} className={input.ranged ? 'is-selected' : ''}
                                                onClick={() => change({ ranged: true })}>Range</button>
                                    </div>
                                    <UnitSelect catalog={catalog} code={input.quantity} unit={form.units[input.quantity]} label={name}
                                                onChange={(unit) => setUnit(input.quantity, unit)} />
                                </div>
                                {input.ranged ? (
                                    <div className="fluid-range">
                                        <label>From
                                            <input className="input" inputMode="decimal" value={input.low} aria-label={`${name} from`}
                                                   onChange={(event) => change({ low: event.target.value })} />
                                        </label>
                                        <label>To
                                            <input className="input" inputMode="decimal" value={input.high} aria-label={`${name} to`}
                                                   onChange={(event) => change({ high: event.target.value })} />
                                        </label>
                                        <label>States
                                            <input className="input" inputMode="numeric" value={input.count} aria-label={`${name} states`}
                                                   onChange={(event) => change({ count: event.target.value })} />
                                        </label>
                                        <label className="check" title="Equal ratios between states, on a logarithmic axis">
                                            <input type="checkbox" checked={input.log} aria-label={`${name} logarithmic`}
                                                   onChange={(event) => change({ log: event.target.checked })} />
                                            Log
                                        </label>
                                    </div>
                                ) : (
                                    <div className="fluid-range">
                                        <label>At
                                            <input className="input" inputMode="decimal" value={input.value} aria-label={`${name} value`}
                                                   onChange={(event) => change({ value: event.target.value })} />
                                        </label>
                                    </div>
                                )}
                            </section>
                        );
                    })}

                    {problem && <p className="form-note-error fluid-problem" role="alert">{problem}</p>}

                    {ranged > 0 && (
                        <section className="card fluid-card" aria-label="Properties">
                            <h3 className="eyebrow">Properties</h3>
                            <div className="fluid-outputs">
                                {catalog.quantities
                                    .filter((quantity) => quantity.code !== 'Q' && !form.inputs.some((input) => input.quantity === quantity.code))
                                    .map((quantity) => {
                                        const chosen = form.outputs.includes(quantity.code);
                                        return (
                                            <div key={quantity.code} className="fluid-output">
                                                <label className="check">
                                                    <input type="checkbox" checked={chosen} onChange={() => toggleOutput(quantity.code)}
                                                           disabled={!chosen && form.outputs.length >= catalog.maxOutputs} />
                                                    {quantity.label}
                                                </label>
                                                <UnitSelect catalog={catalog} code={quantity.code} unit={form.units[quantity.code]}
                                                            label={quantity.label} onChange={(unit) => setUnit(quantity.code, unit)} />
                                            </div>
                                        );
                                    })}
                            </div>
                        </section>
                    )}

                    <section className="card fluid-card" aria-label="Coolant path">
                        <h3 className="eyebrow">Coolant path</h3>
                        <select className="input" aria-label="Run to draw the coolant of" value={form.run ?? ''} disabled={cooled.length === 0}
                                onChange={(event) => fluids.chooseRun(event.target.value === '' ? null : Number(event.target.value))}>
                            <option value="">{cooled.length === 0 ? 'No finished run has cooling channels' : 'None'}</option>
                            {cooled.map((entry) => (
                                <option key={entry.runId} value={entry.runId}>Run {entry.runId}: {entry.title || entry.runName}</option>
                            ))}
                        </select>
                        <p className="muted fluid-hint">Draws a run's coolant over the diagram of its own fluid, one line a pass.</p>
                    </section>
                </div>
            </div>
        </div>
    );
}
