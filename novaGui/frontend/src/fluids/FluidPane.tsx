/* ========================================
   FLUID PANE
   The right side of the Fluids workspace: one figure a property (novaGui.fluidFigures), or the table
   of a single state, with the validation status of the values shown and a note of the states left
   blank. A figure stays up while the next one solves.
   Sean Bowman [12/03/2026]
   ======================================== */

import { useEffect, useRef, useState } from 'react';

import { ValidationBadge } from '../analyze/ValidationBadge';
import type { FluidFigure } from '../types';
import { loadPlotly } from '../view/PlotlyFigure';
import { rangedCount } from './fluidModel';
import type { FluidsView } from './useFluids';

function FluidPlot({ figure }: { figure: FluidFigure }) {
    const host = useRef<HTMLDivElement>(null);
    const [message, setMessage] = useState('');

    useEffect(() => {
        let cancelled = false;
        const element = host.current;
        loadPlotly()
            .then((Plotly) => {
                if (cancelled || !element) {
                    return undefined;
                }
                setMessage('');
                return Plotly.react(element, figure.data as Plotly.Data[], { ...figure.layout, autosize: true } as Partial<Plotly.Layout>, {
                    responsive: true, displaylogo: false, scrollZoom: true,
                    toImageButtonOptions: { format: 'png', filename: `nova-fluid-${figure.key.replace('/', '-')}`, scale: 2 },
                });
            })
            .catch((failure: Error) => !cancelled && setMessage(failure.message));
        return () => {
            cancelled = true;
        };
    }, [figure]);

    // The plot follows the pane's size, and waits while the workspace is hidden
    useEffect(() => {
        const element = host.current;
        if (!element) {
            return undefined;
        }
        const observer = new ResizeObserver(() => {
            if ((element as unknown as { _fullLayout?: unknown })._fullLayout && element.clientWidth > 0) {
                loadPlotly().then((Plotly) => Plotly.Plots.resize(element)).catch(() => undefined);
            }
        });
        observer.observe(element);
        return () => {
            observer.disconnect();
            loadPlotly().then((Plotly) => Plotly.purge(element)).catch(() => undefined);
        };
    }, []);

    return (
        <div className="figure-pane">
            <div ref={host} className="plotly-host" />
            {message && <div className="figure-overlay figure-message">{message}</div>}
        </div>
    );
}

export function FluidPane({ fluids }: { fluids: FluidsView }) {
    const { catalog, form, result, solving, error, problem } = fluids;

    return (
        <section className="fluid-pane card" aria-label="Fluid properties">
            <div className="result-head">
                <span className="result-name">{result ? result.fluid : 'Fluid properties'}</span>
                {result && <ValidationBadge info={result.validation} subject={`${result.fluid} properties`} />}
                {solving && <span className="muted fluid-solving"><span className="spinner" /> Solving</span>}
                <span className="toolbar-spacer" />
                {form && rangedCount(form) === 2 && (
                    <div className="segmented" role="group" aria-label="Drawn as">
                        <button type="button" aria-pressed={!form.surface} className={form.surface ? '' : 'is-selected'}
                                onClick={() => fluids.change({ ...form, surface: false })}>Map</button>
                        <button type="button" aria-pressed={form.surface} className={form.surface ? 'is-selected' : ''}
                                onClick={() => fluids.change({ ...form, surface: true })}>Surface</button>
                    </div>
                )}
                <button type="button" className="button" disabled={!result || problem !== ''} onClick={fluids.saveCsv}>Save CSV</button>
            </div>
            {error && catalog && <div className="result-status is-warn" role="alert">{error}</div>}
            {!error && result?.notes.map((note) => <div key={note} className="result-status">{note}</div>)}
            <div className="result-content">
                {!result && !error && <div className="empty"><span className="spinner" /> {catalog ? 'Solving' : 'Starting the property backend'}</div>}
                {result && result.kind === 'point' && (
                    <div className="results-table">
                        <div className="pane-scroll">
                            <table className="result-table fluid-table">
                                <tbody>
                                    <tr>
                                        <td className="result-label">Phase</td>
                                        <td className={`result-value ${result.phase ? '' : 'is-blank'}`}>{result.phase || 'none'}</td>
                                        <td className="result-unit" />
                                    </tr>
                                    {result.table.map((row) => (
                                        <tr key={row.code}>
                                            <td className="result-label">{row.label}</td>
                                            <td className={`result-value ${row.value === null ? 'is-blank' : ''}`}>{row.value ?? 'not defined'}</td>
                                            <td className="result-unit">{row.unit === '-' ? '' : row.unit}</td>
                                        </tr>
                                    ))}
                                </tbody>
                            </table>
                        </div>
                    </div>
                )}
                {result && result.kind !== 'point' && (
                    <div className="figure-view">
                        <div className="figure-grid">
                            {result.figures.map((figure) => <div key={figure.key} className="figure-cell"><FluidPlot figure={figure} /></div>)}
                        </div>
                    </div>
                )}
            </div>
        </section>
    );
}
