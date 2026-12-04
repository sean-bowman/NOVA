/* ========================================
   FLUIDS STATE
   What the Fluids workspace holds: the catalog and the fluid from the server, the form, and the last
   result. The catalog loads when the workspace first opens, which starts the property worker.

   The form draws as it changes, after a short pause. One request is out at a time: changes made
   meanwhile wait, and the latest goes out when it returns, so a slow grid never queues behind others.
   Sean Bowman [12/03/2026]
   ======================================== */

import { useCallback, useEffect, useRef, useState } from 'react';

import { api, fileStem, saveBlob } from '../api';
import type { FluidCatalog, FluidInfo, FluidResult, Mode } from '../types';
import { diagrams, emptyForm, fitted, rangedCount, requestOf, withDiagram, type Diagram, type FluidFormState, type Ranges } from './fluidModel';

const pause = 300;              // [ms] after the last change before the form draws

export interface FluidsView {
    catalog: FluidCatalog | null;
    info: FluidInfo | null;
    form: FluidFormState | null;
    result: FluidResult | null;
    solving: boolean;
    problem: string;            // what keeps the form from drawing
    error: string;              // what the server said
    change: (next: FluidFormState) => void;
    chooseFluid: (name: string) => void;
    chooseDiagram: (diagram: Diagram) => void;
    chooseRun: (runId: number | null) => void;
    saveCsv: () => void;
}

export function useFluids(open: boolean, mode: Mode, onError: (title: string, message: string) => void): FluidsView {
    const [catalog, setCatalog] = useState<FluidCatalog | null>(null);
    const [info, setInfo] = useState<FluidInfo | null>(null);
    const [form, setForm] = useState<FluidFormState | null>(null);
    const [result, setResult] = useState<FluidResult | null>(null);
    const [solving, setSolving] = useState(false);
    const [error, setError] = useState('');
    const reach = useRef<Ranges | undefined>(undefined);        // the states the run's coolant runs between
    const asked = useRef(0);

    // -- The catalog, and the fluid it opens on -- //
    useEffect(() => {
        if (!open || catalog) {
            return undefined;
        }
        let cancelled = false;
        setError('');
        api.fluids()
            .then(async (loaded) => {
                const described = await api.fluid(loaded.fluids[0].name);
                if (!cancelled) {
                    setCatalog(loaded);
                    setInfo(described);
                    setForm(withDiagram(emptyForm(loaded), diagrams[0], loaded, described));
                }
            })
            .catch((failure: Error) => !cancelled && setError(failure.message));
        return () => {
            cancelled = true;
        };
    }, [open, catalog]);

    // -- Drawing -- //
    const reading = form && catalog ? requestOf(form, catalog) : null;
    const problem = reading && !reading.ok ? reading.problem : '';
    const wantedKey = reading?.ok ? JSON.stringify({ request: reading.request, drawn: mode, surface: form?.surface ?? false }) : '';
    const wanted = useRef('');
    const busy = useRef(false);

    const send = useCallback(() => {
        const key = wanted.current;
        if (busy.current || key === '') {
            return;
        }
        busy.current = true;
        setSolving(true);
        const { request, drawn, surface } = JSON.parse(key);
        api.fluidStates(request, drawn, surface)
            .then((solved) => {
                if (wanted.current === key) {
                    setResult(solved);
                    setError('');
                }
            })
            .catch((failure: Error) => {
                if (wanted.current === key) {
                    setError(failure.message);
                }
            })
            .finally(() => {
                busy.current = false;
                if (wanted.current !== key) {
                    send();
                } else {
                    setSolving(false);
                }
            });
    }, []);

    useEffect(() => {
        if (!open || wantedKey === '') {
            return undefined;
        }
        const timer = window.setTimeout(() => {
            if (wanted.current !== wantedKey) {
                wanted.current = wantedKey;
                send();
            }
        }, pause);
        return () => window.clearTimeout(timer);
    }, [open, wantedKey, send]);

    // -- Choices that need the server first -- //
    const chooseFluid = useCallback((name: string) => {
        const request = ++asked.current;
        api.fluid(name)
            .then((described) => {
                if (request !== asked.current || !catalog) {
                    return;
                }
                reach.current = undefined;
                setInfo(described);
                setForm((previous) => previous && fitted({ ...previous, run: null }, catalog, described));
            })
            .catch((failure: Error) => request === asked.current && onError('Fluid not loaded', failure.message));
    }, [catalog, onError]);

    const chooseDiagram = useCallback((diagram: Diagram) => {
        if (catalog && info) {
            setForm((previous) => previous && withDiagram(previous, diagram, catalog, info, previous.run !== null ? reach.current : undefined));
        }
    }, [catalog, info]);

    const chooseRun = useCallback((runId: number | null) => {
        const request = ++asked.current;
        if (runId === null) {
            reach.current = undefined;
            setForm((previous) => previous && { ...previous, run: null });
            return;
        }
        api.runCoolant(runId)
            .then(async (coolant) => {
                const described = await api.fluid(coolant.fluid);
                if (request !== asked.current || !catalog) {
                    return;
                }
                reach.current = coolant.ranges;
                setInfo(described);
                setForm((previous) => {
                    if (!previous) {
                        return previous;
                    }
                    const next = { ...previous, run: runId };
                    // The coolant is drawn over a map, so a line or a single state gives way to one
                    return rangedCount(next) === 2 ? fitted(next, catalog, described, coolant.ranges)
                        : withDiagram(next, diagrams[0], catalog, described, coolant.ranges);
                });
            })
            .catch((failure: Error) => request === asked.current && onError('Coolant not drawn', failure.message));
    }, [catalog, onError]);

    const saveCsv = useCallback(() => {
        if (!reading?.ok) {
            return;
        }
        api.fluidCsv(reading.request)
            .then((blob) => saveBlob(blob, `${fileStem(result?.fluid ?? 'fluid', 'fluid')}States.csv`))
            .catch((failure: Error) => onError('CSV not saved', failure.message));
    }, [reading, result, onError]);

    return { catalog, info, form, result, solving, problem, error, change: setForm, chooseFluid, chooseDiagram, chooseRun, saveCsv };
}
