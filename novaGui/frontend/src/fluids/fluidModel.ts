/* ========================================
   FLUID FORM MODEL
   What the Fluids workspace asks for, and the request it makes of it. A state takes two inputs,
   each a value or a range: no range gives a table of the state, one a line for each property, two a
   map of it. The texts are in the units shown; the request carries SI values.

   A diagram is a starting point: it sets which inputs run and what is drawn, and the ranges come
   from the fluid (novaGui.fluids describeFluid). Every field can be changed after.
   Sean Bowman [12/03/2026]
   ======================================== */

import { fromSI, toSI } from '../design/units';
import type { FluidCatalog, FluidInfo, FluidRequest } from '../types';

export interface FluidInput {
    quantity: string;
    ranged: boolean;
    value: string;
    low: string;
    high: string;
    count: string;
    log: boolean;                   // the states are spaced by ratio
}

export interface FluidFormState {
    fluid: string;
    inputs: [FluidInput, FluidInput];
    outputs: string[];
    units: Record<string, string>;
    surface: boolean;               // a map draws as a surface in 3D
    run: number | null;             // a kept run whose coolant is drawn over a map
}

interface DiagramInput {
    quantity: string;
    ranged: boolean;
    log?: boolean;
}

export interface Diagram {
    key: string;
    label: string;
    title: string;
    inputs: [DiagramInput, DiagramInput];
    outputs: string[];
}

/** The least and greatest of each quantity, SI units. */
export type Ranges = Record<string, [number, number]>;

export const diagrams: Diagram[] = [
    { key: 'ph', label: 'P-h', title: 'Pressure against enthalpy', outputs: ['T'],
      inputs: [{ quantity: 'H', ranged: true }, { quantity: 'P', ranged: true, log: true }] },
    { key: 'ts', label: 'T-s', title: 'Temperature against entropy', outputs: ['P'],
      inputs: [{ quantity: 'S', ranged: true }, { quantity: 'T', ranged: true }] },
    { key: 'pt', label: 'P-T', title: 'Pressure against temperature', outputs: ['D'],
      inputs: [{ quantity: 'T', ranged: true }, { quantity: 'P', ranged: true, log: true }] },
    { key: 'isobar', label: 'Isobar', title: 'Properties along a line of constant pressure', outputs: ['D', 'Cp', 'VIS', 'TCX'],
      inputs: [{ quantity: 'T', ranged: true }, { quantity: 'P', ranged: false }] },
    { key: 'state', label: 'State', title: 'Every property of one state', outputs: [],
      inputs: [{ quantity: 'T', ranged: false }, { quantity: 'P', ranged: false }] },
];

const mapCount = '61';
const lineCount = '301';

export function rangedCount(form: FluidFormState): number {
    return form.inputs.filter((input) => input.ranged).length;
}

/** Whether two quantities fix a state. */
export function paired(catalog: FluidCatalog, first: string, second: string): boolean {
    return catalog.pairs.includes(first + second) || catalog.pairs.includes(second + first);
}

/** A bound as text to five figures, rounded into the range so it never passes the fluid's limit. */
export function boundText(value: number, up: boolean): string {
    if (value === 0 || !Number.isFinite(value)) {
        return '0';
    }
    const step = 10 ** (Math.floor(Math.log10(Math.abs(value))) - 4);
    const rounded = (up ? Math.ceil(value / step - 1e-9) : Math.floor(value / step + 1e-9)) * step;
    return String(Number(rounded.toPrecision(5)));
}

function shown(catalog: FluidCatalog, units: Record<string, string>, quantity: string, value: number): number {
    return fromSI(catalog.units, value, quantity, units[quantity]);
}

/** What an input is held at to start with: room temperature, about twice the critical pressure, else the critical point's. */
function heldValue(info: FluidInfo, quantity: string): number {
    if (quantity === 'Q') {
        return 0;
    }
    const [low, high] = info.ranges[quantity];
    const wanted = quantity === 'T' ? 300 : (quantity === 'P' ? 2 * info.critical.P : info.critical[quantity]);
    return Math.min(Math.max(wanted, low), high);
}

/**
 * An input set from a fluid: its range, the value it is held at, and how many states. `path` widens
 * the range to hold a run's coolant, with a margin.
 */
export function fittedInput(input: FluidInput, form: FluidFormState, catalog: FluidCatalog, info: FluidInfo,
                            path?: [number, number]): FluidInput {
    let [low, high] = info.ranges[input.quantity];
    if (path) {
        const margin = 0.05 * (path[1] - path[0]);
        low = Math.min(low, input.log ? path[0] / 2 : path[0] - margin);
        high = Math.max(high, input.log ? path[1] * 2 : path[1] + margin);
        // The margin stops at the fluid's own limits
        if (input.quantity === 'T') {
            low = Math.max(low, info.limits.minTemperature);
            high = Math.min(high, info.limits.maxTemperature);
        } else if (input.quantity === 'P') {
            high = Math.min(high, info.limits.maxPressure);
        }
    }
    return {
        ...input,
        low: boundText(shown(catalog, form.units, input.quantity, low), true),
        high: boundText(shown(catalog, form.units, input.quantity, high), false),
        value: String(Number(shown(catalog, form.units, input.quantity, heldValue(info, input.quantity))
            .toPrecision(input.quantity === 'P' ? 2 : 4))),
        count: rangedCount(form) === 2 ? mapCount : lineCount,
    };
}

/** The form's ranges and values set from a fluid, the quantities and what is drawn kept. */
export function fitted(form: FluidFormState, catalog: FluidCatalog, info: FluidInfo, reach?: Ranges): FluidFormState {
    const inputs = form.inputs.map((input) => fittedInput(input, form, catalog, info, reach?.[input.quantity]));
    return { ...form, fluid: info.name, inputs: inputs as [FluidInput, FluidInput] };
}

/** The form set up for a diagram of a fluid. */
export function withDiagram(form: FluidFormState, diagram: Diagram, catalog: FluidCatalog, info: FluidInfo,
                            reach?: Ranges): FluidFormState {
    const inputs = diagram.inputs.map((input) => ({
        quantity: input.quantity, ranged: input.ranged, log: input.log ?? false, value: '', low: '', high: '', count: '',
    })) as [FluidInput, FluidInput];
    const both = inputs.every((input) => input.ranged);
    const next = { ...form, inputs, outputs: diagram.outputs.length > 0 ? diagram.outputs : form.outputs, run: both ? form.run : null };
    return fitted(next, catalog, info, both ? reach : undefined);
}

/** The diagram a form is set up for, by its inputs, or null. */
export function diagramOf(form: FluidFormState): Diagram | null {
    const key = (input: { quantity: string; ranged: boolean }) => `${input.quantity}${input.ranged ? '*' : ''}`;
    const wanted = form.inputs.map(key).sort().join();
    return diagrams.find((diagram) => diagram.inputs.map(key).sort().join() === wanted) ?? null;
}

export function emptyForm(catalog: FluidCatalog): FluidFormState {
    const blank: FluidInput = { quantity: 'T', ranged: false, value: '', low: '', high: '', count: '', log: false };
    const units = Object.fromEntries(Object.entries(catalog.units).map(([code, entry]) => [code, entry.units[0].unit]));
    return { fluid: '', inputs: [blank, { ...blank, quantity: 'P' }], outputs: [], units, surface: false, run: null };
}

/**
 * The form with one input changed. A new quantity, or a change between a value and a range, takes the
 * fluid's own range and value for that input; the other keeps its own.
 */
export function withInput(form: FluidFormState, at: 0 | 1, patch: Partial<FluidInput>, catalog: FluidCatalog,
                          info: FluidInfo): FluidFormState {
    const inputs = form.inputs.map((input, index) => (index === at ? { ...input, ...patch } : input)) as [FluidInput, FluidInput];
    const next = { ...form, inputs, run: inputs.every((input) => input.ranged) ? form.run : null };
    if (patch.quantity === undefined && patch.ranged === undefined) {
        return next;
    }
    inputs[at] = fittedInput(inputs[at], next, catalog, info);
    // A line takes more states than one side of a map
    inputs[1 - at] = { ...inputs[1 - at], count: inputs[at].count };
    const drawn = inputs.map((input) => input.quantity);
    return { ...next, outputs: next.outputs.filter((code) => !drawn.includes(code)) };
}

/** The form with one quantity shown in another unit, its entries converted. */
export function withUnit(form: FluidFormState, catalog: FluidCatalog, quantity: string, unit: string): FluidFormState {
    const convert = (text: string) => {
        const number = Number(text);
        if (text.trim() === '' || !Number.isFinite(number)) {
            return text;
        }
        const si = toSI(catalog.units, number, quantity, form.units[quantity]);
        return String(Number(fromSI(catalog.units, si, quantity, unit).toPrecision(8)));
    };
    const inputs = form.inputs.map((input) => (input.quantity !== quantity ? input
        : { ...input, value: convert(input.value), low: convert(input.low), high: convert(input.high) })) as [FluidInput, FluidInput];
    return { ...form, inputs, units: { ...form.units, [quantity]: unit } };
}

export type Asked = { ok: true; request: FluidRequest } | { ok: false; problem: string };

/** The request a form makes, or the first thing that keeps it from making one. */
export function requestOf(form: FluidFormState, catalog: FluidCatalog): Asked {
    const label = (code: string) => catalog.quantities.find((quantity) => quantity.code === code)?.label ?? code;
    const refuse = (problem: string): Asked => ({ ok: false, problem });
    const [first, second] = form.inputs;
    if (!paired(catalog, first.quantity, second.quantity)) {
        return refuse(`${label(first.quantity)} and ${label(second.quantity).toLowerCase()} do not fix one state.`);
    }
    const ranged = rangedCount(form);
    const most = ranged === 2 ? catalog.maxAxisCount : catalog.maxLineCount;
    const inputs: FluidRequest['inputs'] = [];
    for (const input of form.inputs) {
        const name = label(input.quantity);
        const read = (text: string) => (text.trim() === '' || !Number.isFinite(Number(text)) ? null
            : toSI(catalog.units, Number(text), input.quantity, form.units[input.quantity]));
        if (!input.ranged) {
            const value = read(input.value);
            if (value === null) {
                return refuse(`${name} needs a number.`);
            }
            inputs.push({ quantity: input.quantity, value });
            continue;
        }
        const low = read(input.low);
        const high = read(input.high);
        const count = Number(input.count);
        if (low === null || high === null) {
            return refuse(`${name} needs a number at each end.`);
        }
        if (high <= low) {
            return refuse(`${name} has to run from a lower value to a higher one.`);
        }
        if (input.log && low <= 0) {
            return refuse(`${name} has to start above zero to be spaced by ratio.`);
        }
        if (!Number.isInteger(count) || count < 2 || count > most) {
            return refuse(`${name} takes 2 to ${most} states.`);
        }
        inputs.push({ quantity: input.quantity, low, high, count, log: input.log });
    }
    if (ranged > 0 && form.outputs.length === 0) {
        return refuse('Choose a property to draw.');
    }
    return { ok: true, request: { fluid: form.fluid, inputs, outputs: ranged > 0 ? form.outputs : [], units: form.units,
                                  run: ranged === 2 ? form.run : null } };
}
