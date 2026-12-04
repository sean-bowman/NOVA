/* ========================================
   FLUIDS WORKSPACE TESTS
   The form model (fluids/fluidModel.ts): a diagram's ranges from the fluid, units converted in place,
   an input that changes kind, a run's coolant widening the ranges, and the request or the reason
   there is none. The form (FluidForm.tsx) rendered over that model, and the hook (useFluids.ts)
   sending one request at a time.
   Sean Bowman [12/03/2026]
   ======================================== */

import { act, fireEvent, render, renderHook, screen, waitFor, within } from '@testing-library/react';
import { useState } from 'react';
import { afterEach, describe, expect, it, vi } from 'vitest';

import { api } from '../src/api';
import { FluidForm } from '../src/fluids/FluidForm';
import {
    boundText, diagramOf, diagrams, emptyForm, fitted, paired, requestOf, withDiagram, withInput, withUnit, type FluidFormState,
} from '../src/fluids/fluidModel';
import { useFluids, type FluidsView } from '../src/fluids/useFluids';
import type { FluidCatalog, FluidInfo, FluidResult, RunEntry } from '../src/types';

const one = (unit: string) => ({ si: unit, units: [{ unit, scale: 1, offset: 0 }] });

const catalog: FluidCatalog = {
    backend: 'CoolProp',
    fluids: [{ name: 'Methane', label: 'Methane', common: true }, { name: 'Xenon', label: 'Xenon', common: false }],
    quantities: [
        { code: 'T', label: 'Temperature', input: true }, { code: 'P', label: 'Pressure', input: true },
        { code: 'D', label: 'Density', input: true }, { code: 'H', label: 'Enthalpy', input: true },
        { code: 'S', label: 'Entropy', input: true }, { code: 'Q', label: 'Vapor quality', input: true },
        { code: 'Cp', label: 'Specific heat', input: false }, { code: 'VIS', label: 'Viscosity', input: false },
        { code: 'TCX', label: 'Thermal conductivity', input: false },
    ],
    units: {
        T: { si: 'K', units: [{ unit: 'K', scale: 1, offset: 0 }, { unit: 'degC', scale: 1, offset: 273.15 }] },
        P: { si: 'Pa', units: [{ unit: 'MPa', scale: 1e6, offset: 0 }, { unit: 'bar', scale: 1e5, offset: 0 }] },
        D: one('kg/m^3'), H: { si: 'J/kg', units: [{ unit: 'kJ/kg', scale: 1e3, offset: 0 }] },
        S: { si: 'J/(kg K)', units: [{ unit: 'kJ/(kg K)', scale: 1e3, offset: 0 }] }, Q: one('-'), Cp: one('J/(kg K)'),
        VIS: one('Pa s'), TCX: one('W/(m K)'),
    },
    pairs: ['TP', 'TD', 'TS', 'TQ', 'PD', 'PH', 'PS', 'PQ', 'DH', 'DS', 'HS'],
    maxAxisCount: 161, maxLineCount: 1001, maxOutputs: 2,
};

const methane: FluidInfo = {
    name: 'Methane',
    limits: { minTemperature: 90.6941, maxTemperature: 625, maxPressure: 1e9 },
    critical: { T: 190.564, P: 4599200, D: 162.66, H: 415590, S: 2562 },
    ranges: { T: [90.6941, 381.128], P: [45992, 18396800], D: [0.2, 451.5], H: [-71820, 1104733], S: [-710, 7658], Q: [0, 1] },
};

const diagram = (key: string) => diagrams.find((entry) => entry.key === key)!;
const opened = (key: string) => withDiagram(emptyForm(catalog), diagram(key), catalog, methane);

describe('the fluid form model', () => {
    it('opens a diagram on ranges from the fluid, rounded inside its limits', () => {
        const form = opened('pt');
        expect(form.inputs.map(({ quantity, low, high, count, log }) => [quantity, low, high, count, log])).toEqual([
            ['T', '90.695', '381.12', '61', false], ['P', '0.045992', '18.396', '61', true]]);
        expect(form.outputs).toEqual(['D']);
        expect(diagramOf(form)?.key).toBe('pt');
    });

    it('rounds a bound toward the inside of the range, below zero as well', () => {
        expect(boundText(90.6941, true)).toBe('90.695');
        expect(boundText(90.6949, false)).toBe('90.694');
        expect(boundText(-71.82008, true)).toBe('-71.82');
        expect(boundText(0, true)).toBe('0');
    });

    it('sends SI values whatever unit is shown', () => {
        const form = withUnit(opened('isobar'), catalog, 'T', 'degC');
        expect(form.inputs[0].low).toBe('-182.455');
        const asked = requestOf(form, catalog);
        expect(asked.ok && asked.request.inputs[0]).toMatchObject({ quantity: 'T', low: expect.closeTo(90.695, 6), count: 301 });
        expect(asked.ok && asked.request.inputs[1]).toEqual({ quantity: 'P', value: 9.2e6 });
    });

    it('asks for no properties of a single state', () => {
        const asked = requestOf({ ...opened('state'), outputs: ['D'] }, catalog);
        expect(asked.ok && asked.request).toMatchObject({ outputs: [], inputs: [{ quantity: 'T', value: 300 }, { quantity: 'P', value: 9.2e6 }] });
    });

    it('widens the ranges to hold a run\'s coolant, inside the fluid\'s limits', () => {
        const form = fitted({ ...opened('pt'), run: 4 }, catalog, methane, { T: [115, 620], P: [1.8e7, 2e7] });
        expect(form.inputs[0].high).toBe('625');
        expect(form.inputs[1].high).toBe('40');
        expect(form.run).toBe(4);
    });

    it('gives a new quantity its own range and keeps the other input\'s entries', () => {
        const typed = withInput(opened('pt'), 1, { high: '5' }, catalog, methane);
        const changed = withInput(typed, 0, { quantity: 'D' }, catalog, methane);
        expect(changed.inputs[0]).toMatchObject({ quantity: 'D', low: '0.2', high: '451.5' });
        expect(changed.inputs[1].high).toBe('5');
        // Density is an axis now, so it is not drawn over itself
        expect(changed.outputs).toEqual([]);
    });

    it('drops the coolant when a map becomes a line, and gives the line its count of states', () => {
        const line = withInput({ ...opened('pt'), run: 4 }, 1, { ranged: false }, catalog, methane);
        expect(line.run).toBeNull();
        expect(line.inputs[0].count).toBe('301');
    });

    it.each<[string, (form: FluidFormState) => FluidFormState, string]>([
        ['an entry that is not a number', (form) => withInput(form, 0, { low: 'cold' }, catalog, methane), 'Temperature needs a number at each end.'],
        ['a range that runs backward', (form) => withInput(form, 0, { low: '400' }, catalog, methane), 'lower value to a higher one'],
        ['a ratio from below zero', (form) => withInput(form, 1, { low: '-1' }, catalog, methane), 'above zero'],
        ['too many states', (form) => withInput(form, 0, { count: '900' }, catalog, methane), '2 to 161 states'],
        ['nothing to draw', (form) => ({ ...form, outputs: [] }), 'Choose a property'],
        ['a pair that fixes no state', (form) => ({ ...form, inputs: [form.inputs[0], { ...form.inputs[1], quantity: 'H' }] }), 'do not fix one state'],
    ])('says what is wrong with %s', (_name, spoil, problem) => {
        const asked = requestOf(spoil(opened('pt')), catalog);
        expect(asked.ok).toBe(false);
        expect(!asked.ok && asked.problem).toContain(problem);
    });

    it('pairs quantities in either order', () => {
        expect(paired(catalog, 'P', 'T')).toBe(true);
        expect(paired(catalog, 'T', 'H')).toBe(false);
    });
});

const runEntry = (runId: number, cooled: boolean) => ({ runId, runName: `engine${runId}`, title: '', config: { makeCoolingChannels: cooled } }) as unknown as RunEntry;

function Harness({ start, chooseRun }: { start: FluidFormState; chooseRun: FluidsView['chooseRun'] }) {
    const [form, change] = useState(start);
    const asked = requestOf(form, catalog);
    const fluids: FluidsView = {
        catalog, info: methane, form, result: null, solving: false, problem: asked.ok ? '' : asked.problem, error: '', change,
        chooseFluid: vi.fn(), chooseDiagram: (entry) => change(withDiagram(form, entry, catalog, methane)), chooseRun, saveCsv: vi.fn(),
    };
    return <FluidForm fluids={fluids} runs={[runEntry(1, true), runEntry(2, false)]} />;
}

describe('the fluid form', () => {
    it('offers only the quantities that pair with the other input', () => {
        render(<Harness start={opened('pt')} chooseRun={vi.fn()} />);
        const offered = within(screen.getByLabelText('Input 1 quantity')).getAllByRole('option').map((option) => option.textContent);
        expect(offered).toEqual(['Temperature', 'Density', 'Enthalpy', 'Entropy', 'Vapor quality']);
    });

    it('writes the problem under the inputs as an entry stops reading', () => {
        render(<Harness start={opened('pt')} chooseRun={vi.fn()} />);
        fireEvent.change(screen.getByLabelText('Temperature from'), { target: { value: 'x' } });
        expect(screen.getByRole('alert').textContent).toBe('Temperature needs a number at each end.');
    });

    it('stops at the most properties drawn at once', () => {
        render(<Harness start={opened('pt')} chooseRun={vi.fn()} />);
        fireEvent.click(screen.getByLabelText('Specific heat'));
        expect((screen.getByLabelText('Viscosity') as HTMLInputElement).disabled).toBe(true);
        fireEvent.click(screen.getByLabelText('Density'));
        expect((screen.getByLabelText('Viscosity') as HTMLInputElement).disabled).toBe(false);
    });

    it('lists the runs that have cooling channels', () => {
        const chooseRun = vi.fn();
        render(<Harness start={opened('pt')} chooseRun={chooseRun} />);
        const select = screen.getByLabelText('Run to draw the coolant of');
        expect(within(select).getAllByRole('option').map((option) => option.textContent)).toEqual(['None', 'Run 1: engine1']);
        fireEvent.change(select, { target: { value: '1' } });
        expect(chooseRun).toHaveBeenCalledWith(1);
    });
});

describe('drawing as the form changes', () => {
    afterEach(() => vi.restoreAllMocks());

    it('holds changes while a request is out, then sends the latest alone', async () => {
        const answers: ((result: FluidResult) => void)[] = [];
        vi.spyOn(api, 'fluids').mockResolvedValue(catalog);
        vi.spyOn(api, 'fluid').mockResolvedValue(methane);
        const solve = vi.spyOn(api, 'fluidStates').mockImplementation(() => new Promise((resolve) => answers.push(resolve)));
        const onError = vi.fn();
        const { result } = renderHook(() => useFluids(true, 'dark', onError));
        await waitFor(() => expect(solve).toHaveBeenCalledTimes(1));

        for (const high of ['300', '310', '320']) {
            act(() => result.current.change(withInput(result.current.form!, 0, { high }, catalog, methane)));
            await act(() => new Promise((resolve) => setTimeout(resolve, 350)));
        }
        expect(solve).toHaveBeenCalledTimes(1);

        const solved = (fluid: string) => ({ kind: 'map', fluid, figures: [], table: [], notes: [], phase: '', backend: '', validation: null }) as FluidResult;
        await act(async () => answers[0](solved('stale')));
        expect(result.current.result).toBeNull();
        expect(solve).toHaveBeenCalledTimes(2);
        expect(solve.mock.calls[1][0].inputs[0]).toMatchObject({ high: 320e3 });
        await act(async () => answers[1](solved('latest')));
        expect(result.current.result?.fluid).toBe('latest');
        expect(result.current.solving).toBe(false);
    });
});
