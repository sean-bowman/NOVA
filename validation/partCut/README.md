# The Fused Part at a Volute

NOVA checks the volute, its line and its fillets one at a time. This folder cuts a wedge out of the part as it is fused, round the shipped engine's outlet volute, and solves it whole in Gmsh and CalculiX: elastic under pressure, elastic with the jacket's heat, and at collapse. Slices half a channel wide, taken all the way round, carry a mesh fine enough for the 1 mm walls the wedge is too large for.

**Cross-checked, not validated.** The volute holds what NOVA sizes it to, and the line outlasts what gives way. The place that gives way first is one it does not check: the channels' mouth into the scroll, at 1.36 times the pressure on yield. The factor of safety there is 1.10, so the engine holds.

![The outlet volute cut out of the fused part](../../featureShowcase/voluteCut.png)

## The model

- **Shape.** The exact kernel's own union of the jacket, the scroll, the line and their fillets, less the passages, from the plane the line leaves in to 60 degrees round. Instruments' ports, interface flanges and the mark are left out.
- **Pressure.** The coolant's 11.58 MPa on every passage, and the gas's on the chamber's wall. Forward of the chamber's first station, where the injector stands, the wall carries no gas pressure and takes no heat.
- **Supports.** The forward rim is held, as the injector would hold it. The cut across the jacket pulls with the axial load of the ring check, and the line's cut face with the pressure on its bore. The two radial planes are planes of symmetry.
- **Metal.** GRCop-42 at 124 GPa, yielding at 177.6 MPa. The mouth and the scroll stand within a few kelvin of the coolant, at 257 K, where the yield is that at room temperature. The jacket aft of the volute is kept elastic at collapse; [pitchSection](../pitchSection/README.md) has the jacket's own.

The solver is the one [pitchSection](../pitchSection/README.md) holds to a ring's exact limit, on second-order tetrahedra.

## Collapse

Perfectly plastic, every load growing together. The mesh is 1.0 mm at the mouth unless the table says.

| Where | Mesh at the mouth, mm | Times the pressure |
| --- | --- | --- |
| Slice, 30 degrees from the line | 1.0 | 1.41 |
| | 0.6 | 1.41 |
| | 0.4 | 1.41 |
| | the wedge's sizes | 1.46 |
| Slice, 54 degrees | 1.0 | 1.38 |
| Slice, 90 degrees | 1.0 | 1.37 |
| Slice, 150 degrees | 1.0 | 1.36 |
| Slice, 210 degrees | 1.0 | 1.36 |
| Slice, 270 degrees | 1.0 | 1.36 |
| Slice, 330 degrees | 1.0 | 1.42 |
| Slice, 30 degrees, its mouth kept elastic | 1.0 | over 2.5 |
| The wedge, with the line | 2, one element through the wall | 1.54 |

- **The mouth goes first, all the way round.** Where the channels open into the scroll the shell ends, and the ribs' last few millimeters tie the scroll's aft side to the hot wall. They yield from the bore outward, and the neck where the hot wall climbs to the scroll goes with them.
- **The scroll holds.** With the mouth kept elastic it carries 2.5 times its pressure, the most that was tried, against the 1.50 it is sized to on yield.
- **The wedge reads high.** Its mesh is too coarse for the mouth, so its 1.54 is no measure of it. The line and its joint outlast the mouth in it. [lineJoint](../lineJoint/README.md) has the joint's own limit.
- **The ribs' ends strain most.** With the metal hardening by 1100 MPa a unit of strain, the slope from GRCop-42's yield to its ultimate strength at 30 percent elongation, they stretch 6 percent at the engine's own pressure. With no hardening they stretch 9 to 14.

## The fillets

The largest principal stress on each fillet, elastic. NOVA's figure is the fillet's factor times the 118.4 MPa the volute and the line are sized to.

| Fillet | Radius, mm | NOVA's, MPa | Pressure, MPa | On a finer mesh | Pressure and heat, MPa |
| --- | --- | --- | --- | --- | --- |
| Line on the volute | 3.2 | 273 | 158 | 160 | 275 |
| Volute's aft side on the shell | 2.4 | 235 | 84 | 90 | 690 |
| Volute's forward side | 1.6 | 237 | 416 | 466 | 176 |

- **The line's crotch is bounded.** Pressure bends both shells there and nothing said the factor times the wall's stress would hold. It does, by 1.7.
- **The forward fillet is not.** It lies on the neck, on the gas's side, and the scroll's pressure bends the neck, a load the factor does not know of. On a slice the stress settles at 377 MPa as the mesh closes from 1.0 to 0.28 mm (341, 355, 374, 377); beside the line it is higher. NOVA's fatigue rule still gives it 1670 loadings within its factors, as far as the alloy's curve goes.
- **Heat loads the aft fillet.** The jacket is hot and the scroll cold. The stress is elastic and a displacement drives it, so what counts is its strain, 0.56 percent. NOVA counts no thermal strain in a fillet.
- The slice at 270 degrees gives 886 MPa at the forward fillet, on one sliver of an element. The slices beside it give 304 and 339.

## Limits

- The two symmetry planes take the scroll as uniform over the sweep. It tapers.
- The forward rim is held rigidly and the injector is not modeled.
- The alloy's stress-strain curve is one straight line past yield. No published curve for printed GRCop-42 was found.
- Displacements are small, so the stiffening of a wall that bulges is left out.
- The inlet volute's mouth is not solved.

## Running it

`cut.py` runs in NOVA's environment on a pickled run whose blends are on and takes 40 s. `halfPitch.py` and `solve.py` run where `gmsh`, `scipy` and CalculiX's `ccx` are:

    python cut.py <run>.pkl <cut> [turned=60]
    python solve.py <cut> 6 6
    python solve.py <cut> 6 6 elastic finer=0.4
    python halfPitch.py <cut> <slice> 30
    python solve.py <slice> 5 3 mouth=1.0

A slice takes 2 to 4 minutes and the wedge 100. `results/` holds each run's `found.json` under its own name, and what the figure draws.
