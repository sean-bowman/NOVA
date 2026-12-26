# The Fused Part at a Volute

NOVA checks a volute, its line, its fillets and the channels' mouths one at a time. This folder cuts pieces out of the part as it is fused, round a volute, and solves each whole in Gmsh and CalculiX. **Slices** run from the middle of a channel to the middle of the rib beside it, small enough to mesh the 1 mm walls at the mouth finely, and are taken to collapse. A **wedge** 60 degrees round takes in the outlet's line as well, elastic under pressure, elastic with the jacket's heat, and at collapse.

**Cross-checked, not validated.** The mouths' check (`NOVA.voluteMouths`) gives 0.82 to 1.02 of the load each of 22 slices of three engines collapses at. No printed part taken to burst was found.

![How a mouth comes apart, what the check gives beside the solver, and what raises the margin](../../featureShowcase/voluteMouths.png)

## The mouths at collapse

Every load grows together until no equilibrium is found, in metal that yields at 177.6 MPa and does not harden. The check is given the same one strength, so the two differ only in how the part comes apart. Both columns are times the engine's own pressures.

| Mouth | Held forward by | Degrees from the line | Finite elements | `voluteMouths` | The check's way |
| --- | --- | --- | --- | --- | --- |
| Single-pass example, inlet | its jacket | 30 | 0.67 | 0.67 | Tears |
|  |  | 90 | 0.73 | 0.74 | Tears |
|  |  | 156 | 0.98 | 0.97 | Tears |
| Single-pass example, outlet | a flange | 30 | 0.75 | 0.69 | Tears |
|  |  | 90 | 0.81 | 0.77 | Tears |
|  |  | 150 | 1.06 | 0.90 | Tears |
|  |  | 180 | 1.69 | 1.43 | Tears |
| Methalox example, outlet | a flange | 30 | 0.91 | 0.93 | Parts |
|  |  | 90 | 0.94 | 0.95 | Parts |
|  |  | 150 | 1.12 | 1.02 | Parts |
| Methalox example, outlet | a plain neck | 30 | 0.66 | 0.66 | Tears |
|  |  | 90 | 0.72 | 0.62 | Tears |
|  |  | 150 | 0.87 | 0.72 | Tears |
| Shipped engine, outlet | a flange | 30 | 1.79 | 1.71 | Parts |
|  |  | 90 | 1.88 | 1.76 | Parts |
|  |  | 150 | 2.12 | 1.94 | Parts |
|  |  | 162 | 2.18 | 2.04 | Parts |
| Shipped engine, outlet | a plain neck | 30 | 1.63 | 1.58 | Tears |
|  |  | 90 | 1.59 | 1.57 | Tears |
|  |  | 150 | 1.62 | 1.53 | Tears |
| Single-pass example, inlet, thickened | its jacket | 30 | 1.34 | 1.35 | Tears |
| Single-pass example, outlet, thickened | a plain neck | 30 | 1.31 | 1.31 | Tears |

- **The check errs to the safe side.** Where each scroll is weakest it comes to 0.91 to 1.02 of the solver's load, and it strays farthest, to 0.82, toward a scroll's tail. The slices it runs over the solver on are over by 2 percent at most.
- **Both volutes of the single-pass example and the methalox example's outlet yield below their own pressure.** Their ribs are 1 mm and their climbs run out radially under a plain scroll. The shipped engine's outlet climbs at 45 degrees with a wide skirt behind it.
- **What holds the part matters.** A flange that touches the scroll stops the climb's free half from swinging, so the part can only be pulled straight apart. That raises the methalox outlet from 0.66 to 0.91 times.
- **The thickened mouths hold.** The single pass with 2 mm ribs and 3 mm of wall under each climb carries 1.34 times at the inlet and 1.31 at the outlet, against a factor of 1.10.
- **The mesh.** Elements at the mouth are 1 mm. At 0.7 mm the single pass's inlet comes to 0.66 and at 0.5 mm to 0.65, from 0.67; the methalox outlet at 0.7 mm to 0.90, from 0.91.
- **Past yield.** With the metal hardening by 1100 MPa a unit of strain, the slope from GRCop-42's yield to its ultimate strength at 30 percent elongation, the single pass's ribs strain 29 percent at the inlet's own pressure, as far as the alloy stretches. The shipped engine's outlet strains 4 percent at its own.
- **The scroll holds.** With the shipped engine's jacket and mouth kept elastic, its scroll carries 2.5 times its pressure, the most that was tried, against the 1.50 it is sized to on yield.

## What raises a mouth's margin

The single-pass example's margins on yield, inlet and outlet, with each metal at its own temperature:

| Ribs, mm | Pressure spent, MPa | 1 mm under the climb | 2 mm | 3 mm | 4 mm |
| --- | --- | --- | --- | --- | --- |
| 1 | 0.09 | -0.40 / -0.38 | -0.35 / -0.32 | -0.24 / -0.17 | -0.24 / -0.09 |
| 1.5 | 0.11 | -0.23 / -0.25 | -0.17 / -0.18 | -0.03 / -0.00 | -0.03 / +0.07 |
| 2 | 0.20 | -0.06 / -0.11 | +0.03 / -0.03 | +0.19 / +0.16 | +0.19 / +0.25 |

Thicker ribs narrow the channels, so the jacket spends more pressure. The wall under the climb (`climbWallThickness`) costs the coolant nothing. The aft climb has room for no more than 3 mm: its wall meets the gas wall there.

## The wedge

The shipped engine's outlet from the plane its line leaves in to 60 degrees round.

![The outlet volute cut out of the fused part](../../featureShowcase/voluteCut.png)

The largest principal stress on each fillet, elastic. NOVA's figure is the fillet's factor times the 118.4 MPa the volute and the line are sized to.

| Fillet | Radius, mm | NOVA's, MPa | Pressure, MPa | On a finer mesh | Pressure and heat, MPa |
| --- | --- | --- | --- | --- | --- |
| Line on the volute | 3.2 | 271 | 153 | 158 | 260 |
| Volute's aft side on the climb | 2.5 | 227 | 79 | 81 | 613 |
| Volute's forward side on the climb | 1.5 | 237 | 316 | 343 | 189 |

- **The factor bounds the line's fillet.** It comes to 0.58 of NOVA's figure, and the volute's aft fillet to 0.36.
- **It does not bound the volute's forward fillet.** The pressure bends the neck that fillet stands on, to 1.45 times NOVA's figure, and the finer mesh raised it 8 percent. The 3 mm neck is this folder's own choice, and the shipped engine draws nothing there.
- **Heat governs the aft fillet.** The hot jacket pulls on the cold scroll, to 613 MPa in elastic metal. That is past yield, so it is a strain the fillet takes at each firing, which NOVA does not count.
- **The mouth gives way first, all the way round.** The wedge carries 1.71 times its pressures, and a step to 1.73 found no equilibrium. The strain runs away in the climb under the scroll, from the line's plane to 60 degrees round, to 370 percent at the most, and stays under 11 percent in the rest of the scroll and the line. The slices reach 1.59 to 1.63 there on elements of 1 mm. The wedge's are coarser, which stiffens it.

## The model

- **Shape.** The exact kernel's own union of the jacket, the scroll, the line, a flange where one is drawn, and their fillets, less the passages. Instruments' ports and the mark are left out.
- **Pressure.** The coolant's on every passage, at the volute's own pressure, and the gas's on the chamber's wall. Forward of the chamber's first station, where the injector stands, the wall carries no gas pressure and takes no heat.
- **Supports.** The far rim of what is joined past the scroll is held: the flange where one is drawn, and otherwise a plain neck 3 mm thick on the gas side's line that stands clear of the scroll. An aft inlet with no extension is held by its jacket. The cut across the jacket pulls with the axial load of the ring check, and the line's cut face with the pressure on its bore. The two radial planes are planes of symmetry.
- **Metal.** GRCop-42 at 124 GPa, yielding at 177.6 MPa. The mouth and the scroll stand within a few kelvin of the coolant, where the yield is that at room temperature. The jacket past the volute is kept elastic at collapse; [pitchSection](../pitchSection/README.md) has the jacket's own.

The solver is the one [pitchSection](../pitchSection/README.md) holds to a ring's exact limit, on second-order tetrahedra.

## Limits

- The two symmetry planes take the scroll as uniform over the sweep. It tapers.
- The injector is not modeled, and neither is an extension.
- The alloy's stress-strain curve is one straight line past yield. No published curve for printed GRCop-42 was found.
- Displacements are small, so the stiffening of a wall that bulges is left out.
- The shipped engine's inlet manifold, which its ports open into, is checked and not solved.

## Running it

`cut.py` and `mouths.py` run in NOVA's environment, the first on a pickled run whose blends are on and whose lines are drawn. `solve.py` runs where `gmsh`, `scipy` and CalculiX's `ccx` are:

    python cut.py <run>.pkl <slices>/tp30 slice turned=30
    python solve.py <slices>/tp30 6 3 limit mouth=1.0
    python mouths.py <runs> <slices>
    python cut.py <run>.pkl <wedge>
    python solve.py <wedge> 6 5
    python solve.py <wedge> 6 5 elastic finer=0.4

A slice takes 2 to 5 minutes. The wedge takes 5 elastic, 11 on the finer mesh and two hours to collapse. `results/` holds the comparison (`mouths.json`), each fillet's stress on both meshes (`wedge.json`, `wedgeFine.json`), the two solutions with hardening and the scroll's own limit, and what the figures draw.
