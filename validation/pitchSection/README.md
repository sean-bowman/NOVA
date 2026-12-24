# The Jacket's Pitch in Finite Elements

NOVA checks a jacket with closed forms that take its loads apart: the ring round it, the hot wall's bending over a channel, the ribs in tension, the strain a firing puts in the wall. This folder solves one pitch of the jacket with all of them at once, in Gmsh and CalculiX, at stations along the shipped engine. The solver is first held to a NASA contractor's finite-element analyses of cooled cylinders, then run on the 17 cylinders NASA cycled to failure.

**Cross-checked, not validated.** NOVA's pressure checks err to the safe side at all 30 stations. Three things came out that they missed: the ribs, which govern the bell; the strain at a round channel's thinnest wall, twice the free mismatch; and the wall's temperature, which runs up to 129 K over NOVA's on the same films.

![The shipped engine's jacket in finite elements](../../featureShowcase/jacketSections.png)

## The solver

Half a pitch, from the middle of a channel to the middle of a rib, one layer of 20-node bricks thick. The two radial planes are planes of symmetry and the far face strains along the axis as one plane. Conduction is transient on the gas's and the coolant's films. Yielding is von Mises, with linear kinematic hardening through firings and none at collapse. Every property follows the temperature.

A plain ring that cannot strain along its axis collapses at 2 / sqrt(3) of its yield times ln(outer / inner). The solver gives 42.104 MPa against 42.105.

## Against NASA's finite elements

Armstrong analyzed Quentmeyer's cylinders with BOPACE (NASA CR-159522 and CR-165241): 72 channels 1.69 mm wide under a 0.889 mm wall, liquid hydrogen in the channels, 3.5 s a cycle. The films, pressures, times and metals here are the report's.

| Quantity, OFHC copper | Report | Here | Difference |
| --- | --- | --- | --- |
| Hot face over the channel, end of the hot phase | 805 K | 818 K | +13 K |
| Hot face over the rib | 785 K | 800 K | +15 K |
| Coolant's side of the wall | 698 K | 714 K | +16 K |
| Back of the closeout | 462 K | 472 K | +10 K |
| Hot face's movement at chilldown | -0.1323 mm | -0.1318 mm | 0.3 % |
| Coolant face's movement at chilldown | -0.1358 mm | -0.1354 mm | 0.3 % |
| Wall over the channel after 10 cycles | 0.865 mm | 0.881 mm hardening, 0.820 mm without | between the two |
| Strain range over the channel, OFHC copper | 1.6 % | 2.05 % | +28 % |
| Strain range, half-hard Amzirc | 1.6 % | 1.74 % | +9 % |
| Strain range, NARloy-Z | 1.8 % | 2.08 % | +15 % |

Meshes of 4, 6 and 8 elements through the wall agree on the strain range within 1.1 percent. How fast the wall thins depends on how the metal hardens, which one linear slope does not settle: the report's wall lies between this solver's with hardening and without.

## NASA's cylinders

Each cylinder's two published temperatures, the hot face's peak and the greatest drop to the back, set its two films. Its strain range over the channel, the mean across the wall, reads a life off the same fatigue curve `wallLife` uses.

| Alloy | Cylinder | Measured | Strain range | Life at it | Over measured |
| --- | --- | --- | --- | --- | --- |
| OFHC copper | 42 | 56 | 2.77 % | 65 | 1.17 |
| OFHC copper | 19 | 120 | 2.32 % | 96 | 0.80 |
| OFHC copper | 23 | 150 | 2.62 % | 74 | 0.49 |
| OFHC copper | 24 | 168 | 2.54 % | 79 | 0.47 |
| OFHC copper | 43 | 177 | 2.33 % | 95 | 0.54 |
| OFHC copper | 34 | 210 | 1.96 % | 139 | 0.66 |
| OFHC copper | 35 | 220 | 1.81 % | 164 | 0.75 |
| OFHC copper | 22 | 236 | 2.03 % | 129 | 0.55 |
| OFHC copper | 48 | 2044, unbroken | 1.07 % | 513 | 0.25 |
| NARloy-Z | 8 | 556 | 1.61 % | 1546 | 2.78 |
| NARloy-Z | 9 | 688 | 2.18 % | 832 | 1.21 |
| Half-hard Amzirc | 46 | 106 | 2.48 % | 866 | 8.17 |
| Half-hard Amzirc | 44 | 119 | 2.93 % | 627 | 5.27 |
| Half-hard Amzirc | 45 | 340 | 1.41 % | 3298 | 9.70 |
| Half-hard Amzirc | 40 | 381 | 1.84 % | 1727 | 4.53 |
| Half-hard Amzirc | 39 | 505 | 1.25 % | 4476 | 8.86 |
| Half-hard Amzirc | 27 | 944 | 1.12 % | 5807 | 6.15 |

- **OFHC copper that broke lands at 0.47 to 1.17 of its measured life.** The closed form gives 0.20 to 0.60 on the same cylinders.
- **The other alloys come out over it**, half-hard Amzirc by 4.5 to 9.7 times. A better strain read on a fatigue curve is not a life to design by. The cylinders thinned and tore, and the closed form counts that where this reading does not.
- **Cylinders 34 and 48 were not matched.** The films that come nearest miss the two temperatures by 15 and 26 K, with the coolant's at the edge of its search, 7.4 times the report's.

## The shipped engine

`engineCases.py` reads each section off a run: its shape, films, pressures and what the closed forms say. The hot wall is GRCop-42, 1 mm thick, and the coolant is at its inlet pressure, as in the checks. "Collapse" is how many times its pressures the section carries on yield, with no factor of safety.

| Station, mm | Pass | Channel, mm | Hot face, K | NOVA's, K | Collapse | Ring | Hot wall | Ribs | Strain, mean | Strain, largest | NOVA's |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| -313 | up | 9.0 | 578 | 523 | 1.32 | 1.12 | 7.73 | 1.52 | 1.63 % | 2.84 % | 3.75 % |
| -134 | up | 9.0 | 912 | 792 | 1.30 | 1.12 | 5.69 | 1.24 | 3.58 % | 6.69 % | 5.79 % |
| -3 | up | 4.8 | 905 | 795 | 2.34 | 1.46 | 6.52 | 2.66 | 2.46 % | 4.37 % | 5.81 % |
| 67 | up | 8.5 | 706 | 614 | 2.30 | 2.68 | 3.51 | 1.65 | 2.39 % | 4.64 % | 4.44 % |
| 136 | up | 5.7 | 312 | 278 | 3.02 | 4.42 | 6.83 | 2.64 | 0.24 % | 0.33 % | 1.89 % |
| 154 | down | 6.2 | 241 | 205 | 2.80 | 4.40 | 6.32 | 2.43 | 0.18 % | 0.22 % | 1.33 % |
| 357 | up | 10.7 | 274 | 246 | 1.68 | 3.31 | 3.05 | 1.41 | 0.23 % | 0.40 % | 1.64 % |
| 587 | up | 14.0 | 257 | 233 | 1.28 | 2.71 | 2.15 | 1.07 | 0.22 % | 0.40 % | 1.54 % |
| 803 | up | 16.2 | 245 | 223 | 1.11 | 2.42 | 1.80 | 0.92 | 0.21 % | 0.37 % | 1.47 % |

- **Collapse.** The section carries 1.12 to 1.60 times what the least of the three checks gives it. The bell goes with its ribs, at 1.15 to 1.20 times their check's pressure; without that check NOVA would have put the exit at 1.80 where it collapses at 1.11. The chamber's barrel goes with its ring.
- **Strain.** At one wall temperature the mean across the wall is at most 1.07 of the free mismatch, which is what the closed form has it carry. The strain gathers at the bore's face over the channel's middle, where the wall is thinnest, to at most 2.0 of the mismatch. `structuralMargins.strainGathers` is that figure. It is read off these sections, so it is calibrated and not validated. NOVA's strain in the table carries it and still falls 13 percent short at the barrel, because NOVA's wall is 120 K cooler there.
- **Temperature.** From 233 mm forward of the throat to the throat the hot face over a channel runs 109 to 129 K over NOVA's, and the bell's 21 to 36 K. NOVA's heat enters a round channel through the half of its perimeter that faces the wall, taken at one temperature. A 1 mm wall over a 9 mm channel cannot carry heat round to all of that half. The flux agrees within 5 percent. A second solution written apart from CalculiX, on linear triangles, puts the barrel at 912.3 K against 912.1.
- **Life.** At the barrel the fatigue curve gives 44 firings at the mean strain and 6 at the largest, against `wallLife`'s 8.
- **Thinning.** The barrel's wall loses 10.6 um in its first firing and none after. With a tenth of the hardening it loses 6 um in the third.

## Limits

- The hardening is NARloy-Z's: none of GRCop-42's was found. Twice as much takes the barrel's largest strain from 6.7 to 5.6 percent, and a tenth as much raises it to 7.5.
- The films rise and fall with NASA's cylinder times. NOVA solves no transient.
- One film stands on the whole of a channel's wall. A real one is weaker where the wall is cool and the coolant is stratified.
- The two passes are solved apart, each with neighbors like itself.
- Creep, the printed surface and the metal's change with heat are not counted.
- The section is square to the axis. The bell's lean is left out.

## Running it

`cylinders.py` takes about 11 minutes on five workers and `jacket.py` about 25, in an environment with `gmsh`, `scipy` and CalculiX's `ccx`. `engineCases.py <run>.pkl` runs in NOVA's own environment on a pickled run. The sources are in [docs/references_finiteElementSections_2026-12-23.md](../../docs/references_finiteElementSections_2026-12-23.md).
