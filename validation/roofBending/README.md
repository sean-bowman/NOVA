# Roofed Volute Section: NOVA's Sizing Against a Plane-Strain Solution

Cross-checked, not validated. The thin-ring frame analysis NOVA sizes a roofed volute's uniform wall with (`NOVA.structuralMargins.roofFrame`) is compared with a two-dimensional elastic finite-element solution of the same section. A wall that thickens toward the roof's apex is sized on such a solution (`NOVA.roofCrown`), and both walls are taken to plastic collapse. No test of a pressurized roofed section was found.

## Contents

- [Summary](#summary)
- [Why a roof needs its own check](#why-a-roof-needs-its-own-check)
- [What the model solves](#what-the-model-solves)
- [Results](#results)
- [A tapered crown](#a-tapered-crown)
- [A pointed arch](#a-pointed-arch)
- [Limits](#limits)
- [Files](#files)

## Summary

Read at the apex, where NOVA reads it, the frame analysis is 18 to 44 percent over the greatest stress the finite-element solution finds across a flat, at walls from a tenth to half the bore's radius. The sizing therefore errs to the safe side by that much. Along a flat, away from where its bending changes sign, the frame follows the solution within 5 percent at a wall a tenth of the radius and by up to 30 percent at half the radius, where thin-ring theory no longer holds. The solver reproduces Lame's thick cylinder within 0.02 percent before any roof is read.

At the hoop wall alone, about a tenth of the radius, a roofed section carries about 190 times its pressure in membrane and bending, against 10 for the plain ring. A uniform wall for the shipped engine comes to half the radius.

A wall that thickens toward the apex holds the same pressure at the same allowable in 48 percent less metal, with 0.19 of the radius round the arc. It collapses at 1.38 to 1.47 times its design pressure, the allowable taken for the yield, against 2.5 to 2.9 times for the uniform wall.

## Why a roof needs its own check

A roof makes a circular bore printable by replacing its crown with two flats at the overhang limit (`NOVA.printPreparation.roofSection`). Pressure inside a non-circular ring bends it toward a circle. A plain ring carries its pressure in membrane alone; the teardrop's flats and apex carry it in bending as well, and bending stress scales with the radius over the wall squared. The hoop relation the scroll is otherwise sized by sees none of this.

A beam model of one flat, clamped at the apex by symmetry and resting on the arc at its tangent point, gives a moment of p L^2 / 8 at most. The finite-element solution finds about 2.6 times that at the apex. The tangent point is no support: the arc beside it turns and moves as the whole section rounds out, and the moment at the apex comes from the ring as a whole. The frame analysis solves the ring as a whole.

## What the model solves

The section in its own plane, in plane strain, which holds while the scroll's radius is large against the section. The bore is the teardrop on a circle of unit radius with flats at 45 degrees, the overhang limit on the shipped engine. The shell is the same teardrop on the circle one wall larger, so the wall is uniform and the flats are parallel. The half on one side of the roof's axis is meshed, with that axis a plane of symmetry, and a unit pressure acts on the bore.

| Item | Setting |
| --- | --- |
| Elements | Six-node isoparametric triangles, three-point quadrature, from Gmsh |
| Solver | Written in `roofSection.py`, sparse direct solve |
| Material | Linear elastic, Poisson's ratio 0.33; the stress under pressure does not depend on the modulus |
| Walls | 0.1, 0.2, 0.35 and 0.5 of the bore's radius |
| Meshes | Element sizes of a quarter and an eighth of the wall |
| Reading | Along lines square to the flat through the wall, the stress along the flat split into its mean and its linear part across the wall (membrane and bending, as ASME VIII-2 Annex 5-A linearizes them) |

The bore's apex is a re-entrant corner of the metal, where the elastic stress is singular. The station nearest it stands a fiftieth of the flat back from it, and the linearization integrates through the corner's field there. A net section check leaves the peak at the corner out, as it leaves out every stress concentration.

The frame analysis solves the same teardrop as a closed thin ring on its centerline, half a wall out from the bore, by Castigliano's method (Roark's Formulas for Stress and Strain, chapter 9). Both ends of the half ring lie on the axis of symmetry, where the shear is zero and the section neither turns nor moves across the axis. Those two conditions fix the force and moment at the apex.

## Results

### The solver against Lame

| Wall over radius | Elements | Hoop at the bore | Lame | Mean hoop | Lame |
| --- | --- | --- | --- | --- | --- |
| 0.1 | 1308 | 10.5213 | 10.5238 | 9.9993 | 10.0000 |
| 0.1 | 5144 | 10.5232 | 10.5238 | 9.9999 | 10.0000 |
| 0.3 | 494 | 3.8895 | 3.8986 | 3.3311 | 3.3333 |
| 0.3 | 1856 | 3.8969 | 3.8986 | 3.3332 | 3.3333 |

Stresses are over the pressure. On the finer mesh the hoop stress at the bore is within 0.04 percent of Lame's and the mean within 0.01 percent.

### The roofed section

The greatest membrane and bending stress across a flat, over the pressure, against the frame read at the apex on the wall's thickness:

| Wall over radius | Elements, coarse and fine | Solution, coarse | Solution, fine | Frame at the apex | Frame over the solution |
| --- | --- | --- | --- | --- | --- |
| 0.10 | 1416, 5494 | 184.2 | 192.0 | 227.3 | +18 % |
| 0.20 | 747, 2873 | 49.6 | 48.1 | 64.1 | +33 % |
| 0.35 | 471, 1772 | 18.9 | 17.7 | 24.5 | +38 % |
| 0.50 | 359, 1336 | 9.0 | 9.5 | 13.7 | +44 % |

The two meshes agree within 7 percent. The station nearest the apex carries most of that difference, because the corner's field is resolved more finely on the finer mesh.

Along a flat, each station's distance from the bore's apex over the flat's length, the solution on the finer mesh beside the frame at the same place on the centerline:

| From the apex | 0.10: solution, frame | 0.20: solution, frame | 0.35: solution, frame | 0.50: solution, frame |
| --- | --- | --- | --- | --- |
| 0.02 | 192.0, 187.6 | 48.1, 46.8 | 17.7, 15.1 | 9.5, 7.3 |
| 0.05 | 175.8, 171.5 | 45.7, 42.8 | 15.5, 13.9 | 7.9, 6.7 |
| 0.1 | 149.9, 145.9 | 39.0, 36.5 | 13.5, 11.8 | 7.2, 5.7 |
| 0.25 | 81.5, 77.9 | 21.8, 19.7 | 8.0, 6.4 | 4.4, 3.1 |
| 0.5 | 21.1, 24.1 | 8.4, 10.2 | 4.2, 5.4 | 2.6, 3.7 |
| 0.75 | 67.5, 70.0 | 20.0, 21.5 | 7.9, 9.0 | 4.5, 5.4 |
| 1 | 76.4, 78.5 | 22.2, 23.5 | 8.6, 9.6 | 4.8, 5.6 |

Mid-flat the bending changes sign, so the stress there is small and the two differ most in proportion. At a wall a tenth of the radius every other station agrees within 5 percent. The frame reads low near the apex at thick walls, where the corner's metal is a block rather than a ring; reading it at the apex itself, on the wall's thickness, puts it over the solution at every wall.

### The shipped design point

NOVA sizes a roofed circular wall so that the frame's membrane stress plus two thirds of its bending stress, with the mean radial stress, is the volute's allowable. The 1.5 credit on bending is the rectangular section's shape factor, as ASME BPVC VIII-2 5.2.2.4 allows membrane and bending together against membrane alone. On the shipped engine the coolant's pressure over the allowable would put a uniform wall at half the bore's radius: 8.0 mm on the inlet manifold's throat and 13.6 mm on the outlet volute's. Its walls taper instead.

## A tapered crown

The bending sits at the apex, so a uniform wall sized to the apex is thicker than the rest of the ring needs. The tapered wall keeps the bore and draws the shell as the same shape, on a circle one side wall larger, with its flats steeper than the bore's (`NOVA.roofCrown`). The wall is the side wall round the arc and grows along the flats to the apex.

The apex is about as thick as the bore's radius, where no ring theory holds. `taperedCrown.py` solves the section in plane strain and records two numbers for it: the force and the moment across the roof's axis at the apex. The stress on any other cut through the wall follows from those by statics. `src/NOVA/assets/roofCrown.json` tabulates them over side walls of 0.04 to 1 radius, shell angles from the overhang limit to 75 degrees and limits of 30 to 60 degrees, and NOVA reads it.

**The statics.** On the uniform walls above, the stress on the cuts agrees with the stress read off the solution within 1 percent from a twentieth of the flat outward, at walls to 0.35 of the radius, and within 3 percent at 0.5. At the station nearest the corner the two differ by up to 8 percent.

**The table between its points.** Seven sections off the table's points, solved afresh on meshes half as coarse, give the apex's force within 0.02 percent and its moment within 0.4 percent of what NOVA reads.

**The collapse.** The largest pressure an elastic, perfectly plastic section holds, by von Mises, in plane strain with small displacements. On a thick cylinder the solver finds 0.2102 and 0.4680 times the yield at walls of 0.2 and 0.5 radius, against the exact 2 ln(b/a) / sqrt(3) of 0.2105 and 0.4682. Each section below is sized to its allowable, and its collapse is over the design pressure with that allowable as the yield:

| Overhang limit | Allowable over pressure | Wall | Side wall over radius | Shell angle | Metal over radius squared | Collapse over design |
| --- | --- | --- | --- | --- | --- | --- |
| 45 | 6.0 | Tapered | 0.307 | 65.0 | 3.74 | 1.45 |
| 45 | 6.0 | Uniform | 0.734 | 45 | 6.74 | 2.49 |
| 45 | 10.3 | Tapered | 0.186 | 62.1 | 2.19 | 1.44 |
| 45 | 10.3 | Uniform | 0.499 | 45 | 4.19 | 2.76 |
| 45 | 20.0 | Tapered | 0.095 | 59.0 | 1.17 | 1.38 |
| 45 | 20.0 | Uniform | 0.324 | 45 | 2.53 | 2.88 |
| 35 | 10.3 | Tapered | 0.145 | 53.4 | 1.43 | 1.42 |
| 35 | 10.3 | Uniform | 0.377 | 35 | 2.89 | 2.52 |
| 55 | 10.3 | Tapered | 0.273 | 68.7 | 3.70 | 1.47 |
| 55 | 10.3 | Uniform | 0.660 | 55 | 6.34 | 2.95 |

An allowable of 10.3 times the pressure is about the shipped outlet volute's. The two meshes agree within 4 percent, and the finer gives the lower pressure, which the table lists. The shipped walls are sized to the yield over 1.5 (`voluteFOS`), so their collapse stands about 2.2 times over the coolant's pressure.

![The two walls, and the stress each carries](../../featureShowcase/roofCrown.png)

## A pointed arch

A pointed arch over the bore carries its pressure with more bending than the flat roof, by both methods, at every radius it can take, so NOVA keeps the flat roof (`pointedArch.py`).

Each side of the arch is a circular arc tangent to the bore, of a radius k times the bore's, meeting the other on the roof's axis at an apex whose tangents stand at the overhang limit, so the crown faces the plate no flatter than the limit, as the flat roof's does. The arc meets the bore at an angle a from the build direction with sin a = k sin(limit) / (k - 1). That angle reaches the bore's widest point at k = 1 / (1 - sin(limit)), 3.41 at 45 degrees, and no arch of a smaller radius meets the bore and the limit both. As k grows the arch closes on the flat roof. Every arch encloses the flat roof and stands further from the bore, so the apex, where the bending is greatest, sits on a longer lever.

The frame analysis, sized at an allowable of 10.3 times the pressure, about the shipped outlet volute's:

| Crown | Wall over radius | Apex over radius | Bore's area over radius squared |
| --- | --- | --- | --- |
| Flat roof | 0.499 | 1.414 | 3.356 |
| Arch, k = 50 | 0.505 | 1.429 | 3.370 |
| Arch, k = 20 | 0.515 | 1.454 | 3.395 |
| Arch, k = 8 | 0.544 | 1.534 | 3.480 |
| Arch, k = 4 | 0.636 | 1.828 | 3.868 |
| Arch, k = 3.41 | 0.786 | 2.412 | 4.893 |

The flat roof's wall is the one `NOVA.structuralMargins.roofWallRatio` sizes at that allowable. The finite-element solution, the largest membrane and bending stress across the wall over the pressure, read all round the section from a fiftieth of the crown back from the apex; in every case it is greatest there:

| Wall over radius | Flat roof, coarse and fine | Arch k = 8 | Arch k = 4 |
| --- | --- | --- | --- |
| 0.3 | 25.0, 22.5 | 30.1, 26.1 | 38.2, 37.2 |
| 0.5 | 8.9, 9.5 | 11.4, 11.1 | 15.9, 14.0 |

On the finer mesh the arch carries 16 percent more than the flat roof at k = 8 and 47 to 65 percent more at k = 4. The meshes move each case by up to 13 percent and leave the order as it is.

## Limits

- **Plane strain.** The scroll's own curvature, the taper of its sections and the jacket and skirt it stands on are left out. The first two change the section by a few percent over its own size; the jacket and skirt stiffen it.
- **No fatigue at the apex.** The bore's apex is a sharp inner corner. A net section check and a collapse pressure both leave its stress concentration out, and a scroll cycled many times would crack there first.
- **The frame at one overhang limit.** Every frame comparison is at 45 degrees. A flatter limit lengthens the flats. The tapered wall's table and collapse cover limits from 30 to 60 and 35 to 55 degrees.

## Files

| File | Holds |
| --- | --- |
| `roofSection.py` | The mesh, the solver, the readings and the cases |
| `results/roofSection.json` | Every case's readings |
| `taperedCrown.py` | The tapered wall: the table NOVA reads, the check of it between its points, and the collapse of both walls |
| `results/taperedCrown.json` | The check's and the collapse's numbers |
| `pointedArch.py` | The pointed arch: its geometry, its frame analysis and its finite-element cases on `roofSection.py`'s solver |
| `results/pointedArch.json` | The arch's sized walls and largest stresses |

`python validation/roofBending/roofSection.py validation/roofBending/results/roofSection.json` reruns every case in about three minutes, and `python pointedArch.py results/pointedArch.json`, run from this folder, reruns the arch's in about five. `python taperedCrown.py table ../../src/NOVA/assets/roofCrown.json` rewrites the table in about three, and `python taperedCrown.py check results/taperedCrown.json` reruns the tapered wall's checks in under one. They need the `gmsh` and `scipy` modules, and the last `pint`.
