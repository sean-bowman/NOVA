# Blends: Stress Factors of Filleted Joints and Rounded Roof Apexes

The factors are cross-checked against published formulas, not validated against a measured joint. NOVA rolls a fillet into every corner where one body of the fused part stands on another (`NOVA.blends`) and sizes it to what it leaves of the corner's stress concentration. Published charts cover a flat bar with a shoulder at 90 degrees. The corners of a printed engine are open 50 to 155 degrees, and a roofed bore has no chart at all, so this directory solves both by finite elements and holds the solution to the cases that are published.

## Contents

- [Summary](#summary)
- [The solution](#the-solution)
- [A wall on a thick body](#a-wall-on-a-thick-body)
- [The crossing angle](#the-crossing-angle)
- [A roofed bore's apex](#a-roofed-bores-apex)
- [Limits](#limits)
- [Files](#files)

## Summary

| What | Held to | Result |
| --- | --- | --- |
| Flat bar with shoulder fillets, D/d = 2, pulled and bent | Pilkey's Table 6-1, fitted to Peterson's charts | -1.0 to +1.7 percent, 8 cases |
| The same at D/d = 3 | The same | -4.4 to +0.1 percent, 8 cases |
| Plain ring under inside pressure | Lame's thick cylinder | Within 0.02 percent, walls of 0.15 and 0.4 of the bore |
| A wall on a thick body, corners of 30 to 150 degrees | No published case | Tabulated for `NOVA.blends.stressFactor` |
| A roofed bore with its apex rounded | No published case | Tabulated for `NOVA.blends.apexFactor` |

## The solution

Six-node triangles in plane strain, linear and elastic, meshed by Gmsh with 14 elements to each radian of a fillet. The stress is the greatest principal one at the nodes of the fillet's face, averaged over the elements that share each node.

Poisson's ratio is 0.33. The bar is held to charts for plane stress, where the in-plane stresses of a body loaded on its edges are the same.

## A wall on a thick body

A wall of thickness t stands on a block with a fillet of radius r on each side, pulled along itself and bent. The wall leans, so one of its corners is open wider than a right angle and the other less, and one solution gives both. The factor is the greatest stress on the fillet over the wall's nominal stress. `stressFactor` takes the larger of the pulled and the bent one:

| r/t | 45 deg | 60 | 75 | 90 | 105 | 120 | 135 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.05 | 3.07 | 3.02 | 2.99 | 3.73 | 4.32 | 4.27 | 3.39 |
| 0.1 | 2.32 | 2.30 | 2.26 | 2.80 | 3.30 | 3.33 | 2.70 |
| 0.2 | 1.80 | 1.80 | 1.76 | 2.12 | 2.57 | 2.64 | 2.18 |
| 0.35 | 1.52 | 1.53 | 1.53 | 1.73 | 2.16 | 2.25 | 1.82 |
| 0.5 | 1.41 | 1.42 | 1.42 | 1.54 | 1.96 | 2.03 | 1.61 |
| 0.75 | 1.31 | 1.32 | 1.34 | 1.39 | 1.79 | 1.84 | 1.38 |
| 1 | 1.26 | 1.27 | 1.28 | 1.34 | 1.74 | 1.73 | 1.21 |

A corner open 105 to 120 degrees is the worst. The load comes down the wall and has to turn farthest there, on a side the fillet does little to support.

## The crossing angle

A blend's face runs into each surface at 5 degrees instead of tangent to it, because the kernels lose a tangent crossing. At a right angle, pulled:

| Crossing | r/t = 0.2 | 0.5 | 1.0 |
| --- | --- | --- | --- |
| 0 deg | 2.11 | 1.52 | 1.26 |
| 3 deg | 2.12 | 1.53 | 1.27 |
| 5 deg | 2.12 | 1.54 | 1.34 |
| 8 deg | 2.21 | 1.70 | 1.45 |
| 15 deg | 2.80 | 2.09 | 1.77 |

The table NOVA reads is solved at 5 degrees.

## A roofed bore's apex

A roof's two flats meet in an inner corner whose stress the crown's sizing leaves out ([roofBending](../roofBending/README.md)). Here the corner is an arc tangent to both flats, and the greatest stress on it is taken over the stress the crown was sized to. A crown that thickens toward the apex, at an overhang limit of 45 degrees:

| Pressure over allowable stress | rho/R = 0.04 | 0.07 | 0.1 | 0.15 | 0.2 | 0.3 | 0.4 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.05 | 5.04 | 3.75 | 3.08 | 2.53 | 2.24 | 1.92 | 1.66 |
| 0.1 | 5.85 | 4.38 | 3.59 | 2.84 | 2.39 | 1.92 | 1.62 |
| 0.2 | 6.98 | 5.25 | 4.33 | 3.44 | 2.90 | 2.23 | 1.82 |

A uniform wall sized to its roof has less at the same radius, 1.1 to 1.3 at rho/R = 0.2.

## Limits

- The wall is straight and its load is even along the corner. Where a line leaves its volute the pressure bends both shells, more at the crotch than at the flank, and nothing makes the factor times the wall's nominal stress a bound there. A solution of the fused part ([partCut](../partCut/README.md)) has the shipped engine's outlet crotch at 0.6 of it, and the outlet volute's forward fillet at 2.0 times it.
- The body under the wall is thick. A volute on a 2 mm shell bends the shell too.
- No thermal strain, no residual stress and no allowance for the surface a printer leaves.

A strain survey of a pressurized volute with its line, or of a printed coupon with the same corner, would close the gap.

## Files

| File | What it does |
| --- | --- |
| [jointFactors.py](jointFactors.py) | The bar, the leaning wall and the crossing angles; writes `results/jointFactors.json` and the table in `src/NOVA/assets/blendFactors.json` |
| [apexFactors.py](apexFactors.py) | The plain ring and the roofed bores; writes `results/apexFactors.json` and its tables in the same asset |
