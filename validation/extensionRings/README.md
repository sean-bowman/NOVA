# Extension Rings: Bays, Blades and the Side Load Against Tests

The bays and rings are validated against collapse tests; the side load is calibrated on one engine. NOVA puts rings round a radiation-cooled extension (`NOVA.extensionRings`) from three formulas: the collapse of a cone between two rings, the buckling of a ring in its plane, and the side load of an exhaust that separates unevenly, with the way a ringed shell carries it. This directory holds each to what has been measured, and to finite elements where nothing has.

## Contents

- [Summary](#summary)
- [The shell between two rings](#the-shell-between-two-rings)
- [The rings](#the-rings)
- [The side load](#the-side-load)
- [Finite elements](#finite-elements)
- [Limits](#limits)
- [Files](#files)

## Summary

| What | Held to | Result |
| --- | --- | --- |
| A bay's collapse, with its knockdown | 36 cylinders, 1934 | Test over formula 0.99 to 2.00, mean 1.43; one of 36 under 1, by 1 percent |
| The same without the knockdown | The same tests | Mean 1.11, standard deviation 0.11 |
| The lesser of a bay and a ring | 20 framed cylinders, 1935 | Test over formula 1.02 and up |
| The side load at K = 0.4 | J-2S at sea level, mean values | 6.1 to 7.3 kN against 6.9 to 7.1 at 45 to 51 times the ambient; 10.8 against 7.1 at the peak. A calibration |
| A cone's collapse without its knockdown | Finite elements, 6 shells | Elements over formula 1.19 to 1.53 |
| The greatest stress in a ring | Finite elements, 3 extensions, 14 rings | Elements over formula 0.95 to 1.28; the sizing allows 1.3 |
| A ringed extension's collapse | The same | 1.96 to 2.11 times its weakest bay, without the knockdown |

## The shell between two rings

Windenburg and Trilling collapsed 36 steel cylinders 16 inches across under pressure on the side and the ends, with the yield strength and modulus of each on record. Their walls were R/t 73 to 260 and their lengths L/R 0.25 to 4. NOVA joins NASA SP-8019's buckling pressure to the pressure that yields the hoop, 1/p^2 = 1/p_elastic^2 + 1/p_yield^2, and the tests cover both ends of that: the long thin models buckle and the short thick ones yield.

A cylinder is a cone of no angle, and SP-8019 gives both the same formula through the mean radius of curvature. Its knockdown of 0.75 was set as a lower bound to tests of cones.

## The rings

Trilling's 20 cylinders carry a pair of light frames 0.2 in wide and 0.1 to 0.5 in deep. NOVA's ring formula, Levy's with a strip of shell on the blade, gives the frames alone the pressure on half a bay to either side. The three models with the deepest frames are the ones a design would draw, frames at least 1.4 times as strong as the bay, and their bays hold 1.02 to 1.17 times what they are given. The lightest frames went with the shell in the tests at 14 times their own buckling pressure, because the shell between the heads holds them round. NOVA does not count on that.

## The side load

Schmucker's method gives the line's displacement from a coefficient of 0.05 on the wall's pressure over its slope. With the slope in natural logarithms that gives loads 2.3 times under the report's own curves for the J-2S and under the measured ones. Taking the slope in decades recovers both, so NOVA carries 0.05 ln 10 = 0.115. The J-2S's measured loads are mean values, which the report matches with a shape factor of 0.3 to 0.4; a design takes 1, the line displaced over half the way round.

| Chamber over ambient pressure | Measured mean [kN] | NOVA at K = 0.4 [kN] |
| --- | --- | --- |
| 29.5 | 1.5 | 2.6 |
| 35.5 | 2.4 | 3.5 |
| 41.5 | 4.0 | 5.0 |
| 45.5 | 7.0 | 6.1 |
| 48.5 | 7.1 | 7.1 |
| 51 | 6.9 | 7.3 |
| 55 | 4.8 | 9.7 |
| 59 | 3.0 | 6.8 |
| 62.5 | 1.2 | 3.8 |

The contour between the throat and the exit is not in the report and is drawn as a parabola. The wall pressure is read off its Fig. 21, whose slope over the last third of the bell is small and hard to read, and the load there goes with one over it.

## Finite elements

`ringedShell.py` meshes the half section of a shell and its rings in eight-node quadrilaterals and lets the displacements go round as cos n a, so that no thin-shell theory enters. It repeats Donnell's cylinder within 0.3 percent and Levy's free ring within 0.4.

Three extensions are drawn as NOVA rings them, each with its own temperatures and pressures:

| Extension | Rings | Collapse over the weakest bay's | Stress at the rings' edges over NOVA's |
| --- | --- | --- | --- |
| 0.47 m exit radius, 1.5 mm | 5 | 2.11 | 1.03, 1.02, 1.09, 1.24, 1.06 |
| 0.47 m, 2.0 mm | 3 | 1.96 | 0.95, 1.08, 1.10 |
| 1.0 m, 3.0 mm | 6 | 1.98 | 1.03, 0.99, 1.02, 1.08, 1.28, 1.10 |

The collapse is a bay's: 18 to 23 waves round, with the rings standing. The shell and rings going together, 3 waves round, hold 1.5 to 1.7 times that. The stress is worst under the formula at the ring next to the exit, where the shell has only one side to carry the load to. The allowance of 1.3 on the bending covers it, and the numbers above are before it.

## Limits

- The shells of the tests were round to within a wall's thickness. SP-8019's knockdown is for shells about as round.
- The bending is elastic, and the metal's properties are one number at each station, at the shell's temperature.
- No measured peak of a side load was found for an engine free of its stand's motion. The peak's shape and the factor of 2 for its suddenness are bounds.
- Nothing here is at temperature, and creep, fatigue, welds and vibration are not looked at.

## Files

| File | What it does |
| --- | --- |
| `collapseTests.py` | The 56 collapse tests and the J-2S, a few seconds. Writes `results/collapseTests.json` |
| `ringedShell.py` | The finite elements, half a minute. Writes `results/ringedShell.json` |

Both run in NOVA's environment. The sources are in [docs/references_extensionRings_2026-12-23.md](../../docs/references_extensionRings_2026-12-23.md).
