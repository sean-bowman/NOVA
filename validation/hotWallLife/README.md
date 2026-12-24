# Hot Wall Life Under Repeated Firings

NOVA counts the firings a hot wall lasts by Porowski, Badlani and Kasraie's ligament method ([wallLife.py](../../src/NOVA/wallLife.py)): the wall over a channel yields each time it heats and each time it cools, bulges a little further under the coolant's pressure, thins, and tears or cracks. This folder holds it to the method's own worked examples and to the copper cylinders NASA cycled to failure.

**Compared, and outside any acceptance criterion.** The life is a bound to design by and not a prediction. With the standard's factors the life is under the measured one for every cylinder, by 3.8 times or more. Without them it runs from 0.04 to 1.4 times the measured cycles.

## The method's worked examples

NASA CR-165585 (1981), Appendix A, and the table its program prints.

| Quantity | Report | NOVA | Error |
| --- | --- | --- | --- |
| OFHC copper, plastic strain a cycle | 0.751 % | 0.751 % | +0.01 % |
| OFHC copper, bulge a cycle | 0.000294 in | 0.000297 in | +0.9 % |
| OFHC copper, cycles to tear | 103 | 102.5 | -0.5 % |
| NARloy-Z, plastic strain a cycle | 0.4445 % | 0.4445 % | 0.00 % |
| NARloy-Z, bulge a cycle | 0.00015 in | 0.000151 in | +0.4 % |
| NARloy-Z, cycles of thinning | 88 | 87.5 | -0.6 % |
| NARloy-Z, strain at the last shape | 2.242 % | 2.244 % | +0.1 % |
| NARloy-Z, cycles at that strain | 747 | 745.9 | -0.1 % |
| Program, life at cycles 1, 62 and 194 | 1751.3, 986.1, 212.7 | 1751.3, 986.1, 212.8 | 0.03 % at most |

The bulge is a little larger because the report drops a factor near one from its flow rule in the examples and NOVA keeps it. The report's life for NARloy-Z is 835, the 747 added to the 88. NOVA charges the fatigue of the first 88 as well and gives 776.

This shows the method is written down right. It does not show the method is right.

## NASA's cylinders

NASA TM X-73665 (Quentmeyer, 1977): 72 channels 1.69 mm wide under a 0.889 mm wall, in a chamber at 4.14 MPa with liquid hydrogen in the channels, 3.5 s a cycle. Every wall that failed had thinned and bulged first. The hot face's temperature and the range of the drop from it to the cylinder's back are the report's own thermal analysis, read off its figures to about 2 percent. Strengths, moduli and fatigue curves are read off NASA CR-134806 (1975). Nothing is fitted.

![Predicted against measured cycles to failure](results/cylinders.png)

"Range" is the ligament's mean temperature over the jacket's through a cycle: the cylinder's own, and the one NOVA takes on an engine, with the jacket at the coolant's inlet temperature throughout. "Design" is the life with 1.15 on the strain and 4 on the cycles (NASA-STD-5012C, 8.2), over the measured life.

| Alloy | Cylinder | Hot face, K | Own range, K | NOVA's range, K | Measured | On its own range | As NOVA runs it | Over measured | Design over measured |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OFHC copper | 42 | 1000 | 758 | 916 | 56 | 46, thinning | 34, fatigue | 0.60 | 0.12 |
| OFHC copper | 19 | 889 | 683 | 805 | 120 | 50, thinning | 42, fatigue | 0.35 | 0.07 |
| OFHC copper | 23 | 1021 | 837 | 937 | 150 | 40, fatigue | 32, fatigue | 0.22 | 0.04 |
| OFHC copper | 24 | 959 | 755 | 875 | 168 | 46, thinning | 37, fatigue | 0.22 | 0.04 |
| OFHC copper | 43 | 889 | 680 | 805 | 177 | 50, thinning | 42, fatigue | 0.24 | 0.05 |
| OFHC copper | 34 | 807 | 668 | 723 | 210 | 52, thinning | 48, thinning | 0.23 | 0.05 |
| OFHC copper | 35 | 727 | 488 | 643 | 220 | 71, thinning | 55, thinning | 0.25 | 0.06 |
| OFHC copper | 22 | 817 | 629 | 733 | 236 | 55, thinning | 48, thinning | 0.20 | 0.04 |
| OFHC copper | 48 | 507 | 406 | 423 | 2044, unbroken | 89, thinning | 85, thinning | 0.04 | 0.01 |
| NARloy-Z | 8 | 736 | 548 | 652 | 556 | 50, thinning | 40, thinning | 0.07 | 0.02 |
| NARloy-Z | 9 | 893 | 677 | 809 | 688 | 37, thinning | 30, thinning | 0.04 | 0.01 |
| Half-hard Amzirc | 46 | 1013 | 775 | 929 | 106 | 14, thinning | 10, thinning | 0.10 | 0.02 |
| Half-hard Amzirc | 44 | 1134 | 887 | 1050 | 119 | 11, thinning | 9, thinning | 0.07 | 0.02 |
| Half-hard Amzirc | 45 | 751 | 595 | 667 | 340 | 672, fatigue | 465, fatigue | 1.37 | 0.26 |
| Half-hard Amzirc | 40 | 825 | 558 | 741 | 381 | 814, fatigue | 15, thinning | 0.04 | 0.01 |
| Half-hard Amzirc | 39 | 700 | 543 | 616 | 505 | 899, fatigue | 606, fatigue | 1.20 | 0.23 |
| Half-hard Amzirc | 27 | 657 | 507 | 573 | 944 | 1141, fatigue | 765, fatigue | 0.81 | 0.16 |

- **Thinning is on the safe side.** Walls NOVA says thin and tear lasted 4 to 26 times longer.
- **Fatigue alone is not.** On its own temperature range, half-hard Amzirc comes out 1.2 to 2.1 times over. The report saw those walls thin, and the method stops their thinning too early.
- **The range NOVA takes is a bound.** It is 1.04 to 1.33 times the cylinders' own.

## Why it spreads

Thinning stops after 750 n^1.25 cycles, with n the metal's hardening exponent. That is the source's own fit, partly to finite-element results. A wall that necks just before then fails at tens of cycles, and one that necks just after lasts hundreds. NARloy-Z shows it: the source's example necks at 89 cycles against 87.5 of thinning, so it goes on to 776, close to the 556 and 688 measured. At the cylinders' own temperatures the same alloy necks at 50 and 37.

## Limits

- The coolant's pressure and the drop through the wall are the worked example's, 547 psi and 200 degF. The cylinders' report gives neither.
- Four cylinders carried no thermocouples and are left out: 1, 10, 33 and 41. So is 56, whose aged Amzirc has no strengths on record.
- The cylinders' channels are rectangular. NOVA reads a round one as the flat ligament that bends to the same stress, and no cycled chamber with round channels was found to hold that to.
- No cycled chamber of printed GRCop-42 with its failures reported was found. Its fatigue curve is the printed alloy's own.

## Running it

`python cylinders.py results/cylinders.json results/cylinders.png`, run from this folder, takes a few seconds.
