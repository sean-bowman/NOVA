# Interface Flanges: The Appendix 2 Method Against Finite Elements

Cross-checked here; validated against a worked example in the tests. NOVA sizes the flanges a cooled jacket bolts to its injector and to an extension by (`NOVA.boltedJoint`) by the integral flange method of ASME BPVC Section VIII Division 1, Mandatory Appendix 2. `tests/testInterfaceFlange.py` repeats a published calculation by that method. This check asks what the example cannot: whether the hub factors hold for a tapered hub, and how the method stands on two shapes the appendix was not written for, a ring on a jacket's shell and ribs and a ring whose back is a 45 degree cone. The reference is an elastic finite-element solution of the same section.

## Contents

- [Summary](#summary)
- [The worked example](#the-worked-example)
- [What the solution is](#what-the-solution-is)
- [Results](#results)
- [What NOVA does with them](#what-nova-does-with-them)
- [Limits](#limits)
- [Files](#files)

## Summary

The stress NOVA sizes a ring by is 0.95 to 1.11 times the solution's on every hub and shell the appendix describes and on every ribbed wall, and 1.26 and 1.72 times on the two sections drawn with a cone behind the ring. The wall's bending stress holds within 2 percent where the hub is as long as the shell's own bending length, and within 3 percent on a ribbed wall. The ring's turn is the least certain: the solution turns it up to 15 percent farther than the method, so NOVA holds it to 0.3 degrees over an allowance of 1.2.

## The worked example

Pressure Vessel Engineering's "Loads on Flanges" works a 16 inch integral flange of one thickness through Appendix 2 at 100 psi. NOVA's numbers beside it:

| Quantity | Example | NOVA | Difference |
| --- | --- | --- | --- |
| Moment, bolted up [in lbf] | 269196 | 269163 | 0.01 % |
| Hub stress, bolted up [psi] | 28577 | 28573 | 0.01 % |
| Radial stress, bolted up [psi] | 8454 | 8461 | 0.1 % |
| Tangential stress, bolted up [psi] | 6943 | 6916 | 0.4 % |
| Rigidity index, bolted up | 0.452 | 0.4522 | 0.04 % |
| Hub stress, firing [psi] | 5945 | 5945 | 0.0 % |
| Rigidity index, firing | 0.094 | 0.0941 | 0.1 % |

The example prints four figures and rounds its shape factors to three decimals, which is where the tangential stress, a difference of two larger numbers, takes its 0.4 percent.

## What the solution is

Axisymmetric six-node triangles from Gmsh, six Gauss points, a sparse direct solve, written in `flangeSection.py`. The bolts pull on the face at the bolt circle and the seal pushes back at its own, each spread over a narrow band whose edges are corners of the mesh. That is the bolted-up condition, and it turns the ring with W (C - G) / 2 and nothing else. The wall runs eight bending lengths past the ring.

| Reading | How it is taken |
| --- | --- |
| Turn | The slope of a straight line through the ring's axial displacements |
| Wall stress | From the bending moment where the wall leaves the ring and where its hub ends, summed from the nodal forces the elements on one side put on the cut, which balances exactly |
| Radial stress in the ring | A straight line through the stress over the thickness, just outside the hub |
| Hoop stress in the ring | At the inner edge of the face, a free corner where it is the only stress: E u / r |
| Effective stress | The wall's over 1.5, the ring's greater, or the mean of the two, whichever is most, as the appendix's limits combine |

Three sets of cases. *Plain* hubs taper as the appendix describes. On a *ribbed* wall the ribs are a layer with no hoop stiffness and their share of the alloy's stiffness in the plane of the section, closed at the jacket's end by solid metal. The *drawn* sections are those of the shipped engine's injector flange and a methane booster's, cone and all.

## Results

The method over the solution. g1/g0 is the hub's thickness at the ring over the wall's, h/h0 its length over the wall's bending length sqrt(B g0).

| Case | g1/g0 | h/h0 | Turn | Wall stress | Ring, radial | Ring, hoop | Effective |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Worked example, one thickness | 1.00 | 0 | 0.95 | 1.11 | 1.78 | 0.61 | 1.03 |
| Thin shell, one thickness | 1.00 | 0 | 1.15 | 0.98 | 0.88 | 0.93 | 0.98 |
| Thin shell, hub 2, long | 2.00 | 1.00 | 1.09 | 1.02 | 1.06 | 0.71 | 1.02 |
| Thin shell, hub 3, long | 3.00 | 1.00 | 1.04 | 1.02 | 1.11 | 0.56 | 0.95 |
| Thin shell, hub 2, short | 2.00 | 0.40 | 1.17 | 1.11 | 0.96 | 0.83 | 1.11 |
| Thin shell, hub 4, longer | 4.00 | 1.60 | 0.92 | 1.01 | 1.25 | 0.40 | 1.09 |
| Ribbed, shipped extension | 1.00 | 0 | 0.95 | 1.03 | 1.11 | 0.09 | 1.03 |
| Ribbed, wider ribs | 1.00 | 0 | 0.93 | 1.00 | 1.10 | 0.03 | 1.04 |
| Ribbed, 2.8 m engine | 1.00 | 0 | 0.87 | 0.98 | 1.05 | -0.55 | 1.05 |
| Drawn, shipped injector | 3.05 | 0.35 | 1.99 | 2.10 | 1.21 | 1.35 | 1.72 |
| Drawn, methane booster | 1.63 | 0.13 | 1.79 | 2.13 | 0.87 | 1.04 | 1.26 |

Halving the mesh moves the turn, the wall's moments and the hoop stress by 0.3 percent at the most. The radial stress is read through a band of the ring and moves by up to 12 percent.

**Hubs.** The factors for a tapered hub come from Table 2-7.1's equations, and the solution uses none of them. On thin shells with hubs as long as the bending length the wall's stress agrees within 2 percent. A hub of 0.4 of that length is 11 percent less stressed than the method says.

**The ring's hoop stress.** The method's is low where the hub is heavy, down to 0.4 of the solution's. It is small beside the wall's stress in those cases and does not govern; the effective stress is off by 5 percent at worst.

**Ribs.** NOVA puts the shell and its ribs into the appendix as one plain cylinder with the same bending and hoop stiffness. The wall's stress then agrees within 3 percent. The ring's hoop stress there is near zero by the method and small in the solution.

**A thin ring** also bends as a plate between the wall and the bolts, which the appendix's rigid section leaves out. With the plate's slope added (`boltedJoint.plateTurn`) the 2.8 m engine's 10 mm ring turns 0.87 of the solution's turn; without it, 0.49.

**The cone.** The method counts a hub that ends halfway to the bolts. The drawn cone is far more metal, and the solution's wall carries half the stress and turns half as far. NOVA does not claim that back.

## What NOVA does with them

- The effective stress stays within the alloy's allowable, a yield over `voluteFOS` 1.5 unless set. The 5 percent the method can be under is inside that factor.
- The turn is held to 0.3 degrees over `turnAllowance`, 1.2.
- The end load's tension is added to the wall's bending stress. The appendix leaves it out, and these cases carry none.

## Limits

- Elastic and axisymmetric. The load between bolts is even here; NOVA multiplies the moments by the appendix's spacing factor where bolts stand far apart, and no case here tests it.
- Bolted up only. Pressure on the bore and the end load are not solved.
- The bolt holes are not in the model. The appendix leaves them out too.
- The seal, the preload's scatter and the threads in a printed alloy are outside it. A torque-tension test and a proof test of a printed joint would close them.

## Files

| File | What it is |
| --- | --- |
| `flangeSection.py` | The solver and the cases; `python flangeSection.py results/flangeSection.json`, about 80 seconds on four processes, in an environment with numpy, scipy and gmsh |
| `results/flangeSection.json` | Every reading, by the method and by the solution, with its change on the finer mesh |
