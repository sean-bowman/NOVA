# Limit Analysis of a Line's Joint

A finite-element limit analysis of the joint between a feed or drain line and the ring scroll it leaves, run as a cross-check of the closed forms NOVA sizes that joint with and writes its margins from ([src/NOVA/structuralMargins.py](../../src/NOVA/structuralMargins.py)).

## Contents

- [Summary](#summary)
- [Why the joint needs its own check](#why-the-joint-needs-its-own-check)
- [What the model solves](#what-the-model-solves)
- [Running it](#running-it)
- [Results](#results)
- [Validation status](#validation-status)
- [Files](#files)

## Summary

The area-pressure balance holds on NOVA's joints, by about 2 percent where it sizes them. Thickened as NOVA draws them beside scrolls sized by hoop stress alone, the joints of the shipped engine's two lines collapse at 1.53 times their design pressure on yield, where the balance sizes them to 1.50. Left at the line's own wall they collapse at 1.10. Beside a line narrower than its scroll the joint collapses where the scroll alone does, so its stress is the scroll's wall's; NOVA takes the larger of the two. The code index NOVA charges a moment at the joint with is on the safe side by 1.51 to 2.60. The method reproduces the exact limit of a closed cylinder to 0.1 percent and three published tee limits to within 4 percent.

## Why the joint needs its own check

A ring scroll's flow splits at its throat, so the line that holds the scroll's velocity is sqrt(2) times as wide as the throat. It opens a hole in the scroll wider than the scroll, and the published rules for an opening stop short of that: the area-pressure method of the European codes is written for an opening up to 0.8 of the shell's bore, and the tee rules of ASME and KTA for a branch no wider than its run. Seen from the line, though, the joint is a closed pipe with two branches 0.63 to 0.70 of its bore, which is inside those limits. NOVA sizes the line's wall where it joins by the area-pressure balance taken that way, with effective lengths of sqrt((d + s) s) along each wall.

That balance had to be shown to hold on the shape NOVA draws, which has a ball end and a thickened wall no published case has. Two questions were asked of the analysis: does the joint the balance sizes collapse at or above the pressure the balance says it holds, and does the code index NOVA applies to the feed system's moments err to the safe side.

## What the model solves

The joint in its own frame: the scroll's bore along y, the line's along z, and the line's end as NOVA draws it, a ball of the line's own radius cut flat 35 degrees off its axis, stood off the scroll's inner line by 0.06 of the scroll's radius. Its wall is thicker from the ball to sqrt((d + s) s) past the scroll's outside and tapers back over three times the difference. The dimensions are those of the shipped engine's two lines with Grayloc hubs on scrolls whose walls are sized by hoop stress alone, all of it sized to 133 MPa (1.5 on a yield of 199.6 MPa), read from a run of NOVA, and of a line 0.6 of the inlet scroll's bore sized at 4.0 on ultimate. A roofed scroll's wall is several times thicker, and beside it the balance holds at the line's own wall, so these are the joints that ask most of it.

| Item | Setting |
| --- | --- |
| Metal | Elastic, perfectly plastic by von Mises; modulus 600 and Poisson ratio 0.33, stresses over the yield strength |
| Mesh | Gmsh, second-order tetrahedra (CalculiX C3D10), finest at the crotch; 0.58 mm there on the inlet joints, whose thinnest wall is 1.51 mm |
| Solver | CalculiX 2.24 from conda-forge, static, small displacements, with the load raised until Newton's method stops converging |
| Pressure | On every face of both bores, the ends closed by the axial stress a closed pipe carries |
| Moment | At the line's end, as a linear traction over its section, with the pressure held at its design value; the scroll's ends held |
| Symmetry | A quarter under pressure; a half under a moment, along or across the scroll |

The plain tees and the cylinder check the method against what is known. The tees take the published case's run and branch as the scroll and the line, with the line running on both ways and no ball.

What the model leaves out: the ring's own curvature, which within 60 mm turns the scroll away from the line, the taper of the scroll's section away from its throat, the small offset of the line's axis from the scroll's where it leans, and the jacket and skirt beneath the scroll, which stiffen it.

## Running it

```bash
conda create -n nova-fe -c conda-forge calculix gmsh python-gmsh numpy python=3.12
CCX=<path to ccx> LIMITFOLDER=<scratch folder> python validation/lineJoint/limitAnalysis.py validation/lineJoint/cases.json validation/lineJoint/results/limitLoads.json
```

On Windows conda-forge keeps ARPACK in `Library/mingw-w64/bin`, which the script puts on CalculiX's path. Each joint takes 4 to 18 minutes on eight threads. A collapsing solution can stall in its last step, so a solve silent for five minutes is stopped and the loads it converged at are kept.

## Results

The limit load is the last one CalculiX converges at, as a share of the yield strength for a pressure and in yield strength times cubic millimeters for a moment. The pressure on the wet faces, seen along the line, matches the line's open end to 0.6 percent in every joint case, which shows every face of both bores carries it.

### The method against what is known

| Case | Elements | Limit analysis | Reference | Difference |
| --- | --- | --- | --- | --- |
| Closed cylinder, radius 9.5, wall 1 | 6719 | 0.1155 | 0.1156, exact | -0.1 % |
| Tee, r/R 0.6, R/T 10, t/T 0.6 | 7195 | 0.0634 | 0.0631, Lee et al. eq. 1 | +0.5 % |
| Tee, r/R 0.8, R/T 5, t/T 1 | 3431 | 0.1618 | 0.1650 | -1.9 % |
| Tee, r/R 0.4, R/T 10, t/T 1 | 5693 | 0.0959 | 0.0924 | +3.7 % |

The reference is a closed form fitted to another set of finite-element analyses (Kim, Lee and Park, 2008), whose fitting error the paper does not state, so differences of a few percent are as close as the comparison can show.

### NOVA's joints under pressure

The stress a limit implies is the design pressure over the limit, times the yield strength: the stress at which the joint, at its design pressure, would be at collapse. Where it is under the balance's stress the balance errs to the safe side.

| Joint | Elements | Limit | Stress the limit implies | Balance | Collapse over design pressure |
| --- | --- | --- | --- | --- | --- |
| Inlet, the line's own 2.34 mm wall | 21704 | 0.0667 | 181 MPa | 260 MPa | 1.10 |
| Inlet, 4.79 mm at the joint | 30590 | 0.0923 | 131 MPa | 133 MPa | 1.53 |
| The same, coarser mesh | 11768 | 0.0929 | 130 MPa | 133 MPa | 1.54 |
| Outlet, the line's own 3.54 mm wall | 20396 | 0.0641 | 181 MPa | 259 MPa | 1.10 |
| Outlet, 7.54 mm at the joint | 27751 | 0.0888 | 130 MPa | 133 MPa | 1.53 |
| The same, coarser mesh | 11067 | 0.0890 | 130 MPa | 133 MPa | 1.53 |
| An 18.7 mm line, 4.43 mm at the joint | 27899 | 0.1069 | 113 MPa | 90 MPa; the scroll's wall 130 MPa | 1.77 |

- **Thickening is what makes the joint meet its factor.** At the line's own wall each joint is at collapse at 1.10 times its design pressure, under the 1.5 of `voluteFOS` that every other wall of the volute is sized to. At the thickness the balance asks for, 1.53.
- **The balance's margin is thin where it sizes the joint.** On a plain tee it runs 12 to 26 percent over the stress a limit implies; here, 2 percent. A thicker line wall does least once the collapse moves into the thin scroll beside it, whose own limit is 0.1070 on the inlet and 0.1091 on the outlet.
- **A narrow line's joint is the scroll.** The 18.7 mm line's joint collapses at 0.1069, the scroll's own 0.1070, at a pressure the balance alone would have put 25 percent higher. The joint's stress in NOVA is therefore the larger of the balance's and the scroll wall's hoop stress beside it. That makes a line under 1.5 in, held to a burst factor of 4.0, report a negative margin at its joint: its volute is sized to 1.5 on yield, which on GRCop-42 is 3.0 on ultimate.
- **The mesh does not move it.** The coarser meshes, at under half the elements, are within 0.7 percent.

### NOVA's joints under a moment

At the design pressure, a moment at the line's end that bends it along the scroll or across it. The index is KTA 3201.2's for a tee (eq. 8.4-49), the moment at which it brings the joint to yield with no factor.

| Joint | Bending | Limit moment | Index at yield | Limit over index |
| --- | --- | --- | --- | --- |
| Inlet | Along the scroll | 690 N m | 323 N m | 2.14 |
| Inlet | Across the scroll | 488 N m | 323 N m | 1.51 |
| Outlet | Along the scroll | 3121 N m | 1202 N m | 2.60 |
| Outlet | Across the scroll | 2698 N m | 1202 N m | 2.24 |

Across the scroll the two arms carry the moment in torsion, which is the weaker way. The index is used past the diameter range it was written for, a branch wider than its run, and errs to the safe side in all four cases.

## Validation status

**Cross-checked, not validated.** The analysis reproduces the exact limit of a closed cylinder to 0.1 percent and three published finite-element tee limits to within 4 percent, which shows the method is sound. On NOVA's joint it is a second unvalidated model, so where it agrees with the closed forms the two are consistent, not shown right. No test of a printed joint, or of any joint whose branch is the wider pipe, was found to close the gap. A pressurized coupon of the joint taken to burst would close it.

## Files

- [limitAnalysis.py](limitAnalysis.py): the model, the deck and the run.
- [cases.json](cases.json): every case, in millimeters and over the yield strength.
- [results/limitLoads.json](results/limitLoads.json): each case's limit load beside its inputs.

Author: Sean Bowman
