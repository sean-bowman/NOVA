# Hot Wall Over a Channel

The coolant's pressure over the gas's bends the hot wall between the ribs. NOVA checks it as a fixed beam whose thickness follows the channel's bore (`ligamentRatio` in [structuralMargins.py](../../src/NOVA/structuralMargins.py)). This folder holds the beam to a plane-strain finite-element solution of one pitch of the jacket.

**Cross-checked, not validated.** The solver reproduces an exact solution, and the beam errs to the safe side of the solver in every case. No test of a printed hot wall taken to failure under pressure was found.

## The solver

Jeffery's exact solution for a pressurized hole near the free face of a half plane (Phil. Trans. R. Soc. A 221, 1921, p. 265) gives the stress on the face over the hole as 4 a^2 / (d^2 - a^2) times the pressure, a the hole's radius and d the depth of its center. The hole stands in a block 40 radii to each side.

| Radius over wall | Exact | Coarse mesh | Fine mesh | Fine mesh's error |
| --- | --- | --- | --- | --- |
| 2 | 3.200 | 3.219 | 3.204 | +0.12 % |
| 8 | 15.059 | 15.071 | 15.049 | -0.07 % |

## The jacket's section

Half a pitch, from the middle of a channel to the middle of a rib, with the hot wall, the channel and the shell. The rib's side moves as one with no outside force on it. Lengths are over the hot wall's thickness and bending stresses over the pressure, each the largest along the span on the fine mesh. The shell is 2 thick, and 4 over the circle 9 wide.

| Channel | Width | Depth | Rib | Beam | Finite element | Beam over finite element |
| --- | --- | --- | --- | --- | --- | --- |
| Circle | 2 | 2 | 1 | 0.74 | 0.60 | 1.24 |
| Circle | 4 | 4 | 1 | 1.89 | 0.73 | 2.60 |
| Circle | 9 | 9 | 1 | 5.89 | 3.52 | 1.68 |
| Circle | 16 | 16 | 1 | 12.19 | 6.50 | 1.88 |
| Rectangle, corners 0.25 | 2 | 4 | 1 | 1.47 | 1.14 | 1.29 |
| Rectangle, corners 0.25 | 4 | 8 | 2 | 6.32 | 5.12 | 1.23 |
| Rectangle, corners 0.25 | 8 | 8 | 2 | 27.56 | 23.99 | 1.15 |
| Rectangle, corners 0.25 | 8 | 8 | 8 | 27.56 | 23.37 | 1.18 |

The meshes move the finite-element bending by 1.6 percent at most.

## Limits

- The section also carries a mean stress along the wall, the coolant's push in the cut channel. That is the ring check's (`jacketMargins`), and the two are not added.
- The solution is elastic, flat and at one temperature. The jacket's curve, the helix of a helical channel and the gradient through the wall are left out.
- Repeated firings are not covered.

## Running it

`python ligament.py results/ligament.json`, run from this folder, reruns every case in under half a minute. It needs the `gmsh` and `scipy` modules.
