# Feed and Drain Line References

Sources for the fittings a volute's line can end in and for what the line costs the coolant. Collected 2026-12-19.

Two questions drove the search: which published tables give each fitting's dimensions in full, since NOVA draws none it has no source for, and what loss coefficient a line has where it meets a ring scroll.

These back [src/NOVA/feedLines.py](../src/NOVA/feedLines.py) and the tables in [src/NOVA/assets/lineFittings.json](../src/NOVA/assets/lineFittings.json).

---

## Grayloc Clamp Connector Catalog, Oceaneering, GB-00001 Rev A, 2026

- **URL:** <https://shsunde.com/content/products/Grayloc/Grayloc_Clamp_Connector_Catalog_2026.pdf>
- **Accessed:** 2026-12-19
- **Relevance:** The maker's own dimensions for butt weld hubs, with the pressure each size is rated for. It is the source of every `grayloc` size.
- **Key findings:**
  - Hub Details, pages 7 and 8, gives pipe outside diameter A, bore B, lip diameter C, length D, neck diameter E, lip thickness F and recess depth R for pipe sizes 1/2 to 6, 76 hubs in all. The shoulder the clamp bears on slopes 25 degrees from the face.
  - Maximum allowable working pressure is tabulated for three combinations of hub, clamp and bolting steel, at two temperatures each. It rests on ASME Section VIII Division 2 Part 5 calculations with ASME B31.3 allowable stresses. NOVA keeps the SA105 hub at 100 F.
  - The seal seat's taper, diameter and depth are not dimensioned. A printed hub's seat has to be cut to the maker's drawing.

## MS33656 Rev J, Fitting End, Standard Dimensions for Flared Tube Connection and Gasket Seal

- **URL:** <https://everyspec.com/MS-Specs/MS3/MS33000-MS33999/MS33656J_13785/>
- **Accessed:** 2026-12-19
- **Relevance:** The military standard for a 37 degree flared-tube end, approved for public release. It is the source of every `flared` size. SAE AS4395 replaced it and is sold, so AS4395 was not read.
- **Key findings:**
  - Table I covers sizes 2 to 48, tubing from 1/8 to 3 in, with the bore, the seat, the nose, the thread and its length. The thread is MIL-S-8879 UNJ, class 3A.
  - The standard gives no pressure rating.
  - The scan blurs the nose length of sizes 28 and 32. From size 12 to 32 the nose is the seat's cone plus 0.133 in, which makes them 0.451 and 0.461 in. The other rows follow that rule to 0.001 in, and tests/testFeedLines.py holds it.

## ASME B16.5 welding neck flanges, classes 900 and 1500

- **URL:** <https://thermometricscorp.com/PDFs/Flange-Dimensions-Weight/class-1500-flanges.pdf> and <https://thermometricscorp.com/PDFs/Flange-Dimensions-Weight/class-900-flanges.pdf>, against <https://www.texasflange.com/products/flange-dims-weights/ansi-b16-5-forged-flanges/class-1500/> and its class 900 page
- **Accessed:** 2026-12-19
- **Relevance:** The dimensions of every `flange` size. The standard itself is sold, so two suppliers' tables of it were read against each other.
- **Key findings:**
  - The two agree to 0.01 in, their rounding, on every dimension of every size NOVA keeps, pipe sizes 1/2 to 6. Below size 3, class 900 takes the class 1500 dimensions.
  - A third table, the Engineering ToolBox's, gives 1 1/8 in holes for the size 3 class 900 flange where these two give 1.00 in.
  - The raised face is 0.25 in high in both classes, and the tabled thickness and length leave it out. Project Materials' table (<https://blog.projectmaterials.com/flanges/flange-dimensions/asme-b16-5-welding-neck-flange-sizes>) gives the size 3 class 900 length both ways, 4.00 in without it and 4.25 in with it.
  - The bore is the purchaser's, so a flange is bored to its line.

## ASME B16.5 pressure ratings, Engineering ToolBox

- **URL:** <https://www.engineeringtoolbox.com/ansi-flanges-pressure-temperature-d_342.html>
- **Accessed:** 2026-12-19
- **Relevance:** The rating that picks a flange's class.
- **Key findings:**
  - A Group 1.2 steel flange is rated for 155 bar in class 900 and 259 bar in class 1500 at 50 C.

## Generalized Fluid System Simulation Program, Version 6.0, NASA/TM-2013-217492

- **URL:** <https://ntrs.nasa.gov/citations/20140003178>
- **Accessed:** 2026-12-19
- **Relevance:** NASA's feed system code, which tabulates Hooper's two-constant loss coefficients. It is the source of the joint's loss.
- **Key findings:**
  - Table 7, page 51: a tee used as an elbow has K1 = 1000 and K-infinity = 1.0 as a stub-in branch, 800 and 0.8 flanged or welded, and 500 and 0.7 screwed.
  - The coefficient is K1 / Re + K-infinity (1 + 1 / D), D in inches, so a small bore loses more heads than a large one.
  - The table does not tell a flow that divides from one that combines.

## Hybrid Physics-Based and Data-Driven Modeling of Vascular Bifurcation Pressure Differences, arXiv:2402.15651

- **URL:** <https://arxiv.org/abs/2402.15651>
- **Accessed:** 2026-12-19
- **Relevance:** An open paper that states, as its eq. 3, the junction model of Mynard and Valen-Sendstad (2015), an independent check on the joint's coefficient.
- **Key findings:**
  - The static pressure drop into a branch is rho u2^2 (1 - (u1 / u2) cos(3/4 (pi - theta))), with theta the angle between the two branches.
  - With theta at 90 degrees and one speed throughout, the total pressure loss is 1.24 velocity heads. Hooper's stub-in tee gives 1.33 at a 76 mm bore and 1.57 at 44 mm.
  - The same paper finds the model under-predicts the pressure drop it compares with, for blood vessels.

## Sources looked for and not obtained

- **Idelchik, Handbook of Hydraulic Resistance, symmetrical tees.** No readable copy of the diagrams was found. ASHRAE's table of Idelchik's coefficients covers a tee with a through run, and a dovetail wye.
- **Crane TP-410 and Miller, Internal Flow Systems.** Both are sold; only statements about them were found.
- **A measurement of a line joining a ring manifold.** None was found, so the joint's loss stays unvalidated.
