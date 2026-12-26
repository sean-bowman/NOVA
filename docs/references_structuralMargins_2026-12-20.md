# Structural Margin References

Sources for the factors of safety, the stresses and the strengths behind NOVA's structural margins. Collected 2026-12-20.

Three questions drove the search: which factors of safety a liquid engine's lines are held to, which published relation covers a joint where the line is wider than the scroll it meets, and which alloys have an ultimate strength that can be traced to a source. The checks of a volute's roof, a skirt and the jacket's ring asked for the method for a closed ring of any shape, the credit on bending in a section's wall and the standard's treatment of a thermal load.

These back [src/NOVA/structuralMargins.py](../src/NOVA/structuralMargins.py), its roof check in [validation/roofBending](../validation/roofBending/README.md), the joint in [src/NOVA/feedLines.py](../src/NOVA/feedLines.py) and the ultimate strengths in [src/NOVA/materials.py](../src/NOVA/materials.py).

---

## NASA-STD-5012C Change 1, Strength and Life Assessment Requirements for Liquid-Fueled Space Propulsion System Engines

- **URL:** <https://standards.nasa.gov/standard/NASA/NASA-STD-5012>
- **Accessed:** 2026-12-20
- **Relevance:** The factors of safety and the form of the margin.
- **Key findings:**
  - Table 1, metallic structures: 1.10 on net section yield and 1.40 on net section ultimate under mechanical loads, and 1.50 on net section ultimate for pressure in a test configuration. Proof is 1.20 times the design pressure, corrected for the test's temperature.
  - The margin is the allowable load over the applied load times the factor, less one, at the maximum design condition.
  - A main propellant line is a pressure-loaded component and takes the table's factors for metallic structures. Note 4 holds components of pressurized systems, "generally lines 2 in in diameter or less", to the pressurized system requirements instead, ANSI/AIAA S-080A and SSCMAN 91-710.
  - Section 5.2 asks for material properties that suit the process and the environment, and refers to NASA-STD-6030 for printed metal. NOVA's are typical values.
  - Section 6.4 forbids taking credit for pressure where it relieves another load.
  - Section 8.2, fatigue: 1.15 on the strain of a part that does not rotate before it is read against the life curve, and a calculated low-cycle life of 4 times the service life. NOVA holds the hot wall's life to both.
  - Section 5.1: a load a displacement drives, thermal expansion among them, takes an analysis factor of 1.0 beside the mechanical loads at theirs, and in a linear analysis one that relieves the mechanical loads is left out. Yield and ultimate are checked under mechanical loads only.
  - Table 1 checks the maximum design condition, mechanical and displacement-driven loads together, as a point strain on ultimate: 2.08 on the strain at the limit load (note 8). NOVA checks a skirt's thermal tie this way, against the alloy's elongation.

## AFSPCMAN 91-710 Volume 3, Launch Vehicles, Payloads, and Ground Support Systems Requirements, 1 July 2004

- **URL:** <https://explorers.larc.nasa.gov/2019APSMEX/MO/pdf_files/AFSPCMAN%2091-710.pdf>
- **Accessed:** 2026-12-20
- **Relevance:** The burst factors for a small line.
- **Key findings:**
  - Table 12.3: lines and fittings under 1.5 in take a burst factor of 4.0 and over 1.5 in 2.5, both with a proof factor of 1.5.
  - SSCMAN 91-710 superseded this manual in 2022. Its server refused the request, so the table was not compared with the current one.

## KTA 3201.2 (2017-11), Components of the Reactor Coolant Pressure Boundary of Light Water Reactors, Part 2: Design and Analysis

- **URL:** <https://www.kta-gs.de/fileadmin/regelprogramm/3200/3201_2_engl_2017_11_ber.pdf>
- **Accessed:** 2026-12-20
- **Relevance:** A complete public code for piping under pressure and moments, in English. It gives the bend's stress and the indices a line's loads are checked with.
- **Key findings:**
  - Eq. A 4-9: the mean stress at a bend's inner side, p d / 2s (2r - d/2) / (2r - d - s) + p/2.
  - Eq. 8.4-1: primary stress under pressure and moment, B1 p d_a / 2s + B2 M / Z. B1 and B2 are 0.5 and 1 for a straight pipe; for a bend -0.1 + 0.4 h and 1.3 / h^(2/3) with h = 4 s R / d_m^2 (eqs. 8.4-34, 8.4-35); for a tee 0.5 and 0.5 (d_a / 2s)^(2/3) on the run (eq. 8.4-49), with the wall of the plain pipe the tee is as strong as (eq. A 4-29).
  - Annex A 4.6 and 4.7 size a tee by the same area-pressure balance, with shorter effective lengths and a second check on the metal nearest the opening. Against the published limit pressures below, its two stresses run 0.98 to 1.60 and 1.44 to 2.07 times what the limits imply.
  - It holds the ratio of the two walls at an opening to 2 for bores up to 50 mm, to keep the shape from raising the local stress. A joint NOVA sizes can pass that ratio, because the line alone is thickened.

## The Pressure Area Method for Nozzle Reinforcement in Pressure Vessels, W. Stikvoort, IJMSM 2(4), 2025

- **URL:** <https://ijmsm.org/volume2-issue4/IJMSM-V2I4P101.pdf>
- **Accessed:** 2026-12-20
- **Relevance:** An open statement of the area-pressure method with the effective lengths the European codes use.
- **Key findings:**
  - The length along each wall is a factor times sqrt(d_m s). The factor is 1 for an opening up to 4 such lengths across and falls to 0.75 at 16 (from CODAP).
  - The method is a limit-load balance: it sets aside local stress concentration, bending and openings close to each other.
  - Its worked example, a 273 mm nozzle with a pad in a 1600 mm shell at 150 MPa, allows 2.25 MPa. The paper's finite-element model of it allows 2.83 MPa.
  - Its limits are an opening no wider than 0.8 of a cylinder's bore, and a nozzle wall up to twice the shell's.

## Plastic Limit Loads for Idealized Branch Junctions under Combined Pressure and Bending, Lee, Ryu, Kim and Yoon, 17th European Conference on Fracture, 2008

- **URL:** <https://gruppofrattura.it/ocs/index.php/esis/ECF17/paper/download/6783/3337>
- **Accessed:** 2026-12-20
- **Relevance:** Closed forms fitted to finite-element limit loads of plain tees, the published result NOVA's balance is held against.
- **Key findings:**
  - Eq. 1 gives the limit pressure for radius and wall ratios up to 1 and a run of radius over wall from 5 to 20, for elastic-perfectly plastic metal by von Mises, with closed ends and no reinforcement.
  - Over 30 tees in that range the area-pressure stress with lengths of sqrt((d + s) s) is 1.12 to 1.26 times the one the limit implies. Tresca over von Mises is 1.155 of that.

## Ultimate strengths

- **GRCop-42.** GRCop-42 Development and Hot-fire Testing, Gradl et al., AIAA-2019-4228 (<https://ntrs.nasa.gov/citations/20190030433>, accessed 2026-12-20). Table 3 gives 51.3 ksi ultimate and 29 ksi yield for extruded bar, and 52.0 and 51.5 ksi ultimate with 25.1 and 25.0 ksi yield for two L-PBF machines after HIP. Figures 6 and 7 draw both strengths against temperature for wrought bar without tabulating them. The wrought bar yields 14 percent higher than the printed at room temperature. NOVA's yield and ultimate curves are a manufacturer's table for the printed alloy, whose room-temperature values agree with Table 3 (25.8 ksi yield, 52.3 ksi ultimate). Above 400 degC the table's yield runs over NASA's wrought curve, 51 against 31 MPa at 800 degC; the table's publication was not located, so NOVA takes the wrought curve there, the lower of the two.
- **CuCrZr.** Development of the material property handbook and database of CuCrZr, Zhang, Gaganidze and Gorley, Fusion Engineering and Design 144, 2019 (<https://scientific-publications.ukaea.uk/wp-content/uploads/DEVELOPMENT-OF-THE-MATERIAL-PROPERTY-HANDBOOK-AND-DATABASE-OF-CUCRZR.PDF>, accessed 2026-12-20). Eq. 5: 413.45 - 0.42631 T MPa for solution annealed and aged bar, 20 to 700 degC, standard deviation 25 MPa. Eq. 3 gives its yield, 289 MPa at 20 degC.
- **NARloy-Z.** High-Temperature, Low-Cycle Fatigue of Advanced Copper-Base Alloys for Rocket Nozzles, Part I, Conway, Stentz and Berling, NASA CR-134627, 1974 (<https://ntrs.nasa.gov/citations/19740017910>, accessed 2026-12-20). 315 MPa ultimate and 200 MPa yield at room temperature, 120 and 105 MPa at 593 degC. The curve down to 33 K is NASA CR-134806's ([references_materialProperties_2026-09-08.md](references_materialProperties_2026-09-08.md)).
- **OFHC copper.** Copper Development Association, C10100 (<https://alloys.copper.org/alloy/C10100>, accessed 2026-12-20). 32 ksi typical in the annealed OS050 temper, with a 10 ksi yield. NASA CR-134806 has both against temperature, 7.7 ksi at 0.2 percent offset at room temperature.
- **Inconel 718 and 625.** Special Metals bulletins (<https://www.specialmetals.com/documents/technical-bulletins/inconel/inconel-alloy-718.pdf> and <https://www.specialmetals.com/documents/technical-bulletins/inconel/inconel-alloy-625.pdf>, accessed 2026-12-20). Tables 19 and 21 of the first; 120 to 150 ksi for annealed bar in the second.

## Roark's Formulas for Stress and Strain, 8th edition, W. C. Young, R. G. Budynas and A. M. Sadegh, McGraw-Hill, 2012

- **URL:** none; a book
- **Accessed:** not accessed online; cited for the method named
- **Relevance:** The frame analysis of a roofed volute section.
- **Key findings:**
  - Chapter 9, curved beams: a closed ring of any shape under any self-equilibrated load is solved by Castigliano's theorem, with the redundant force and moment at a section fixed by its rotation and displacement there.
  - Where the ring and its load are symmetric about an axis, the shear on that axis is zero, which leaves two unknowns at one end of the half ring: the force across the axis and the moment. NOVA's `roofFrame` solves for those two.

## Plane Stress and Plane Strain in Bipolar Co-ordinates, G. B. Jeffery, Philosophical Transactions of the Royal Society A 221, 1921, pp. 265-293

- **URL:** <https://doi.org/10.1098/rsta.1921.0009>
- **Accessed:** not accessed online; cited for the result named
- **Relevance:** The exact stress beside a pressurized hole near a free face, which the finite-element solver in `validation/hotWall` is held to.
- **Key findings:**
  - On the face, straight over a hole of radius a whose center is d deep, the stress is 4 a^2 / (d^2 - a^2) times the pressure. NOVA's solution of the same case, which does not use the formula, comes to it within 0.12 percent on its fine mesh.

## ASME Boiler and Pressure Vessel Code, Section VIII Division 2, Part 5: Design by Analysis Requirements

- **URL:** none; sold
- **Accessed:** not accessed online; cited for the provision named
- **Relevance:** The credit on bending NOVA takes in a roofed section's wall.
- **Key findings:**
  - Paragraph 5.2.2.4, elastic stress analysis: primary local membrane plus bending stress is held to S_PL, 1.5 times the allowable that membrane stress alone is held to. The factor is a rectangular section's shape factor, the ratio of its fully plastic moment to its first-yield moment.
  - Annex 5-A linearizes a stress across a wall into its membrane and bending parts, as `validation/roofBending` reads its solution.

## Development of a Simplified Procedure for Thrust Chamber Life Prediction, J. S. Porowski, M. L. Badlani and B. Kasraie, NASA CR-165585, 1981

- **URL:** <https://ntrs.nasa.gov/citations/19820013379>
- **Accessed:** 2026-12-22
- **Relevance:** The method NOVA counts the hot wall's firings by.
- **Key findings:**
  - A channel's hot wall as a beam held at both ribs, yielding each half cycle under a thermal strain while the coolant's pressure bends it. Its equations 1 to 57 give the bulge and thinning a cycle, the thickness it necks at, and the strain at the thinnest section.
  - Thinning stops after 750 n^1.25 cycles, a relation fitted partly to finite-element results.
  - Appendix A works two examples: OFHC copper, 103 cycles by thinning, and NARloy-Z, 88 cycles of thinning and 747 more to crack. Appendix C lists the program and its output.

## Experimental Fatigue Life Investigation of Cylindrical Thrust Chambers, R. J. Quentmeyer, NASA TM X-73665, 1977

- **URL:** <https://ntrs.nasa.gov/citations/19770024295>
- **Accessed:** 2026-12-22
- **Relevance:** The tests the life method is compared with.
- **Key findings:**
  - 22 cylinders of OFHC copper, Amzirc and NARloy-Z: 21 failed after 56 to 944 cycles, and one of OFHC was stopped unbroken at 2044.
  - Every failed wall had thinned and bulged into the chamber before it tore.
  - Figs. 15 to 19 give the hot face's temperature and the greatest range of its difference from the back. NOVA reads each cylinder's off them to about 2 percent. The coolant's pressure is not given.

## Thrust Chamber Life Prediction, Volume I: Mechanical and Physical Properties of High Performance Rocket Nozzle Materials, J. J. Esposito and R. F. Zabora, NASA CR-134806, 1975

- **URL:** <https://ntrs.nasa.gov/citations/19750021165>
- **Accessed:** 2026-12-22
- **Relevance:** Strengths, moduli and fatigue curves of the cylinders' alloys.
- **Key findings:**
  - Yield, ultimate and modulus of half-hard Amzirc, NARloy-Z and annealed OFHC copper from 28 to 811 K, as curves.
  - Fatigue at 0.002/s, Figs. 10, 19 and 27. OFHC copper and NARloy-Z at 810 K: 100 cycles at 2.3 and 5.9 percent, 1000 at 0.8 and 2.0.
  - NARloy-Z yields at 198 MPa at 255 K and 120 MPa at 811 K, and annealed OFHC copper at 54 and 31.

## Low Cycle Fatigue Behavior of GRCop-42 at Cryogenic, Ambient, and Elevated Temperatures, G. Demeneghi, P. Gradl, A. Diaz and K. Hazeli, TMS 2024

- **URL:** <https://ntrs.nasa.gov/citations/20240002513>
- **Accessed:** 2026-12-23
- **Relevance:** The fatigue curve of printed GRCop-42 that the shipped engine's life is read off.
- **Key findings:**
  - L-PBF and HIP, fully reversed strain ranges of 0.7, 1.0 and 2.0 percent at -195, 21, 200, 400, 600 and 800 degC, three specimens each. The averages are read off the figures to about 2 percent.
  - At 2.0 percent the lives are 609 cycles at 21 degC, 235 at 400 and 161 at 800. At 0.7 percent they are 6680, 2460 and 1780.
  - Wrought bar shows no such fall: AIAA-2019-4228, Fig. 2, pools room temperature to 600 degC, about 600 cycles at 2.0 percent and 10000 at 0.7.

## Sources looked for and not obtained

- **The journal version of the GRCop-42 fatigue work** (Fatigue & Fracture of Engineering Materials & Structures, 2025, doi 10.1111/ffe.14526). Its preprint server refused the request, so the conference slides stand in.
- **Cycles to failure of a printed GRCop-42 chamber, or of any chamber with round channels.** None was found.

- **A test of a line printed into a ring scroll, or of any joint whose branch is the wider pipe.** None was found, so the joint is cross-checked and not validated.
- **A test of a pressurized roofed or teardrop section, or of a printed regenerative jacket taken to burst.** None was found, so the roof is cross-checked and the jacket's ring unvalidated.
- **ANSI/AIAA S-080A, EN 13445-3, AD 2000-B9 and CODAP.** All are sold; what is said of them here comes from the open sources above.
- **An ultimate strength for AlSi10Mg that matches the store's yield.** NOVA's yield for it has no primary source, so it gets no ultimate margin.
