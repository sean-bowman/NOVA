# Finite-Element Section References

Sources for the finite-element check of a cooled jacket: published solutions the solver can be held to, with the geometry, metals, films and times given in full. Collected 2026-12-23.

One question drove the search: which published analysis of a thrust chamber's wall is specified well enough to repeat.

These back [validation/pitchSection](../validation/pitchSection/README.md). The cylinders' tests and the method `wallLife` runs are in [references_wallLife_2026-12-22.md](references_wallLife_2026-12-22.md).

---

## NASA CR-159522, Structural Analysis of Cylindrical Thrust Chambers, Volume I

- **URL:** <https://ntrs.nasa.gov/api/citations/19790010902/downloads/19790010902.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** Lockheed's finite-element analysis (BOPACE, March 1979) of the cylinders Quentmeyer cycled to failure. The benchmark `cylinders.py` repeats.
- **Key findings:**
  - Section: inner radius 33.02 mm, wall 0.889 mm, 72 channels 1.69 by 1.27 mm, copper closeout 4.953 mm. The half pitch is held between two radial planes and strains along the axis with the closeout's mean.
  - Films at the hot condition: gas 20,200 W/m^2/K at 3364 K, coolant 48,300 W/m^2/K at 50 K. Pressures: 2.78 MPa in the chamber and 6.55 MPa in the channels hot, 96.5 kPa and 5.10 MPa cold.
  - One cycle: 0.05 s up, 1.5 s hot, 0.3 s down, 1.65 s cold.
  - Figure 12, end of the hot phase for OFHC copper: 805 K on the hot face over the channel, 785 K over the rib, 698 K on the coolant's side, 462 K at the back.
  - Strain ranges over the channel: 1.6 percent for OFHC copper and half-hard Amzirc, 1.8 percent for NARloy-Z.
  - The OFHC wall thins from 0.8855 to 0.8649 mm over 10 cycles and the Amzirc wall from 0.8854 to 0.8839 mm.

## NASA CR-165241, Structural Analysis of Cylindrical Thrust Chambers, Volume II

- **URL:** <https://ntrs.nasa.gov/api/citations/19810018657/downloads/19810018657.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** The same analysis carried on (March 1981). It supplies the metals' curves.
- **Key findings:**
  - Yield, hardening slope and modulus of OFHC copper, half-hard Amzirc, NARloy-Z and the electroformed closeout from 28 to 811 K, and their expansion from 33 to 811 K.
  - Amzirc and NARloy-Z conduct 0.93 and 0.80 of OFHC copper's.

## NASA CR-134979, Three-Dimensional Thrust Chamber Life Prediction

- **URL:** <https://ntrs.nasa.gov/citations/19760012141>
- **Accessed:** 2026-12-23
- **Relevance:** Boeing's earlier analysis (Armstrong and Brogren, March 1976) of a chamber's wall by the same code. Read for its cycle and its boundary conditions; no number here is taken from it.
- **Key findings:**
  - Solves a chamber's throat section through its cycle in two and in three dimensions.
