# References: a structural jacket of a second alloy

Sources for a copper alloy liner under a nickel alloy jacket: how each alloy changes length from room temperature down to liquid hydrogen's, what a joint of the two has been measured to hold, and how strong a nickel alloy is when it is laid onto copper.

## Mechanical and Thermal Properties of Two Cu-Cr-Nb Alloys and NARloy-Z (Ellis and Keller, NASA/CR-2000-210055)

- **URL:** <https://ntrs.nasa.gov/citations/20000064095>
- **Accessed:** 2026-12-28
- **Relevance:** The only measured expansion found for a GRCop alloy below room temperature. It sets `materials.thermalStrain` for GRCop-42.
- **Key findings:**
  - Equation 22, GRCop-84 from 70 to 1273 K: `dL/L [%] = -0.3287 + 2.265e-4 T^1.285`, T in kelvin, fitted to 15 specimens of five powder lots. The fit is zero at 293 K to 6e-5 percent.
  - It gives a mean coefficient of 19.2e-6 1/K from room temperature to 1000 degC, the value NASA/TP-2020-5005040 plots for GRCop-84.
  - From 300 to 900 degC it is within 1.1 percent of the mean coefficient on record for GRCop-42, which has no measurement below room temperature. NOVA takes GRCop-84's fit for GRCop-42.
  - NARloy-Z expands 7.6 percent more than GRCop-84 at 773 K.

## Thermal expansion of ten alloys from 20 to 293 K (Clark, AEC-NASA Tech Brief 69-10707)

- **URL:** <https://ntrs.nasa.gov/citations/19690000623>
- **Accessed:** 2026-12-28
- **Relevance:** Covers Inconel 625, which has no NIST cryogenic curve. The full data are in Cryogenics 8(5), 1968, and were not read.
- **Key findings:**
  - Inconel 625 and Inconel 718 were both measured from 20 to 293 K.
  - The brief states that an alloy's room-temperature coefficient is a good indicator of its total contraction. NOVA takes Inconel 718's NIST curve for Inconel 625, multiplied by the ratio of their room-temperature coefficients, 12.8 / 13.0.

## Contraction from 293 K by alloy

Computed by `materials.thermalStrain` from the two sources above and the NIST cryogenic fits already on record. A liner of GRCop-42 in a jacket of Inconel 718 would be 0.086 percent shorter than the jacket at 20 K and 0.045 percent shorter at 90 K were the two apart.

| Temperature [K] | GRCop-42 (as GRCop-84) [%] | OFHC copper [%] | Inconel 718 [%] | Inconel 625 [%] |
| --- | --- | --- | --- | --- |
| 20 | 0.3245 | 0.3256 | 0.2389 | 0.2352 |
| 77 | 0.2750 | 0.3044 | 0.2237 | 0.2202 |
| 111 | 0.2390 | 0.2706 | 0.2018 | 0.1987 |
| 200 | 0.1301 | 0.1496 | 0.1144 | 0.1127 |

## Bimetallic GRCop chamber development and joint tests (Gradl et al., AIAA Propulsion and Energy 2021)

- **URL:** <https://ntrs.nasa.gov/citations/20210018594>
- **Accessed:** 2026-12-28
- **Relevance:** Tensile tests across the joint of a printed GRCop liner and a deposited jacket. It sets `materials.bondStrength`.
- **Key findings:**
  - Table 1, Inconel 625 laid on printed GRCop-84 by an electron beam on wire: 216.7 MPa yield and 381.5 MPa ultimate as deposited; 200.0 and 327.1 MPa after hot isostatic pressing, with lower 95 percent confidence values of 192.6 and 319.3 MPa. The bars broke at the joint with GRCop-84 left on both halves. The table prints 27.4 ksi beside 327.1 MPa, which is 47.4 ksi.
  - Table 3, NASA HR-1 laid on GRCop-42 by laser with no layer between: 359 to 373 MPa as built, 324 to 345 MPa stress relieved, 283 to 338 MPa solution treated, 331 to 338 MPa aged. With a layer of Cu-30Ni some bars broke at 173 to 255 MPa from cracks already in them.
  - Fig. 6, printed bars of GRCop-42 on Inconel 625, hot isostatically pressed: as strong as GRCop-42 alone or slightly stronger at 21, 204, 427 and 649 degC, and they broke in the copper.
  - Laying the 625 on with an electron beam shortened the liner by up to 10 percent, left stresses near GRCop-84's yield strength and cracked some of the 625 layers.

## Influence of interfacial characteristics on the mechanical properties of Inconel 718 and GRCop-84 (Onuike and Bandyopadhyay, Additive Manufacturing 27 (2019) 576-585)

- **URL:** <https://par.nsf.gov/servlets/purl/10354355>
- **Accessed:** 2026-12-28
- **Relevance:** The one shear test found of a joint between a nickel alloy and a GRCop alloy. The value was read from the authors' later review, linked here; the paper itself was not read.
- **Key findings:**
  - Inconel 718 and GRCop-84 printed together by laser on powder broke in shear at 220 +/- 18 MPa, and at 231 +/- 27 MPa after thermal cycling.
  - NOVA takes the joint's tensile ultimate over the square root of three, 184 MPa, 16 percent under the measured mean.

## Laser powder directed energy deposition of Inconel 625 on GRCop-42 (Rieffer and Wessman, J. Manuf. Mater. Process. 9(2) (2025) 34)

- **URL:** <https://www.mdpi.com/2504-4494/9/2/34>
- **Accessed:** 2026-12-28
- **Relevance:** A second laboratory's tensile tests on the same pair. Used to judge the values above, not in the code. The numbers were read from a summary of the page and not checked against its table.
- **Key findings:**
  - As built the joints yielded at 243 to 274 MPa and broke at 358 to 364 MPa.
  - After 200 h at 816 degC they yielded at 208 to 213 MPa and broke at 339 to 342 MPa.
  - They broke at the interface or in the copper, never in the 625.

## Electron beam freeform fabrication of Inconel 625 on GRCop-84 (Hales, Domack and Taminger, NASA/TP-2020-5005040)

- **URL:** <https://ntrs.nasa.gov/citations/20205005040>
- **Accessed:** 2026-12-28
- **Relevance:** The strength of deposited Inconel 625, GRCop-84's melting range, and a deposit that cracked. It sets `Inconel 625 deposited`.
- **Key findings:**
  - Table 1, Inconel 625 as deposited, ultimate / yield / elongation: electron beam on powder 750 MPa, 410 MPa, 44 percent; laser sintered 744 MPa, 485 MPa, 43 percent; arc on wire 721 MPa, 438 MPa, 49 percent. Cast 625 is 710 MPa, 350 MPa and 48 percent.
  - GRCop-84 starts to melt at 1077 degC and is liquid at 1083 degC, so nothing joined to it can have a nickel alloy's solution treatment or hot isostatic pressing above that.
  - Every ring of 625 laid on GRCop-84 cracked between its first layers, where copper had mixed into it.

## Wire-arc additive manufacturing of Inconel 718 with direct ageing (Song et al., Scientific Reports 13 (2023) 19235)

- **URL:** <https://par.nsf.gov/servlets/purl/10536581>
- **Accessed:** 2026-12-28
- **Relevance:** Deposited 718 with a heat treatment a copper liner can stand. It sets `Inconel 718 deposited`.
- **Key findings:**
  - As fabricated: 427.7 MPa yield, 787.4 MPa ultimate, 36.2 percent elongation.
  - Aged at 700 degC for 16 h with no solution treatment: 1029.0 MPa yield, 1263.1 MPa ultimate, 18.6 percent elongation.

## Deposited Inconel 718 with full heat treatment (Auburn University and NASA, NTRS 20230010244)

- **URL:** <https://ntrs.nasa.gov/citations/20230010244>
- **Accessed:** 2026-12-28
- **Relevance:** Shows what the full treatment would give, which a jacket on copper cannot have.
- **Key findings:**
  - Fig. 5: laser powder deposited 718 yields at about 1095 MPa and breaks at about 1290 MPa, against 1155 and 1385 MPa wrought.
  - The treatment starts with hot isostatic pressing at 1162 degC, above the temperature GRCop-84 melts at.

## Not found

- No measured strength of a joint between a nickel alloy and NARloy-Z, CuCrZr or OFHC copper. The bond has no margin for those liners.
- No tensile test of a joint below room temperature.
- No shear test at any temperature but room.
