# Extension Ring References

Sources for the rings that hold a radiation-cooled nozzle extension round: the buckling of cones, of cylinders and of rings, the separation of an overexpanded exhaust and its side load, and the strength of C103 when hot. Collected 2026-12-23.

Four questions drove the search: what pressure collapses a cone between two rings, with tests to hold the formula to; how stiff a ring has to be; what an exhaust that separates unevenly pushes with, with an engine it was measured on; and which data give C103's modulus and strength against temperature.

These back [src/NOVA/extensionRings.py](../src/NOVA/extensionRings.py), C103's curves in [src/NOVA/materials.py](../src/NOVA/materials.py) and [validation/extensionRings](../validation/extensionRings/README.md).

---

## Buckling of Thin-Walled Truncated Cones, NASA SP-8019, 1968

- **URL:** <https://ntrs.nasa.gov/citations/19690014753>
- **Accessed:** 2026-12-23
- **Relevance:** The collapse of the shell between two rings, and in bending.
- **Key findings:**
  - Equation 7 and 8: 0.92 g E / [(L/R)(R/t)^(5/2)] with g = 0.75, a lower bound to the tests, on the slant length and the mean radius of curvature.
  - Equation 5 and 6: bending with g = 0.41 between 10 and 60 degrees, and an equivalent cylinder under 10.
  - Section 4.3.1.2 advises against the published formulas for a cone that buckles together with its rings until there are more tests.

## Buckling of Thin-Walled Circular Cylinders, NASA SP-8007, 1968

- **URL:** <https://ntrs.nasa.gov/citations/19690013955>
- **Accessed:** 2026-12-23
- **Relevance:** The knockdown in bending of the cylinder SP-8019 falls back on: 1 - 0.731 (1 - exp(-sqrt(R/t)/16)).

## Collapse by Instability of Thin Cylindrical Shells Under External Pressure, D. F. Windenburg and C. Trilling, Trans. ASME APM-56-20, 1934

- **URL:** <https://dome.mit.edu/handle/1721.3/48059> (U.S. Experimental Model Basin Report 385)
- **Accessed:** 2026-12-23
- **Relevance:** The tests the bay formula is validated against.
- **Key findings:**
  - Table 3: 36 steel cylinders 16 in across, each with its wall, length, yield strength, modulus, collapse pressure and number of lobes.
  - The short thick models yield and the long thin ones buckle, so the table covers both ends of the formula.

## The Influence of Stiffening Rings on the Strength of Thin Cylindrical Shells Under External Pressure, C. Trilling, U.S. Experimental Model Basin Report 396, 1935

- **URL:** <https://dome.mit.edu/handle/1721.3/48033>
- **Accessed:** 2026-12-23
- **Relevance:** Levy's formula for a ring's strength under the pressure on its spacing, and 20 models with light frames that test it.
- **Key findings:**
  - Equation 4: q = 24 E I / D^3 round the ring.
  - Frames at least three walls deep held the shell; the lightest, two walls deep, went with it at about 0.7 of its strength.
  - Every published frame formula was conservative against the tests.

## Flow Processes in Overexpanded Chemical Rocket Nozzles, Part 2: Side Loads Due to Asymmetric Separation, R. H. Schmucker, NASA TM-77395, 1984 (translation of TUM-LRT-TB-19, 1973)

- **URL:** <https://ntrs.nasa.gov/api/citations/19840011403/downloads/19840011403.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** The separation pressure, the side load, and the J-2S's measured loads.
- **Key findings:**
  - Equation 13: p_i / p_a = (1.88 M - 1)^-0.64. Equation 20 and 21: the line's displacement and the force.
  - The coefficient is printed as 0.05 within 20 percent, from the J-2D's wall pressures. The report's curves for the J-2S follow from it with the slope of the wall pressure in decades.
  - The greatest load comes 10 to 20 percent under the pressure that fills the nozzle and falls almost in a line to nothing there.
  - Only the J-2S's loads were free of the engine's own motion, which the report says can put the others out by more than 500 percent.

## Liquid Rocket Engine Nozzles, NASA SP-8120, 1976

- **URL:** <https://ntrs.nasa.gov/citations/19770009165>
- **Accessed:** 2026-12-23
- **Relevance:** Practice with bands on nozzle extensions.
- **Key findings:**
  - The F-1's extension bands were made stronger than they had to be because the side loads could not be calculated well.
  - Section 3.2.1.1.1: bands are shaped and sized for the start transient, overexpansion and gimbaling.

## Niobium C-103 Alloy for Space Exploration, Materion data sheet

- **URL:** the maker's site, <https://materion.com>
- **Accessed:** 2026-12-23
- **Relevance:** C103's modulus, expansion and minimum strengths.
- **Key findings:**
  - Yield 276 MPa at room temperature and 124 MPa at 1093 degC, ultimate 386 and 172, recrystallized sheet.
  - Modulus 90 GPa at room temperature and 64 GPa at 1200 degC.

## Niobium C-103 Alloy, Golden Sunbird Metals, 2026

- **URL:** <https://gsalloy.com/niobium-c-103-alloy-composition-properties-applications-in-high-temperature-aerospace/>
- **Accessed:** 2026-12-23
- **Relevance:** Minimum strengths at five temperatures the data sheet does not give.
- **Key findings:**
  - Yield 172, 159, 145 and 131 MPa at 538, 649, 760 and 871 degC, and 55 MPa at 1371. The table names no source; it repeats Materion's minimums at both temperatures they share.

## ATI C-103 on MatWeb

- **URL:** <https://www.matweb.com/search/datasheet.aspx?MatGUID=ed50a3a07706450590669cedc7784150>
- **Accessed:** 2026-12-23
- **Relevance:** A second value at 1370 degC: 72 MPa yield and 90 ultimate, over the 55 and 76 that NOVA carries.

## Looked for and not found

- A peak side load measured on an engine whose stand did not move.
- A collapse test of a ring-stiffened cone, or of any shell of C103 at temperature.
- DNV-RP-C202's limit on a ring's height over its width, whose text was not reachable. NOVA uses the buckling of a plate held along one side.
