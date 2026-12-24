# Blend References

Sources for the fillets between the bodies of a fused part: the stress concentration of a shoulder fillet and what has been published for corners that are not square. Collected 2026-12-23.

Two questions drove the search: which published stress concentration a finite-element solution of a filleted joint can be held to, and whether one covers a corner open wider or narrower than a right angle.

These back [src/NOVA/blends.py](../src/NOVA/blends.py) and [validation/blends](../validation/blends/README.md).

---

## Shoulder Fillets in a Flat Bar, AmesWeb

- **URL:** <https://amesweb.info/stress-concentration-factor-calculator/shoulder-fillets-in-flat-bar.aspx>
- **Accessed:** 2026-12-23
- **Relevance:** Pilkey's Table 6-1 formulas for a flat bar with opposite shoulder fillets, fitted to Peterson's charts. The finite elements are held to them.
- **Key findings:**
  - K = C1 + C2 (2h/D) + C3 (2h/D)^2 + C4 (2h/D)^3, with each C a polynomial in sqrt(h/r) over 0.1 to 2 and 2 to 20.
  - In bending over h/r 0.1 to 2 the page prints the last term of C4 as -0.200 h/r. With that sign the factor of a bar whose shoulders vanish does not go to 1; with +0.200 it does, and the finite elements agree with it within 2 percent. [jointFactors.py](../validation/blends/jointFactors.py) carries +0.200.

## Chapter 3, Section 13: Stress Concentration, Budynas and Nisbett

- **URL:** <https://highered.mheducation.com/sites/dl/free/0071311130/365764/Ch03_Section13_Stress_Concentration.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** A tutorial that takes one filleted bar through the charts, theory and finite elements.
- **Key findings:**
  - Compares a rectangular filleted bar in tension and in pure bending by experiment, analysis and finite elements, with Peterson's book as the chart source.

## Shoulder-Fillet Stresses Finesse, Machine Design

- **URL:** <https://www.machinedesign.com/3d-printing-cad/fea-and-simulation/article/21832451/shoulderfillet-stresses-finesse>
- **Accessed:** 2026-12-23
- **Relevance:** How far Peterson's shoulder-fillet curves can be trusted.
- **Key findings:**
  - Tipton, Sorem and Schmidt found Peterson's equations for round shafts under by as much as 24 percent, because they were carried over from similar shapes. The flat bar used here is not one of them.

## Stress Concentration Formulas for Shoulder Fillets in a Flat Test Specimen, Noda et al., ASTM, 2004

- **URL:** <https://store.astm.org/jte11799.html>
- **Accessed:** 2026-12-23 (abstract)
- **Relevance:** A second set of formulas for the same bar, for any size of fillet.
- **Key findings:**
  - Covers tension and bending. The formulas are behind the abstract and were not read.

## Stress Concentration Factors of Welded Plate T-Joints, 2021

- **URL:** <https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7865917/>
- **Accessed:** 2026-12-23 (search summary only; the site refuses automated reading)
- **Relevance:** The nearest published case to a wall on a thick body with a corner that is not square.
- **Key findings:**
  - Fits formulas for tension, bending and shear over a weld angle of 30 to 60 degrees and a toe radius up to 1.3 of the throat.
  - A weld's toe is a corner of 120 to 150 degrees with a flank of its own, so the formulas do not carry over to one fillet across the whole corner. The table NOVA reads is solved for that shape instead.
