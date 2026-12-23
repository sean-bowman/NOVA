# Interface Flange References

Sources for the flanges a cooled jacket bolts to its injector and to an extension by: the flange method, a worked example of it, the bolts, and the seals with their glands. Collected 2026-12-23.

Three questions drove the search: which published calculation gives every intermediate number of an ASME Appendix 2 flange, so that the method can be held to it; what preload and factors NASA asks of a bolted joint that must not leak; and which seal catalogs give a gland in full.

These back [src/NOVA/boltedJoint.py](../src/NOVA/boltedJoint.py), [src/NOVA/interfaceFlanges.py](../src/NOVA/interfaceFlanges.py) and the tables in [src/NOVA/assets/flangeJoints.json](../src/NOVA/assets/flangeJoints.json).

---

## Loads on Flanges, Pressure Vessel Engineering Ltd

- **URL:** <https://www.pveng.com/wp-content/uploads/2016/06/Loads_On_Flanges.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** A worked calculation of an integral flange by ASME VIII-1 Appendix 2, with every load, arm, moment, factor and stress printed. It is the reference the flange method is validated against.
- **Key findings:**
  - Pages 12 to 14: a 16 in bore, 22 in outside, 1.75 in ring on a 0.75 in wall, sixteen 1 in bolts on 20.25 in, 100 psi. Hub stress 28577 psi bolted up and 5945 psi firing, rigidity index 0.452 and 0.094.
  - The document writes out the equations for the factors T, U, Y and Z and the limits on each stress.
  - It takes pi/4 as 0.785 in one load and 0.7854 in another, a difference of 0.05 percent.

## ASME BPVC Section VIII Division 1, Mandatory Appendix 2

- **URL:** the code is sold by ASME; its equations were read from the worked example above and from published reprints of Table 2-7.1. The contents of ASME's own example book, PTB-4 2021, are at <https://www.asme.org/getmedia/bbc3215e-7760-43ff-a736-600db9f48551/PTB-4-2021_Table-of-Contents.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** The flange method itself: Table 2-7.1's equations for F, V and f, the stress limits, the rigidity index and the bolt spacing.
- **Key findings:**
  - At a hub of one thickness F and V are 0.908920 and 0.550103. The equations as NOVA solves them approach both within half a percent.
  - The rigidity index is 1 where an integral flange turns 0.3 degrees.
  - Past a bolt spacing of 2 a + t the moments grow by the square root of the spacing over it.

## NASA-STD-5020B, Requirements for Threaded Fastening Systems in Spaceflight Hardware, 2021

- **URL:** <https://standards.nasa.gov/sites/default/files/standards/NASA/B/0/2021-08-06-nasa-std-5020b_final.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** The bolts' preload, its scatter and relaxation, and the equations for each margin.
- **Key findings:**
  - Table 3: a lubricated bolt torqued to a value scatters by 25 percent either way. Table 1: 5 percent relaxes.
  - Equations 6 to 17 give the margins on ultimate and yield by whether the joint parts before the bolt fails. Equation 19 is the margin on separation.
  - 4.2.2 asks a fitting factor of 1.15 of a joint whose separation is critical. 4.7.4 asks that a bolt break before its threads strip.

## NASA-STD-5012C, Strength and Life Assessment Requirements for Liquid-Fueled Space Propulsion System Engines

- **URL:** read for [the structural margins](references_structuralMargins_2026-12-20.md)
- **Accessed:** 2026-12-20
- **Relevance:** The factor on joint separation.
- **Key findings:**
  - Table 1: 1.40 where separation is safety critical, on top of 5020B's fitting factor.

## ASTM A453/A453M, High-Temperature Bolting, with Expansion Coefficients Comparable to Austenitic Stainless Steels

- **URL:** <https://ncsx.pppl.gov/NCSX_Engineering/ModCoil_TF-Coil_VVSA_Fab/Jobs1451_1459_1408/003-Modular%20Coils/003-Type%20C%20Coil/C1/Bolts/astm%20a453.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** The strengths of the bolt grades NOVA holds. Grade 660 is A-286, the usual bolt of a hot joint on an engine.
- **Key findings:**
  - Table 5: grade 660 classes A, B and C yield at 585 MPa and break at 895, class D at 725 and 895, grade 665 class A at 830 and 1170.

## Parker O-Ring Handbook, ORD 5700

- **URL:** <https://wp.optics.arizona.edu/optomech/wp-content/uploads/sites/53/2016/10/Parker-O-ring-handbook.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** The gland of every `oRing` section and the AS568 sizes.
- **Key findings:**
  - Design Chart 4-2, page 4-14, gives a face seal gland's depth and width for five sections, with one width for liquids and one for vacuum and gases.
  - Under pressure from inside, the gland's outside is the ring's mean outside diameter less up to 1 percent and no more than 0.060 in.
  - Table 9-1 lists the AS568 sizes. The largest inside diameter is 25.94 in, so a larger joint takes a ring cut to length.

## Technetics Group, Metal Seals Master Catalog, 2020

- **URL:** <https://technetics.com/wp-content/uploads/2021/01/MetalSealsMstrCatalog_2020-lo-res.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** The gland and seating load of every `cRing` section.
- **Key findings:**
  - Pages 38 to 40, C-FLEX spring-free C-rings: free height, groove depth, least groove width, diametral clearance, the range of seal diameters and the seating load per inch for seven sections.
  - The groove's outside is the seal's plus the clearance and two platings.
  - The load to seat a C-ring is small beside the gas's: 0.125 in in Alloy 718 asks for a few kilonewtons on the shipped engine's injector.

## Searched for and not found

- A metal E-ring's gland dimensions in a catalog that could be read. Parker's site refuses automated downloads and was left alone.
- A published test of a bolted flange printed in a copper alloy.
