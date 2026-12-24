# Part Mark References

Sources for the code and the text a printed part carries: how a Data Matrix code is made, and how large its cells must be to read on a metal part. Collected 2026-12-23.

Two questions drove the search: which published example holds the encoder, and what a marking standard says of cell size, curvature and depth on a rough wall.

These back [src/NOVA/partMark.py](../src/NOVA/partMark.py) and [src/NOVA/dataMatrix.py](../src/NOVA/dataMatrix.py), with the checks in [validation/partMark](../validation/partMark/README.md).

---

## NASA-STD-6002D, Applying Data Matrix Identification Symbols on Aerospace Parts

- **URL:** <https://standards.nasa.gov/sites/default/files/standards/NASA/D/0/NASA-STD-6002D.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** The rules NOVA holds a mark to. Sections 4.2.1.2 (curved faces), 4.2.1.8 (roughness, Table 4 and Figure 7) and 4.2.1.9 (depth), with Table 1 for the cell each process makes.
- **Key findings:**
  - Revision D is of 2008. Change 1, of 2016, makes it inactive for new design because "the technology has changed". Its numbers are open where ISO's and SAE's are sold.
  - Table 4's least cell runs from 0.0075 in at Ra 20 microinches to 0.030 in at 420. Figure 7 fits 6e-5 times the roughness plus 0.0067 in, within 0.0020 in of every row.
  - A code on a cylinder is a rectangular symbol sized to 5 percent of the circumference, or to the band of light a curve reflects, about 16 percent of its diameter. NOVA draws square symbols alone and holds them to the 5 percent.
  - In most uses a mark goes no deeper than a tenth of the part's thickness.
  - Typical cells: laser marking 0.010 in, dot peening 0.022, engraving and milling 0.040, metal laid down by laser (LENS) 0.040, casting and forging 0.060. No row covers a powder bed.
  - It prefers marks that do not cut the surface on safety-critical parts, and asks that one that does be approved.

## ZXing, ErrorCorrectionTestCase.java

- **URL:** <https://raw.githubusercontent.com/zxing/zxing/master/core/src/test/java/com/google/zxing/datamatrix/encoder/ErrorCorrectionTestCase.java>
- **Accessed:** 2026-12-23
- **Relevance:** Quotes the worked example of ISO/IEC 16022:2000, Annex R, whose text is sold and was not read.
- **Key findings:**
  - `123456` encodes as 142 164 186, with the check words 114 25 5 88 102.
  - The same file gives the check words 138 234 82 82 95 for the codewords 66 129 70, the letter A with two of padding.

## ZXing-C++, version 3.2.2

- **URL:** <https://github.com/zxing-cpp/zxing-cpp>
- **Accessed:** 2026-12-23 (the `zxing-cpp` package from PyPI)
- **Relevance:** The independent reader. A development tool alone: NOVA does not need it to draw a mark.
- **Key findings:**
  - Reads every random text at the nine sizes NOVA draws, and the code off the print meshes of four rings and an engine.

## Formlabs Fuse 1 Design Guide

- **URL:** <https://soa.syr.edu/live/files/684-formlabs-fuse-1-design-guide>
- **Accessed:** 2026-12-23 (search extract)
- **Relevance:** The nearest open numbers for raised text from a powder bed, for a polymer.
- **Key findings:**
  - Least raised text on a flat face 0.35 mm wide and 0.15 mm high, least sunk 0.3 mm wide and 0.1 mm deep.
  - The metal standard, ISO/ASTM 52911-1, showed only its contents. No open number for raised text in a metal powder bed was found, so NOVA's 0.5 mm line and 0.4 mm height are choices.
