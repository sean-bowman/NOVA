# Part Mark: the Code Against an Independent Reader

The code on a part is validated against the standard's worked example and cross-checked with an independent reader. A printed mark has not been read. NOVA draws a Data Matrix code (`NOVA.dataMatrix`) and wraps it, with the NOVA mark and a few lines of text, onto a face of the fused part (`NOVA.partMark`). [readBack.py](readBack.py) hands what NOVA draws to ZXing-C++ 3.2.2, whose authors share nothing with NOVA's encoder.

## Summary

| What | Held to | Result |
| --- | --- | --- |
| The codewords of `123456` | ISO/IEC 16022, the worked example | 142 164 186 and the check words 114 25 5 88 102, exact |
| Random texts at each of nine sizes, 10 by 10 to 26 by 26 | ZXing-C++ | 300 of 300 read at every size |
| The code on a ring's print mesh, raised and sunk, on a cylinder and a 30 degree cone | ZXing-C++ | 4 of 4 read, each as drawn |
| The code on the full engine's print mesh, raised 0.4 mm on the shell | ZXing-C++ | Read as drawn |
| The exact part's surface in the middle of 81 pieces and 46 bare patches on that engine | The drawn height | 2.2e-7 mm off at most |
| The volume the mark adds to that engine's mesh | Its area times its height | 5.3 percent over, of 11 allowed |

## The code

The encoder's test ([tests/testPartMark.py](../../tests/testPartMark.py)) holds it to the example in Annex R of the standard's 2000 edition, as ZXing's own test quotes it. The random texts then cover what the example does not: padding, digit pairs beside letters, every size's error correction and every size's order of placing.

## The code on a part

The script reads a part from its STL alone. It divides the facets round the mark until none is over an eighth of a millimeter, places each by its distance round and along the face, and takes its height off the face. The picture is dark where that height is over half the mark's depth either way. A height scanner would see this on a perfect print.

The engine is the shipped one with both lines, both flanges, twelve ports and blends. The mark went on the barrel's shell, 380 mm forward of the throat at 283 degrees, 91.5 by 18.5 mm with cells of 0.84 mm.

The mesh's facets lie up to 0.032 mm inside the shell there, a chord round the axis and another along it. A raised mark fills that gap, so it adds more than its area times its height. The fused part's check allows two chords and one percent.

## What the marking standard says

NASA-STD-6002D has been closed to new designs since 2016. It gives three rules NOVA applies ([docs/references_partMark_2026-12-23.md](../../docs/references_partMark_2026-12-23.md)):
- **Cell against roughness.** Its Table 4 asks 0.76 mm on the roughest surface it covers, Ra 10.7 um. The default cell of 0.84 mm reads there.
- **Curvature.** A code takes no more than 5 percent of the circumference. The engine's takes 1.2. The standard also asks for a rectangular symbol on a cylinder, and NOVA draws square ones alone.
- **Depth.** A sunk mark goes no deeper than a tenth of the wall in most uses. A 0.4 mm mark breaks this in any shell under 4 mm, and the run says so.

Its Table 1 gives the cell each process typically makes: 1.0 mm for engraving, milling and metal laid down by laser, 1.5 mm for a cast one. It has no row for a powder bed. A cell of 1.0 mm asks for `markStroke` 0.6 mm.

## Limits

- **A printed mark is unvalidated.** The mesh is a perfect print. A real one has rounded corners, powder sintered to its sides and a surface of one color. A coupon in the part's alloy at two or three strokes and heights, scanned as printed and after its finish, would settle which sizes read.
- **The reader gets heights, not light.** A camera sees a raised mark by its shadows. The marking standard shows sunk marks filled with a contrasting color, which NOVA leaves to whoever finishes the part.
- **A mark under a coating or a braze** is not considered.

## Files

- [readBack.py](readBack.py): the random texts, the four rings and, given a run's pickle and its part, the engine. About three minutes.
- [results/readBack.json](results/readBack.json): what it found.
