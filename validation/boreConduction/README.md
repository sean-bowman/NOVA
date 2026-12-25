# The Wall Behind a Round Channel

A round channel stands closest to the hot wall under its middle, so its wall has no one temperature on either face. NOVA reads that wall's temperatures from a table ([boreConduction.py](../../src/NOVA/boreConduction.py)). `cell.py` solves the conduction, writes the table and holds both to what is known.

**Cross-checked, not validated.** The conduction reproduces three closed forms, and the station agrees with CalculiX on the same films. No measurement of a jacket with round channels was found to hold either to.

![The wall behind a round channel in two metals](../../featureShowcase/boreConduction.png)

## The solution

Half a pitch, from the middle of a bore to the middle of the web, square to the channel. One film stands on the flat hot face, one on the whole bore, and the closeout's outer face passes no heat. Four groups in bore radii fix the answer: the wall over the bore, half the web, and the two films' Biot numbers h r / k. The table holds 14,112 solutions over them and is read by cubic interpolation in the logarithms.

A jacket's section is a wedge and the table's a strip. The map x = c theta, y = c ln(rho / c), with c the axis's distance to the bore's middle, carries one onto the other and leaves conduction as it was, so the station's lengths and films are scaled by it before the table is read.

## Against closed forms

| Check | Exact | Here |
| --- | --- | --- |
| A row of line sinks under a uniformly heated face, bore 1/20 of the pitch | two logarithms | within 0.7 % |
| The same, bore 1/40 of the pitch | two logarithms | within 0.17 % |
| Metal at one temperature over the coolant, times pi Bi | 1 | 1.0001 |
| Five more radii of metal over the bores | 2.5 | 2.49999 |

A bore is not a line. The difference from the sinks falls with the square of the bore's size over the pitch, as it must.

## The table

| Check | Worst | Mean |
| --- | --- | --- |
| Read between its points, 400 places drawn over its range | 0.76 % | 0.06 % |
| Grid halved, six places at its corners | 0.60 % | 0.14 % |

Past its ends the logarithms run on straight. Twice as far as an end they stay within 5 percent of the solution, except over webs of twenty bore radii, where the web's own temperature is 12 percent out.

## Against CalculiX

[validation/pitchSection](../pitchSection/README.md) solves 29 sections of the shipped engine's jacket in CalculiX, with the metal's conductivity following its temperature. On the same films and shapes the jacket solve comes out over it by

| Temperature | Least | Most |
| --- | --- | --- |
| Hot face at its highest | 0.3 K | 4.7 K |
| Hot face's mean | 0.4 K | 3.7 K |
| Bore's face under its middle | 0.2 K | 2.6 K |

The most is at the throat, where the channel is narrowest in its pitch and the web runs hotter than the wall over the channel; elsewhere the hot face is within 3 K. NOVA takes one conductivity for the section, the mean between the hot face and the bore. `boreWall` alone, solved again on each section with that mean, stays within 3.5 K of all three temperatures (`results/boreConduction.json`).

## Limits

- **One film stands on the whole bore.** A coolant heated from one side runs hotter there and its film is weaker, which puts the real wall over this one. A supercritical coolant near its critical temperature does so most.
- The film's coefficient is the pipe correlation's, whose status is the coolant side's.
- Heat along the channel is left out.
- A coating is counted into the gas's film, so heat does not spread along it.

## Running it

`python validation/boreConduction/cell.py` from the NOVA root, in NOVA's environment, takes about a minute on eight workers. It writes the table to `src/NOVA/assets/boreConduction.npz` and the checks to `results/boreConduction.json`.
