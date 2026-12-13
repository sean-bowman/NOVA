# Geometry route trial: OpenCASCADE against manifold3d

OpenCASCADE, called through OCP alone, is the route for NOVA's fused part, and manifold3d goes beside it as the check on every part it builds. Both libraries fused both trial engines into one valid solid. Only OpenCASCADE keeps NOVA's exact surfaces, which the STEP output needs, and so do the blends of S3 and the mark of S10, which are features of the exact solid. manifold3d's part is triangles.

OpenCASCADE's answers depend on how the bodies' faces enter it, and it reports nothing when they are wrong. Split at every seam before the boolean, the shipped engine's 60 up channels never broke into the outlet volute: the bore came out a sealed cavity and the passages fell into 122 networks where the bodies make 62. Kept whole, the boolean is right on both engines, but the wrapped channels of the single-pass engine mesh to an STL 6.8 percent over the solid's volume with 180 edges in more than two facets. OpenCASCADE raised nothing in either case: `BRepCheck_Analyzer` passed the split part, and the mesher returned its STL without complaint. manifold3d's fuse of the same bodies, which was right in every case, caught the first; reading the STL back from disk caught the second.

manifold3d is also the cheap one: its boolean took 6.2 s on the single-pass engine against 68.6 s, its memory peaked at 0.74 GB against 4.89 GB, and it adds 3 MB to an install against 171 MB. Running it beside OpenCASCADE costs seconds and gives every export an independent answer to hold the exact part to.

---

## Contents

- [What the trial built](#what-the-trial-built)
- [Results](#results)
- [The four criteria](#the-four-criteria)
- [How the faces enter the kernel](#how-the-faces-enter-the-kernel)
- [The print mesh](#the-print-mesh)
- [What the trial found in NOVA's bodies](#what-the-trial-found-in-novas-bodies)
- [What S1 builds on this](#what-s1-builds-on-this)
- [Validation](#validation)
- [Reproducing the trial](#reproducing-the-trial)

---

## What the trial built

Two engines from the cooling showcase's cached runs, each fused by both libraries from the same bodies:

| Engine | Circuit | Channels | Manifolds |
|---|---|---|---|
| `novaSinglePass` | Single pass, counterflow, to an area ratio of 3 | 60 circular, wrapped | Inlet and outlet volutes |
| `NOVANozzle`, the shipped engine | One-and-a-half pass (B), to the exit | 60 up and 60 down, circular, straight | Outlet volute; turnaround ring at the exit |

`novaSinglePass` is the sixty-channel jacket with both volutes that S1's criteria name. The shipped engine carries twice the channels and the turnaround torus, and NOVA's bodies do not close its circuit today, which the trial measures rather than repairs.

The bodies, in millimeters with the nozzle axis on Z:

- **Jacket.** The region between the hot wall and the shell, revolved. A land under each volute carries the channels' climb from the jacket into the volute, which no NOVA body encloses: the revolved rectangle from the hot wall up to 2 mm inside the volute's bore, running axially from the shell's end to the hot wall's forward end at the injector, or aft to 2 mm past the channels' last point. The lands are the trial's stand-in for the interface bodies S1 and S3 design.
- **Channels.** Each channel grid as a tube capped by its planar end sections, patterned about the axis.
- **Volutes.** Each scroll and its shell as closed rings. NOVA's `ring` scroll closes on itself round the axis, so both grids close in both directions.
- **Turnaround.** The ring of the shipped engine's circuit as a torus, with a wall of `Turnaround.wallThickness`.

The fused part is the union of the material bodies (jacket, volute shells, turnaround wall) less the union of the passages (channels, volute bores, turnaround bore). The radiation-cooled extension of `novaSinglePass` is a separate part in another alloy and is left out.

**The two routes.** The B-rep route takes the channel and volute surfaces from `stepExport.fitLoftSurface`, the fit NOVA's STEP writer uses, sews each body into an OpenCASCADE solid, and runs one general fuse and one general cut. A tube enters as one B-spline face closing on its own seam; a ring enters as two halves round the axis, since the sewer cannot close a face that closes on itself both ways. The mesh route tessellates the same fitted surfaces to a chord tolerance of 0.01 mm, placing samples by the local curvature, and runs the same union and difference in manifold3d. Each engine and route runs in a fresh process limited to ten logical processors, so its import time and peak memory are its own.

**Versions.** Python 3.14.10 on Windows 11 with 16 GB of memory; OCP 8.0.1.1 (`cadquery-ocp-novtk`); manifold3d 4.0.0; build123d 0.14.0 for the import and size comparison only.

---

## Results

| | `novaSinglePass`, B-rep | `novaSinglePass`, mesh | `NOVANozzle`, B-rep | `NOVANozzle`, mesh |
|---|---|---|---|---|
| Valid | `BRepCheck_Analyzer` True | No error | `BRepCheck_Analyzer` True | No error |
| Topology | 1 solid, 2 shells, 84 faces | genus 61 | 1 solid, 2 shells, 317 faces | genus 61 |
| Fused volume [mm^3] | 2,446,236 | 2,450,025 | 9,905,795 | 9,923,737 |
| Passage networks | 1 | 1 | 62 | 62 |
| Passage outside the metal [mm^3] | 0 | 0 | 156.6 | 175.3 |
| Body build [s] | 4.0 | 3.2 | 3.3 | 2.8 |
| Boolean [s] | 68.6 | 6.2 | 92.3 | 13.8 |
| Validity check [s] | 45.2 | 0.4 | 64.6 | 2.6 |
| Peak memory after the boolean [GB] | 4.89 | 0.74 | 5.81 | 1.41 |
| STEP | 28.2 MB in 3.9 s | none | 42.0 MB in 7.6 s | none |
| STL at 0.01 mm | 11.0 M triangles, 525 MB | 1.19 M triangles, 57 MB | 53.3 M triangles, 2,542 MB | 2.59 M triangles, 124 MB |
| STL volume against the solid | +6.823 % | 0.000 % | +0.108 % | 0.000 % |
| STL edges not in exactly two facets | 180 | 0 | not counted above 20 M facets | 0 |

The B-rep part's faces are all exact: on `novaSinglePass`, 72 B-spline surfaces, 6 cylinders, 4 planes and 2 surfaces of revolution; on the shipped engine, 182 planes, 126 B-spline surfaces, 3 cylinders, 3 tori, 2 surfaces of revolution and 1 cone. The B-rep STLs are meshed from the part read back through the STEP reader, which [The print mesh](#the-print-mesh) explains.

The mesh route's genus reads the passages directly. The outer surface of a thick revolved shell is a torus, whose Euler characteristic is zero, so the genus manifold3d reports is the cavity's. On `novaSinglePass` the cavity is two rings joined by 60 channels, and a graph of two loops joined by 60 edges bounds a surface of genus 61, which is the count. On the shipped engine the same count comes from different handles, the outer surface joined to the outlet volute's ring through 60 open up channels, so it is not a check there.

The single-pass engine's passages form one network and none of them leaves the metal, which is the closed circuit the bodies describe once the lands enclose the channels' climb. The shipped engine's 62 networks and its channel ends outside the metal are gaps in NOVA's bodies, described [below](#what-the-trial-found-in-novas-bodies); both routes find the same ones.

---

## The four criteria

S1 fixed the criteria before the trial ran.

**A valid result on the sixty-channel jacket with both volutes.** Both routes pass on both engines as the trial builds them. The B-rep part passes `BRepCheck_Analyzer`; manifold3d reports no error, and its output is a manifold mesh by construction, whose STL read back from disk shares every edge between exactly two facets. The two routes agree on the passage networks, on the passage outside the metal to within 12 percent of a sliver of 157 to 175 mm^3, and on the fused volumes to 0.15 and 0.18 percent, which is the mesh route's tessellation bias. The pass carries a qualification: OpenCASCADE's validity check also passed the wrong part in [How the faces enter the kernel](#how-the-faces-enter-the-kernel), so on its own it does not establish a valid part.

**Wall time and memory.** The mesh route is faster by an order of magnitude and lighter by a factor of four to seven:

| | B-rep | Mesh |
|---|---|---|
| Kernel import [s] | 1.99 (the OCP modules used) | 0.01 |
| Boolean, `novaSinglePass` [s] | 68.6 | 6.2 |
| Boolean, shipped engine [s] | 92.3 | 13.8 |
| Peak memory after the boolean, `novaSinglePass` [GB] | 4.89 | 0.74 |
| Peak memory after the boolean, shipped engine [GB] | 5.81 | 1.41 |
| Peak memory over the whole run, shipped engine [GB] | 8.3 | 2.0 |

One to two minutes of boolean and four to six gigabytes is affordable for an export that runs once per design; it is not affordable inside the GUI server's process, which is why the fused export belongs in a process of its own, as the trial runs it. The B-rep run's peak over the whole export comes from meshing the part at 0.01 mm, which [The print mesh](#the-print-mesh) takes up.

**Installed size.** Each route's footprint beyond what NOVA already installs, from the distributions' records, with the deflated size the desktop bundle's zip would carry:

| Route | Distributions | Installed [MB] | Deflated [MB] | Import [s] |
|---|---|---|---|---|
| OCP alone | `cadquery-ocp-novtk`, `cadquery-ocp-proxy` | 171.3 | 45.7 | 1.99 |
| build123d over OCP | build123d and 38 more, among them IPython, jedi, ezdxf and an 86 MB materials library | 308.3 | 145.1 | 8.90 |
| manifold3d | `manifold3d` | 3.1 | 1.1 | 0.01 |

[stepExport_2026-09-20.md](stepExport_2026-09-20.md) measured OCP 7 at 89.9 MB and 7.0 s to import build123d on Python 3.10; the OCP 8.0.1 wheel for Python 3.14 is nearly twice that size. The trial drives OCP directly, and nothing in it needs build123d, which adds 137 MB and 7 seconds of import for conveniences NOVA does not use. On the desktop app the OCP route adds about 46 MB to a 103 MB zip. The OCP wheel is Apache-2.0 and the OpenCASCADE libraries inside it are LGPL-2.1 with Open CASCADE's exception, which a bundle satisfies by shipping them as the separate, replaceable DLLs the wheel already installs.

**Exact surfaces.** Only the B-rep route keeps them. Every face of its fused part is a B-spline surface, a surface of revolution or an analytic surface, and the part writes to STEP as those surfaces. The mesh route's part is triangles; it cannot write a STEP file a CAD package can offset, fillet or section, which is the reason NOVA writes STEP at all ([stepExport_2026-09-20.md](stepExport_2026-09-20.md)).

The first criterion does not separate the routes, the second and third favor the mesh route, and the fourth decides for B-rep, because the end product is a STEP file and the later items build on an exact solid. S3's blends are fillets on the B-rep, which the mesh route would have to draw as surfaces of its own, and S10's mark is a sunk or raised feature on an exact face.

---

## How the faces enter the kernel

The trial ran a second arrangement of the B-rep route, `--split-seams`, with every closed surface split into halves at its seams before the boolean: a tube in two faces round its section, a ring in four. On `novaSinglePass` it cures the mesher's fault with tubes that close on their own seam. On the shipped engine it breaks the boolean.

| | Faces as built | Split at the seams |
|---|---|---|
| Boolean, `novaSinglePass` [s] | 68.6 | 137.4 |
| Boolean, shipped engine [s] | 92.3 | 219.4 |
| Shipped engine: shells | 2 | 3 |
| Shipped engine: passage networks | 62 | 122 |
| Shipped engine: fused volume [mm^3] | 9,905,795 | 9,888,152 |
| `BRepCheck_Analyzer` | True on both | True on both |

With the seams split, the shipped engine's outlet volute bore comes out as a sealed cavity of its own, its full 1,159,983 mm^3, and the 60 up channels each end blind against it. The channels enter the bore radially at its tangent bottom, which is where the bore's sections start, so the split puts a face boundary exactly along the line every channel cuts through, and the boolean misses all sixty intersections. Kept whole, the same spot is a seam edge and the boolean finds them. The single-pass engine's wrapped channels reach the bore obliquely, and there the split costs nothing but time.

Nothing in OpenCASCADE flagged this part. The fault showed as nearly twice the passage networks, a third shell and a volume 0.18 percent low, each of which disagrees with manifold3d's fuse of the same bodies. That comparison is what S1 carries into every export.

---

## The print mesh

The STL a part writes for print preparation has to enclose the solid's volume to within its chord bias, and every edge in it has to be shared by exactly two facets. OpenCASCADE's mesher, `BRepMesh_IncrementalMesh`, met both in some arrangements on the single-pass engine and in none on the shipped engine. The study meshes each fused part five ways at 0.05 mm and the single-pass part again at 0.01 mm; the route runs add the rest of the 0.01 mm rows:

| Engine | Faces | Meshed from | Deflection [mm] | Triangles | Volume against the solid | Edges not in exactly two facets |
|---|---|---|---|---|---|---|
| `novaSinglePass` | As built | the boolean's result | 0.05 | 2.75 M | +0.41 % | 0 |
| `novaSinglePass` | As built | after `ShapeFix_Shape` | 0.05 | 2.75 M | +0.41 % | 0 |
| `novaSinglePass` | As built | STEP read-back | 0.05 | 2.75 M | +0.41 % | 0 |
| `novaSinglePass` | As built | closed faces divided | 0.05 | 2.44 M | **+45.99 %** | **2474** |
| `novaSinglePass` | As built | closed faces divided, through STEP | 0.05 | 2.52 M | +0.42 % | 0 |
| `novaSinglePass` | As built | the boolean's result | 0.01 | 11.01 M | **+6.82 %** | **180** |
| `novaSinglePass` | As built | after `ShapeFix_Shape` | 0.01 | 11.01 M | **+6.82 %** | **180** |
| `novaSinglePass` | As built | STEP read-back | 0.01 | 11.01 M | **+6.82 %** | **180** |
| `novaSinglePass` | As built | closed faces divided | 0.01 | 13.02 M | **+45.73 %** | **5043** |
| `novaSinglePass` | As built | closed faces divided, through STEP | 0.01 | 13.33 M | +0.083 % | 0 |
| `novaSinglePass` | Split at the seams | the boolean's result | 0.05 | 2.49 M | **+11.82 %** | **23** |
| `novaSinglePass` | Split at the seams | after `ShapeFix_Shape` | 0.05 | 2.52 M | +0.42 % | **23** |
| `novaSinglePass` | Split at the seams | STEP read-back | 0.05 | 2.52 M | +0.42 % | 0 |
| `novaSinglePass` | Split at the seams | STEP read-back | 0.01 | 13.36 M | +0.082 % | 0 |
| `NOVANozzle` | As built | the boolean's result | 0.05 | 10.23 M | +0.56 % | **180** |
| `NOVANozzle` | As built | after `ShapeFix_Shape` | 0.05 | 10.23 M | +0.56 % | **180** |
| `NOVANozzle` | As built | STEP read-back | 0.05 | 10.24 M | +0.56 % | **180** |
| `NOVANozzle` | As built | closed faces divided | 0.05 | 9.58 M | **+7.38 %** | **1437** |
| `NOVANozzle` | As built | closed faces divided, through STEP | 0.05 | 9.63 M | +0.56 % | **180** |
| `NOVANozzle` | As built | STEP read-back | 0.01 | 53.32 M | +0.108 % | not counted |
| `NOVANozzle` | Split at the seams | the boolean's result | 0.05 | 9.67 M | +0.56 % | **1360** |
| `NOVANozzle` | Split at the seams | after `ShapeFix_Shape` | 0.05 | 9.67 M | +0.56 % | **1360** |
| `NOVANozzle` | Split at the seams | STEP read-back | 0.05 | 9.65 M | +0.56 % | **180** |
| `NOVANozzle` | Split at the seams | STEP read-back | 0.01 | 52.24 M | +0.107 % | not counted |

Three faults show in it.

**A tube that closes on its own seam.** Kept as one B-spline face closing on itself, a wrapped channel tube is bridged by the mesher at 0.01 mm: its triangulation reports a deflection of 8.94 mm, the channel's diameter at the volute, and the single-pass STL encloses 6.8 percent more than the solid with 180 edges in more than two facets. The surfaces are sound; sampled on a 400 by 6,000 grid of their parameters, no channel or volute surface folds. Dividing the closed faces at their seams after the boolean (`ShapeUpgrade_ShapeDivideClosed`) and meshing the STEP read-back of the divided part removes the fault on that engine: at 0.01 mm the read-back meets the solid's volume to +0.083 percent, with every edge in exactly two facets.

**The part as the boolean leaves it.** Meshed straight from the kernel's result, the divided part and the split-seam part both come out wrong, by up to 46.0 percent in volume, the divided part with thousands of open edges. `ShapeFix_Shape` restores the split-seam part's volume but not its edges. The same parts written to STEP and read back mesh to the right volume: the reader rebuilds the topology from the written geometry and heals it, and something in that rebuild beyond what `ShapeFix_Shape` does is what the mesher needs. The trial did not isolate which step. Meshing goes through the STEP read-back in every arrangement for that reason; it costs a read of 5.4 s on `novaSinglePass`.

**Channel ends flush with a face.** The shipped engine's 180 non-manifold edges sit at the 60 down channels' aft ends, three to a channel at 3, 9, 15 degrees and onward round the axis, along each channel mouth's rim on the jacket's aft face. The channel's planar end section lies in the plane of that face, and the boolean leaves a zero-thickness double face over each mouth. The volume is right and the edges are wrong in every arrangement tried, so the fault is in the part rather than in how it reaches the mesher: coplanar faces are the configuration B-rep booleans handle worst, and S1's turnaround ports remove it.

OpenCASCADE's mesher is also the costly one. At a nominal 0.01 mm it places between 9 and 21 times the triangles manifold3d's curvature-placed samples need, and takes 82 s on `novaSinglePass` and 999 s on the shipped engine, which is where the shipped run's 8.3 GB peak comes from. S7 sets the deflection the print path uses; 0.05 mm, about one powder layer, gives the triangle counts in the study above.

---

## What the trial found in NOVA's bodies

The bodies NOVA builds today leave three gaps in a fused part, two for S1 and one for S2, and their surfaces have three properties S1 builds around.

**The channels' climb into a volute has no body around it.** Between the end of the shell and the volute, each channel turns from the wall to the scroll through open space: the jacket stops at the shell's end and the volute shell starts at the scroll. The trial's lands enclose the climb; without them every channel would open to the outside there. S1 has to build the interface body, and S3 blends it.

**The shipped engine's circuit does not close.** Its passages fall into 62 networks where a closed circuit is one: the outlet volute with its 60 up channels, each of the 60 down channels on its own, and the turnaround bore. The turnaround ring sits on the shell at the exit with its bore's lowest point at r = 337.5 mm, inside the 2 mm shell and 1.3 mm clear of the channels' outer edge at 336.2 mm, so nothing connects a channel to it. The inlet ring manifold at an area ratio of 3 has no body, so each down channel ends blind at its forward end, 82.5 mm aft of the throat. Both families end at the exit plane, flush with the jacket's aft face, and 157 to 175 mm^3 of channel lies past it, open to the outside. S1 needs the inlet manifold as a body, ports from both families into the turnaround, and the jacket's aft end closed around them.

**The volutes are sealed rings.** NOVA's `ring` scroll closes on itself, and its grids carry no port toward the Grayloc seal bore, so the volute's cavity has no way out. That is S2's line and interface; until it lands, a fused part's coolant cavity is closed.

**The channels enter each bore at its seam.** The volute sections start at the bore's tangent bottom, which is where every channel breaks in. A seam or a face boundary along the line sixty intersections cross is the worst place for one, as the split-seam arrangement showed. Starting the sections at the bore's outer side moves it out of the way.

**The channel surface carries up to 0.1 percent more volume than its stations imply.** Both kernels read the same excess on the wrapped channels (+0.095 percent on `novaSinglePass`, +0.081 percent on the shipped engine's up channels) and none on the straight down channels. It sits where the channel radius changes fastest, between the throat and the aft interface, where the surface fit and a cubic through the 60 station areas interpolate the same data differently, by up to 0.7 percent in radius halfway between stations. It is the spread between two interpolants of NOVA's station data, not an error of either kernel, and it shrinks with `numCrossSections`.

**The fit is fold-free.** No channel or volute surface folds anywhere on a 400 by 6,000 sample of its parameter plane, so the tubes enter the kernel as simple solids. The tightest is the shipped engine's up channel in its turn into the volute, whose normal stays within 40 degrees of the outward direction from its section's center.

---

## What S1 builds on this

- **The kernel.** OpenCASCADE through `cadquery-ocp-novtk` under an optional `cad` extra, imported inside the export function, never at package import. build123d is not needed.
- **The bodies.** Each body enters the kernel with as few faces as sewing allows, a tube as one face and a ring as two halves round the axis, using `stepExport`'s fits, so the fused part's surfaces are the ones NOVA's STEP writer already validates. The volute sections start away from the line the channels break in along.
- **The check.** manifold3d fuses the same bodies on every export, and the two parts are held to agree: the same passage networks, the same shell count, and fused volumes within the mesh route's chord bias. A disagreement fails the export. It costs about 19 s on the shipped engine and 3 MB of install.
- **The print mesh.** manifold3d's part, from the same check, until the part carries features only the exact solid has. Before S3's blends or S10's mark land, OpenCASCADE's own mesh has to pass the STL checks on every engine: closed faces divided after the boolean and the STEP read-back meshed got it there on the single-pass engine, and the shipped engine's flush channel ends go with the turnaround ports.
- **The process.** The fused export runs in its own process, as the trial does, so the four to six gigabytes the boolean peaks at are never held by the GUI server.
- **The missing bodies.** The interface body under each volute, the inlet ring manifold of a multi-pass circuit, the turnaround's ports and the closed aft end, as listed above, so that the fused shipped engine is one passage network.
- **The desktop bundle.** About 46 MB more in the zip once the GUI offers the fused export; a pip install takes it with `pip install nova-nozzle[cad]`.

---

## Validation

**Body construction is validated against closed-form references computed from NOVA's grids without either kernel.** The jacket is checked by Pappus on its own outline, V = 2 pi times the outline's first moment about the axis; a channel by the integral of section area along its path, V = integral of A (n . dc/ds) ds, exact for planar sections that do not overlap; a volute ring by V = integral of M dtheta, where M is the first moment of a meridional section about the axis, exact because NOVA's volute sections lie in meridional planes to 1e-9; the torus by 2 pi^2 R r^2. Section areas and moments come from a periodic cubic through each section's points, the curve the surface fits use round a section.

| Body | Reference [mm^3] | B-rep | Mesh, 0.01 mm chord |
|---|---|---|---|
| `novaSinglePass` jacket | 3,671,738 | +0.00002 % | -0.021 % |
| `novaSinglePass` channel, one | 25,995 | +0.095 % | -0.203 % |
| `novaSinglePass` inlet volute bore | 679,131 | -0.00041 % | -0.069 % |
| `novaSinglePass` inlet volute shell | 819,362 | -0.00038 % | -0.064 % |
| `novaSinglePass` outlet volute bore | 1,159,988 | -0.00042 % | -0.057 % |
| `novaSinglePass` outlet volute shell | 1,397,421 | -0.00037 % | -0.053 % |
| `NOVANozzle` jacket | 21,010,707 | +0.00062 % | -0.0064 % |
| `NOVANozzle` up channel, one | 107,631 | +0.081 % | -0.086 % |
| `NOVANozzle` down channel, one | 83,666 | +0.00042 % | -0.171 % |
| `NOVANozzle` outlet volute bore | 1,159,988 | -0.00042 % | -0.057 % |
| `NOVANozzle` outlet volute shell | 1,390,269 | -0.00038 % | -0.053 % |
| `NOVANozzle` turnaround bore | 996,957 | 0.0000 % | -0.112 % |
| `NOVANozzle` turnaround wall | 1,183,967 | 0.0000 % | -0.104 % |

Every body passes `BRepCheck_Analyzer` in the B-rep route and every mesh is accepted by manifold3d. The B-rep volumes meet the references to within 0.001 percent except on the wrapped channels, whose 0.08 to 0.095 percent is the interpolation spread described above. The mesh volumes sit below the references by the inscribed-polygon deficit their chord tolerance implies, 0.29 percent of a section's area at 48 sides on the channels and less on the larger sections; the -0.20 percent on the single-pass channel is that deficit less the fit's +0.095 percent.

**The fused part has no closed-form reference.** The two routes' fused volumes agree to 0.15 percent on `novaSinglePass` and 0.18 percent on the shipped engine, the mesh route higher in both, which is the sign and size of its tessellation deficit on the passages it subtracts. They agree on the passage networks exactly and on the passage outside the metal to within the tessellation of a sliver. That is a cross-check between two tools, not a validation of either: a defect both kernels shared would pass it. It is still the check that caught the B-rep route's wrong part, which OpenCASCADE's own validity check passed. The STL checks read each route's own output back from disk.

**What is not validated.** The trial says nothing about the strength, printability or flow of the fused part; the lands are a stand-in, not a design. The B-rep timings are for these two engines on one workstation, with OpenCASCADE's parallel mode on ten logical processors, and they grow with the face count.

---

## Reproducing the trial

```bash
pip install cadquery-ocp-novtk manifold3d psutil build123d
python featureShowcase/buildCoolingShowcase.py        # the cached engines, if not already built
python experimental/geometryRouteTrial.py             # both engines, both routes, the mesh study
python experimental/geometryRouteTrial.py --split-seams
```

build123d is installed only for the size and import comparison. The trial writes the fused parts (STEP, native `.brep`, STL), one JSON record per engine and route, the mesh study and a summary to `experimental/routeTrial/`, and the split-seam arrangement to `experimental/routeTrial/splitSeams/`. A run of the default arrangement takes about 58 minutes, most of it the B-rep route's 0.01 mm mesh of the shipped engine, and peaks near 8 GB.
