# Structural Geometry Roadmap

The work that takes NOVA from the flow path of a nozzle to a complete part: the structural bodies around the flow path, the blends that join them, a first structural assessment of each, and an export that makes the whole one solid, ready to print or to open in any CAD package. Each item says what it is for, what it would take and what it depends on. Items keep their number when others close, so a reference to S3 stays good. This is a plan, not a schedule.

---

## The end product

One solid per part, holding the flow path NOVA builds today and the structure around it: the jacket with its closeout, the volutes with their lines and interfaces, flanges at each end, rings on the extension and bosses for instrumentation, blended where they meet and marked with where they came from. It writes to STEP for drawings, inspection and anyone who needs to edit it, and to STL or 3MF for print preparation, without a pass through a CAD package.

LEAP 71's computationally generated engines show the kind of end product: one printable body with its manifolds, flanges and structure grown in. Their kernel, PicoGK, builds geometry in voxels on OpenVDB. NOVA builds each body as an exact surface placed from the solved flow and joins the bodies, which keeps the surfaces NOVA already writes to STEP. The route differs; the end product is the same kind of thing.

## Where NOVA stands

- **Bodies.** The hot wall and shell are revolved profiles. The channels, the turnaround, the split channels, the volute passages, the volute shells and their print supports are cross sections swept along paths. Each is a structured (u, v) grid of points.
- **Export.** `exports.py` writes each body as its own STL. `experimental/stepExport.py` writes the same bodies as exact STEP surfaces, checked against OpenCASCADE and opened in SolidWorks ([stepExport_2026-09-20.md](reports/stepExport_2026-09-20.md)), and is not yet wired into a run's export. Neither closes a body into a solid or joins two bodies, so assembling a part is a CAD user's job today.
- **Interfaces.** Each volute ends in a transition to a Grayloc seal bore (`inletGraylocDiameter`, `outletGraylocDiameter`), and nothing is drawn beyond it. The chamber's forward end and the joint between the regenerative section and the extension carry no flange.
- **Structure.** The volute wall is sized by hoop stress against the alloy's yield curve at the coolant temperature, with a toroidal crotch factor (`Volute.hoopStressCalculator`). The hot wall and shell thicknesses are inputs (`hotWallThickness`, `shellThickness`). `channelSizing` interpolates the wall alloy's yield strength and elongation for margin checks that are not written yet.

## Geometry route

Joining bodies needs booleans, which NOVA does not have. [stepExport_2026-09-20.md](reports/stepExport_2026-09-20.md) recommends build123d over OpenCASCADE behind an optional `cad` extra, imported lazily, because the kernel takes 7.0 s to load and 89.9 MB to install. A mesh boolean library is the other credible route, and an implicit kernel a third.

| Route | Joins and blends | Output | Cost |
|---|---|---|---|
| B-rep: build123d over OpenCASCADE | Exact booleans and native fillets; fillets fail on some edge configurations | STEP, and STL or 3MF by tessellation | 7.0 s import, 89.9 MB installed |
| Mesh: manifold3d | Robust, fast booleans on closed meshes; every blend must be drawn as its own surface | STL or 3MF only | One compiled dependency |
| Implicit: voxels on OpenVDB, as PicoGK | Smooth blends by construction; marks and lattices are easy | Mesh only; the voxels must resolve the thinnest wall, so memory grows quickly with part size | Discards NOVA's exact surfaces |

The implicit route makes blending trivial, but it gives up the exact surfaces NOVA already writes and validates, and with them the STEP output. The choice between the first two is S1's to make, by measurement.

---

## Items

| Item | Title | Effort | Depends on |
| --- | --- | --- | --- |
| [S1](#s1-closed-bodies-and-one-fused-part) | Closed bodies and one fused part | Large | |
| [S2](#s2-feed-and-drain-lines) | Feed and drain lines | Medium | S1 |
| [S3](#s3-blends-between-bodies) | Blends between bodies | Large | S1 |
| [S4](#s4-interface-flanges) | Interface flanges | Medium | S1 |
| [S5](#s5-extension-stiffening-rings) | Extension stiffening rings | Medium | S1 |
| [S6](#s6-instrumentation-ports) | Instrumentation ports | Small | S1, S3 |
| [S7](#s7-print-preparation) | Print preparation | Medium | S1 |
| [S8](#s8-structural-margins) | Structural margins | Large | Each body's own item |
| [S9](#s9-finite-element-cross-check) | Finite-element cross-check | Large | S1, S8 |
| [S10](#s10-embossed-mark) | Embossed mark (stretch) | Small | S1 |

A new item takes the next number, S11.

S1 comes first, because every other item joins something to something. The bodies follow, S2, S4 and S5, each landing with its own margin from S8. S3 follows once two bodies meet. S7 and S9 work on the fused part. S6 and S10 can land whenever their dependencies have.

### S1. Closed bodies and one fused part

Each body closes into a solid. The hot wall and shell become the region between their two profiles, revolved, which the STEP report names as the writer's next extension. The channels, the turnaround and the volute passages become tubes subtracted from it, and the volute shells and print supports become solids of their own. One boolean union then makes the part, with the passages as voids. The same solid writes STEP and STL or 3MF, so the two cannot disagree. The experimental STEP writer moves into `exports.py` as part of this item, which the report recommends doing first.

The route is chosen by a trial on the shipped engine before anything is built on it: build123d over OpenCASCADE against manifold3d. The criteria are fixed before the trial runs:
- a valid result on the sixty-channel jacket with both volutes (`BRepCheck_Analyzer`, or a manifold mesh with no self-intersections);
- wall time and memory;
- installed size, since the desktop bundle carries it;
- whether the result keeps exact surfaces.

Two checks hold the fused part. Its volume and wetted area match the sum of its bodies less their overlaps, computed independently. A flood fill through the voids confirms every passage still connects its inlet to its outlet.

### S2. Feed and drain lines

The line beyond each volute is left to the CAD user today. This item draws it: a tube from each scroll throat along a path set by a direction, a clocking angle and a length, with no bend tighter than a set number of diameters, ending in an interface. The interfaces are a Grayloc hub, a flared-tube boss and a bolted flange. Their dimensions come from the fitting's own standard or catalog as data; NOVA does not invent them.

The wall thickness follows from hoop stress with the bend factor `Volute.hoopStressCalculator` already applies to the scroll. The line's pressure drop adds to the circuit's, so the reported inlet pressure includes it.

### S3. Blends between bodies

A union leaves a sharp re-entrant edge wherever two bodies meet: the volute against the shell, the line against the scroll, the flange against the line, a ring against the extension. A sharp edge concentrates stress and prints poorly. Each join gets a fillet whose radius is held between two limits: a stress concentration target from Peterson's factors for a shoulder fillet, and the largest radius the printer holds without support at the build angle.

NOVA can draw the fillet itself by the rolling-ball construction. Offset each surface by the radius and intersect the two offsets; that intersection is the path of the ball's center. Project it back onto each surface for the fillet's two edges, then sweep the arc between them. Under the B-rep route, OpenCASCADE's fillet on the fused edge is the alternative. It fails on some edges, and S1's trial should show how often. This is the hardest geometric item.

### S4. Interface flanges

The chamber meets an injector at its forward end, and on an engine with a bolted extension it meets the extension at its aft end. Each joint is a flange: a bolt circle, a bolt count and size, a raised face, a seal gland and machining stock on the sealing face. The bolts carry the chamber pressure acting over the seal diameter plus the seal's seating load. The gland is sized to the seal's own standard: AS568 for an O-ring, or the manufacturer's data for a metal C-seal or E-seal. The flange is checked by ASME BPVC Section VIII Division 1, Mandatory Appendix 2, which gives the bolt loads, the flange stresses and the rotation a seal tolerates (S8).

### S5. Extension stiffening rings

A thin extension can buckle under external pressure. At a sea-level start the bell runs overexpanded, so the attached wall ahead of the separation point sits below ambient pressure on the inside. Separation then moves asymmetric side loads along the wall as it travels. Rings stiffen the extension. Their spacing and section come from the buckling of thin truncated cones (NASA SP-8019), with each ring's moment of inertia sized to hold a node between bays.

NOVA already carries the inputs: the wall pressure along the bell, the Summerfield separation criterion (`separationPressureRatio`) and the radiative extension's shell temperature. The temperature matters because a ring runs cooler than the shell it stiffens, and the difference strains the joint.

### S6. Instrumentation ports

Test hardware needs pressure taps and thermocouple wells. They go on the volutes for the jacket's inlet and outlet state, on the lines, and through the shell into a channel. Each is a boss with a standard straight-thread port (SAE J1926, MS33649) and a drilled passage to the flow, placed by station and clocking. The boss joins the shell or scroll through a blend (S3). The passage has to clear the neighboring channels, which NOVA checks against the channel geometry it holds.

### S7. Print preparation

The fused part prints in one orientation, and each surface's angle to the build plate decides whether it needs support. NOVA already shapes the volutes for overhang and grows their supports (`inletVolutePrintability`, `outletVolutePrintability`). This item extends the overhang check to the whole part for a chosen build direction: it flags down-facing surfaces past the limit, then grows supports or reshapes where it can.

Every closed cavity needs a path for unfused powder to leave. The channels drain through the volutes, and any void that does not drain is flagged. Sealing faces and flange faces carry machining stock, and a datum feature gives inspection something to measure from.

### S8. Structural margins

Every body gets a margin of safety from a closed-form check. The factors of safety are inputs whose defaults follow NASA-STD-5012. The margins appear in the result table, each badged by its validation status like every other number there ([validationStatus.md](validationStatus.md)).

- **Hot wall.** The ligament between channels carries two loads. The coolant-to-gas pressure difference loads it as a beam across the channel width, and the through-wall temperature difference strains it thermally. Both read the yield strength and elongation curves `channelSizing` already interpolates. Cyclic life comes from Porowski's ligament model, which treats ratcheting, fatigue and tensile instability [1, 2], held against Quentmeyer's thermally cycled cylinders [3].
- **Closeout shell.** Hoop and axial membrane stress under coolant pressure.
- **Volutes.** The hoop check exists, with the toroidal crotch factor.
- **Lines.** Hoop stress with the bend factor, plus the bending stress at each bend from the line's own routing.
- **Flanges.** ASME BPVC Section VIII Division 1, Mandatory Appendix 2.
- **Extension and rings.** Buckling of truncated cones (NASA SP-8019) and of cylinders (NASA SP-8007).
- **Blends.** Peterson's stress concentration factor at the fillet radius, applied to the stress in the body the fillet joins.

Each closed form is validated against a worked example from its own source before its margin is reported. The sources are Roark's Formulas for Stress and Strain, ASME PTB-4 (the Section VIII Division 1 example problem manual) and SP-8019's design recommendations, each with its own test under `validation/`.

The hot-wall life is the check with test data behind it, and also the one most likely to be wrong. Porowski's comparison covers OFHC copper and NARloy-Z only. Cyclic data for an additively manufactured alloy is the gap.

Each body's check lands with that body. The shared machinery (the factor inputs, the table rows and the badges) lands with the first.

### S9. Finite-element cross-check

The closed forms treat each body alone. The fused part from S1 can be meshed with Gmsh and solved with CalculiX, both open source, under one load case:
- coolant pressure in the passages;
- gas pressure on the hot wall;
- the temperature field from the jacket solve.

Its stresses at the hot wall, the blends and the flanges are compared with S8's. Two unvalidated solutions that agree are a cross-check, not a validation. The nearest validation reference is Quentmeyer's cycled cylinders [3], whose geometry, loads and cycles to failure are published, solved the same way.

### S10. Embossed mark

A generated part should carry where it came from:
- the NOVA mark;
- the run's identity, a hash of its configuration;
- the date, the NOVA version and a serial.

These can also go in a Data Matrix code that a reader scans back to the configuration. The mark is raised or sunk on a chosen face, such as a flange face or the volute shell. Every NOVA body is a (u, v) grid, so a flat mark wraps onto a curved face in that face's own coordinates rather than being projected along one direction, which keeps characters on a steep flank from smearing.

The feature sizes start from about 0.5 mm stroke and 0.3 to 0.5 mm height or depth, to be confirmed on a printed coupon. A sunk mark must not cut into a wall's sized thickness, which S8's margin for that body checks.

The mark is the nozzle's characteristic net: the bell's wall and six Mach lines traced through the solved net, mirrored about the axis. Three right-running lines leave the wall at 0.1, 1.2 and 3.2 throat radii past the throat; three left-running lines leave the axis at 1.5, 4 and 8.5. A line that passes into the uniform core ahead of the exit plane carries on straight at its last slope, as a Mach line does in uniform flow. The start points are spread down the bell because lines that all leave the throat run together there at small sizes. The mark is one raised level of lines, with no shading and no lettering.

![The NOVA mark: the reference nozzle's bell and six Mach lines traced through its characteristic net](images/characteristicLatticeMark.svg)

Drawn from the reference nozzle, the mark's smallest size is 26 by 21 mm. At that size the Mach lines are 0.51 mm wide, the wall lines 0.71 mm, and the closest pair of lines in one family leaves 0.81 mm between them. The construction runs on any contour NOVA solves, so a part can carry this drawing or one traced through its own net.

---

## Across every item

Each item lands the way NOVA's other features do:
- configuration keys in the README's reference;
- fields in the GUI's Design form and a layer in its 3D view;
- tests that hold the geometry's closure and the margins' numbers;
- a validation statement in each new module;
- figures in `featureShowcase/`.

Every new body is optional and off by default, so a configuration that names none of them builds the nozzle it builds today.

---

## References

[1] Porowski, J. S., O'Donnell, W. J., Badlani, M. L., Kasraie, B., and Kasper, H. J.: *A Simplified Design Procedure for Life Prediction of Rocket Thrust Chambers*. AIAA Paper 82-1251, 1982. <https://ntrs.nasa.gov/citations/19820051552>

[2] Porowski, J. S., Badlani, M. L., and Kasraie, B.: *Development of a Simplified Procedure for Thrust Chamber Life Prediction*. NASA CR-165585, 1981. <https://ntrs.nasa.gov/citations/19820013379>

[3] Quentmeyer, R. J.: *Experimental Fatigue Life Investigation of Cylindrical Thrust Chambers*. NASA TM X-73665, 1977. <https://ntrs.nasa.gov/citations/19770024295>
