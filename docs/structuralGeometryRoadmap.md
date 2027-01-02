# Structural Geometry Roadmap

The work that takes NOVA from the flow path of a nozzle to a complete part: the structural bodies around the flow path, the blends that join them, a first structural assessment of each, and an export that makes the whole one solid, ready to print or to open in any CAD package. Each item says what it is for, what it would take and what it depends on. Items keep their number when others close, so a reference to S3 stays good. This is a plan, not a schedule.

---

## The end product

One solid per part, holding the flow path NOVA builds today and the structure around it: the jacket with its closeout, the volutes with their lines and interfaces, flanges at each end, rings on the extension and bosses for instrumentation, blended where they meet and marked with where they came from. It writes to STEP for drawings, inspection and anyone who needs to edit it, and to STL or 3MF for print preparation, without a pass through a CAD package.

LEAP 71's computationally generated engines show the kind of end product: one printable body with its manifolds, flanges and structure grown in. Their kernel, PicoGK, builds geometry in voxels on OpenVDB. NOVA builds each body as an exact surface placed from the solved flow and joins the bodies, which keeps the surfaces NOVA already writes to STEP. The route differs; the end product is the same kind of thing.

## Where NOVA stands

- **Bodies.** The hot wall and shell are revolved profiles, as is the shroud that carries the jacket along each flare's climb into its volute. The channels, a multi-pass jacket's return bends and its inlet manifold's ports, the split channels, the volute passages, the volute shells and their print supports are cross sections swept along paths, each a structured (u, v) grid of points.
- **Export.** `exports.py` writes each body as its own STL and its own STEP file, in millimeters and in one frame. The STEP files hold exact surfaces (`stepWriter.py`): the hot wall as a surface of revolution, the jacket between the hot wall and the shell as a solid of revolution, and every swept body as a solid bounded by a B-spline surface through its grid. A channel is a tube capped flat at both ends, as are a return bend and a port; the volute passages and the print supports close on themselves; each volute shell holds its passage as a void; the shroud is a solid of revolution sharing the jacket's end face. OpenCASCADE reads each body back valid, with areas and volumes matching closed forms and independent integrals to about 1e-9. With `fusedPart` on, the run joins the jacket, the shrouds, the volutes and the passages into one solid besides, written as STEP and STL (S1). The part is then checked for printing in a chosen build orientation (S7).
- **Interfaces.** A volute can carry a line from its throat to a Grayloc hub, a flared-tube end, a bolted flange or a plain stub (S2). The jacket's ends can carry the flanges it bolts to its injector and to an extension by (S4). A test article can carry bosses for pressure taps and thermocouples on any of them (S6). A fillet can run along every corner where these bodies meet (S3).
- **Structure.** The volute wall is sized by hoop stress against the alloy's yield curve at the coolant temperature, with a toroidal crotch factor (`Volute.hoopStressCalculator`), and a roofed circular wall by the bending its roof carries (S8). The shell is the passage offset by that thickness along the passage's own normal (`geometryTools.offsetSweptSurface`), and mitered where the area law kinks at a ring's tongue and throat and at a squircle's corner, so it holds the sized thickness square to the surface at every grid point. An offset in each section's plane would leave it thinner by the cosine of the passage's lean: 0.971 of the 1.0 mm floor on the NOVA nozzle's outlet volute, where the passage leans 13.9 degrees. Between sections the cubic fit of the STEP surfaces rounds the area law's kink at the tongue, where one section step can halve the area, and the wall between the fitted surfaces comes in under the floor there: 0.976 to 0.997 mm on the six cooling showcase engines and two small runs. That gap halves each time the section count doubles. Each print support's wall takes a width per section (`inletVoluteSupportThickness`, `outletVoluteSupportThickness`) and reaches that far into the volute wall, so it must be thinner than the wall. The hot wall's thickness is an input (`hotWallThickness`); the shell's is set at each station of the jacket, uniform, read off a profile or sized to the ring check (S12). Every body, the hot wall included, carries margins against NASA-STD-5012C's factors (S8). The hot wall's life under repeated firings is not written yet.

## Geometry route

Joining bodies needs booleans, which NOVA does not have. Three routes are credible: a B-rep kernel, a mesh boolean library and an implicit kernel. The implicit route makes blending trivial, but it gives up the exact surfaces NOVA already writes and validates, and with them the STEP output. The other two were measured against each other on two engines ([geometryRouteTrial_2026-12-13.md](reports/geometryRouteTrial_2026-12-13.md)), and S1 builds on the B-rep route.

| Route | Joins and blends | Output | Measured cost |
|---|---|---|---|
| B-rep: OpenCASCADE through OCP | Exact booleans and native fillets | STEP, and STL or 3MF by tessellation | Boolean about 80 s on the sixty-channel jacket with both volutes, peaking near 4 GB; 171 MB installed, 46 MB in the desktop zip; 2.1 s to import |
| Mesh: manifold3d | Robust, fast booleans on closed meshes; every blend must be drawn as its own surface | STL or 3MF only | Boolean about 7 s on the same jacket, peaking below 1 GB; 3 MB installed; 0.01 s to import |
| Implicit: voxels on OpenVDB, as PicoGK | Smooth blends by construction; marks and lattices are easy | Mesh only; the voxels must resolve the thinnest wall, so memory grows quickly with part size | Discards NOVA's exact surfaces |

Both measured routes fused both engines into one valid solid. OpenCASCADE is the only one that keeps the exact surfaces the STEP output needs, and the mark of S10 is a feature of that exact solid. It is driven through OCP alone: build123d adds 137 MB and seven seconds of import for conveniences NOVA does not use. Its answers depend on how the bodies' faces enter it, and its own validity check passed a part whose channels never broke into their volute; manifold3d was right in every case the trial ran, so it goes beside OpenCASCADE as the check on every fused part.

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
| [S11](#s11-pointed-arch-crown) | Pointed-arch crown | Closed | S7, S8 |
| [S12](#s12-closeout-that-follows-its-load) | Closeout that follows its load | Medium | S1, S8 |
| [S13](#s13-crown-thickened-toward-its-apex) | Crown thickened toward its apex | Medium | S7, S8 |
| [S14](#s14-wall-temperature-over-a-wide-channel) | Wall temperature over a wide channel | Medium | S9 |
| [S15](#s15-ribs-sized-to-their-load) | Ribs sized to their load | Medium | S8, S9 |
| [S16](#s16-channels-mouth-into-a-volute) | Channels' mouth into a volute | Medium | S1, S9 |
| [S17](#s17-structural-jacket-of-a-second-alloy) | Structural jacket of a second alloy | Large | S1, S8, S12 |

A new item takes the next number, S18.

S1 comes first, because every other item joins something to something. The bodies follow, S2, S4 and S5, each landing with its own margin from S8. S3 follows once two bodies meet. S7 and S9 work on the fused part. S6 and S10 can land whenever their dependencies have.

### S1. Closed bodies and one fused part

Each body is a solid in a run's export. The jacket is the region between the hot wall and shell profiles, revolved (`stepWriter.writeRevolvedSolid`). The channels, the return bends, the ports and the volute passages are the solids subtracted from it, and the volute shells, holding their passages as voids, the print supports, the shrouds and the port collar are solids of their own (`stepWriter.writeSweptSolid`, `stepWriter.writeRevolvedSolid`). With `fusedPart` on, one boolean union then makes the part, with the passages as voids, and the part writes STEP for CAD and STL for printing (`fusedPart.py`).

Every offset that builds one surface from another runs along that surface's normal where it has one, and is mitered where it creases. A revolved offset does so already, since the normal of a meridional profile is the normal of the surface it revolves into; the volute shell does so through `geometryTools.offsetSweptSurface`. Every print support is a closed section of the width asked of it, so every body is a solid the union can take.

The kernel is OpenCASCADE through OCP, with manifold3d beside it, both under an optional `cad` extra imported inside the export function ([geometryRouteTrial_2026-12-13.md](reports/geometryRouteTrial_2026-12-13.md)). The part is built this way:
- **Both kernels take the same surfaces,** the fits each body's own STEP file carries. OpenCASCADE's part is the STEP file. manifold3d's is the STL, at a chord of 0.02 mm, and it carries every feature the exact solid does, S3's blends among them, since each is a body both kernels fuse.
- **No body shares a face with another where the exact kernel would have to find it.** OpenCASCADE's boolean returns a wrong answer without an error on surfaces that coincide or nearly do: the jacket joined to its outlet shroud came back as the jacket alone. Bodies of revolution that share an edge are spliced into one outline, meshes that share a face are stitched, and a channel that opens through the jacket's end face is carried on smoothly past it.
- **A section with corners enters as one face a side, each on a surface of its own,** since the boolean does nothing, and says nothing, on a face with a crease in it, and loses about one crossing in fifty between faces that share a creased surface.
- **The joined metal is held to the mesh kernel's size and closed surfaces before anything is cut from it.** Where two rings' seams stand in one plane and cross at a small angle, the boolean can drop a piece and say nothing: one fillet beside the inlet volute cost the part 660 cm³. It can also leave a hole through a joint that has none, or an edge loose in a face. A fillet of 40 mm³ on 25 million shows in neither the volume nor the surfaces if it goes missing, so every body that shows on the mesh kernel's metal has to show on the exact one. The metal is joined all at once, and again with the seams turned to other places round the axis where the two kernels differ by 0.1 percent, by a surface or by a body, or the exact kernel finds its own shape unsound. After that it is joined a body at a time. Each step is held to the mesh kernel's union of the same bodies, and one that comes out wrong is done again with that body's seam elsewhere, if it is a ring. Where that does not help, or the body has no seam to move, it is joined to a body it touches first and the two to the rest. The shipped engine with its lines and fillets on takes this path: its inlet line leaves the manifold past the edge of the roof, and with the manifold in place the kernel finds only one side of the crossing between the line and its fillet.
- **One pitch of passages is joined once, held to the mesh kernel's, and turned.** Two round passages that cross on their axes, as a port and its channel do, are where the exact kernel most often fails; the join is tried again with the section seams moved round until it is right. The pitches are then cut ten at a time. On the shipped engine without its roofs, skirts and datums that holds the peak to 3.3 GB, where one cut takes 7.4 GB.
- **A jacket with nothing but cornered channels is cut once and sewn.** One wedge of it, between the middles of two lands, loses its one channel, and its copies are sewn round the axis. The SSME-like example's 390 rectangular channels take half a minute this way; cut from the whole jacket they ran past forty minutes.
- **The export runs in a process of its own,** for about nine minutes on the shipped engine with six logical processors.

Five checks hold the part, and one that fails any of them is not written:
- The coolant's passages form one network where a volute gathers the channels and one per pitch where none does.
- The passages reach the outside at the channel mouths the design leaves open and nowhere else, counted from Euler characteristics, so a leak shows however small it is.
- The two kernels' parts are each one solid with the same closed surfaces and the same Euler characteristic on each. With the mesh kernel's passages in one network this says the exact part's are too. Where they differ the mesh is refined first, to 0.005 mm at most, since chords open slivers between surfaces that graze.
- Their volumes and areas agree once the mesh part has back what its chords lose: to 3.5e-5 and 1.6e-4 at worst on the six shipped and example engines.
- The STEP file, read back, is the part the checks ran on, and the STL shares every edge between exactly two facets.

| Engine | Mass [kg] | Closed surfaces | Volume, mesh over exact | Time [s] | Peak memory [GB] |
| --- | --- | --- | --- | --- | --- |
| NOVANozzle | 89.52 | -120 and 0 | -1.6e-5 | 529 | 5.2 |
| novaSinglePass | 17.40 | -120 and 0 | +3.5e-5 | 170 | 2.0 |
| keroloxF1 | 3344.4 | -180 | -1.7e-6 | 174 | 3.7 |
| hydroloxVulcain | 116.01 | -360 | -2.7e-5 | 154 | 1.8 |
| methaloxBooster | 60.17 | -480 | -1.6e-5 | 495 | 5.7 |
| ssmeNozzle | 206.93 | -780 | +2.3e-6 | 226 | 3.3 |

The surfaces are given by their Euler characteristics: the outside first, then the coolant cavity where the volutes seal it. The shipped engine's time is on six logical processors, the examples' on ten. Five runs with squircle volutes pass as well, the shipped engine with a squircle outlet among them, in 97 to 350 s at up to 5.4 GB.

The part has three limits. A volute without a line (S2) is sealed at its throat, so the coolant cavity of an engine with two such volutes is closed. A cutwater scroll is refused, because the part closes each volute into a ring. A volute's internal print support runs the width of its bore and walls the outer half of it off from the channels, so a part with one is refused. The squircle section exists to print without internal supports, and the fused part takes none: its print supports stand outside it, to be removed after the build (S7).

The trial found bodies NOVA did not build, without which the shipped engine's passages fell into 62 networks rather than one and its channel mouths lay flush with the jacket's aft face, leaving double faces in the B-rep part. The fused part then found the fourth. S1 builds them:
- **Shroud.** The jacket carried along each flare's climb into its volute, revolved: it starts on the jacket's own end face, stands the hot wall and the shell off the channel's surface as the STEP export fits it, never thinner than the jacket's depth and never inside the gas wall, and closes the channel in to a hot wall past its end, inside the volute's bore, where the passage cuts it open (`nozzleVolutes.shroudOutline`). Each climb is swept on stations of its own, at least eight, so the fitted channel follows the fillet and flare rather than bowing off them between two or three stations; the jacket keeps the stations it is solved on (`regenChannels.interfacedStationFractions`). With the shell at a uniform 2 mm the shipped engine's channel stands, as drawn, 0.97 mm at its nearest from the shroud's gas side, 1.97 mm from its shell side and 1.00 mm from its end, where 1, 2 and 1 are asked.
- **Inlet manifold.** A one-and-a-half-pass jacket's inlet volute is a ring scroll of circular section on the shell over the down channels' forward ends, its sections growing square to the shell, its bore lifted off it by half its wall, its throat set by `inletManifoldVelocity` (31.2 mm at 30 m/s on the shipped engine). Each down channel reaches it through a port square to the wall, 0.95 of the channel's bore. The metal ahead of a down channel's forward end, where the up channels widen toward its line, closes it; the build refuses one thinner than the clamped-plate thickness over the port or the volute's minimum wall (4.2 mm on the shipped engine, against 1 mm). A two-pass jacket's manifold would sit beside the outlet volute's climb at the injector end and is not built.
- **Return bends.** Each down channel turns into the up channel beside it through a 180 degree bend of the channel's bore at the aft end, its centerline radius half the pitch, so the families are equal in number and no ring, port or end plate is needed (`turnaround.py`). Both channels end where the bend starts; the metal between its crown and the aft face is sized as a clamped plate over the bore, 2.2 mm on the shipped engine, and the bend loses 2.0 kPa there, by Idelchik's smooth-bend coefficient.
- **Port collar.** Where the inlet manifold's scroll is small, its wall meets the shell in a strip no wider than a port, and the ports broke through beside it in 30 places on the shipped engine. A revolved ring of metal, a wall wider than the ports each side, closes them in between the shell and the scroll (`nozzleVolutes.manifoldCollarOutline`).

A multi-pass jacket's shell closes in the larger of its two families at each station. On the F-1-like example the last down channel is 3 mm larger in radius than the up channel beside it and stood 1 mm out through a shell that followed the up channels alone.

The squircle volute's sections start away from the line the channels break in along; a circle's start on its outer side already. The volutes stand 5 mm of flare off the wall on the example engines and on the shipped engine's inlet. The shipped outlet volute's flare climbs at 45 degrees to print (S7) and runs 8 mm to leave room for its roofed wall (S13), and its scroll sits at a radius of 100 mm, 4.8 mm clear of the wall.

### S2. Feed and drain lines

A line runs from each scroll's throat to the fitting the rest of the feed system meets ([feedLines.py](../src/NOVA/feedLines.py)). `inletLineFitting` and `outletLineFitting` name the fitting, and `off`, the default, draws no line.

- **Joint.** A ring scroll's flow splits at its throat, so a line that holds the scroll's velocity has twice the throat's area, a bore sqrt(2) times as wide. It is too wide to end inside the scroll, so its end is a ball of its own radius resting on the ring's inner line, which reaches no nearer the jacket than the scroll does. A narrower line ends inside the bore. One within 7 percent of the scroll's bore would graze it along both sides, so it narrows to the edge of that band where it joins.
- **Route.** The line leaves in the throat's meridional plane at `LineLean` from the radial, turns once through `LineTurn` toward `LineClocking` on a centerline of `lineBendRadius` bores, and runs straight for `LineLength`. With no lean given it leaves at the overhang limit toward the build direction, so nothing inside it needs a support. A line that would run into the nozzle, its own scroll or the other line is refused.
- **Wall.** The mean stress across it, with the factor the inner side of a bend adds, at the pressure of the line's fitting. It is sized to the least stress `voluteFOS` and the factors of safety allow (S8).
- **The joint's wall.** The line opens a hole in the scroll as wide as itself, and the metal near the opening carries what the pressure puts on it. Where the scroll's own wall cannot carry it, the line's wall is thicker where it joins, sized by the area-pressure balance to the same stress (S8); beside a roofed scroll's uniform wall the balance holds at the line's own, and beside the thinner tapered one (`voluteRoofWall`) it does not. It stays thick through the crotch and as far past the scroll as that balance counts it, then tapers back. The scroll's own wall is left as it is.
- **Fittings.** A Grayloc hub, a 37 degree flared end, an ASME B16.5 welding neck flange of class 900 or 1500, or a plain stub. Their dimensions are data, 106 sizes in [lineFittings.json](../src/NOVA/assets/lineFittings.json) with the source of each ([references_feedLines_2026-12-19.md](references_feedLines_2026-12-19.md)). With no size given NOVA takes the smallest whose bore takes the line and whose published rating, which MS33656 does not give, is at least its pressure. A rating is for the steel its source names, not for the part's alloy. The surfaces that seal carry `printMachiningStock`; a thread and a hub's seal seat are cut after the build.
- **Pressure.** The line loses a stub-in tee's head where it joins, a bend's and its own friction. The pressure at an inlet's fitting is the scroll's plus the loss, and at an outlet's the scroll's less it. The loss is unvalidated: no measurement of a line printed into a ring scroll was found.

In the fused part the lines' walls and fittings join the metal, their bores the passages, and a flange's bolt holes are cut. Each line opens the circuit to the outside once, which the opening check counts. The datum report gives each fitting's face, the place the rest of the feed system is built to.

On the shipped engine with a Grayloc hub on each line:

| Line | Hub | Bore | Wall | Wall at the joint | Length | Velocity | Loss | Pressure at the hub |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Inlet | 2 XS 2GR20 | 49.3 mm | 3.42 mm | 6.32 mm | 204 mm | 24.0 m/s | 55 kPa | 12.07 MPa |
| Outlet | 3 STD 3GR27 | 77.9 mm | 4.89 mm | 9.50 mm | 286 mm | 73.3 m/s | 41 kPa | 10.95 MPa |

The circuit itself loses 1011 kPa. The part passes every check at 97.9 kg, 8.4 kg more than without the lines, and prints at tilt 0 with nothing inside to support. Outside, 125 cm^2 needs supports: the shoulders the clamps bear on, which face the plate at 25 degrees, and the undersides of the two lines.

![The shipped nozzle with its feed and drain lines, and the three fittings](../featureShowcase/feedLines.png)

What is left:
- **Supports under a fitting.** A hub's shoulder stands up to a meter above the part below it. A cone of metal under it, machined away with the stock, would print without the support.
- **Cutwater scrolls.** Neither a line nor the fused part takes one: both are drawn for a ring.

### S3. Blends between bodies

A union leaves a sharp corner wherever two bodies meet: a volute against the shell, a line against its scroll, a fitting against its line, a ring against the extension. A sharp corner concentrates stress and prints poorly. `blends` rolls a fillet into each ([blends.py](../src/NOVA/blends.py)). It is off unless a configuration names it.

Each fillet is what a ball leaves as it rolls along the corner, drawn as a body of its own that both kernels fuse with the metal before the passages are cut. Neither kernel has to find an edge and round it, so the two still build the same part and still check each other. A volute's sections lie in planes through the axis, so the ball beside one is stood in each section's own plane. Beside a line it is stood in half planes through the line's axis. A line wider than its scroll has a corner that runs down the scroll's side, which no such plane cuts square, so there the ball is followed along the corner in space, down onto the jacket and up the other side. The fillet's arc runs into each surface at 5 degrees instead of tangent to it, because the kernels lose a tangent crossing.

Its edges are sunk a few hundredths of a millimeter, and two straight sides run from them to a point deep in the corner. All of that has to follow the metal closely between the places the ball is stood at. An edge or a side that comes out leaves a slit behind it, which each kernel closes or not by its own rounding. The ball beside a volute is therefore stood in sections of the surface the kernels build, drawn to 0.01 mm, and at more places wherever an edge or a side comes within 0.02 mm of the open. The jacket's outline is drawn as finely, on the curve the kernels pass through its stations: straight lines between them lie up to 0.9 mm off that curve at the shipped engine's throat. In a narrow corner, where straight sides from the usual depth run too close to the surface, the edges are sunk by up to 0.4 mm. Two surfaces meshed to 0.01 mm, as the part is once the kernels differ, cannot stray that far apart. A corner can also jump. The shipped engine's outlet volute sinks its 45 degree flat through the jacket's 45 degree shoulder, and within half a degree round the axis the corner goes 8 mm from the shoulder's foot to its top. There is no corner in between to round, so the fillet stops with a flat end a step short of the jump and starts again past it. It stops as well where it would stand less than 0.03 mm over its corner. A surface drawn across the jump buckles, and the exact kernel cannot close the curves a buckled face cuts. On the example engines a fillet stops twice round its volute at the most, and the corner is left sharp for 3 to 11 mm at each. All of them join at the first attempt. So do 40 scrolls sunk through a shoulder, 24 at other heights, rates and radii and 16 nudged by a rounding error.

The radius leaves no more than `blendStressFactor` of the corner's stress concentration, 2 by default. Peterson's charts cover a flat bar with a square shoulder, and the corners here are open 50 to 155 degrees, so the factors come from a finite-element solution of a wall on a thick body that repeats the charts' bar within 5 percent ([validation/blends](../validation/blends/README.md)). A fillet that faces the plate past the overhang limit stops at half the largest hole that prints without support. None is drawn under 1 mm. `blendRadius` sets one radius for all.

A roofed bore's apex, which S13 left sharp, is rounded the same way: to the factor over the stress its crown was sized to, or to the largest arc that prints. An extension's rings carry the fillet at their feet in the extension's own section.

On the shipped engine with a Grayloc inlet, a flanged outlet and both interface flanges, 12 fillets of 1.0 to 3.2 mm add 40 g. The volutes' own reach the factor of 2 at 1.0 to 2.6 mm. The outlet line's stops at what prints, 3.2 mm, and leaves 2.3. The outlet bore's apex stops there too and leaves 3.3. The corner under the injector flange lies inside the outlet volute, so it takes none. The walls at their allowable stress could be loaded 1524 times at the worst of them, with NASA-STD-5012C's factors on fatigue in the number, and `firingCycles` gets a margin against it.

![Cuts through the filleted corners, and what each fillet leaves of its corner's stress](../featureShowcase/blends.png)

S9's solution of the fused part puts the crotch of the outlet line on its volute, where the pressure bends both shells, at 158 MPa against the 271 of the factor times the wall's stress. The same solution puts the outlet volute's forward fillet at 343 MPa against 237, because the pressure bends the neck it stands on, taken there as 3 mm thick (S16).

What is left: the thermal strain in a fillet between a cold scroll and a hot shell, 0.56 percent on the outlet volute's aft side. A Grayloc hub's shoulder is its clamp's seat and stays sharp.

### S4. Interface flanges

The chamber meets an injector at its forward end, and on an engine with a bolted extension it meets the extension at its aft end. `injectorFlange` and `extensionFlange` draw the flange at each joint and size it ([interfaceFlanges.py](../src/NOVA/interfaceFlanges.py), [boltedJoint.py](../src/NOVA/boltedJoint.py)). Both are off unless a configuration names them.

What stands at an end decides the flange's shape. At a plain face, as at the shipped engine's aft end, a *collar* stands round the shell with its gland and bolts outside it. Where the channels climb out of the jacket into a volute, the gas side's own line runs on inside the volute as a *neck*, to a face past everything the volute has there. An end the channels open through takes no flange, since a manifold has to gather them first. A neck toward the injector is taken to be filled by the injector's body, and has to be: by a fin's estimate it would pass the wall's 800 K limit within 8 mm of its root in GRCop-42, and within 2 mm in Inconel 718, if it stood bare in the shipped engine's chamber. A neck toward the extension stands in the gas with no coolant behind it, and is left out where a fin's estimate of its temperature passes the wall's limit; an inlet volute that hangs back over the jacket leaves the end plain, and then a collar fits.

The ring is the integral flange of ASME BPVC Section VIII Division 1, Mandatory Appendix 2, whose hub factors are solved from the appendix's equations. A collar's ring stands on a shell only 2 mm thick, which alone would ask for a ring twice as thick; the ribs under the shell bend with it as one T section, and the appendix is given the plain cylinder that is as stiff in bending and in hoop. The bolts carry the gas's pressure over the seal, what is given from outside and the seal's own seating load. Their preload, its scatter and their margins follow NASA-STD-5020B. The gland is Technetics' for a metal C-ring or Parker's for an O-ring. Of every bolt size and count that holds, NOVA takes the one whose ring has the least metal.

The method repeats a published worked example within 0.4 percent. Finite elements put the stress it sizes by at 0.95 to 1.11 times theirs on tapered hubs and ribbed walls, and at 1.26 and 1.72 times on the two sections drawn with a cone behind the ring ([validation/interfaceFlange](../validation/interfaceFlange/README.md)). The solution turns some rings farther than the method, so the turn is held under the seal's 0.3 degrees by an allowance of 1.2.

The flange is drawn as printed. Its back is a cone at the overhang limit, the face carries the machining stock, and each bolt hole is blind, at its tap drill, with a cone for an end so that it prints with the face on the plate. A volute's shell can reach over the cone and shut a hollow in behind the ring, so the cone's foot moves up the jacket's outline until a search of the section at 48 clockings finds none. Where two shells graze between those clockings a hollow a fraction of a millimeter across can still stand; the fused part fills any under 1 mm^3, in both kernels, and its report counts them. The gland, the raised land and the threads are cut after the build, and the results give their dimensions.

On the shipped engine with both switched on, the injector's joint is 12 M14 bolts on 213 mm through a 48.5 mm ring, for 201 kN, and the extension's 14 M6 on 701 mm through a 12.5 mm ring, for 9.5 kN. They add 23 kg to a part of 89.5 kg, most of it because the alloy yields at a third of what a flange steel does. The part fuses with every check passed and prints with no support.

What is left: the preload's change as the joint cools and heats, which NOVA does not count; an E-ring, whose catalog was not found; and a bolt in shear, for a joint that carries thrust across its face.

### S5. Extension stiffening rings

A thin extension can buckle under the air outside it. At a sea-level start the bell runs overexpanded, so the wall ahead of the separation point sits well below ambient on the inside, and the separation puts a side load on the wall as it travels. `extensionRings` puts rings round the radiation-cooled extension that hold it round ([extensionRings.py](../src/NOVA/extensionRings.py)). It is off unless a configuration names it.

The pressure at each station is the most it carries through a start and a stop: the ambient less Schmucker's separation pressure where the exhaust reaches it at full chamber pressure, 0.3 of the ambient where it never does. A bay between two rings is a cone held round at its ends, by NASA SP-8019 with its knockdown of 0.75 and joined to the hoop's yield. The bays are as long as leaves each the same margin, and there are the fewest that hold. Each ring is a blade square to the axis, stiff enough not to buckle in its own plane under half a bay's pressure to either side.

The side load sets most blades. Its peak is Schmucker's with the separation displaced over half the way round, counted twice because it comes suddenly. The shell takes a share by carrying it to the joint and the other rings, which leaves a ring as little as a tenth of what it would bend by alone. The results give the force and the moment the joint to the jacket has to take, which is what `extensionFlangeForce` and `extensionFlangeMoment` ask for.

Everything is worked out at the shell's own solved temperature, as it is at shutdown. A ring radiates from both faces and runs up to 320 K cooler than its shell. The mismatch at a start, with the ring cold and the shell hot, is held against the alloy's elongation.

The bay formula is held to 36 cylinders collapsed in 1934, of which one falls under it by 1 percent, and the rings' to 20 framed cylinders of 1935, of which none does. Finite elements of three ringed extensions put the greatest stress at a ring's edge at 0.95 to 1.28 times the formula's, which an allowance of 1.3 covers ([validation/extensionRings](../validation/extensionRings/README.md)). The side load is calibrated on the J-2S and not validated.

On the methalox booster example, whose extension of C103 ends at 0.47 m radius, a 1.5 mm shell takes 5 rings of 2.1 to 3.0 mm by 21 to 31 mm, 7.9 kg on a shell of 21.2 kg. At 1 mm it takes 13, 13.0 kg on 14.1 kg. The kerolox F-1 example's 1 mm shell, 1.7 m in radius at the exit, is too thin for any number: NOVA draws none and names the 3.3 mm that rings can hold.

The extension is a part of its own alloy, so it is not fused with the jacket. NOVA writes it with its rings as one solid, `Extension.step` and `Extension.stl`, and draws it in the 3D view.

What is left: how the extension is made, since its rings overhang squarely and no print check covers it; the weld or braze of a ring; creep; and a vibration check.

### S6. Instrumentation ports

Test hardware needs pressure taps and thermocouples. `instrumentPorts` lists them ([instrumentPorts.py](../src/NOVA/instrumentPorts.py)): on the volutes for the jacket's inlet and outlet state, on the lines, and through the shell into a channel. Each is a boss with a straight-thread O-ring port (SAE J1926 or MS33649) in its face and a small hole to the coolant. None is drawn unless a configuration names it.

The configuration gives the body, the clocking and, for a channel, the station; NOVA finds the rest. The boss's axis passes through the middle of the passage it reads and leans off radial by the least that prints without a support, 45 degrees on the shipped engine. Its foot is a plane along the wall, just deep enough to be inside the metal all round. Its face is the nearest that leaves 2 mm of metal between the port and every passage, a hole two diameters long and 4 mm of clear boss under it. The hole keeps `infillThickness` from every passage but its own, and the space in front of the face is kept free for the fitting. A port with no such place is left out and the run says why. The throat is the tightest place for one: the wall there curves up on both sides of the boss, and a foot in one plane stays inside it only under a small one. On the shipped engine that is SAE size 2 or MS33649 size 4 at the most, on bosses 17.1 and 18.5 mm across; 10 mm aft every size to 5 fits.

The part carries each boss as printed, as it does a flange: machining stock on the face, and the hole at its tap drill with a cone at its bottom. The results list the thread, the counterbore and the face's place and direction for whoever cuts them.

They also give what each port should read, the solution's own pressure and temperature there. A wall tap reads high, by up to 7.4 times the wall shear beside it in the largest measurement found (McKeon and Smits, 2002). On the shipped engine that is 1 kPa in a volute, and in a channel 0.1 kPa in the bell and 80 kPa at the throat, of 12 MPa.

On the shipped engine with both lines and both flanges, twelve ports on the volutes, the lines and the channels fuse into the part with every check passed and none asks for a support. They add 0.6 kg. With `blends` on, a boss takes a fillet round its foot (S3). Where a boss straddles the edge of a scroll narrower than itself, the fillet follows the corner down the scroll's side. A boss whose side a line passes within a few millimeters of takes none, as no ball fits between the two.

![Three ports cut through their axes, and how far a tap reads high](../featureShowcase/instrumentPorts.png)

What is left: a thermocouple's well, a closed end in place of the open hole, for a coolant that must not reach the fitting; a foot that follows the wall, for a larger boss at the throat; the metric port, ISO 6149; and how fast each instrument answers.

### S7. Print preparation

The fused part prints in one orientation, and each surface's angle to the build plate decides whether it needs support. Every support stands outside the part and is removed after the build: the internal supports a circular volute can grow (`inletVolutePrintability`, `outletVolutePrintability`) stay out of the fused part. A passage wall cannot take a support that comes out again, so it has to print as drawn.

**The print check** ([printPreparation.py](../src/NOVA/printPreparation.py)) reads the fused part's mesh once its other checks pass, in the same process and in seconds. The build orientation is an input: `printTilt` is the angle between the nozzle axis and the build direction, 0 with the exit plane on the plate and 180 with the forward end on it, and `printClocking` the side that turns toward the plate as the part tilts. The limits are inputs too, with the general L-PBF rules of NASA MSFC as defaults (Gradl, AIAA liquid rocket engine training, 2020, NTRS 20205004976, slide 18): `printOverhangAngle` 45 degrees, `printUnsupportedHole` 0.250 in and `printSmallestHole` 0.030 in.
- **Overhangs.** Facets that face the plate past the limit gather into regions, each on the outside or on a passage wall; the mesh kernel keeps the body each facet came from. A region's width is twice the greatest distance from a point of it to its edge, which on the crown of a horizontal round hole of diameter D is 2 D sin(limit / 2). A region no wider than the largest unsupported hole's crown prints as drawn. A wider one outside needs a support; a wider one on a passage wall will not print, and the run warns once for each body where that happens.
- **Drains.** Each coolant network reaches the outside through a channel mouth or holds a volute, whose line (S2) is its way out where one is drawn. A network with neither is a sealed cavity full of powder. So is a pocket, a cavity with no passage's wall in it, left where the metal bodies meet round a gap.
- **Narrowest passage.** Each passage's section at every station, against the smallest hole.

The report's `print` entry holds the results, `<name>PartOverhangs.stl` the facets that need action (attribute word 1 on a passage wall), and the GUI's Print overhangs view draws them on the part standing on its plate. The check is unvalidated: its geometry reproduces closed forms to 0.5 percent, and no part it passed or flagged has been compared with a build.

**Shaping and supports.** Four more pieces make a part printable and say what printing it takes:
- **Roofs.** A volute whose printability is `roof` has the crown of its bore and of its shell pointed at the build direction once the scroll is sized: the two lines tangent to the section at the overhang limit either side of it, meeting at an apex (`printPreparation.roofSection`). A circle becomes the squircle's teardrop, and any section takes one. The roof is drawn in each section's meridional plane, so it asks for a build along the axis, `printTilt` 0 or 180. The area law and the hoop wall are the section's own: the roof adds void the scroll's sizing does not count, and its flat faces carry the pressure in bending, which is S8's to check.
- **Skirts.** With `inletVoluteSkirt` or `outletVoluteSkirt` on, each section of that volute's shell runs down to the jacket along its own tangent at the overhang limit, on the side away from the axis, and the space between that line, the section and the jacket is metal (`printPreparation.skirtedSweep`). The line is the shallowest that prints, so the skirt is the least metal that holds the section up. It takes the place of a support that would stand on the part and be cut away. It is part of the shell's own sections, because a second body would leave the shell along a tangent, where the exact kernel's boolean fails without saying so; its foot runs on down the middle of the jacket, so the two join across the jacket's outside alone, and the skirt ends 30 degrees up the section past its innermost point, which fills the crevice there that a port collar could otherwise close into a pocket. Where the jacket falls toward the axis under the scroll, as it does on the forward side of the shipped engine's inlet manifold, the two surfaces part sooner, and the skirt ends where the section stands 4 mm off the jacket, or four fifths of the way to where it would have ended on a section too small for that. That leaves the space under the roof's inner face open, with room under the skirt's end for a fillet. The foot leaves the middle line for that end at the point nearest it, which lies between the jacket's stations, so the skirt's edges run smoothly round the jacket as the scroll shrinks. Like a roof it asks for `printTilt` 0 or 180. A scroll whose skirt would miss the jacket hangs over the plate, where its supports can stand, so it gets none and the run says so.
- **End faces.** Each straight end face of the jacket that no shroud starts on and no channel opens through is squared to the axis by a ring of revolution that shares it, and carried out by `printMachiningStock`. A bell's jacket ends on the normal from its last wall station, 9 degrees off radial on the shipped engine, so without the ring the face on the plate touched it along its inner edge only. No standard sets a machining allowance for powder bed fusion, so the stock is 0 unless set.
- **Supports.** Under each outside region that needs one, a column drops from each facet down the build direction to the part below or to the plate, cast against the part's mesh. `<name>PartSupports.stl` is their envelope; the report gives its volume, its footprint on the plate and on the part, and the tallest column.

**The shipped engine prints standing on its exit plane.** Both its volutes carry a roof, and its outlet flare climbs to the volute at 45 degrees (`outletVoluteTilt`), so its channels reach the volute with no horizontal run. Both volutes stand on skirts. With the fused part on it prints with no support anywhere, inside or out, at 89.5 kg with its datums and 1 mm of stock on each. Without the skirts the two shells need 384 cm^2 of supports that stand on the part, up to 477 mm from the outlet volute to the bell, an envelope of 8.9 L; the skirts that replace them weigh 2.6 kg.

**Datums.** `printDatums` gives the part the surfaces it is machined and inspected from ([datumFeatures.py](../src/NOVA/datumFeatures.py)), a primary, a secondary and a tertiary datum in ASME Y14.5's scheme, each holding what the ones before leave free.
- **Datum A** is the jacket's end face on the plate, squared and stocked as above. It sets the axial place and the two tilts of the axis.
- **Datum B** is a band round the outside of the shell, turned to a cylinder, which centers the axis. It stands `datumBandHeight` proud of the shell over a land `datumBandWidth` long, its side toward the plate sloped at the overhang limit. Unless `datumBandPosition` is given it goes in the middle of the longest cylinder on the shell clear of the volutes, which is the chamber's barrel on the shipped engine, 965 mm from A.
- **Datum C** is a flat on the band, half the band's height deep, which sets the angle about the axis the volutes' ports are measured from. It faces the outlet volute's throat unless `datumFlatClocking` is given.

Each is drawn `printMachiningStock` outside its finished place. The report gives both places and puts the throat plane, the jacket's far end and each volute's throat in the frame the datums make, and each datum's area on the fused part is held to its closed form, so a part where another body cuts into a datum or covers it is refused. The sizes are inputs with defaults that are choices, and so is the shipped engine's 1 mm of stock: no standard consulted sets them for a printed part. Datum A needs a plain end face on the plate, so an engine whose channels open through that end takes no datums; NOVA would need a manifold that closes it. A flange at that end (S4) carries the datum on its face, bolt holes and all.

On the shipped and example engines at the default limits (`featureShowcase/buildPrintShowcase.py`; the widest region past the limit on each passage, in mm, against 4.86 mm, the crown of a 6.35 mm hole):

| Engine | Exit plane on the plate (0) | Forward end on the plate (180) | Narrowest passage [mm] |
| --- | --- | --- | --- |
| NOVANozzle | prints | outlet volute 42.5, return bend 11.9, inlet manifold 24.4 | 3.36 |
| novaSinglePass | outlet volute 36.2, inlet volute 28.4, channel 6.1 | outlet volute 36.2, inlet volute 28.4, channel 6.1 | 3.45 |
| novaSinglePass, squircle volutes at -45 | outlet volute 38.5, inlet volute 30.3, channel 6.1 | channel 5.6 | 3.45 |
| keroloxF1 | return bend 15.2 | return bend 24.8 | 13.85 |
| hydroloxVulcain | prints | prints | 3.73 |
| methaloxBooster | outlet volute 42.0 | outlet volute 42.0 | 2.93 |
| ssmeNozzle | prints, with a support under the aft face | prints | 0.99 |

- The shipped engine's roofs point toward its forward end, so turned over they point at the plate and its bores fail.
- The example engines keep their volutes as drawn. A circular volute's bore, 38 to 54 mm across at its throat, fails at its crown either way up. So do the single-pass example's channels where they run level into its outlet volute, 7.9 mm across. A falling flare at the single-pass example's aft volute would set the volute over its radiative extension's wall, which the volute build refuses.
- The squircle section prints its bore with its square corner pointing up: turned 45 degrees toward the exit (`inletVoluteTilt`, `outletVoluteTilt` of -45) and standing on its forward end. At a volute tilt of 0 the corner leaves a flat top and the bore fails either way up.
- A return bend's arch faces the plate when the exit is up, 11.9 mm wide on the shipped engine and 24.8 mm on the F-1-like example; with the exit down the inside of the bend faces the plate instead, 15.2 mm wide on the F-1-like example. The shipped engine's bends print with the exit down.
- The squared end face takes the F-1-like example's 3528 cm^2 of outside overhang at its aft face to none.
- The Vulcain-like example prints as drawn either way up. The SSME-like example does standing on its forward end, which is how it ships. Its channels open through the aft face, so no stock can square that face, and on the plate the 7.6 mm of shell round them needs a support.

S8 checks the strength of these shapes: a roof's flat faces in bending under the coolant's pressure, which sizes a roofed wall, and the skirt as a tie between a scroll and a jacket that run at different temperatures.

### S8. Structural margins

Every body gets a margin of safety from a closed-form check. The factors of safety are inputs whose defaults follow NASA-STD-5012. The margins appear in the result table, each badged by its validation status like every other number there ([validationStatus.md](validationStatus.md)).

- **Hot wall and ribs.** In place, under pressure, under thermal strain and under repeated firings; see [what is checked](#margins-in-place) below. The life is Porowski's ligament model, which treats ratcheting, fatigue and tensile instability [1, 2], held against Quentmeyer's thermally cycled cylinders [3].
- **Jacket ring.** In place; see [what is checked](#margins-in-place) below. The closeout's local bending over a rectangular channel stays open.
- **Volutes.** In place, roofs included.
- **Lines.** In place with S2.
- **Skirts.** In place.
- **Flanges.** ASME BPVC Section VIII Division 1, Mandatory Appendix 2.
- **Extension and rings.** Buckling of truncated cones (NASA SP-8019) and of cylinders (NASA SP-8007).
- **Blends.** Peterson's stress concentration factor at the fillet radius, applied to the stress in the body the fillet joins.

Each closed form is held to a reference before its margin is reported: a worked example from its own source where one exists (Roark's Formulas for Stress and Strain, ASME PTB-4, the Section VIII Division 1 example problem manual, and SP-8019's design recommendations), and a finite-element cross-check where none does, each with its own test under `validation/`.

The hot-wall life is the check with test data behind it, and also the one most likely to be wrong: 0.04 to 1.4 times the measured cycles on NASA's cylinders. A cycled chamber of a printed alloy, or one with round channels, is the gap.

Each body's check lands with that body.

#### Margins in place

[structuralMargins.py](../src/NOVA/structuralMargins.py) holds the checks. Each adds `Margin` records to the run, with its stress, strength, factor and the model it stands on. The result table lists them, the section's badge is the weakest of their models, and the run warns of every negative one.

- **Factors.** `yieldFOS` 1.10 and `ultimateFOS` 1.40 are NASA-STD-5012C's for a metallic structure. `pressureFOS` is the factor on ultimate under pressure alone. Left null it is 1.5 for a volute and the jacket, and for a line it follows the standard by bore: 1.5 over 2 in, and the 2.5 and 4.0 of a pressurized system below that and below 1.5 in. A load a displacement drives, a thermal mismatch, takes no factor on yield or ultimate; it is checked as a point strain, 2.08 on the strain against the elongation.
- **Strengths.** The materials store's, at the warmer of the coolant and room temperature. They are typical values and not design allowables. GRCop-42's yield is the printed alloy's: a manufacturer's table, 177.6 MPa at 25 degC against NASA's 173 MPa on L-PBF and HIP bars, and NASA's wrought curve from 400 degC, where the table runs above it. An alloy whose ultimate strength has no traceable source gets margins on yield alone, and the run says so.
- **A line under pressure.** The wall by the mean stress across it, and the joint by the area-pressure balance.
- **A line under load.** `inletLineForce`, `inletLineMoment` and their outlet twins are what the feed system puts on each fitting, taken to point the worst way. The wall, each bend and the joint are checked with the pressure and the load together, by KTA 3201.2's primary stress indices. The result table also gives the moment each fitting can take before a margin reaches zero, which is the limit to design the feed system's supports to.
- **A scroll.** Its wall by the same mean stress at the inner crotch of the torus it is, and its roof where it has one.
- **A roof.** The teardrop is solved as a closed ring of its own shape by Castigliano's method, and its stress is the greatest membrane and bending stress round it on the wall's thickness, with the 1.5 credit on bending a rectangular section has (ASME BPVC VIII-2, 5.2.2.4). A roofed circular wall is sized to it.
- **A skirt.** The strain its tie between the scroll and the jacket can be made to carry: no more than the whole free mismatch between the scroll's coolant and the coolant anywhere in the jacket, at the largest expansion coefficient the store holds.
- **The jacket's ring.** The net section through a channel, the hot wall's and the shell's ligaments together. Round the ring they carry the gas's pressure times its radius and the coolant's pressure on the cut channel; along the axis, the gas's push on the walls downstream, with the thrust taken at the forward end. Each ligament's strength is at its own temperature, the hot wall at its metal's gas-side temperature, which under a barrier coating is the coating's inner face. The check runs at each station of the jacketed wall on that station's channel depth and shell, and the run also reports the uniform shell that would bring the least margin to zero.
- **The hot wall.** The wall over a channel, on two loads. The coolant's pressure over the gas's bends it between the ribs, as a fixed beam whose thickness follows the channel's bore, with the 1.5 credit on bending. Its heat strains it against the cold jacket, by the whole free mismatch with the coolant's inlet temperature held in two directions, and that is checked as a point strain. Over a round channel the strain gathers where the wall is thinnest, so it is doubled there, a factor read off finite elements (S9).
- **The ribs.** The coolant pushes the shell off the hot wall and the ribs hold the two together, so each rib carries the coolant's pressure over a channel's width in tension. The check runs at each station, on the thinnest rib between the channels cut there.

- **The hot wall's life.** How many firings the wall over a channel lasts ([wallLife.py](../src/NOVA/wallLife.py)). It yields each time it heats and each time it cools, bulges further under the coolant's pressure, thins, and tears or cracks. The run reports the cycles, how the wall fails and where, and the firings it is good for with the standard's factors, 4 on life and 1.15 on strain. `firingCycles` asks for a number and adds a margin. GRCop-42, OFHC copper and NARloy-Z have fatigue curves on record; another alloy gets no life, and the run says so.

The route itself puts no bending in a line. Cut a pressurized line anywhere, and the pressure on the piece beyond the cut sums to one force along the line through the middle of the section, whatever the route. A turn costs the factor at the bend's inner side and nothing more.

A roof costs far more than its hoop wall. Pressure bends a teardrop toward a circle, so at the hoop wall, about a tenth of the bore's radius, a roofed section carries about 190 times its pressure in membrane and bending, against 10 for the plain ring: a margin of about -0.94 on yield. Sized to the frame analysis, one wall all round both of the shipped engine's scrolls would be half the bore's radius, 8.0 mm on the inlet manifold's throat and 13.1 mm on the outlet volute's. A plane-strain finite-element solution of the roofed section, its solver held to Lame within 0.04 percent, finds the frame read at the apex 18 to 44 percent over its greatest stress across a flat, at walls of a tenth to half the radius ([validation/roofBending](../validation/roofBending/README.md)). A pointed-arch crown does not win the metal back (S11); a wall that thickens toward its apex does, and the shipped engine carries one (S13).

Under a uniform 2 mm shell the jacket's ring is at -0.42 on yield on the chamber's barrel, 264 mm forward of the throat. The shipped engine's shell is sized to the check instead (S12).

The shipped engine's hot wall holds +0.66 on yield under pressure, at the exit, where the channels are 16 mm wide over a 1 mm wall. Its thermal strain at a point is at most 5.9 percent, just aft of the throat, with +0.65 against the elongation. The beam runs 1.15 to 2.6 times the bending of a plane-strain finite-element solution of a pitch of the jacket ([validation/hotWall](../validation/hotWall/README.md)). The two checks on the hot wall's section, its bending and the ring's hoop force, stand apart. Taking the bending out of the hot wall's share of the ring, by the limit of a rectangular section under both, costs the shipped ring 0.015 on yield on the barrel. Its shell is sized to a margin of 0.02 (`shellMargin`) to cover that, which leaves +0.005 with both loads counted; a test holds every station to zero or better (`tests/testStructuralMargins.py`).

**The shipped engine's ribs are sized to their load** (S15). One millimeter thick from end to end they would be its least margin, -0.16 on yield at the exit, where the channels are 16 mm wide, and under zero over the last 250 mm of the bell. Finite elements put a section with such ribs at 1.12 to 1.20 times the pressure their check gives (S9).

The shipped engine's hot wall lasts 8 firings by this method, thinning over the chamber's barrel 264 mm forward of the throat, and 2 within the standard's factors. The method is a bound: walls it says thin and tear lasted 4 to 26 times longer in NASA's cylinders ([validation/hotWallLife](../validation/hotWallLife/README.md)). Its reading of a round channel as a flat ligament is NOVA's own and has no test behind it. On this engine the wall is short-lived because it runs near 800 K there, one millimeter thick over channels 9 mm wide, with 5 MPa across it. A cooler wall, narrower channels or a thicker wall lengthens it.

![Firings the shipped engine's hot wall lasts at each station](../featureShowcase/hotWallLife.png)

The joint's closed forms are held to a finite-element limit analysis of the joint NOVA draws, in Gmsh and CalculiX ([validation/lineJoint](../validation/lineJoint/README.md)). Beside scrolls sized by hoop stress alone, the joints of the shipped engine's lines collapse at 1.53 times their design pressure on yield where the balance sizes them to 1.50, and at 1.10 at the line's own wall. Beside a line narrower than its scroll the scroll's own wall gives way first, so a joint's stress is the larger of the balance's and that wall's. The index on a moment at the joint errs to the safe side by 1.51 to 2.60. Against 30 published tee limits the balance runs 12 to 26 percent over, and it reproduces Stikvoort's worked example. All of this is a cross-check: no test of a printed joint was found. Beside a roofed scroll's uniform wall the balance holds at the line's own. The shipped engine's scrolls taper toward the roof and are thinner round the arc, so both its joints are thickened: the inlet's from 3.4 to 6.3 mm, the outlet's from 4.9 to 9.5 mm.

What the checks leave out: the hot wall's bending and the ring's hoop force together, fatigue anywhere but in the hot wall, a squircle section's flatter sides in bending, the closeout's local bending over a rectangular channel, the stress concentration at a crotch or at a roof's apex, the skirt's temperatures through a start, thermal loads between a line and the jacket, the fitting's own strength in the part's alloy, and the line's inertia under vibration.

### S9. Finite-element cross-check

The closed forms of S8 treat each body alone. Finite elements in Gmsh and CalculiX put the coolant's pressure, the gas's and the jacket's heat on the shipped engine at once. Two unvalidated solutions that agree are a cross-check and not a validation.

**The solver** is held to a ring's exact limit within 0.01 percent and to NASA's own finite-element analyses of Quentmeyer's cylinders [3]: temperatures within 16 K, the wall's movement within 0.3 percent, strain ranges 9 to 28 percent over. On the 17 cylinders that were cycled, its strain on the alloys' fatigue curves gives 0.47 to 1.17 of the measured life for the OFHC copper that broke, and 4.5 to 9.7 times it for half-hard Amzirc. Strain on a fatigue curve is therefore no life to design by, and `wallLife`'s closed form stays.

**The jacket**, a pitch at 29 stations ([validation/pitchSection](../validation/pitchSection/README.md)):
- The ring, the hot wall and the ribs together err to the safe side. The section carries 1.1 to 1.8 times what the least of the three checks gives.
- The ribs govern the bell. S8 had no check of them and has one from this.
- The strain over a round channel gathers at the wall's thinnest place, to 1.8 times the free mismatch at 800 K. S8 doubles it.
- The hot face is within 5 K of the jacket solve's on the same films (S14).

![The shipped engine's jacket in finite elements](../featureShowcase/jacketSections.png)

**The fused part**, slices of the exact solid round the volutes of three engines, and a wedge with the shipped engine's outlet line ([validation/partCut](../validation/partCut/README.md)):
- The channels' mouth into the scroll gives way first, at 1.59 times the pressure on yield on the shipped engine, and at 0.66 to 0.75 on two examples with ribs of 1 mm. S8 had no check of it and has one from this (S16).
- The shipped engine's scroll itself carries over 2.5 times, against the 1.50 it is sized to.
- The line's crotch, which S3 left open, is within its bound and outlasts the mouth.

![The outlet volute cut out of the fused part](../featureShowcase/voluteCut.png)

**The flanges** have their own finite-element sections ([validation/interfaceFlange](../validation/interfaceFlange/README.md)).

What is left: the inlet manifold's ports, the return bends and the skirts, which are not solved; and strain measured on a printed part, which nothing here replaces.

### S10. Embossed mark

A printed part says what it was made from ([partMark.py](../src/NOVA/partMark.py)). `partMark` raises a mark from a face or sinks it in, and `markFace` names the face: the jacket's shell or the rim of either interface flange (S4). None is drawn unless a configuration asks. From left to right, with the forward end up, it carries:
- the NOVA mark;
- a Data Matrix code of the lines beside it ([dataMatrix.py](../src/NOVA/dataMatrix.py));
- a line each for the NOVA version, the run's identity, the date and the serial.

**The identity** is the SHA-256 hash of the configuration, less the keys that only draw, export or name a run, cut to 12 digits. `<name>PartMark.json` holds the whole hash and the configuration beside the part, so the digits lead back to what made it.

**The drawing** is flat, and wraps onto its face in the face's own coordinates, distance round the axis and distance along the outline. A projected letter would smear on a slope. Every size follows `markStroke`, 0.5 mm unless set, and the mark stands `markDepth` off the face, 0.4 mm unless set. It goes in the middle of the largest patch the volutes, lines, ports, datums and rings leave clear, unless `markPosition` and `markClocking` say. With no such patch it is left out and the run says why.

**A sunk mark thins the shell.** The jacket ring's margin (S8) is taken again with the mark's depth off every station under it, and a mark that leaves it negative is left out. The run also says where a mark breaks a rule of NASA-STD-6002D: a sunk mark deeper than a tenth of its wall, or a code wider than 5 percent of the circumference.

**On the part** the mark goes on last, touching its one face. The exact kernel's boolean cannot be trusted with it: on an engine's part it leaves a letter out now and then, or beside the part as a solid of its own, and says nothing. The shipped engine with its lines, flanges, fillets and ports all on lost the same letter at every small turn of the mark, where the jacket on its own took it. So the mark is built onto its face without one. Its outlines become holes in the face, the sides and tops of its letters are sewn to them, and the sewn faces take the face's place. A mark that runs over an edge of the face, such as the jacket's seam, is still joined by the boolean, held to its size, and joined again a hundredth of a millimeter round the axis up to four times in all. A letter lost would change neither the part's topology nor its size by enough to see, so the exact part's surface is measured in the middle of every letter, cell and bare patch. On the shipped engine with both lines, both flanges and twelve ports, 127 such places stand at their height within a nanometer. The mark adds 180 mm^3 and 1260 faces. An independent reader makes out the code on the print mesh ([validation/partMark](../validation/partMark/README.md)).

![The mark on the engine's part, the place it takes on the shell, and a cut across its code](../featureShowcase/partMark.png)

What is left: a coupon in the part's alloy, which would show the least stroke and height that read as printed; and a volute's shell as a face to mark.

**The NOVA mark** is the nozzle's characteristic net: the bell's wall and six Mach lines traced through the solved net, mirrored about the axis. Three right-running lines leave the wall at 0.1, 1.2 and 3.2 throat radii past the throat; three left-running lines leave the axis at 1.5, 4 and 8.5. A line that passes into the uniform core ahead of the exit plane carries on straight at its last slope, as a Mach line does in uniform flow. The start points are spread down the bell because lines that all leave the throat run together there at small sizes. The mark is one raised level of lines, with no shading and no lettering.

![The NOVA mark: the reference nozzle's bell and six Mach lines traced through its characteristic net](images/characteristicLatticeMark.svg)

Drawn from the reference nozzle, the mark's smallest size is 26 by 21 mm. At that size the Mach lines are 0.51 mm wide, the wall lines 0.71 mm, and the closest pair of lines in one family leaves 0.81 mm between them. The construction runs on any contour NOVA solves, so a part can carry this drawing or one traced through its own net.

### S11. Pointed-arch crown

Closed. A pointed arch carries the roof's pressure with more bending than the flat roof at every radius it can take, so the flat roof stays ([validation/roofBending](../validation/roofBending/README.md#a-pointed-arch)).

Each side of the arch is a circular arc tangent to the bore, meeting the other at an apex whose tangents stand at the overhang limit. The arc meets the bore at an angle a from the build direction with sin a = k sin(limit) / (k - 1), k the arc's radius over the bore's, so no arch below k = 1 / (1 - sin(limit)), 3.41 at 45 degrees, meets the bore and the limit both. Every arch above it encloses the flat roof and stands further from the bore, which puts the apex, where the bending is greatest, on a longer lever. Sized by the frame analysis at an allowable of 10.3 times the pressure, the flat roof's wall is 0.50 of the bore's radius, the arch's 0.54 at k = 8 and 0.79 at k = 3.41. The plane-strain solution agrees: at one wall the arch carries 16 percent more than the flat roof at k = 8 and 47 to 65 percent more at k = 4.

### S12. Closeout that follows its load

The shell's thickness is set at each station of the jacketed wall ([jacketShell.py](../src/NOVA/jacketShell.py)), and `shellSizing` says how:

- **Uniform.** `shellThickness` at every station, the default for a configuration that does not say.
- **Profile.** Read off `shellProfile`, a list of [key, thickness] pairs in the key `shellProfileKey` names: the signed area ratio or the fraction along the jacket, as for a manual channel profile. Linear between the points and flat outside them.
- **Sized.** The thinnest shell at each station whose ring check meets `shellMargin`, never thinner than `shellThickness`, which is then the thinnest the process prints. A station's net section carries its own load on its own shell, so each station is sized alone, by bisection on its margin.

The shell is set once the channels are sized, since a sized shell reads the solved wall temperatures. Everything built from it reads the local thickness: the jacket's outline and its STEP solid, the shroud round each flare's climb, the inlet manifold's ports over a multi-pass jacket, the end faces and their stock, and the fused part's checks. The datum band is rooted half the thinnest shell deep, so it stays inside the shell wherever it stands. A flare's turn into its volute is scaled on `shellThickness`, because the turn sets the stations the jacket is solved on. Where the shell is thicker than the climb turns in, the shroud's outside runs up the plane of the jacket's end face, since a line stood that far off the turn would fold over the jacket.

The ring check runs at each station on the depth the shell closes over there (`channelDepthTrimmed`), the larger family's where two run side by side.

The shipped engine's shell is sized to a margin of 0.02, which leaves room for the hot wall's bending between the ribs (S8). It is thickest over the chamber's barrel, 4.06 mm at 264 mm forward of the throat, where 6.75 MPa of gas pushes on a 1 mm hot wall at 800 K under a 90 mm radius. Toward the injector face the hot wall cools to 475 K and the shell thins to 3.77 mm; through the contraction the pressure falls, and the shell is at its 2 mm floor from 20 mm forward of the throat to the exit. Every sized station holds +0.02 on yield. The part passes every check and prints at tilt 0 with nothing to support:

| Shell | Least margin of the jacket's ring | Part |
| --- | --- | --- |
| Uniform, 2 mm | -0.42 on yield | 86.9 kg |
| Sized with no slack, 2.00 to 3.96 mm | 0.00 on yield | 89.4 kg |
| Sized as shipped, 2.00 to 4.06 mm | +0.02 on yield | 89.5 kg |
| Uniform, 3.96 mm | 0.00 on yield | 111.0 kg |

A sized shell closes the margin for 2.5 kg, where a uniform one takes 24.1 kg. The slack adds 0.14 kg.

The examples carry sized shells as well:

| Example | Shell | Sized to, on yield | At 2 mm throughout | Part | Of which the sizing |
| --- | --- | --- | --- | --- | --- |
| Single pass | 2.00 to 3.94 mm | +0.02 | -0.40 | 17.4 kg | 2.9 kg |
| Methalox | 2.00 to 11.88 mm | +0.05 | -0.77 | 60.2 kg | 28.7 kg |
| Vulcain-like | 2.04 to 16.15 mm | +0.07 | -0.82 | 116.0 kg | 75.0 kg |
| SSME-like | 7.50 to 32.91 mm | +0.02 | -0.91 | 206.9 kg | 156.2 kg |
| F-1-like | 5.00 to 31.92 mm | +0.09 | -0.87 | 3344 kg | 1159 kg |

Counting the hot wall's bending as well leaves +0.006 to +0.012 on each. The slack differs because the bending costs each ring something else: 0.04 on the methalox booster just past the throat, where 20 MPa of coolant stands over 1 MPa of gas and the shell is near its thinnest, 0.06 on the Vulcain-like example at the joint and 0.08 on the F-1-like example 670 mm past the throat. The methalox booster's barrel is heavy because its load is: 10 MPa of gas inside a 170 mm radius takes 10 mm of cold GRCop-42 at a factor of 1.10, before the coolant's own pressure and the hot wall's lost strength. The last three carry 1.4 to 2.7 times its pressure times radius on the same kind of metal. S17 would put a stronger one there.

Two examples need more than a shell. With ribs of 1 mm the SSME-like example's hot wall would stand at -0.18 on ultimate and its ribs at -0.08 on yield; ribs sized to a margin of 0.25 narrow the channels and hold both. The F-1-like example's channels are up to 33 mm wide, over which a 1 mm hot wall would stand at -0.45 on yield. Its wall is 2 mm, 18 K hotter at its hottest and no dearer in pressure. Both also start from a thicker floor, 7.5 and 5 mm, because toward the jacket's aft end the bending takes most of the hot wall's strength and leaves the ring to the shell.

What is left: the ring check is the one load the shell is sized to. The closeout's local bending over a rectangular channel is not checked (S8).

### S13. Crown thickened toward its apex

`voluteRoofWall` set to `tapered` thickens a roofed scroll's wall toward the roof's apex and leaves it thin round the arc ([roofCrown.py](../src/NOVA/roofCrown.py)). It is off by default, and the shipped engine has it on.

The roof's bending sits at its apex, so a uniform wall sized to the apex is far thicker than the rest of the ring needs. The bore keeps its roof at the overhang limit. The shell is the same shape on a circle one side wall larger, with its flats steeper, which prints wherever the limit does.

The apex comes to about one radius thick, where no ring theory holds. A plane-strain finite-element solution supplies the force and the moment across the roof's axis there, tabulated over the side wall, the shell's angle and the overhang limit, and statics gives the stress on every other cut. The side wall and the angle are the pair that holds the pressure in the least metal.

| Shipped engine | Uniform | Tapered |
| --- | --- | --- |
| Inlet manifold's wall round the arc | 8.0 mm | 3.0 mm |
| Outlet volute's wall round the arc | 13.1 mm | 4.8 mm |
| Metal in a section, over the bore's radius squared | 4.19 | 2.19 |
| Outlet crown's height over the bore's center, over the bore's radius | 2.12 | 2.55 |
| Outlet flare that stands the volute 5 mm off the wall | 20 mm | 8 mm |
| The fused part's mass | 99.7 kg | 89.5 kg |
| Margin on yield, as `voluteFOS` sets | +0.36 | +0.36 |
| Collapse over the coolant's pressure, plane strain | 4.1 | 2.2 |

![The two walls, and the stress each carries](../featureShowcase/roofCrown.png)

The bore's apex is a sharp inner corner that this check leaves out. S3 rounds it and reads the fatigue there.

### S14. Wall temperature over a wide channel

The heat a round channel's wall takes in over the channel's middle has a thin wall and the film right behind it. The heat to either side has the channel's flank and the web to go to, as far as the metal carries it. The jacket solve reads both off one plane solution of half a pitch ([boreConduction.py](../src/NOVA/boreConduction.py)), tabulated over the wall, the web and the two films. The gas works against the hot face's mean. The wall temperature reported, and held to `maxWallTemperature`, is the face's highest.

![The wall behind a round channel in two metals](../featureShowcase/boreConduction.png)

The solution reproduces three closed forms, and S9's 29 sections put the hot face within 5 K of the jacket solve's ([validation/boreConduction](../validation/boreConduction/README.md)). The section behind each stands square to the channel, because one that leans round the wall has less than its share of the circumference.

On the shipped engine the up pass runs from 3.4 mm wide at the throat to 16.0 mm at the exit, spends 1.01 MPa over both passes and leaves the hydrogen at 255 K. The chamber's wall sits at its 800 K limit from the barrel to the throat.

**A poor conductor has a coolest channel.** In a copper alloy a smaller channel runs a cooler wall. In Inconel the metal between two channels is the hottest place, and a smaller channel leaves more of it. The sizing finds the size with the coolest wall and stops with an error where even that is over the limit. In Inconel the F-1-like example's 2 mm wall stops at 1462 K, so its channels are bored in GRCop-42.

What is left: the film. One coefficient stands on the whole bore, and a coolant heated from one side cools less under the hot wall. Nothing here has been held to a measured jacket with round channels.

### S15. Ribs sized to their load

The coolant's pressure pushes the shell off the hot wall over a channel's width, and the rib beside it holds the two together. The rib's thickness is set at each station of the jacketed wall ([jacketRibs.py](../src/NOVA/jacketRibs.py)), and `ribSizing` says how:

- **Uniform.** `infillThickness` at every station, the default for a configuration that does not say.
- **Sized.** The thinnest rib at each station whose check meets `ribMargin`, never thinner than `infillThickness`, which is then the thinnest the process prints.

A rib of thickness t beside a width w meets a margin m where t is at least k w, with k = p (1 + m) FS / F, at the coolant's inlet pressure and the strengths of the metal at the rib's root. The channel gives up the width, so the ribs belong to the sizing march and not to a pass after it. The march solves a station, reads k off the root's temperature and solves the station again until k stands still. All three channel shapes take it, as do both passes of a two-pass jacket and a channel through its split.

| Engine | Ribs | Least rib margin | Pressure spent | Coolant leaves at |
| --- | --- | --- | --- | --- |
| Shipped | 1 mm | -0.16 | 1.011 MPa | 255.0 K |
| Shipped | Sized | +0.005 | 1.011 MPa | 255.1 K |
| F-1-like example | 0.5 mm | -0.72 | 1.82 MPa | 356.0 K |
| F-1-like example | Sized | +0.001 | 2.21 MPa | 356.2 K |

The shipped engine's ribs thicken over the last 250 mm of the bell only, to 1.2 mm at the exit. S9's sections put that stretch at 1.31 to 1.33 times its pressure on yield, against a factor of 1.10.

![The ribs between the shipped engine's channels](../featureShowcase/jacketRibs.png)

**A leaning channel's rib.** A circle narrower than its share of the wall leans round it until the pitch square to it holds the channel and its rib, so the rib between two leaning channels is the one asked for. The channels of a jacket with two passes run straight, in the solve as in the part. Where one pass has the wall to itself, as the shipped engine's up pass does forward of its inlet, a straight channel leaves the metal beside it that it does not fill: 2 mm over the chamber, and 2.3 mm just forward of the throat.

What is left: more channels where the wall is wide, which the split gives a single pass only.

### S16. Channels' mouth into a volute

Where the channels open into a scroll the shell ends. The scroll's own crown, the ribs between the channels as they climb and the hot wall are left to hold the jacket on one side to the part on the other, against the coolant's pressure on the open scroll. A run with volutes reports each mouth's margins on yield and on ultimate ([voluteMouths.py](../src/NOVA/voluteMouths.py)).

The check finds the least load that takes the part apart, in three ways. One side can move straight off the other, on a surface found by a search over every one there is. The ribs can tear open under the scroll while the free half of the climb swings back, which a flange that touches the scroll stops. Or the ribs can part up to the scroll's bore while a scroll too thick to shear through opens round them like a clamp. In the last two the scroll's wall folds with the pressure's tension already in it, so it is held to the limit of a wall under both. A part can do some of each, and the check finds the load that sets off the two together.

| Mouth, with no flange beside it | Margin on yield | On ultimate |
| --- | --- | --- |
| Shipped engine, outlet | +0.41 | +1.11 |
| Shipped engine, inlet manifold | +1.80 | +3.12 |
| Single-pass example, inlet | +0.10 | +0.65 |
| Single-pass example, outlet | +0.04 | +0.56 |
| Methalox example, outlet | +0.12 | +0.62 |

On 28 slices of the fused part the check gives 0.75 to 0.98 of the load finite elements collapse at ([validation/partCut](../validation/partCut/README.md)). They take the outlet of the methalox example to 1.54 times its pressure and both mouths of the single pass to 1.41, against a factor of safety of 1.10.

The check comes closest on the shipped engine's outlet with no flange beside it, to 0.97 to 0.98 of the solver, which takes that outlet to 1.59 times its pressure. It reads lowest where the ribs do most of the work: as one parts it cannot draw in along the cut, so it resists more than the plain tension the check counts.

The check reads the section on a raster a fifth of the hot wall fine, from the curves both kernels draw through the jacket's stations. Straight lines between those lie up to 0.5 mm off the curve beside the shipped inlet manifold, and 0.2 mm in the climbs. Finer curves and cells, more places round the scroll, more sections of its wall and more tears each move the margins by 0.01 at the most.

![How a mouth comes apart, what the check gives beside the solver, and what raises the margin](../featureShowcase/voluteMouths.png)

Three things raise a margin. Thicker ribs (`infillThickness`, or `ribMargin` with sized ribs) narrow the channels, so the jacket spends more pressure. `climbWallThickness` thickens the hot wall over the first half of each climb, and `voluteFOS` the scroll's wall. Neither costs the coolant anything. Ribs and climbs of 1 mm and scrolls sized to a factor of 1.5 would leave the two examples at -0.44 to -0.48, giving way under their own pressure. What each ships with:

| Example | Ribs | Under the climb | Scroll sized to | Jacket spends |
| --- | --- | --- | --- | --- |
| Single pass | 2 mm throughout | 3 mm | 1.75 | 0.20 MPa, 0.09 with 1 mm ribs |
| Methalox | sized to a margin of 1.3, 1 mm at the least | 3 mm | 2.5 | 1.91 MPa, 1.78 with 1 mm ribs |

The methalox outlet stands at 18 MPa and needs the thicker scroll. Ribs of 2 mm throughout would spend 3.9 MPa. Sized ones are thick at the chamber end only.

What is left: how often a mouth can be filled to pressure. The ribs' ends strain past yield where the margin is thin, and no fatigue is counted there.

### S17. Structural jacket of a second alloy

The shell carries the gas's pressure on the wall and the coolant's on the channels, and it is cold. Conducting heat is no use there and strength is. `shellMaterial` builds it in a second alloy over the liner's (`material`), and `closeoutThickness` sets how much of the liner's own metal covers the channels under it ([bimetalJacket.py](../src/NOVA/bimetalJacket.py)). It is null by default, for a part of one alloy, and no shipped configuration has it on.

| Engine | Shell of the liner's alloy | Deposited Inconel 625 | Deposited Inconel 718 |
| --- | --- | --- | --- |
| Vulcain-like | 2.04 to 16.15 mm, 92 kg | 1.50 to 7.08 mm, 39 kg | 1.50 to 3.33 mm, 20 kg |
| SSME-like | 6.79 to 32.91 mm, 171 kg | 3.38 to 14.30 mm, 70 kg | 1.78 to 6.50 mm, 32 kg |
| F-1-like | 3.01 to 31.92 mm, 1319 kg | 1.56 to 13.43 mm, 572 kg | 1.50 to 6.19 mm, 330 kg |
| Methalox booster | 1.50 to 11.88 mm, 37 kg | 1.50 to 5.24 mm, 16 kg | 1.50 to 2.53 mm, 9 kg |
| Shipped | 1.50 to 4.06 mm, 22.1 kg | 1.50 to 2.01 mm, 18.5 kg | 1.50 mm, 17.6 kg |

Each is the shell alone, the thinnest that takes the ring check to the margin its configuration asks for, over the channels and hot wall that configuration has. All are at least 1.5 mm, the two-alloy ones with 0.5 mm of that in the closeout.

![A jacket of a second alloy](../featureShowcase/secondAlloyJacket.png)

- **Strengths.** A jacket on copper cannot have a nickel alloy's full heat treatment: GRCop-84 starts to melt at 1077 degC. The store has each alloy as laid down, at strengths measured on deposited bars: 410 MPa on yield for 625, and 1029 MPa for 718 aged at 700 degC. The wrought alloys and 316L can be chosen too, for a jacket made apart and joined on.
- **The ring check** counts the hot wall, the closeout and the jacket each at its own alloy's strength, and a sized shell follows.
- **The mismatch.** GRCop-84's measured fit gives a GRCop-42 liner 0.32 percent of shrinkage from room temperature to 20 K, where 718 has 0.24. The hot wall's strain and its life are still counted against a jacket that shrinks as the liner does. A jacket that shrinks less takes that much off a firing's strain and leaves its range as it was, so both stand for either alloy.
- **The bond** has margins in tension over a rib and in shear, against joints of 625 laid on GRCop-84 [5]. No strength was found for a joint to NARloy-Z, CuCrZr or pure copper, so the SSME-like example gets a warning and no margin there.
- **Volutes, lines, flanges, bosses and fillets** stand on the jacket and are its alloy. A channel's mouth into a volute is checked with the liner's strength under the bond, the jacket's over it and the bond's where the two meet.
- **Two solids.** The fused part is divided along the bond once it has passed its checks ([partAlloys.py](../src/NOVA/partAlloys.py)). Past the cooled wall the bond runs on straight. At an end with a flange on a neck it turns in to the gas side one neck wall behind where the neck leaves the jacket, so the neck and its ring are the jacket's alloy with no copper left under them. The STEP file holds the liner and the jacket as two named solids that meet face to face. Both kernels divide it, and their two solids have to agree in number, surfaces and size. The print check reads the liner alone, which has an STL of its own.

With the 2 mm floor the shipped engine has and 1 mm of closeout, its margins on yield and on ultimate are:

| Shipped engine | GRCop-42 throughout | Jacket of deposited Inconel 718 |
| --- | --- | --- |
| Ring | +0.02 / +0.39 | +0.65 / +0.61 |
| Bond over a rib | -- | +0.005 / +0.06 |
| Bond in shear | -- | +0.63 on ultimate |
| Ribs | +0.005 / +0.09 | the same |
| Hot wall, over a channel and under thermal strain | +0.66 / +0.65 | the same |
| Outlet volute's roof | +0.36 / +1.03 | +0.36 / +0.23 |
| Outlet volute's mouth | +0.41 / +1.10 | +0.32 / +0.43 |

The bond holds what the ribs hold, since the same pull crosses both and the joint yields where the liner does. The volutes are sized to their factor on yield, and 718 breaks at 1.2 times its yield where GRCop-42 takes twice it, so their margins on ultimate drop.

Cross-checked, not validated. Finite elements of the shipped engine's jacket in two metals put a section's collapse at 1.15 to 1.76 times what the least of the pressure checks gives, and the greatest pull on the bond at 0.05 to 0.95 of what its check counts ([validation/pitchSection](../validation/pitchSection/README.md)). Their solver repeats two bonded cylinders in closed form within 0.2 percent.

What it leaves out: the liner's shrinkage as the jacket goes on, and the stress that leaves. NASA measured up to 10 percent along the axis with an electron beam on wire, residual stresses near the liner's yield strength, and cracks where copper mixed into the first layers. NOVA has no model of a deposition. The sources are in [references_secondAlloyJacket_2026-12-28.md](references_secondAlloyJacket_2026-12-28.md).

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

[4] Singh, J., Jerman, G., Bhat, B. N., and Poorman, R.: *Microstructural Evolution of NARloy-Z at Elevated Temperatures*. NASA TM-108419, 1993, figures 1a and 1b. <https://ntrs.nasa.gov/citations/19940009242>

[5] Gradl, P., Teasley, T., Protz, C., Garcia, M., Kantzos, C., and Ellis, D.: *Advancing GRCop-based Bimetallic Additive Manufacturing to Optimize Component Design and Applications for Liquid Rocket Engines*. AIAA Propulsion and Energy Forum, August 2021, slides 7, 9 and 10. <https://ntrs.nasa.gov/citations/20210018647>
