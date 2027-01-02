# -- NOVA: The Fused Part -- #

'''

One printable part from the bodies a cooled nozzle is built of.

NOVA draws a regeneratively cooled nozzle as separate bodies: the jacket, the shroud along each
flare's climb, the volute shells, and the passages the coolant runs in. The fused part is the union
of the metal less the union of the passages, one solid with its coolant circuit as voids, written as
STEP for CAD and as STL for print preparation.

**Two kernels, one part.** OpenCASCADE builds the part that is written to STEP, on the same exact
surfaces each body's own STEP file carries (`stepWriter.fitSweptSurface`, `fitProfileSpline`).
manifold3d fuses the same surfaces as meshes, and its part is the STL. The mesh part is also the
check on the exact one. OpenCASCADE's boolean depends on how the bodies' faces meet, and its own
validity check has passed a part whose sixty channels never broke into their volute
(docs/reports/geometryRouteTrial_2026-12-13.md), so no exact part is written until it agrees with
the mesh part. Both kernels are optional, the `cad` extra, and are imported only here.

**The bodies.** The metal is the jacket, the shrouds and the collar round an inlet manifold's ports,
solids of revolution, and each volute's shell. Each straight end face of the jacket that no shroud
starts on and no channel opens through is squared to the axis and carries the machining stock
(`printPreparation.endFaceRing`). Where datums are asked for, a band on the shell joins the metal and
a block cut from it leaves its flat (`datumFeatures`). A volute with a line adds the line's wall and the
fitting it ends in, a solid of revolution about the line's own end, and a flange's bolt holes are cut
from it (`feedLines`). The passages are one pitch of channels, the
same all the way round the axis, each volute's bore and each line's, which opens through its fitting's
face. A pitch holds everything that repeats with
the up channels: the channel, or a split channel's parent and two daughters, and in a multi-pass
jacket the down channel, its return bend and its port into the inlet manifold. It is joined once and
then turned. A print support is metal inside a bore, added after the passages are cut.

**Where surfaces meet.** The exact kernel's boolean fails without saying so on two surfaces that
coincide or nearly do, and on an edge that runs through another body's opening, so the bodies are
given to it without either:
- the jacket and its shrouds share an end face, so their outlines are spliced into one
  (`spliceOutlines`);
- a channel that reaches the jacket's end face where no volute gathers it opens there, its flat end
  within hundredths of a millimeter of the face. Its surface is carried on smoothly through the face
  and ends one section radius outside (`_extended`);
- a section with corners is one smooth face a side, each on a surface of its own
  (`ExactPart._swept`). Faces that share one creased surface lose about one crossing in fifty where
  channels break into a squircle bore at its corner.

**Filled hollows.** Bodies that cross at a shallow angle can shut in a hollow a fraction of a millimeter
across, too thin to draw a body clear of and too small to print. Each kernel fills every hollow of the
metal under `largestFilled` before the passages are cut, and the report says how many. A larger one stays,
and the print check names it.

Where nothing but channels with corners is cut from the jacket, one wedge of it is cut and its copies
are sewn together (`ExactPart._sewnFromOnePitch`). Cutting them all, the boolean ran past forty
minutes on the SSME-like example's 390 channels.

The part's mark goes on last and is built onto its face, as holes in the face with the letters' sides and tops
sewn to them (`ExactPart._built`). The boolean now and then drops a letter from an engine's part without an error.

An engine with a jacket of a second alloy is fused and checked as one solid and then divided along the bond into a liner and a
jacket, two solids in one STEP file (`partAlloys`). The liner alone is what is printed.

**The checks.** A part that fails any of them is not written.

    networks    The coolant's passages, united on their own, fall into the networks the circuit has:
                one where a volute gathers the channels, one per pitch where none does. A print
                support that walls a lobe of a volute off from its channels shows here.
    openings    The passages reach the outside once at each channel mouth the design leaves open, once at
                each line's end and nowhere else. For metal M and passages P, each place P breaks through M's surface
                takes one disk from each surface, so with chi the Euler characteristic
                    openings = (chi(M) + chi(P) - chi(M - P)) / 2
                which counts a leak through a wall however small it is.
    topology    The exact part and the mesh part are each one solid, with the same number of closed
                surfaces and the same Euler characteristic on each. A channel that misses its volute
                in one kernel, a void sealed off or a wall opened changes one of those numbers. The
                metal is compared before any passage is cut and the part after. Where they differ
                the mesh is refined first, to `finestChord` at most: chords open slivers between
                surfaces that graze, and a finer mesh closes them (`refinedUntil`). Metal that still
                differs is joined again, and at last a body at a time with every step compared. A body that
                does not join the rest so is first joined to one it touches. So is metal without a face of
                a body that shows on the mesh kernel's.
    size        Their volumes and surface areas agree. A mesh inscribed in a curved surface encloses
                less than the surface does, by an amount known for every body on its own, so the mesh
                part's volume is corrected by what its bodies lose and held to `volumeTolerance`.
    validity    BRepCheck_Analyzer passes the exact part.
    datums      Each datum has its closed-form area on the mesh part, so nothing cuts into it or
                covers it.
    files       Every exact check runs on the part read back from its STEP file, not the one in
                memory. The STL is read back from disk, encloses the mesh part's volume and shares
                every edge between exactly two facets.

**A process of its own.** The fuse takes two to nine minutes on the shipped and example engines, about
fifteen with every feature on, mostly in native code, and peaks at two to six gigabytes. `fusePart`
runs it in a child process, so the memory goes back when it ends and a crash in a kernel ends the
export rather than the run. The child is the interpreter started on `childMain`, or in the standalone
build the executable started with `childFlag`; it is not a `multiprocessing` process, which would run a
script's own top level again.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Both kernels are validated on parts with closed-form volumes** in tests/testFusedPart.py, and
checked against each other on every part built. No closed form exists for a whole engine, where the
agreement of the two is a cross-check between two tools: a fault both shared would pass it. They
share the surface fits, which `stepWriter` validates, and nothing after them.

What is not checked: the strength of the part (S8 of docs/structuralGeometryRoadmap.md) and the wall
left between two passages, which the kernels join without comment where they meet. The blends
between bodies are S3's, so each join is a sharp edge. How the part prints is checked once these
checks pass, on the mesh part, in the orientation `PartBodies.printing` gives (`printPreparation`).

Lengths are millimeters in the export frame (`exports.exportFrame`), the nozzle axis on X, except
where a name says otherwise.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import pickle
import subprocess
import sys
import tempfile
import threading
import time
from dataclasses import dataclass, field, replace
from typing import Iterator

# Third-party imports
import numpy as np

# Local imports
from . import datumFeatures, progress, stepWriter
from .errors import FusedPartError, InvalidInputError
from .printPreparation import PrintSettings

__all__ = ['PartBodies', 'Revolved', 'Swept', 'exportFusedPart', 'fusePart', 'kernelsInstalled', 'partBodies']

chordTolerance = 0.02           # [mm] how far a chord of the mesh may stray from its surface
cutParts = 8                    # [-] parts the two stations' spacing beside a cut in an outline is drawn in
finestChord = 0.005             # [mm] the closest the mesh is refined to while the two kernels differ
volumeTolerance = 5.0e-4        # [-] of the part's volume, between the two kernels
areaTolerance = 1.0e-3          # [-] of the part's surface area, between the two kernels
metalTolerance = 1.0e-3         # [-] of the joined metal's volume, before the passages are cut
seamAttempts = 2                # [-] times the exact kernel joins the metal at once, its seams elsewhere the second
stepAttempts = 5                # [-] times it joins a ring to the rest, its seam elsewhere each time, where it could not at once
readBackTolerance = 1.0e-6      # [-] of the part's volume, between the mesh part and its STL
flatTolerance = 5.0e-3          # [mm] a corner of a flat drawing may move by when its polygons are joined
leastShown = 1.0                # [mm^2] of a metal body on the mesh kernel's surface, for the exact kernel to show it too
longestMarkEdge = 2.0           # [mm] of a facet of the part's mark
markReach = 2.5                 # [mm] either side of a mark's face its surface is looked for in
markHeightTolerance = 0.005     # [mm] of the exact part's surface from a mark's drawn height
markTolerance = 0.01            # [-] of the volume a mark should have, over what the mesh's chords account for
markFit = 1.0e-3                # [mm] a mark's face may lie off the part's for the mark to be built onto it
markAttempts, markNudge = 4, 0.01 # times the exact kernel joins a mark it cannot build on, and how far round it is moved each time [mm]
largestFilled = 1.0             # [mm^3] of a hollow shut in where bodies cross, that is filled with metal
faceTolerance = 0.01            # [mm] how near the jacket's end face a channel's end lies to open there
childFlag = '--fuse-part'       # the argument that starts the standalone build as the child
pitchName = 'channel pitch'     # what the mesh part calls one pitch's passages, joined into one mesh
kernelPackages = ('OCP', 'manifold3d')
pitchesPerCut, mostCuts = 10, 12 # pitches the exact kernel cuts with at once, and most cuts it makes
mostPoles, edgePoints = 100, 17 # poles past which a cut edge is refitted, and the points it is refitted through
pitchAttempts = 8               # tries at joining one pitch, its seams moved round between them

# What the child works through, in order, as the run's progress shows it
steps = ('Meshing the bodies', 'Fusing the mesh part', 'Building the exact bodies', 'Fusing the metal',
         'Cutting the passages', 'Writing the STEP file', 'Reading the STEP file back', 'Comparing the two parts',
         'Writing the print mesh', 'Checking how it prints')
alloyStep = 'Dividing the two alloys'    # and once more for a part of two, before its print mesh

#----------------------------------------------------------------------#
# -- Bodies -- #
#----------------------------------------------------------------------#

@dataclass
class Revolved:

    '''

    A solid of revolution, about the nozzle's axis or one of its own.

    Attributes:
    -----------
    name : str
        What it is, for messages.
    pieces : list
        Its closed meridional outline as (axial, radial) pieces in loop order [mm], each ending
        where the next starts. Two points are a straight edge; more are an interpolating spline.
    frame : tuple | None
        (origin [mm], unit direction) of the axis it turns about, the outline's axial distance
        measured from the origin; None turns it about the nozzle's.
    seam : float
        Angle about its axis of the edge the exact solid closes on [rad]. Its surface does not depend on it, but
        where two bodies of one axis cross with their edges in one plane the exact kernel can lose metal.

    '''

    name:   str
    pieces: list
    frame:  tuple | None = None
    seam:   float = 0.0

@dataclass
class Swept:

    '''

    A solid swept from a grid of closed sections.

    Attributes:
    -----------
    name : str
        What it is, for messages.
    grid : numpy.ndarray
        (m, n, 3) points [mm], round the section on axis 0 and along the sweep on axis 1.
    sectionDegree : int
        Spline degree round the section, 1 for a section with corners.
    ring : bool
        True where the sweep closes on itself round the axis; otherwise its two ends are capped flat.
    openEnds : tuple
        Ends of a tube, 0 and 1, that run on out through the part's surface.
    corners : tuple
        Points round the section, besides its first, where a smooth side ends and the next starts; the
        section is then a cubic on each side of its own, or straight between two points next to each other.
    buriedEnds : tuple
        Ends of a passage, 0 and 1, that stand inside another and are drawn narrower than what is left open there.

    '''

    name:          str
    grid:          np.ndarray
    sectionDegree: int = 3
    ring:          bool = False
    openEnds:      tuple = ()
    corners:       tuple = ()
    buriedEnds:    tuple = ()

@dataclass
class Wrapped:

    '''

    A flat drawing wrapped onto a face of revolution and given a thickness: the part's mark (`partMark`).

    The drawing's coordinates are distance round the axis and distance along the face's outline [mm], from its middle. Round
    the axis it is laid out at one radius, so a drawing on a cone narrows with the cone.

    Attributes:
    -----------
    name : str
        What it is, for messages.
    strokes, cells : list
        Convex counterclockwise polygons, (n, 2) arrays [mm], that together cover the drawing. They may overlap.
    gap : float
        Taken off the cells' joined outline all round [mm], so two that meet at a corner stand apart.
    along : numpy.ndarray
        Distance along the face's outline of each point of `line` [mm].
    line, normal : numpy.ndarray
        The outline, (axial, radial) [mm], and the unit vectors out of the face there.
    angle, radius : float
        Of the drawing's middle about the axis [rad], and the radius it is laid out at [mm].
    inner, outer : float
        Height off the face its two sides stand at [mm], the first inside the metal and the second outside.
    raised : bool
        True adds it to the metal and False cuts it out.

    '''

    name:    str
    strokes: list
    cells:   list
    gap:     float
    along:   np.ndarray
    line:    np.ndarray
    normal:  np.ndarray
    angle:   float
    radius:  float
    inner:   float
    outer:   float
    raised:  bool = True

    @property
    def depth(self) -> float:

        '''How far it stands off the face, or goes into it [mm].'''

        return self.outer if self.raised else -self.inner

    def profile(self, height: float):

        '''The face's outline moved off it by a height, as a cubic spline over the distance along it.'''

        from scipy.interpolate import make_interp_spline

        return make_interp_spline(self.along, self.line + height * self.normal, k = 3)

    def place(self, around: np.ndarray, along: np.ndarray, height: np.ndarray) -> np.ndarray:

        '''Points of the drawing at some height off the face, in the export frame [mm].'''

        from scipy.interpolate import make_interp_spline

        axial, radial = (make_interp_spline(self.along, self.line, k = 3)(along)
                         + np.asarray(height)[:, None] * make_interp_spline(self.along, self.normal, k = 3)(along)).T
        angle = self.angle + np.asarray(around) / self.radius
        return np.column_stack([axial, radial * np.cos(angle), radial * np.sin(angle)])

@dataclass
class PartBodies:

    '''

    Everything the fused part is made of, and what it should come out as.

    Attributes:
    -----------
    name : str
        The part's name, which its files and the STEP product carry.
    metal : list
        Revolved and Swept bodies the part's metal is the union of.
    pitch : list
        Swept passages that repeat round the axis, one pitch of them.
    copies : int
        How many pitches there are.
    bores : list
        Swept passages that do not repeat, the volutes' and their lines'.
    supports : list
        Swept bodies of metal inside the bores.
    density : float | None
        Of the part's alloy [kg/m^3].
    printing : printPreparation.PrintSettings | None
        The build orientation and limits the part's print check holds it to, the defaults unless
        given; None skips the check.
    trims : list
        Swept bodies cut from the joined metal before any passage is.
    datums : dict | None
        The part's datums and the areas they should have (`datumFeatures.layout`); None without any.
    ports : list
        Its instrument ports in plain numbers (`instrumentPorts.InstrumentPort.summary`), for whoever machines them.
    mark : Wrapped | None
        The mark on the finished part. It goes on last, so the metal and the passages are joined and checked without it.
    bond : Revolved | None
        Everything nearer the axis than the bond between two alloys (`partAlloys.bondBody`); None for a part of one.
    alloys : tuple
        The liner's and the jacket's, each (name, density [kg/m^3]).

    '''

    name:     str
    metal:    list
    pitch:    list
    copies:   int
    bores:    list = field(default_factory = list)
    supports: list = field(default_factory = list)
    density:  float | None = None
    printing: PrintSettings | None = field(default_factory = PrintSettings)
    trims:    list = field(default_factory = list)
    datums:   dict | None = None
    ports:    list = field(default_factory = list)
    mark:     Wrapped | None = None
    bond:     Revolved | None = None
    alloys:   tuple = ()

    @property
    def networks(self) -> int:

        '''Networks the coolant's passages should fall into: one through a volute, else one a pitch.'''

        return 1 if any(body.ring for body in self.bores) else self.copies

    @property
    def openings(self) -> int:

        '''Places the passages should reach the outside: the open channel ends all the way round, and the lines' ends.'''

        return self.copies * sum(len(body.openEnds) for body in self.pitch) + sum(len(body.openEnds) for body in self.bores)

def jacketSection(nozzle) -> tuple:

    '''

    The jacket's closed meridional outline, alone and with what shares its end faces.

    Returns:
    --------
    tuple
        The jacket's own outline, its gas side first, then its aft end, its shell and its forward end; the
        same with the shrouds joined on; and the outlines past the jacket's by name. Each is a list of
        (axial, radial) pieces in the export frame [mm].

    '''

    from .exports import jacketOutline

    def inMillimeters(pieces: list) -> list:

        return [(np.asarray(axial, dtype = float) * 1e3, np.asarray(radial, dtype = float) * 1e3) for axial, radial in pieces]

    outline = inMillimeters(jacketOutline(nozzle.xRegenNozzleTrimmed, nozzle.rRegenNozzleTrimmed,
                                          nozzle.xNozzleShell, nozzle.rNozzleShell))
    # The outlines past the jacket's are in NOVA's own axial direction
    others = {key: [(-axial, radial) for axial, radial in inMillimeters(getattr(nozzle, key))]
              for key in ('inletShroudOutline', 'outletShroudOutline', 'inletCollarOutline')
              if getattr(nozzle, key, None) is not None}
    return outline, spliceOutlines(outline, [pieces for key, pieces in others.items() if 'Shroud' in key]), others

def pitchPassages(nozzle) -> list:

    '''

    One pitch of a nozzle's coolant passages as the `Swept` tubes both kernels cut, in the export frame [mm].

    '''

    from .exports import _sectionDegree, exportFrame

    outline, channelDegree = jacketSection(nozzle)[0], _sectionDegree(nozzle.channelType)
    pitch = []
    for label, body, degree in (('channel', 'Channel', channelDegree), ('down channel', 'ChannelDown', 3),
                                ('split channel A', 'ChannelSplitA', 3), ('split channel B', 'ChannelSplitB', 3),
                                ('return bend', 'ReturnBend', 3), ('inlet port', 'InletPort', 3)):
        arrays = [getattr(nozzle, f'{c}{body}', None) for c in 'xyz']
        if any(values is None or np.size(values) == 0 for values in arrays):
            continue
        points = np.stack(exportFrame(*arrays), axis = -1)
        openEnds = tuple(end for end in (0, 1) if 'channel' in label and _opensAt(points, -end, (outline[1], outline[3])))
        pitch.append(Swept(label, points, degree, openEnds = openEnds))
    return pitch

def partBodies(nozzle, name: str = 'nozzle', finished: bool = True) -> PartBodies:

    '''

    Every body of a generated nozzle's fused part, kernel-neutral.

    The radiation-cooled extension and an ablative liner are parts of their own, in another alloy,
    and are left out.

    Parameters:
    -----------
    nozzle : Nozzle
        A generated nozzle with a cooling jacket.
    name : str
        The part's name.
    finished : bool
        False leaves out what is drawn on the other bodies, the blends between them and the datums.

    Raises:
    -------
    InvalidInputError
        If the nozzle has no jacket to fuse.
    FusedPartError
        If a volute is a cutwater scroll.

    '''

    from .exports import exportFrame, voluteArrays, voluteSectionDegree
    from .interfaceFlanges import ENDS, joinFlange
    from .printPreparation import endFace, endFaceRing
    from .materials import wallMaterialCurves

    if nozzle.makeCoolingChannels == 'off' or np.ndim(getattr(nozzle, 'xChannel', None)) != 2:
        raise InvalidInputError(
            message = 'The fused part joins a cooling jacket to its passages and volutes, and this nozzle has '
                      'no jacket. Switch makeCoolingChannels on.',
            parameterName = 'makeCoolingChannels', value = nozzle.makeCoolingChannels, validRange = 'on')

    def grid(body: str, sectionOnAxis: int = 0) -> np.ndarray | None:

        arrays = [getattr(nozzle, f'{c}{body}', None) for c in 'xyz']
        if any(values is None or np.size(values) == 0 for values in arrays):
            return None
        points = np.stack(exportFrame(*arrays), axis = -1)
        return np.transpose(points, (1, 0, 2)) if sectionOnAxis == 1 else points

    # -- Metal of revolution, and one pitch of passages -- #
    outline, joined, others = jacketSection(nozzle)
    circuit = getattr(nozzle, 'coolantCircuitSolution', None)
    copies, pitch = int(circuit.up.channelCount if circuit is not None else nozzle.nChannel), pitchPassages(nozzle)

    # The print check's orientation and limits, lengths onto millimeters. A nozzle pickled before
    # they existed takes the defaults
    defaults = PrintSettings()
    printing = PrintSettings(
        tilt = float(getattr(nozzle, 'printTilt', defaults.tilt)),
        clocking = float(getattr(nozzle, 'printClocking', defaults.clocking)),
        overhangAngle = float(getattr(nozzle, 'printOverhangAngle', defaults.overhangAngle)),
        unsupportedHole = 1e3 * float(getattr(nozzle, 'printUnsupportedHole', 1e-3 * defaults.unsupportedHole)),
        smallestHole = 1e3 * float(getattr(nozzle, 'printSmallestHole', 1e-3 * defaults.smallestHole)),
        machiningStock = 1e3 * float(getattr(nozzle, 'printMachiningStock', 0.0) or 0.0))

    # -- The jacket. A flange stands on its end in place of the face, its own stock on it already. Each other
    # end face no shroud starts on and no channel opens through is squared to the axis and carried out by the
    # machining stock, by a ring that shares the face (`endFaceRing`) -- #
    plain, flanged = [], {ENDS[end]: flange for end, flange in (getattr(nozzle, 'interfaceFlanges', None) or {}).items()}
    for outward in (-1.0, 1.0):
        if outward in flanged:
            path = [(-1e3 * axial, 1e3 * radial) for axial, radial in flanged[outward].path]
            joined = joinFlange(joined, path, outward)
            plain.append(outward)
            continue
        face = endFace(joined, outward)
        if face is None or any(_opensAt(body.grid, -end, (face,)) for body in pitch for end in body.openEnds):
            continue
        plain.append(outward)
        ring = endFaceRing(face, outward, printing.machiningStock)
        if ring is not None:
            joined = spliceOutlines(joined, [ring])
    metal = [Revolved('jacket', joined)]
    if 'inletCollarOutline' in others:
        metal.append(Revolved('port collar', others['inletCollarOutline']))

    # -- The volutes -- #
    bores, supports = [], []
    for side in ('Inlet', 'Outlet'):
        volute = getattr(nozzle, f'{side.lower()}Volute', None)
        if volute is None:
            continue
        # Both kernels take a scroll for a ring that closes on itself, so one that stops short of a full
        # turn would be fused with its throat drawn down to its tongue, and no check would tell
        if not stepWriter.gridCloses(grid(f'{side}Volute', 1), axis = 1, tolerance = 1e-3):
            raise FusedPartError(f'The {side.lower()} volute is a cutwater scroll, which stops short of a full turn, and the '
                                 'fused part is drawn for a ring.', check = 'bodies')
        degree = voluteSectionDegree(nozzle, side)
        bores.append(Swept(f'{side.lower()} volute bore', grid(f'{side}Volute', 1), degree, ring = True))
        metal.append(Swept(f'{side.lower()} volute shell', grid(f'{side}VoluteShell', 1), degree, ring = True))
        for part in {'thick': ('Wall', 'Upper', 'Lower'), 'thin': ('Wall', 'Upper')}.get(volute.circlePrintability, ()):
            points = np.stack(exportFrame(*voluteArrays(nozzle, f'{side}VoluteSupport{part}')), axis = -1)
            supports.append(Swept(f'{side.lower()} volute support {part.lower()}',
                                  np.transpose(points, (1, 0, 2)), 1, ring = True))

    # -- Each volute's line and the fitting it ends in. The bore opens through the fitting's face, and
    # a flange's bolt holes are cut from the metal -- #
    trims, datums = [], None
    for side in ('inlet', 'outlet'):
        line = getattr(nozzle, f'{side}Line', None)
        if line is None:
            continue
        metal.append(Swept(f'{side} line', np.stack(exportFrame(*line.shell), axis = -1)))
        bores.append(Swept(f'{side} line bore', np.stack(exportFrame(*line.passage), axis = -1), openEnds = (1,)))
        if line.body is not None:
            loop = 1e3 * np.vstack([line.body['outline'], line.body['outline'][:1]])
            pieces = [(loop[k:k + 2, 0], loop[k:k + 2, 1]) for k in range(len(loop) - 1)]
            metal.append(Revolved(f'{side} fitting', pieces, (np.array(exportFrame(*line.bodyOrigin)),
                                                              np.array(exportFrame(*line.direction, scale = 1.0)))))
            trims += [Swept(f'{side} bolt hole {k + 1}', np.stack(exportFrame(*hole), axis = -1))
                      for k, hole in enumerate(line.boltHoles())]

    # -- The interface flanges' bolt holes, blind at their tap drill and coned at the bottom -- #
    for flange in flanged.values():
        for label, holes in (('hole', flange.boltHoles()), ('hole tip', flange.holeTips())):
            trims += [Swept(f'{flange.end} flange {label} {k + 1}', np.stack(exportFrame(*hole), axis = -1))
                      for k, hole in enumerate(holes)]

    # -- The bosses instruments screw into, each port drilled through its boss to the passage it reads. The port opens
    # through its face -- #
    ports = (getattr(nozzle, 'placedPorts', None) or []) if finished else []
    for port in ports:
        metal.append(Swept(f'{port.name} boss', port.boss()))
        # The port's cone narrows to a point inside the hole
        bores += [Swept(f'{port.name} {label}', tube, openEnds = (1,) if label == 'port' else (),
                        buriedEnds = (1,) if label == 'port cone' else ()) for label, tube in port.passages()]

    # -- The fillets where one body meets another -- #
    if finished:
        metal += [body for blend in getattr(nozzle, 'jointBlends', None) or [] for body in blend.bodies]

    # -- The datums, on the end face that stands on the plate and on the shell -- #
    if finished and getattr(nozzle, 'printDatums', 'off') == 'on':
        datums = _partDatums(nozzle, outline[2], joined, plain, metal, printing)
        metal.append(Revolved(datumFeatures.bandName, datums['band']))
        trims.append(Swept(datumFeatures.flatName, datums['cut'], 1))

    mark, bond, alloys = getattr(nozzle, 'placedMark', None) if finished else None, None, ()
    if finished and getattr(nozzle, 'shellMaterial', None):
        from .partAlloys import bondBody

        bond = bondBody(nozzle, metal)
        alloys = tuple((curves['material'], float(curves['density']))
                       for curves in map(wallMaterialCurves, (nozzle.material, nozzle.shellMaterial)))
    return PartBodies(name = name, metal = metal, pitch = pitch, copies = copies, bores = bores,
                      supports = supports, density = float(wallMaterialCurves(nozzle.material)['density']),
                      printing = printing, trims = trims, datums = datums['report'] if datums else None,
                      ports = [port.summary() for port in ports], mark = None if mark is None else mark.body, bond = bond, alloys = alloys)

def thinnestShell(nozzle) -> float:

    '''

    The thinnest the shell is anywhere along the jacket [m], so a body rooted half that deep in it stays
    inside it wherever it stands.

    '''

    built = getattr(nozzle, 'shellThicknessTrimmed', None)
    return float(nozzle.shellThickness) if built is None or len(built) == 0 else float(np.min(built))

def _partDatums(nozzle, shell: tuple, joined: list, plain: list, metal: list, printing: PrintSettings) -> dict:

    '''

    The datums of a nozzle's part (`datumFeatures.layout`).

    Parameters:
    -----------
    nozzle : Nozzle
        The generated nozzle, for the settings and the volutes' throats.
    shell : tuple
        The shell's outside, (axial, radial) [mm].
    joined : list
        The jacket's outline with its shrouds and end rings [mm].
    plain : list
        The jacket's ends that are plain faces, -1 the aft and +1 the forward.
    metal : list
        The part's other metal bodies, the jacket first.
    printing : PrintSettings
        The build orientation, the overhang limit and the machining stock.

    '''

    from .exports import exportFrame
    from .interfaceFlanges import ENDS
    from .printPreparation import axialUp, endFace

    # The end on the plate looks along the export frame's X as NOVA's own axial direction builds: the
    # aft end, toward -X, at a tilt of 0
    try:
        outward = axialUp(printing.tilt)
    except ValueError:
        raise FusedPartError(f'Datum A is the jacket\'s end face on the plate, which takes a build along the nozzle '
                             f'axis: printTilt 0 or 180, not {printing.tilt:g}.', check = 'datums') from None
    if outward not in plain:
        raise FusedPartError(f'Datum A is the jacket\'s {"aft" if outward < 0 else "forward"} end face, which stands on '
                             'the plate, and that end is not a plain face: channels open through it or climb from it to '
                             'a volute. Switch printDatums off, or print the part the other way up.', check = 'datums')

    # A flange is part of the jacket's own outline, so the stretch of shell it stands on is counted apart
    flanges = {ENDS[end]: flange for end, flange in (getattr(nozzle, 'interfaceFlanges', None) or {}).items()}
    blocked = [tuple(sorted(-1e3 * axial for axial in flange.axialRange)) for flange in flanges.values()]
    for body in metal[1:]:
        if isinstance(body, Swept):
            axial = body.grid[..., 0]
        else:
            axial = np.concatenate([a for a, _ in body.pieces])
            if body.frame is not None:
                # Turned about a line's end, its axial reach is that of the circles its outline sweeps
                lean, radial = float(body.frame[1][0]), np.concatenate([r for _, r in body.pieces])
                middle, reach = body.frame[0][0] + lean * axial, radial * math.sqrt(max(1.0 - lean**2, 0.0))
                axial = np.concatenate([middle - reach, middle + reach])
        blocked.append((float(np.min(axial)), float(np.max(axial))))

    # Each scroll's throat is its largest section, taken before any roof is drawn on it
    throats = []
    for side in ('Outlet', 'Inlet'):
        volute = getattr(nozzle, f'{side.lower()}Volute', None)
        if volute is None:
            continue
        sections = np.stack(exportFrame(volute.zVolute, volute.xVolute, volute.yVolute), axis = -1)[:, :-1]
        centers = sections.mean(axis = 1)
        largest = int(np.argmax(np.linalg.norm(sections - centers[:, None], axis = -1).mean(axis = 1)))
        throats.append((f'{side.lower()} volute', centers[largest]))

    # Each line's finished face, where the rest of the feed system meets the part, and the way it looks
    faces = [(f'{side} {line.kind if line.size else "line"} face', np.array(exportFrame(*line.face)),
              np.array(exportFrame(*line.direction, scale = 1.0)))
             for side, line in ((side, getattr(nozzle, f'{side}Line', None)) for side in ('outlet', 'inlet')) if line is not None]

    # NOVA's axial origin is the throat plane
    far = -outward
    places = [('throat plane', 0.0),
              ('forward end of the jacket' if far > 0 else 'aft end of the jacket',
               far * max(float(np.max(far * np.asarray(axial))) for axial, _ in joined))]
    places += [(f'{flange.end} flange face', -1e3 * flange.face) for flange in flanges.values()]
    position, clocking = (getattr(nozzle, key, None) for key in ('datumBandPosition', 'datumFlatClocking'))
    settings = datumFeatures.DatumSettings(
        position = None if position is None else -1e3 * float(position), width = 1e3 * float(nozzle.datumBandWidth),
        height = 1e3 * float(nozzle.datumBandHeight), clocking = None if clocking is None else float(clocking))
    return datumFeatures.layout(settings, endFace(joined, outward), outward, shell, blocked, throats, places,
                                printing.machiningStock, printing.overhangAngle, 0.5e3 * thinnestShell(nozzle), faces,
                                openings = 1e6 * flanges[outward].holeArea if outward in flanges else 0.0)

def spliceOutlines(outline: list, others: list) -> list:

    '''

    The outline of solids of revolution that share a straight edge, with that edge gone.

    A shroud starts on the jacket's own end face, so the two share an edge of their outlines exactly
    and their union is the one outline that goes round both. Joined here they need no boolean, which
    in OpenCASCADE can drop one of two solids that meet on a whole face without an error.

    Parameters:
    -----------
    outline : list
        The first solid's closed outline, (axial, radial) pieces in loop order.
    others : list
        The other solids' outlines. Each has one edge that is an edge of the outline.

    Raises:
    -------
    FusedPartError
        If an outline shares no edge with the one it joins.

    '''

    def ends(piece: tuple) -> tuple:

        axial, radial = piece
        return np.array([axial[0], radial[0]]), np.array([axial[-1], radial[-1]])

    def same(a: np.ndarray, b: np.ndarray) -> bool:

        return bool(np.linalg.norm(a - b) < 1e-6)

    for other in others:
        found = None
        for i, piece in enumerate(outline):
            for j, candidate in enumerate(other):
                if len(piece[0]) == 2 and len(candidate[0]) == 2:
                    (a, b), (c, d) = ends(piece), ends(candidate)
                    if (same(a, c) and same(b, d)) or (same(a, d) and same(b, c)):
                        found = (i, j, same(a, c))
        if found is None:
            raise FusedPartError('Two bodies of revolution that should share a face do not.', check = 'bodies')
        i, j, sameWay = found
        # The rest of the other loop runs from the shared edge's end to its start. Where the two
        # loops run the edge the same way, that is against the outline, so it is turned round
        rest = other[j + 1:] + other[:j]
        if sameWay:
            rest = [(axial[::-1], radial[::-1]) for axial, radial in rest[::-1]]
        outline = outline[:i] + rest + outline[i + 1:]
    return outline

def _opensAt(points: np.ndarray, end: int, endFaces: tuple) -> bool:

    '''Whether a channel's end section sits on one of the jacket's end faces, where nothing gathers it.'''

    center = points[:-1, end].mean(axis = 0)
    meridional = np.array([center[0], np.hypot(center[1], center[2])])
    for axial, radial in endFaces:
        first, last = np.array([axial[0], radial[0]]), np.array([axial[-1], radial[-1]])
        edge = last - first
        along = (meridional - first) @ edge / (edge @ edge)
        if 0.0 < along < 1.0 and np.linalg.norm(meridional - first - along * edge) < faceTolerance:
            return True
    return False

#----------------------------------------------------------------------#
# -- Surfaces as meshes -- #
#----------------------------------------------------------------------#

def _segments(radius: float, chord: float = chordTolerance) -> int:

    '''Polygon sides that hold a circle of this radius to the chord tolerance.'''

    return max(8, int(math.ceil(np.pi / math.acos(1.0 - chord / max(radius, 2.0 * chord)))))

def _adaptiveParameters(rows: np.ndarray, parameters: np.ndarray, minimum: int,
                        chord: float = chordTolerance) -> np.ndarray:

    '''

    Parameters along a family of curves, spaced so no chord strays past the tolerance.

    A chord of length ds on a curve of curvature k sags k ds^2 / 8, so the local spacing is
    sqrt(8 tol / k). The samples are placed evenly in the count that spacing implies, taking the
    worst of the rows at each parameter.

    Parameters:
    -----------
    rows : numpy.ndarray
        (curves, samples, 3) points.
    parameters : numpy.ndarray
        Their parameters, evenly spaced and fine.
    minimum : int
        Fewest samples to return.
    chord : float
        The tolerance [mm].

    '''

    first = np.gradient(rows, parameters, axis = 1)
    second = np.gradient(first, parameters, axis = 1)
    speed = np.linalg.norm(first, axis = -1)
    curvature = np.linalg.norm(np.cross(first, second), axis = -1) / np.maximum(speed, 1e-30)**3
    density = (np.sqrt(curvature / (8.0 * chord)) * speed).max(axis = 0)
    count = np.concatenate([[0.0], np.cumsum(0.5 * (density[1:] + density[:-1]) * np.diff(parameters))])
    samples = max(minimum, int(math.ceil(count[-1])) + 1)
    if count[-1] <= 0.0:
        return np.linspace(parameters[0], parameters[-1], samples)
    return np.interp(np.linspace(0.0, count[-1], samples), count, parameters)

def _gridTriangles(around: int, along: int, wrap: bool) -> np.ndarray:

    '''Triangles of a grid closed round axis 0, and round axis 1 where `wrap`.'''

    i, j = np.meshgrid(np.arange(around), np.arange(along if wrap else along - 1), indexing = 'ij')
    i, j = i.ravel(), j.ravel()
    a, b = i * along + j, ((i + 1) % around) * along + j
    c, d = ((i + 1) % around) * along + (j + 1) % along, i * along + (j + 1) % along
    return np.vstack([np.column_stack([a, b, c]), np.column_stack([a, c, d])])

def _outward(vertices: np.ndarray, triangles: np.ndarray) -> tuple:

    '''The mesh with its facets facing out, by the sign of the volume they enclose.'''

    corners = vertices[triangles]
    enclosed = np.einsum('ij,ij->i', corners[:, 0], np.cross(corners[:, 1], corners[:, 2])).sum()
    return vertices, triangles if enclosed > 0.0 else triangles[:, ::-1]

def sweptFit(body: Swept) -> dict:

    '''

    The surface both kernels take for a swept body, the one its own STEP file carries.

    A section with corners is a polygon, and a point of it that sits on the straight line between its
    neighbors, in the same proportion at every station, shapes nothing. Those points are left out, so
    a straight side is one strip of the surface rather than several.

    '''

    grid = body.grid
    if body.sectionDegree == 1:
        keep = [0]
        for i in range(1, len(grid) - 1):
            before, here, after = grid[keep[-1]], grid[i], grid[i + 1]
            side = after - before
            share = np.sum((here - before) * side, axis = 1) / np.maximum(np.sum(side * side, axis = 1), 1e-30)
            off = np.linalg.norm(here - before - share[:, None] * side, axis = 1).max()
            if off > 1e-6 or np.ptp(share) > 1e-9:
                keep.append(i)
        grid = grid[keep + [len(grid) - 1]]
    fit = stepWriter.fitSweptSurface(grid, sectionDegree = body.sectionDegree, sweepDegree = 3, closedSweep = body.ring,
                                     corners = body.corners)
    for end in body.openEnds:
        fit = _extended(fit, grid, end)
    return fit

def _extended(fit: dict, grid: np.ndarray, end: int) -> dict:

    '''

    A tube's fit carried on past one end, out to a flat section one section radius away.

    The surface up to the end is the one fitted, to the last bit the spline holds. Past it, each line
    along the tube is one cubic that leaves the end with the fit's own direction and arrives square to
    a copy of the end section moved out along that section's normal. The two join with one continuous
    derivative, at a double knot, so the surface has no crease and the solid no edge there.

    Parameters:
    -----------
    fit : dict
        From `stepWriter.fitSweptSurface`, or this.
    grid : numpy.ndarray
        The grid it was fitted to.
    end : int
        0 for the first station, 1 for the last.

    '''

    from scipy.interpolate import BSpline, make_interp_spline

    degree = fit['alongDegree']
    spline = BSpline(fit['alongKnotVector'], np.moveaxis(fit['net'], 1, 0), degree)
    edge = float(fit['alongKnots'][-1 if end else 0])

    section, inward = grid[:-1, -1 if end else 0], grid[:-1, -2 if end else 1].mean(axis = 0)
    center = section.mean(axis = 0)
    normal = np.linalg.svd(section - center, full_matrices = False)[2][-1]
    normal = normal if normal @ (inward - center) < 0.0 else -normal
    reach = float(np.linalg.norm(section - center, axis = 1).max())

    # The parameter goes on at the pace it has, so the cubic is as long in it as the reach is
    pace = float(np.linalg.norm(np.diff(grid[:-1].mean(axis = 0), axis = 0), axis = 1).sum()
                 / (fit['alongKnots'][-1] - fit['alongKnots'][0]))
    span = reach / pace
    sign = 1.0 if end else -1.0
    value, slope = spline(edge), spline(edge, nu = 1) * sign * span
    arrive, arriveSlope = value + reach * normal, reach * normal

    def line(v: np.ndarray) -> np.ndarray:

        inside = spline(np.clip(v, fit['alongKnots'][0], fit['alongKnots'][-1]))
        s = np.clip((v - edge) * sign / span, 0.0, 1.0)[:, None, None]
        past = ((2.0 * s**3 - 3.0 * s**2 + 1.0) * value + (s**3 - 2.0 * s**2 + s) * slope
                + (3.0 * s**2 - 2.0 * s**3) * arrive + (s**3 - s**2) * arriveSlope)
        return np.where(s > 0.0, past, inside)

    # The whole line lies in one spline space, so interpolating it at that space's own abscissae
    # gives it exactly
    knots = np.asarray(fit['alongKnotVector'], dtype = float)
    inner = knots[degree + 1:-(degree + 1)]
    ends = (knots[0], edge + span) if end else (edge - span, knots[-1])
    inner = np.sort(np.concatenate([inner, [edge] * (degree - 1)]))
    vector = np.concatenate([[ends[0]] * (degree + 1), inner, [ends[1]] * (degree + 1)])
    abscissae = np.clip([vector[i + 1:i + degree + 1].mean() for i in range(len(vector) - degree - 1)],
                        vector[0], vector[-1])
    net = make_interp_spline(abscissae, line(abscissae), k = degree, t = vector).c

    distinct, multiplicities = np.unique(vector, return_counts = True)
    return {**fit, 'net': np.moveaxis(net, 0, 1), 'alongKnotVector': vector, 'alongKnots': distinct,
            'alongMultiplicities': multiplicities, 'alongParameters': abscissae}

def drawnGrid(body: Swept, aroundCount: int | None = None, chord: float = chordTolerance, stations: bool = False) -> np.ndarray:

    '''

    Points on a swept body's fitted surface, close enough that straight lines between them keep within the chord tolerance.

    Parameters:
    -----------
    body : Swept
        The body.
    aroundCount : int | None
        Segments round a smooth section; None takes the body's own radius.
    chord : float
        The tolerance [mm].
    stations : bool
        True for the sections the body was given by and none between them.

    Returns:
    --------
    numpy.ndarray
        (m, n, 3) points [mm], round the section on axis 0 with the first not repeated, and along the sweep on axis 1, where a
        ring's first is not repeated either.

    '''

    from scipy.interpolate import BSpline

    fit = sweptFit(body)

    def evaluate(u: np.ndarray, v: np.ndarray) -> np.ndarray:

        round_ = BSpline.design_matrix(u, fit['aroundKnotVector'], fit['aroundDegree']).toarray()
        along_ = BSpline.design_matrix(v, fit['alongKnotVector'], fit['alongDegree']).toarray()
        return np.stack([round_ @ fit['net'][..., d] @ along_.T for d in range(3)], axis = -1)

    # A section with corners is fitted at degree one, so its own points are its mesh
    if fit['aroundDegree'] == 1:
        u = np.asarray(fit['aroundParameters'])[:-1]
    elif body.corners:
        # Each side to the tolerance on its own, a straight one from corner to corner
        marks, across = np.asarray(fit['aroundParameters'])[[0, *body.corners, -1]], np.linspace(*fit['alongKnots'][[0, -1]], 25)
        sides = []
        for start, stop in zip(marks[:-1], marks[1:]):
            fine = np.linspace(start, stop, 401)
            sides.append(_adaptiveParameters(evaluate(fine, across).transpose(1, 0, 2), fine, 2, chord)[:-1])
        u = np.concatenate(sides)
    else:
        u = np.linspace(0.0, 1.0, (aroundCount or _segments(sectionRadius(body), chord)) + 1)[:-1]
    if stations or fit['alongDegree'] == 1:
        v = np.asarray(fit['alongParameters'])
    else:
        fine = np.linspace(fit['alongKnots'][0], fit['alongKnots'][-1], 4001)
        v = _adaptiveParameters(evaluate(np.linspace(0.0, 1.0, 9)[:-1], fine), fine, 2 * body.grid.shape[1], chord)
    return evaluate(u, v[:-1] if body.ring else v)

def sweptMesh(body: Swept, aroundCount: int | None = None, chord: float = chordTolerance) -> tuple:

    '''

    A swept body's fitted surface as a closed mesh, within the chord tolerance of it.

    Parameters:
    -----------
    body : Swept
        The body.
    aroundCount : int | None
        Segments round a smooth section; None takes the body's own radius. Bodies that meet on a
        shared section take one count, so their meshes share its vertices.
    chord : float
        The tolerance [mm].

    Returns:
    --------
    tuple : (vertices, triangles), facing out

    '''

    points = drawnGrid(body, aroundCount, chord)
    around, along = points.shape[:2]
    vertices, triangles = points.reshape(-1, 3), _gridTriangles(around, along, body.ring)
    if not body.ring:
        # Each end is a fan about its section's center, wound against the side it closes
        first, last = len(vertices), len(vertices) + 1
        vertices = np.vstack([vertices, points[:, 0].mean(axis = 0), points[:, -1].mean(axis = 0)])
        i = np.arange(around)
        k = (i + 1) % around
        triangles = np.vstack([triangles,
                               np.column_stack([np.full(around, first), k * along, i * along]),
                               np.column_stack([np.full(around, last), i * along + along - 1, k * along + along - 1])])
    return _outward(vertices, triangles)

def stitched(meshes: list, tolerance: float = 1e-6) -> list:

    '''

    Closed meshes, with those that share a face joined across it.

    Two bodies that meet on a section carry it to rounding. A vertex within the tolerance [mm] of one
    in an earlier mesh takes that one's place, so the shared face is the same triangles in both, facing
    opposite ways. Both copies go, and the two meshes are one closed mesh. A boolean would have to
    merge the two faces itself, and the mesh kernel leaves slivers where it has triangulated one of
    them afresh.

    Returns:
    --------
    list : (vertices, triangles) of each mesh left, facing as the ones given do

    '''

    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree

    placed = np.zeros((0, 3))
    facets, owners = [], []
    for owner, (vertices, triangles) in enumerate(meshes):
        vertices = np.array(vertices, dtype = float)
        if len(placed):
            distance, index = cKDTree(placed).query(vertices, distance_upper_bound = tolerance)
            near = np.isfinite(distance)
            vertices[near] = placed[index[near]]
        facets.append(np.asarray(triangles, dtype = np.int64) + len(placed))
        owners.append(np.full(len(triangles), owner))
        placed = np.vstack([placed, vertices])

    # Adding zero gives a negative zero the same bits as a positive one
    points, index = np.unique(placed + 0.0, axis = 0, return_inverse = True)
    facets, owners = index.reshape(-1)[np.concatenate(facets)], np.concatenate(owners)

    _, group, uses = np.unique(np.sort(facets, axis = 1), axis = 0, return_inverse = True, return_counts = True)
    shared = uses[group.reshape(-1)] == 2
    order = np.argsort(group.reshape(-1)[shared], kind = 'stable')
    pairs = owners[shared][order].reshape(-1, 2)
    count, chain = connected_components(
        coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape = (len(meshes), len(meshes))),
        directed = False)

    joined = []
    for k in range(count):
        kept = facets[~shared & (chain[owners] == k)]
        used, local = np.unique(kept, return_inverse = True)
        joined.append((points[used], local.reshape(-1, 3)))
    return joined

def sectionRadius(body: Swept) -> float:

    '''The largest reach of a swept body's sections from their centers [mm].'''

    return float(np.linalg.norm(body.grid - body.grid[:-1].mean(axis = 0, keepdims = True), axis = 2).max())

def turnedOnto(direction) -> np.ndarray:

    '''A rotation that takes the X axis onto a unit direction: its columns are the turned axes.'''

    x = np.asarray(direction, dtype = float) / np.linalg.norm(direction)
    y = np.cross(x, [1.0, 0.0, 0.0] if abs(x[0]) < 0.9 else [0.0, 1.0, 0.0])
    y /= np.linalg.norm(y)
    return np.column_stack([x, y, np.cross(x, y)])

def drawnPieces(pieces: list, chord: float = chordTolerance) -> list:

    '''

    An outline's (axial, radial) pieces as both kernels draw them, each with both its ends.

    A piece of more than two points is a spline through them, which leaves the straight lines between them by as much as a
    millimeter where the jacket's stations are far apart and its wall turns fast, as at the throat.

    Parameters:
    -----------
    pieces : list
        The outline's (axial, radial) pieces.
    chord : float
        How far straight lines between the points given back may lie off it [mm].

    '''

    from scipy.interpolate import splev

    drawn = []
    for axial, radial in pieces:
        if len(axial) > 2:
            tck = stepWriter.fitProfileSpline(axial, radial)['tck']
            fine = np.linspace(0.0, 1.0, 20001)
            a, r = splev(fine, tck)
            axial, radial = splev(_adaptiveParameters(np.column_stack([a, r, np.zeros_like(a)])[None], fine, 16, chord), tck)
        drawn.append((np.asarray(axial, dtype = float), np.asarray(radial, dtype = float)))
    return drawn

def drawnOutline(pieces: list, chord: float = chordTolerance) -> np.ndarray:

    '''A closed outline as both kernels draw it (`drawnPieces`): its (axial, radial) points in loop order, the first not repeated.'''

    return np.vstack([np.column_stack(piece)[:-1] for piece in drawnPieces(pieces, chord)])

def cutPiece(piece: tuple, near: np.ndarray) -> tuple:

    '''

    An outline's piece cut in two where the curve both kernels draw through it passes nearest a point.

    A spline through what is left of a piece's points is not the curve it was near the cut, by up to 0.16 mm toward a jacket's ends
    and 0.96 mm at its throat, on the shipped engine and the examples. So each half takes points of that curve close together there
    (`cutParts`), which keeps it to 0.001 and 0.011 mm.

    Parameters:
    -----------
    piece : tuple
        (axial, radial) [mm].
    near : numpy.ndarray
        (axial, radial) of the point [mm].

    Returns:
    --------
    tuple
        The half before the cut and the half after it, (axial, radial) each, None for one with no length, and the point they meet at.

    '''

    from scipy.interpolate import splev
    from scipy.optimize import minimize_scalar

    points = np.column_stack(piece).astype(float)
    fit = stepWriter.fitProfileSpline(*points.T)
    stations = np.asarray(fit['parameters'])

    def at(u) -> np.ndarray:

        return np.column_stack(splev(np.atleast_1d(u), fit['tck']))

    fine = np.linspace(0.0, 1.0, 20001)
    k = int(np.argmin(np.linalg.norm(at(fine) - near, axis = 1)))
    cut = float(minimize_scalar(lambda u: float(np.sum((at(u)[0] - near)**2)), method = 'bounded', options = {'xatol': 1e-12},
                                bounds = (fine[max(k - 1, 0)], fine[min(k + 1, len(fine) - 1)])).x)
    point, halves = at(cut)[0], []
    for way in (-1.0, 1.0):
        beyond = stations[way * (stations - cut) > 0.0][::int(way)]
        # An end of the piece within a micrometer of the cut leaves nothing on that side
        if not len(beyond) or np.linalg.norm(at(beyond[-1])[0] - point) < 1e-3:
            halves.append(None)
            continue
        if len(points) == 2:
            half = np.vstack([point, at(beyond[-1])])
        else:
            # The span the cut leaves may be a sliver, so the close points are laid over the one past it too
            reach = beyond[min(1, len(beyond) - 1)]
            half = np.vstack([point, at(cut + np.arange(1, cutParts) / cutParts * (reach - cut)), at(beyond[min(1, len(beyond) - 1):])])
        halves.append(tuple(half[::int(way)].T))
    return halves[0], halves[1], point

def revolvedMesh(body: Revolved, aroundCount: int, chord: float = chordTolerance) -> tuple:

    '''A solid of revolution as a closed mesh, its outline sampled to the chord tolerance, facing out.'''

    loop = drawnOutline(body.pieces, chord)

    angle = np.linspace(0.0, 2.0 * np.pi, aroundCount + 1)[:-1]
    grid = np.stack([np.outer(loop[:, 0], np.ones(aroundCount)), np.outer(loop[:, 1], np.cos(angle)),
                     np.outer(loop[:, 1], np.sin(angle))], axis = -1)
    if body.frame is not None:
        grid = np.asarray(body.frame[0], dtype = float) + grid @ turnedOnto(body.frame[1]).T
    return _outward(grid.reshape(-1, 3), _gridTriangles(len(loop), aroundCount, wrap = True))

def drawingOf(body: Wrapped):

    '''A wrapped drawing's polygons joined in the flat, as the mesh kernel's cross-section [mm].'''

    from manifold3d import CrossSection, JoinType

    drawing = CrossSection([np.asarray(polygon, dtype = float) for polygon in body.strokes]).simplify(flatTolerance)
    if body.cells:
        cells = CrossSection([np.asarray(polygon, dtype = float) for polygon in body.cells]).simplify(flatTolerance)
        drawing += cells.offset(-body.gap, JoinType.Miter, 2.0)
    return drawing

def flatPoints(body: Wrapped) -> tuple:

    '''

    A point well inside each separate piece of a wrapped drawing, and points of the bare face between them: the light cells
    of its code and the ground its letters stand on, both (n, 2) [mm].

    '''

    from manifold3d import CrossSection, JoinType, triangulate

    def inside(shape) -> list:

        found = []
        for piece in shape.decompose():
            rings = [np.asarray(ring) for ring in piece.to_polygons()]
            corners = np.vstack(rings)[np.asarray(triangulate(rings))]
            across = corners - np.roll(corners, 1, axis = 1)
            sides = np.linalg.norm(across, axis = 2)
            area = 0.5 * np.abs(across[:, 0, 0] * across[:, 1, 1] - across[:, 0, 1] * across[:, 1, 0])
            # The center of the circle inside the triangle that has the widest one
            best = int(np.argmax(area / sides.sum(axis = 1)))
            opposite = np.roll(sides[best], 1)
            found.append(opposite @ corners[best] / opposite.sum())
        return found

    drawing = drawingOf(body)
    low, high = np.reshape(drawing.bounds(), (2, 2))
    ground = CrossSection.square(tuple(high - low + 2.0)).translate(tuple(low - 1.0)) - drawing
    # Narrow necks are closed, so that each hollow of a letter and each light cell counts apart
    return np.array(inside(drawing)), np.array(inside(ground.offset(-0.1, JoinType.Miter, 2.0)))

#----------------------------------------------------------------------#
# -- The mesh part -- #
#----------------------------------------------------------------------#

def _separateSurfaces(triangles: np.ndarray) -> tuple:

    '''How many separate surfaces a triangle mesh has, and which one each used vertex and each facet is on.'''

    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    triangles = np.unique(np.asarray(triangles, dtype = np.int64), return_inverse = True)[1].reshape(-1, 3)
    count = int(triangles.max()) + 1
    links = np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]]])
    surfaces, label = connected_components(
        coo_matrix((np.ones(len(links), dtype = np.int8), (links[:, 0], links[:, 1])), shape = (count, count)),
        directed = False)
    return surfaces, label, label[triangles[:, 0]]

def meshSurfaces(triangles: np.ndarray) -> list:

    '''

    The Euler characteristic of each closed surface of a triangle mesh, in ascending order.

    A closed triangle mesh has three edges to every two facets, so chi = V - E + F = V - F / 2.

    '''

    surfaces, vertexSurface, facetSurface = _separateSurfaces(triangles)
    vertices, facets = (np.bincount(label, minlength = surfaces) for label in (vertexSurface, facetSurface))
    return sorted(int(v) - int(f) // 2 for v, f in zip(vertices, facets))

class MeshPart:

    '''The part fused by manifold3d from meshes held to a chord tolerance, and what its bodies and passages measure.'''

    def __init__(self, bodies: PartBodies, report = lambda step: None, chord: float = chordTolerance):

        import manifold3d

        self._kernel = manifold3d
        self.bodies, self.chord = bodies, chord
        report('Meshing the bodies')

        # One count round the axis for every solid of revolution about it and one round every section of a
        # pitch, so bodies that meet on a shared face share its vertices
        def widest(body: Revolved) -> float:

            return max(float(np.max(radial)) for _, radial in body.pieces)

        axisCount = _segments(max(widest(body) for body in bodies.metal if isinstance(body, Revolved) and body.frame is None),
                              chord)
        pitchCount = _segments(max(sectionRadius(body) for body in bodies.pitch), chord)

        # Every solid is an original of its own, so each facet of the part says which body it came
        # from (`facetOrigins`): the print check needs to know a passage wall from the outside
        self.bodyVolumes, self.bodyAreas, self.origins = {}, {}, {}
        metal = [self._solid(body, *(sweptMesh(body, chord = chord) if isinstance(body, Swept) else
                                     revolvedMesh(body, axisCount if body.frame is None else _segments(widest(body), chord),
                                                  chord))) for body in bodies.metal]
        pitch = [sweptMesh(body, pitchCount, chord) for body in bodies.pitch]
        for body, mesh in zip(bodies.pitch, pitch):
            self._solid(body, *mesh, passage = True)
        bores = [self._solid(body, *sweptMesh(body, chord = chord), passage = True) for body in bodies.bores]
        supports = [self._solid(body, *sweptMesh(body, chord = chord), passage = True) for body in bodies.supports]
        trims = [self._solid(body, *sweptMesh(body, chord = chord)) for body in bodies.trims]
        self.boreSolids = [(body.name, solid) for body, solid in zip(bodies.bores, bores) if body.ring]
        self.metalSolids = metal

        report('Fusing the mesh part')
        onePitch = self._union([self._closed(pitchName, *mesh, passage = True) for mesh in stitched(pitch)])
        turned = [onePitch.rotate((360.0 * k / bodies.copies, 0.0, 0.0)) for k in range(bodies.copies)]
        self.metal = self._union(metal)
        if trims:
            self.metal = self.metal - self._union(trims)
        self.metal, self.filled = self._withoutSpecks(self.metal)
        self.pitchSurfaces, self.metalSurfaces = (meshSurfaces(self._facets(solid)) for solid in (onePitch, self.metal))
        self.passages = self._union(turned + bores)
        self.part = self.metal - self.passages
        self.coolant = self.passages
        if supports:
            blocked = self._union(supports)
            self.coolant = self.passages - blocked
            self.part = self.part + blocked
        self.markVolume = None
        if bodies.mark is not None:
            bare, mark = float(self.part.volume()), self._wrapped(bodies.mark)
            self.part = self.part + mark if bodies.mark.raised else self.part - mark
            self.markVolume = abs(float(self.part.volume()) - bare)
        self.volume, self.area = float(self.part.volume()), float(self.part.surface_area())
        if self.part.status() != manifold3d.Error.NoError or self.part.is_empty():
            raise FusedPartError(f'The mesh kernel could not fuse the bodies: {self.part.status()}.', check = 'mesh')

    def _closed(self, name: str, vertices: np.ndarray, triangles: np.ndarray, passage: bool = False):

        mesh = self._kernel.Mesh64(vert_properties = np.ascontiguousarray(vertices, dtype = np.float64),
                                   tri_verts = np.ascontiguousarray(triangles, dtype = np.uint32))
        solid = self._kernel.Manifold(mesh)
        if solid.status() != self._kernel.Error.NoError:
            raise FusedPartError(f'The {name} does not mesh into a closed solid: {solid.status()}.', check = 'mesh')
        solid = solid.as_original()
        self.origins[int(solid.original_id())] = (name, passage)
        return solid

    def _solid(self, body, vertices: np.ndarray, triangles: np.ndarray, passage: bool = False):

        '''One body's mesh in the kernel, its volume and area kept for the comparison with the exact part.'''

        solid = self._closed(body.name, vertices, triangles, passage)
        self.bodyVolumes[body.name] = float(solid.volume())
        self.bodyAreas[body.name] = float(solid.surface_area())
        return solid

    def _wrapped(self, body: Wrapped):

        '''A wrapped drawing's solid, its facets short enough to follow the face it is on.'''

        flat = drawingOf(body).extrude(body.outer - body.inner)
        flat = flat.refine_to_length(min(longestMarkEdge, math.sqrt(8.0 * body.radius * self.chord)))
        solid = flat.warp_batch(lambda points: body.place(points[:, 0], points[:, 1], body.inner + points[:, 2]))
        mesh = solid.to_mesh64()
        return self._closed(body.name, np.asarray(mesh.vert_properties)[:, :3], np.asarray(mesh.tri_verts))

    def _union(self, solids: list):

        return self._kernel.Manifold.batch_boolean(solids, self._kernel.OpType.Add)

    def _withoutSpecks(self, solid) -> tuple:

        '''A solid with every hollow under `largestFilled` filled, and the volume of each [mm^3].'''

        mesh = solid.to_mesh64()
        vertices, triangles = np.asarray(mesh.vert_properties)[:, :3], np.asarray(mesh.tri_verts, dtype = np.int64)
        surfaces, _, surface = _separateSurfaces(triangles)
        if surfaces == 1:
            return solid, []
        # A hollow's wall faces into it, so the volume it encloses comes out negative
        a, b, c = (vertices[triangles[:, k]] for k in range(3))
        volumes = np.bincount(surface, np.einsum('ij,ij->i', a, np.cross(b, c)) / 6.0, minlength = surfaces)
        specks = np.nonzero((volumes < 0.0) & (volumes > -largestFilled))[0]
        plugs = []
        for k in specks:
            used, corners = np.unique(triangles[surface == k], return_inverse = True)
            plugs.append(self._closed('filled hollow', vertices[used], corners.reshape(-1, 3)[:, ::-1]))
        return self._union([solid, *plugs]) if plugs else solid, [float(-volumes[k]) for k in specks]

    @staticmethod
    def _facets(solid) -> np.ndarray:

        return np.asarray(solid.to_mesh64().tri_verts)

    def facetOrigins(self, solid = None) -> tuple:

        '''

        The part's mesh, or another solid's of this kernel, and the body each facet came from.

        Returns:
        --------
        tuple
            Vertices (n, 3) [mm], triangles (m, 3), and per facet the original id of its body, a key
            of `origins`, which holds each body's name and whether it is a passage.

        '''

        mesh = (self.part if solid is None else solid).to_mesh64()
        triangles = np.asarray(mesh.tri_verts, dtype = np.int64)
        # Runs of facets from one original, `run_index` counting triangle corners
        starts = np.asarray(mesh.run_index, dtype = np.int64) // 3
        origins = np.repeat(np.asarray(mesh.run_original_id, dtype = np.int64), np.diff(starts))
        return np.asarray(mesh.vert_properties)[:, :3], triangles, origins

    def shown(self, solid) -> set:

        '''The names of the bodies with more than `leastShown` of a solid's surface.'''

        vertices, triangles, origins = self.facetOrigins(solid)
        a, b, c = (vertices[triangles[:, k]] for k in range(3))
        found, owner = np.unique(origins, return_inverse = True)
        areas = np.bincount(owner, 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis = 1))
        return {self.origins[int(each)][0] for each, area in zip(found, areas) if area > leastShown}

    def surfaces(self) -> list:

        '''The Euler characteristic of each closed surface of the part.'''

        return meshSurfaces(self._facets(self.part))

    def openings(self) -> int:

        '''Places the passages break through the metal's surface, from the Euler characteristics.'''

        cut = self.metal - self.passages
        chi = [sum(meshSurfaces(self._facets(solid))) for solid in (self.metal, self.passages, cut)]
        return (chi[0] + chi[1] - chi[2]) // 2

    def networks(self) -> list:

        '''The volume of each network the coolant's passages fall into, the largest first [mm^3].'''

        return sorted((float(piece.volume()) for piece in self.coolant.decompose()), reverse = True)

    def leaks(self, limit: int = 4) -> list:

        '''

        Where passages lie outside the metal, for a failed check's message: up to `limit` places,
        each (axial, radius, volume) in NOVA's own axial direction [mm, mm, mm^3], the largest first.

        '''

        places = []
        for piece in sorted((self.passages - self.metal).decompose(), key = lambda solid: -solid.volume())[:limit]:
            points = np.asarray(piece.to_mesh64().vert_properties)[:, :3]
            places.append((-float(points[:, 0].mean()), float(np.hypot(points[:, 1], points[:, 2]).mean()),
                           float(piece.volume())))
        return places

    def write(self, path: str) -> None:

        '''The part as a binary STL.'''

        mesh = self.part.to_mesh64()
        corners = np.asarray(mesh.vert_properties)[:, :3][np.asarray(mesh.tri_verts)]
        writeFacets(path, corners[_apart(corners)], f'NOVA {self.bodies.name}, mm')

def _apart(corners: np.ndarray) -> np.ndarray:

    '''

    The facets whose three corners stay apart in an STL's 32-bit numbers.

    Two corners a hundredth of a micron from each other can come out as one. The two facets on the edge between them then
    have no area, and their other sides are the same line, so without them the facets around still meet two to an edge.

    '''

    rounded = corners.astype(np.float32)
    return ~np.any([np.all(rounded[:, k] == rounded[:, (k + 1) % 3], axis = 1) for k in range(3)], axis = 0)

_stlRecord = np.dtype([('normal', '<f4', 3), ('corners', '<f4', (3, 3)), ('attribute', '<u2')])

def writeFacets(path: str, corners: np.ndarray, header: str, attributes: np.ndarray | None = None) -> None:

    '''Facets, an (n, 3, 3) array of corners [mm], as a binary STL, each with an attribute word if given.'''

    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normals /= np.maximum(np.linalg.norm(normals, axis = 1), 1e-30)[:, None]
    record = np.zeros(len(corners), dtype = _stlRecord)
    record['normal'], record['corners'] = normals, corners
    if attributes is not None:
        record['attribute'] = attributes
    with open(path, 'wb') as handle:
        handle.write(header.encode('ascii', 'replace')[:80].ljust(80, b' '))
        handle.write(np.uint32(len(record)).tobytes())
        handle.write(record.tobytes())

def checkStl(path: str) -> dict:

    '''

    What a binary STL encloses and how its facets meet, read back from the file.

    Returns:
    --------
    dict
        'triangles'; 'volume' by the divergence theorem [mm^3]; 'badEdges', edges not shared by
        exactly two facets, corners being the same vertex where the file gives them the same numbers.

    '''

    with open(path, 'rb') as handle:
        handle.seek(80)
        count = int(np.frombuffer(handle.read(4), dtype = np.uint32)[0])
        corners = np.fromfile(handle, dtype = _stlRecord, count = count)['corners']
    points = corners.astype(np.float64)
    volume = float(np.einsum('ij,ij->i', points[:, 0], np.cross(points[:, 1], points[:, 2])).sum() / 6.0)

    _, index = np.unique(corners.reshape(-1, 3), axis = 0, return_inverse = True)
    facets = index.reshape(-1, 3).astype(np.int64)
    edges = np.sort(np.concatenate([facets[:, [0, 1]], facets[:, [1, 2]], facets[:, [2, 0]]]), axis = 1)
    _, uses = np.unique(edges[:, 0] * (int(facets.max()) + 1) + edges[:, 1], return_counts = True)
    return {'triangles': count, 'volume': volume, 'badEdges': int(np.sum(uses != 2))}

#----------------------------------------------------------------------#
# -- The exact part -- #
#----------------------------------------------------------------------#

def reseamed(body: Swept, attempt: int, place: int) -> Swept:

    '''

    The same swept body with the seam of its sections moved round.

    A closed section's fit is periodic, so its surface does not depend on the point it starts from;
    only the edge the solid closes on moves. Each attempt moves each body of a group, by its place in
    it, to a different share of the way round. A section with corners has its edges at them, and stays.

    '''

    if attempt == 0 or body.sectionDegree == 1:
        return body
    count = len(body.grid) - 1
    start = int(count * ((attempt * (place + 1) * 0.381966) % 1.0))
    order = np.concatenate([np.arange(start, count), np.arange(0, start), [start]])
    return Swept(body.name, body.grid[order], body.sectionDegree, body.ring, body.openEnds, buriedEnds = body.buriedEnds)

def turnedSeam(body, attempt: int, place: int):

    '''

    The same ring or solid of revolution with the seam across it moved round the axis.

    Each attempt moves each body, by its place in the part, to a different share of the way round, so two bodies that
    started in one plane no longer do. Other bodies stay.

    '''

    share = (attempt * (place + 1) * 0.381966) % 1.0
    if attempt and isinstance(body, Revolved):
        return replace(body, seam = body.seam + 2.0 * np.pi * share)
    if attempt == 0 or not isinstance(body, Swept) or not body.ring:
        return body
    count = body.grid.shape[1] - 1
    turned = np.roll(body.grid[:, :-1], -int(count * share), axis = 1)
    return replace(body, grid = np.concatenate([turned, turned[:, :1]], axis = 1))

def wedgeStart(bodies: PartBodies) -> float | None:

    '''

    Where a wedge of the part that holds one whole pitch of its passages starts [rad], or None.

    There is one where the part repeats every pitch, its metal one solid of revolution with nothing in
    it but the pitches, and a plane through the axis passes between one pitch and the next. It is
    taken only for sections with corners. A wedge's copies meet on edges that stay in the part, so a
    part the boolean can make in minutes keeps its hot wall and shell as single faces instead.

    '''

    if bodies.bores or bodies.supports or bodies.trims or len(bodies.metal) != 1 or bodies.copies < 2:
        return None
    if all(body.sectionDegree != 1 for body in bodies.pitch):
        return None
    angles = np.concatenate([np.arctan2(body.grid[..., 2], body.grid[..., 1]).ravel() for body in bodies.pitch])
    middle = np.arctan2(np.sin(angles).mean(), np.cos(angles).mean())
    spread = np.angle(np.exp(1j * (angles - middle)))
    pitch = 2.0 * np.pi / bodies.copies
    if np.ptp(spread) >= 0.98 * pitch:
        return None
    return float(middle + 0.5 * (spread.max() + spread.min()) - 0.5 * pitch)

class ExactPart:

    '''

    The part fused by OpenCASCADE on the exact surfaces, and its measures. Building it joins the metal,
    and `cut` takes the passages out.

    Parameters:
    -----------
    bodies : PartBodies
        What to fuse.
    report : callable
        Called with each step as it starts.
    mesh : MeshPart | None
        The mesh kernel's part, which the joined metal is held to. `mesh` is then the one whose metal has the same
        closed surfaces, on a finer chord where the one given does not, or the last tried where none has.

    '''

    def __init__(self, bodies: PartBodies, report = lambda step: None, mesh: MeshPart | None = None):

        from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt

        self.axis = gp_Ax1(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(1.0, 0.0, 0.0))
        self.bodies, self.report = bodies, report
        self.bodyVolumes, self.bodyAreas, self.shown = {}, {}, set()

        report('Building the exact bodies')
        self.pitch = [self._measured(body) for body in bodies.pitch]
        self.bores = [self._measured(body) for body in bodies.bores]
        self.supports = [self._measured(body) for body in bodies.supports]
        trims = [self._measured(body) for body in bodies.trims]

        # The boolean can drop a body, or a piece of one where two seams cross at a small angle, or leave a hole through it, and
        # say nothing. The metal is held to the mesh kernel's size and closed surfaces and to the bodies that show on it, and
        # fused again with its seams elsewhere where it is not, then a body at a time
        self.mesh, meshes = mesh, [mesh]
        shown = set() if mesh is None else mesh.shown(mesh.metal) & {body.name for body in bodies.metal}
        for attempt in range(1 if mesh is None else seamAttempts):
            if attempt == 0:
                metal = [self._measured(body) for body in bodies.metal]
                report('Fusing the metal')
            else:
                metal = [self._measured(turnedSeam(body, attempt, place)) for place, body in enumerate(bodies.metal)]
            try:
                self._fuse(metal, trims)
            except FusedPartError:
                if mesh is None:
                    raise
                continue
            if mesh is None or (shown <= self.shown and self._sameSize(mesh, mesh.metal, self.shape, bodies.metal)
                                and self._sameSurfaces(meshes) and _isValid(self.shape)):
                break
        else:
            self._fuseInTurn(mesh, trims)
            self._sameSurfaces(meshes)

    def _fuse(self, metal: list, trims: list) -> None:

        '''The metal bodies joined, less the bolt holes and the datums' cuts.'''

        from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse

        joining = BRepAlgoAPI_Fuse()
        self.shape = self._boolean(joining, metal[:1], metal[1:])
        self.shown = {body.name for body, solid in zip(self.bodies.metal, metal) if len(metal) == 1 or _shows([joining], solid, self.shape)}
        self.shape = self._boolean(BRepAlgoAPI_Cut(), [self.shape], trims)
        self.shape, self.filled = _withoutSpecks(self.shape)
        self.metalSurfaces = exactSurfaces(self.shape)

    def _fuseInTurn(self, mesh: MeshPart, trims: list) -> None:

        '''

        `_fuse` with the bodies joined one after another, each held to what the mesh kernel makes of it and the ones before.

        Two shapes at a time is slower than all at once and goes wrong far less often. Where it does, that one body is
        joined again with its seam elsewhere, if it is a ring, and then with a body it touches joined to it first
        (`_pairedFirst`). A fillet is too small a share of the metal for its loss to tell in the volume, so each body that
        shows on the mesh kernel's union has to show on the exact one.

        '''

        from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse

        metal = self.bodies.metal
        # For each body, what it was joined to, the solid that was, and the hollows filled by then
        shape, union, self.filled, before = None, None, [], []

        def again(place: int):

            '''The ways to join a body to the rest: the shape, its hollows filled, those filled for good, and the solid.'''

            for attempt in range(stepAttempts):
                turned = turnedSeam(metal[place], attempt, place)
                if attempt and turned is metal[place]:
                    break
                solid, joining = self._measured(turned), BRepAlgoAPI_Fuse()
                try:
                    joined = solid if shape is None else self._boolean(joining, [shape], [solid])
                except FusedPartError:
                    continue
                if shape is None or metal[place].name not in shown or _shows([joining], solid, joined):
                    yield (*_withoutSpecks(joined), self.filled, solid)
            solid = self._measured(metal[place])
            for host, joined in self._pairedFirst([each[1] for each in before] + [solid], [each[0] for each in before], shown, mesh):
                yield (*_withoutSpecks(joined), before[host][2], solid)

        for place, body in enumerate(metal):
            union = mesh.metalSolids[place] if union is None else mesh._union([union, mesh.metalSolids[place]])
            shown = mesh.shown(union)
            surfaces, kept = meshSurfaces(mesh._facets(mesh._withoutSpecks(union)[0])), None
            for found in again(place):
                if not self._sameSize(mesh, union, found[0], metal[:place + 1]):
                    continue
                same = exactSurfaces(found[0]) == surfaces and _isValid(found[0])
                if same or kept is None:
                    kept = found
                if same:
                    break
            if kept is None:
                raise FusedPartError(f'The exact kernel lost metal where it joined the {body.name} to the rest, with its seam in '
                                     'different places and with each body it touches joined to it first.', check = 'exact boolean')
            before.append((shape, kept[3], self.filled))
            shape, self.filled = kept[0], kept[2] + kept[1]
        self.shape, filled = _withoutSpecks(self._boolean(BRepAlgoAPI_Cut(), [shape], trims))
        self.filled += filled
        self.metalSurfaces = exactSurfaces(self.shape)

    def _pairedFirst(self, solids: list, before: list, shown: set, mesh: MeshPart):

        '''

        The ways to join the last of some bodies to one it touches, and the two to the rest.

        Where a fillet runs along the corner of two bodies past an edge of one, the kernel can find one side of its crossing
        with the other and miss the second, though it finds both with the two alone. The body joined last is taken first: it
        has the fewest to join again after it.

        Parameters:
        -----------
        solids : list
            Every body so far, the last the one to join.
        before : list
            What each of the others was joined to, None for the first.
        shown : set
            The bodies that show on the mesh kernel's union. A join without a face of one is left out.

        Yields:
        -------
        tuple
            The place of the body it was paired with, and the shape.

        '''

        from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse

        last = len(solids) - 1
        for host in range(last - 1, -1, -1):
            if (mesh.metalSolids[host] ^ mesh.metalSolids[last]).is_empty():
                continue
            shape, joins, entered = solids[host], [], {host: 0}
            try:
                for place in [last, *([] if before[host] is None else [None]), *range(host + 1, last)]:
                    joins.append(BRepAlgoAPI_Fuse())
                    entered.setdefault(place, len(joins) - 1)
                    shape = self._boolean(joins[-1], [shape], [before[host] if place is None else solids[place]])
            except FusedPartError:
                continue
            if all(_shows(joins[start:], solids[place], shape) for place, start in entered.items()
                   if place is not None and self.bodies.metal[place].name in shown):
                yield host, shape

    def _sameSize(self, mesh: MeshPart, union, shape, bodies: list) -> bool:

        '''Whether an exact join holds the metal the mesh kernel's union of the same bodies does, less what chords cut off each.'''

        lost, joined = sum(self.bodyVolumes[body.name] - mesh.bodyVolumes[body.name] for body in bodies), sizesOf(shape)[0]
        return abs(float(union.volume()) + lost - joined) < metalTolerance * joined

    def _sameSurfaces(self, meshes: list) -> bool:

        '''

        Whether the joined metal has the closed surfaces of the mesh kernel's, which `mesh` is then the part of.

        Chords can open a hole that the surfaces do not have, so a mesh that differs is drawn finer, to `finestChord` at
        most, and added to those tried.

        '''

        while all(each.metalSurfaces != self.metalSurfaces for each in meshes) and meshes[-1].chord > 1.001 * finestChord:
            meshes.append(checkedMesh(self.bodies, chord = max(0.5 * meshes[-1].chord, finestChord)))
        self.mesh = next((each for each in meshes if each.metalSurfaces == self.metalSurfaces), meshes[-1])
        return self.mesh.metalSurfaces == self.metalSurfaces

    def cut(self, pitchSurfaces: list | None = None) -> 'ExactPart':

        '''

        Cut the passages out of the metal.

        Parameters:
        -----------
        pitchSurfaces : list | None
            The Euler characteristics one joined pitch of the passages is held to, the mesh kernel's.

        Returns:
        --------
        ExactPart
            Itself, its `shape` the part.

        '''

        from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
        from OCP.gp import gp_Trsf
        from OCP.TopLoc import TopLoc_Location

        bodies, pitch = self.bodies, self.pitch
        self.report('Cutting the passages')

        # The pitch is joined once and then turned, so a joint in it that comes out wrong is wrong all
        # the way round. Two round passages that cross on their axes, as a port and its channel do,
        # are where the kernel most often fails, and it depends on where their seams lie
        for self.attempts in range(1, pitchAttempts + 1):
            onePitch = self._boolean(BRepAlgoAPI_Fuse(), pitch[:1], pitch[1:])
            if pitchSurfaces is None or exactSurfaces(onePitch) == pitchSurfaces:
                break
            pitch = [self._swept(reseamed(body, self.attempts, place)) for place, body in enumerate(bodies.pitch)]
        else:
            raise FusedPartError(f'The exact kernel did not join one pitch of the passages as the mesh kernel did, in '
                                 f'{pitchAttempts} attempts with their seams in different places.', check = 'topology')

        def turned(shape, k: int):

            '''A shape turned about the axis by k pitches.'''

            rotation = gp_Trsf()
            rotation.SetRotation(self.axis, 2.0 * np.pi * k / bodies.copies)
            return shape.Moved(TopLoc_Location(rotation))

        wedge = wedgeStart(bodies)
        if wedge is not None:
            self.shape = self._sewnFromOnePitch(onePitch, wedge, turned)
            return self._marked()

        # The bores first, then the pitches a few at a time. The boolean holds every pair of faces it
        # compares, the tools' own pairs among them, so its memory follows the pitches in one cut, and
        # pitches spaced round the axis have no near neighbors to compare
        self.shape = self._boolean(BRepAlgoAPI_Cut(), [self.shape], self.bores)
        cuts = min(mostCuts, math.ceil(bodies.copies / pitchesPerCut))
        for first in range(cuts):
            self.shape = self._boolean(BRepAlgoAPI_Cut(), [self.shape],
                                       [turned(onePitch, k) for k in range(first, bodies.copies, cuts)])
        self.shape = self._boolean(BRepAlgoAPI_Fuse(), [self.shape], self.supports)
        return self._marked()

    def _marked(self) -> 'ExactPart':

        '''

        The part's mark put on it or cut into it, after everything else: it touches one face, and is built onto it (`_built`).

        One that runs over an edge of the face, as over the jacket's seam, is joined by the boolean. That can leave a letter
        out, or beside the part as a solid of its own, or drop metal elsewhere, and say nothing. Which it does depends on where
        the edges fall to the last digits, so a mark that did not come out whole is joined again a hundredth of a millimeter
        round the axis. One that never does is left for `buildPart`'s checks to name.

        '''

        from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
        from OCP.TopAbs import TopAbs_SOLID

        mark, bare = self.bodies.mark, self.shape
        if mark is None:
            return self
        built = self._built(mark)
        if built is not None:
            self.shape = built
            return self
        solids, size = len(_shapesOf(bare, TopAbs_SOLID)), sizesOf(bare)[0]
        expected = markedVolume(mark) if mark.raised else -markedVolume(mark)
        for attempt in range(markAttempts):
            placed = replace(mark, angle = mark.angle + attempt * markNudge / mark.radius)
            self.shape = self._boolean(BRepAlgoAPI_Fuse() if mark.raised else BRepAlgoAPI_Cut(), [bare], self._wrapped(placed))
            if (len(_shapesOf(self.shape, TopAbs_SOLID)) == solids and np.all(markedOffsets(self.shape, mark)[0] < markHeightTolerance)
                    and abs((sizesOf(self.shape)[0] - size) / expected - 1.0) < markTolerance):
                break
        return self

    def _built(self, body: Wrapped):

        '''

        The part with a mark built onto the face it stands on, or None where one face does not hold all of it.

        No boolean is asked. The mark's outlines lie inside one face and cross none of its edges, so nothing has to be
        intersected: each outline becomes a hole in the face, the pieces' sides and tops are sewn to the holes, and what is
        sewn takes the face's place in the part.

        '''

        from OCP.BRep import BRep_Tool
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeVertex, BRepBuilderAPI_Sewing
        from OCP.BRepExtrema import BRepExtrema_DistShapeShape
        from OCP.BRepFill import BRepFill
        from OCP.BRepTools import BRepTools_ReShape
        from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf
        from OCP.gp import gp_Pnt, gp_Pnt2d
        from OCP.IntTools import IntTools_FClass2d
        from OCP.TopAbs import TopAbs_FACE, TopAbs_FORWARD, TopAbs_IN, TopAbs_SHELL, TopAbs_SOLID
        from OCP.TopLoc import TopLoc_Location
        from OCP.TopoDS import TopoDS

        middle = BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float, body.place(*np.zeros((3, 1)))[0]))).Vertex()
        host = min(map(TopoDS.Face, _shapesOf(self.shape, TopAbs_FACE)),
                   key = lambda face: BRepExtrema_DistShapeShape(middle, face).Value())
        surface, location = BRep_Tool.Surface_s(host), TopLoc_Location()
        # The surface as the face holds it, before the face is moved to its place
        held = BRep_Tool.Surface_s(host, location)
        within, projection = IntTools_FClass2d(host, 1e-7), GeomAPI_ProjectPointOnSurf()

        def onHost(flat: np.ndarray) -> np.ndarray | None:

            '''Places of the drawing in the face's own coordinates, or None where one is off the face.'''

            found = []
            for point in body.place(flat[:, 0], flat[:, 1], np.zeros(len(flat))):
                projection.Init(gp_Pnt(*map(float, point)), surface)
                if projection.NbPoints() == 0 or projection.LowerDistance() > markFit:
                    return None
                found.append(projection.LowerDistanceParameters())
                if within.Perform(gp_Pnt2d(*found[-1])) != TopAbs_IN:
                    return None
            return np.array(found)

        above = self._markSurface(body, body.outer if body.raised else body.inner)
        sewing, holed = BRepBuilderAPI_Sewing(1e-5), BRepBuilderAPI_MakeFace(TopoDS.Face(host.Oriented(TopAbs_FORWARD)))
        places = []
        for piece in drawingOf(body).decompose():
            feet, tops = [], []
            for ring in map(np.asarray, piece.to_polygons()):
                feetAt, between = onHost(ring), onHost(0.5 * (ring + np.roll(ring, -1, axis = 0)))
                if feetAt is None or between is None:
                    return None
                places.append(feetAt)
                # A line of the drawing has to be one in the face's coordinates as well
                straight = 0.5 * (feetAt + np.roll(feetAt, -1, axis = 0))
                if any(surface.Value(*map(float, one)).Distance(surface.Value(*map(float, other))) > markFit
                       for one, other in zip(straight, between)):
                    return None
                low, foot = _outlined(feetAt, surface, held, location)
                high, top = _outlined(np.column_stack([np.pi + ring[:, 0] / body.radius, ring[:, 1]]), above)
                for lower, upper in zip(low, high):
                    sewing.Add(BRepFill.Face_s(lower, upper))
                feet.append((foot, feetAt))
                tops.append(top)
            face = BRepBuilderAPI_MakeFace(above, tops[0], True)
            for hole in tops[1:]:
                face.Add(hole)
            sewing.Add(face.Face())
            # A hole runs clockwise in the face's coordinates, whichever way those run along the drawing
            foot, corners = feet[0]
            after = np.roll(corners, -1, axis = 0)
            clockwise = np.sum(corners[:, 0] * after[:, 1] - after[:, 0] * corners[:, 1]) < 0.0
            holed.Add(foot if clockwise else TopoDS.Wire(foot.Reversed()))
            # The face shows again inside a letter's own hollows
            for foot, _ in feet[1:]:
                sewing.Add(BRepBuilderAPI_MakeFace(surface, foot, True).Face())
        # One over the seam has places at both ends of the face's coordinates
        if surface.IsUPeriodic() and np.ptp(np.vstack(places)[:, 0]) > 0.5 * surface.UPeriod():
            return None
        ground = holed.Face().Oriented(host.Orientation())
        sewing.Add(ground)
        sewing.Perform()

        sewn = sewing.SewedShape()
        if len(_shapesOf(sewn, TopAbs_SHELL)) != 1:
            return None
        # The sewer turns the faces to agree with one another, which may be against the part
        ground = sewing.ModifiedSubShape(ground)
        ways = [face.Orientation() for face in _shapesOf(sewn, TopAbs_FACE) if face.IsSame(ground)]
        if len(ways) != 1:
            return None
        if ways[0] != host.Orientation():
            sewn = sewn.Reversed()
        change = BRepTools_ReShape()
        change.Replace(host, sewn)
        shape = change.Apply(self.shape)
        whole = (len(_shapesOf(shape, TopAbs_SOLID)) == len(_shapesOf(self.shape, TopAbs_SOLID))
                 and all(BRep_Tool.IsClosed_s(shell) for shell in _shapesOf(shape, TopAbs_SHELL))
                 and np.all(markedOffsets(shape, body)[0] < markHeightTolerance))
        return shape if whole else None

    # -- Building bodies -- #

    def _markSurface(self, body: Wrapped, height: float):

        '''

        The surface of revolution at a height off a mark's face, in angle [rad] and distance along the face's outline [mm].

        Its seam stands half a turn from the drawing's middle, which is at an angle of pi on it.

        '''

        from OCP.Geom import Geom_SurfaceOfRevolution
        from OCP.gp import gp_Trsf

        spline = body.profile(height)
        knots, multiplicities = np.unique(spline.t, return_counts = True)
        surface = Geom_SurfaceOfRevolution(_profileCurve({
            'controlAxial': spline.c[:, 0], 'controlRadial': spline.c[:, 1], 'knots': knots, 'multiplicities': multiplicities,
            'degree': spline.k}), self.axis)
        rotation = gp_Trsf()
        rotation.SetRotation(self.axis, body.angle - np.pi)
        surface.Transform(rotation)
        return surface

    def _wrapped(self, body: Wrapped) -> list:

        '''

        A wrapped drawing's solids, one to each of its separate pieces.

        Each piece has its two sides on surfaces of revolution, the face's own outline moved off it, and a ruled face
        across the drawing's every straight edge. The edges are straight lines in the surfaces' own coordinates.

        '''

        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing
        from OCP.BRepFill import BRepFill
        from OCP.TopAbs import TopAbs_SHELL
        from OCP.TopoDS import TopoDS

        surfaces, solids = [self._markSurface(body, height) for height in (body.inner, body.outer)], []
        for piece in drawingOf(body).decompose():
            sewing, wires = BRepBuilderAPI_Sewing(1e-4), ([], [])
            for ring in map(np.asarray, piece.to_polygons()):
                corners = np.column_stack([np.pi + ring[:, 0] / body.radius, ring[:, 1]])
                (low, foot), (high, top) = (_outlined(corners, surface) for surface in surfaces)
                wires[0].append(foot)
                wires[1].append(top)
                for lower, upper in zip(low, high):
                    sewing.Add(BRepFill.Face_s(lower, upper))
            for surface, outlines in zip(surfaces, wires):
                face = BRepBuilderAPI_MakeFace(surface, outlines[0], True)
                for hole in outlines[1:]:
                    face.Add(hole)
                sewing.Add(face.Face())
            sewing.Perform()
            shells = _shapesOf(sewing.SewedShape(), TopAbs_SHELL)
            if len(shells) != 1 or not TopoDS.Shell(shells[0]).Closed():
                raise FusedPartError(f'A piece of the {body.name} does not sew into a closed solid.', check = 'exact bodies')
            solids.append(_facingOut(BRepBuilderAPI_MakeSolid(TopoDS.Shell(shells[0])).Solid()))
        return solids

    def _measured(self, body):

        solid = self._revolved(body) if isinstance(body, Revolved) else self._swept(body)
        self.bodyVolumes[body.name], self.bodyAreas[body.name] = sizesOf(solid)
        return solid

    def _sewnFromOnePitch(self, onePitch, start: float, turned):

        '''

        The part sewn from copies of one pitch of it, cut once.

        One wedge of the metal, between the middles of two lands, is cut by its one pitch of passages.
        Its two flat sides are then dropped and its copies sewn round the axis along the edges they
        share. Nothing is asked of the boolean past the first pitch, which is what a section with
        corners needs: each of its sides runs the length of the jacket close beside the hot wall and
        the shell, and every one of those pairs costs the kernel seconds to find apart.

        The sewer compares every loose edge with every other, so the copies go in by stages: a few
        pitches are sewn into one strip, a few strips into a wider one, and so on round. A strip has
        loose edges only along its two sides however wide it is.

        Parameters:
        -----------
        onePitch : TopoDS_Shape
            One pitch of passages.
        start : float
            Angle of the wedge's first side [rad].
        turned : callable
            The shape given turned by a number of pitches.

        '''

        from OCP.BRep import BRep_Tool
        from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing
        from OCP.Geom import Geom_Plane
        from OCP.TopAbs import TopAbs_FACE, TopAbs_SHELL
        from OCP.TopoDS import TopoDS

        pitch = 2.0 * np.pi / self.bodies.copies
        cut = self._boolean(BRepAlgoAPI_Cut(), [self._revolved(self.bodies.metal[0], start, pitch)], [onePitch])
        kept = []
        for face in _shapesOf(cut, TopAbs_FACE):
            surface = BRep_Tool.Surface_s(TopoDS.Face(face))
            if isinstance(surface, Geom_Plane):
                normal, through = surface.Position().Direction(), surface.Location()
                # A side of the wedge is a plane that holds the axis
                if abs(normal.X()) < 1e-9 and abs(normal.Y() * through.Y() + normal.Z() * through.Z()) < 1e-6:
                    continue
            kept.append(face)
        _thinEdges(cut)

        shells, sewn = kept, 1
        while sewn < self.bodies.copies:
            # The smallest number of strips that divides what is left, so each stage is whole
            left = self.bodies.copies // sewn
            strips = next(number for number in range(2, left + 1) if left % number == 0)
            sewing = BRepBuilderAPI_Sewing(1e-4)
            for k in range(strips):
                for shape in shells:
                    sewing.Add(turned(shape, k * sewn))
            sewing.Perform()
            shells, sewn = _shapesOf(sewing.SewedShape(), TopAbs_SHELL), sewn * strips
        if len(shells) != 1 or not TopoDS.Shell(shells[0]).Closed():
            raise FusedPartError(f'The part does not close when its {self.bodies.copies} pitches are sewn together.',
                                 check = 'topology')
        return _facingOut(BRepBuilderAPI_MakeSolid(TopoDS.Shell(shells[0])).Solid())

    def _revolved(self, body: Revolved, start: float | None = None, sweep: float = 2.0 * np.pi):

        '''An outline's edges closed into a face in the meridional plane and turned about the axis, from the body's seam.'''

        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol
        from OCP.gp import gp_Ax3, gp_Dir, gp_Pnt, gp_Trsf
        from OCP.TopLoc import TopLoc_Location

        wire = BRepBuilderAPI_MakeWire()
        for axial, radial in body.pieces:
            if len(axial) == 2:
                edge = BRepBuilderAPI_MakeEdge(*(gp_Pnt(float(a), float(r), 0.0) for a, r in zip(axial, radial)))
            else:
                edge = BRepBuilderAPI_MakeEdge(_profileCurve(stepWriter.fitProfileSpline(axial, radial)))
            wire.Add(edge.Edge())
        if not wire.IsDone():
            raise FusedPartError(f"The {body.name}'s outline does not close.", check = 'exact bodies')
        face = BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()
        start = body.seam if start is None else start
        if start:
            rotation = gp_Trsf()
            rotation.SetRotation(self.axis, start)
            face = face.Moved(TopLoc_Location(rotation))
        solid = BRepPrimAPI_MakeRevol(face, self.axis, sweep).Shape()
        if body.frame is not None:
            x, _, z = turnedOnto(body.frame[1]).T
            placed, home = gp_Trsf(), gp_Ax3(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0), gp_Dir(1.0, 0.0, 0.0))
            placed.SetDisplacement(home, gp_Ax3(gp_Pnt(*map(float, body.frame[0])), gp_Dir(*map(float, z)), gp_Dir(*map(float, x))))
            solid = solid.Moved(TopLoc_Location(placed))
        return _facingOut(solid)

    def _swept(self, body: Swept):

        '''

        A fitted surface sewn into a solid with as few faces as it can have.

        A smooth tube is one face closing on its own seam, with a flat cap across each end. A ring
        kept whole leaves the sewer no pair of edges to join, so it goes in as two halves round the
        axis. Splitting a smooth face further puts edges where channels cross a bore, which the boolean
        then misses. A section with corners is one face a side, each on a surface of its own: the
        boolean does nothing, and reports nothing, on a face with a crease in it, and now and then
        loses a crossing between faces whose shared surface has one.

        '''

        from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace,
                                        BRepBuilderAPI_MakeSolid, BRepBuilderAPI_MakeWire, BRepBuilderAPI_Sewing)
        from OCP.TopAbs import TopAbs_SHELL
        from OCP.TopoDS import TopoDS

        fit = sweptFit(body)
        surface = _splineSurface(fit)
        around, along = [float(knot) for knot in fit['aroundKnots']], [float(knot) for knot in fit['alongKnots']]
        if fit['aroundDegree'] == 1:
            # Each side on a surface of its own two rows, so no face carries the rest of the section
            sides = [(start, stop, _splineSurface(fit | {'net': fit['net'][row:row + 2], 'aroundKnots': (start, stop),
                                                         'aroundMultiplicities': (2, 2)}))
                     for row, (start, stop) in enumerate(zip(around, around[1:]))]
        elif body.corners:
            # The knots of full multiplicity part the net into the sides
            before = np.cumsum([0, *fit['aroundMultiplicities']])
            breaks = [k for k, times in enumerate(fit['aroundMultiplicities']) if times >= 3]
            sides = []
            for a, b in zip(breaks[:-1], breaks[1:]):
                first = 0 if a == 0 else before[a] - 1
                times = [4, *fit['aroundMultiplicities'][a + 1:b], 4]
                sides.append((around[a], around[b], _splineSurface(fit | {
                    'net': fit['net'][first:first + sum(times) - 4], 'aroundKnots': around[a:b + 1], 'aroundMultiplicities': times})))
        else:
            sides = [(around[0], around[-1], surface)]
        middle = 0.5 * (along[0] + along[-1])
        spans = [(along[0], middle), (middle, along[-1])] if body.ring else [(along[0], along[-1])]

        sewing = BRepBuilderAPI_Sewing(1e-4)
        for first, last, side in sides:
            for start, stop in spans:
                sewing.Add(BRepBuilderAPI_MakeFace(side, first, last, start, stop, 1e-7).Face())
        if not body.ring:
            for station in (along[0], along[-1]):
                outline, wire = surface.VIso(station), BRepBuilderAPI_MakeWire()
                for first, last, _ in sides:
                    wire.Add(BRepBuilderAPI_MakeEdge(outline, first, last).Edge())
                sewing.Add(BRepBuilderAPI_MakeFace(wire.Wire(), True).Face())
        sewing.Perform()
        shells = _shapesOf(sewing.SewedShape(), TopAbs_SHELL)
        if len(shells) != 1 or not TopoDS.Shell(shells[0]).Closed():
            raise FusedPartError(f'The {body.name} does not sew into a closed solid.', check = 'exact bodies')
        return _facingOut(BRepBuilderAPI_MakeSolid(TopoDS.Shell(shells[0])).Solid())

    # -- Booleans -- #

    def _boolean(self, operation, arguments: list, tools: list):

        from OCP.OCP.collections import List_TopoDS_Shape

        if not tools:
            return arguments[0]

        def listed(shapes):

            shapeList = List_TopoDS_Shape()
            for shape in shapes:
                shapeList.Append(shape)
            return shapeList

        operation.SetArguments(listed(arguments))
        operation.SetTools(listed(tools))
        operation.SetRunParallel(True)
        # Boxes turned to each face rule out far more pairs than ones square to the axes
        operation.SetUseOBB(True)
        operation.Build()
        if not operation.IsDone():
            raise FusedPartError('The exact kernel could not join the bodies.', check = 'exact boolean')
        return operation.Shape()

    # -- Files -- #

    def write(self, path: str) -> None:

        '''The part as STEP, millimeters, its product named for the part.'''

        from OCP.IFSelect import IFSelect_ReturnStatus
        from OCP.Interface import Interface_Static
        from OCP.STEPControl import STEPControl_StepModelType, STEPControl_Writer

        writer = STEPControl_Writer()
        Interface_Static.SetCVal_s('write.step.product.name', self.bodies.name)
        writer.Transfer(self.shape, STEPControl_StepModelType.STEPControl_AsIs)
        if writer.Write(path) != IFSelect_ReturnStatus.IFSelect_RetDone:
            raise FusedPartError(f'The exact kernel could not write {os.path.basename(path)}.', check = 'files')

def _outlined(corners: np.ndarray, surface, held = None, location = None) -> tuple:

    '''

    A ring of straight lines in a surface's own coordinates, as its edges and their wire.

    Parameters:
    -----------
    corners : numpy.ndarray
        The ring's corners (n, 2), the last not the first.
    surface : Geom_Surface
        What they lie on.
    held, location : Geom_Surface, TopLoc_Location
        The same surface as a face holds it and where that face is moved to, for edges that go into the face.

    '''

    from OCP.BRep import BRep_Builder
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
    from OCP.BRepLib import BRepLib
    from OCP.Geom2d import Geom2d_Line
    from OCP.gp import gp_Dir2d, gp_Pnt2d

    edges, wire = [], BRepBuilderAPI_MakeWire()
    for start, stop in zip(corners, np.roll(corners, -1, axis = 0)):
        length = float(np.linalg.norm(stop - start))
        line = Geom2d_Line(gp_Pnt2d(*map(float, start)), gp_Dir2d(*map(float, (stop - start) / length)))
        edge = BRepBuilderAPI_MakeEdge(line, surface, 0.0, length).Edge()
        BRepLib.BuildCurve3d_s(edge)
        if held is not None:
            BRep_Builder().UpdateEdge(edge, line, held, location, 1e-7)
        edges.append(edge)
        wire.Add(edge)
    return edges, wire.Wire()

def _facingOut(shape):

    '''

    A closed solid with its faces turned to point out of it.

    The solid is rebuilt on its turned shell. A solid that is only marked reversed reads to the
    booleans as everything outside it.

    '''

    from OCP.BRepLib import BRepLib
    from OCP.TopoDS import TopoDS

    solid = TopoDS.Solid(shape)
    BRepLib.OrientClosedSolid_s(solid)
    return solid

def _array(kind, values, convert):

    '''A kernel array, numbered from one, of converted values.'''

    array = kind(1, len(values))
    for index, value in enumerate(values, start = 1):
        array.SetValue(index, convert(value))
    return array

def _profileCurve(fit: dict):

    '''A `stepWriter.fitProfileSpline` fit as the kernel's curve in the plane z = 0.'''

    from OCP.Geom import Geom_BSplineCurve
    from OCP.gp import gp_Pnt
    from OCP.OCP.collections import Array1_double, Array1_gp_Pnt, Array1_int

    poles = list(zip(fit['controlAxial'], fit['controlRadial']))
    return Geom_BSplineCurve(_array(Array1_gp_Pnt, poles, lambda p: gp_Pnt(float(p[0]), float(p[1]), 0.0)),
                             _array(Array1_double, fit['knots'], float),
                             _array(Array1_int, fit['multiplicities'], int), int(fit['degree']), False)

def _splineSurface(fit: dict):

    '''A `stepWriter.fitSweptSurface` fit as the kernel's surface.'''

    from OCP.Geom import Geom_BSplineSurface
    from OCP.gp import gp_Pnt
    from OCP.OCP.collections import Array1_double, Array1_int, Array2_gp_Pnt

    net = fit['net']
    poles = Array2_gp_Pnt(1, net.shape[0], 1, net.shape[1])
    for i in range(net.shape[0]):
        for j in range(net.shape[1]):
            poles.SetValue(i + 1, j + 1, gp_Pnt(*(float(value) for value in net[i, j])))
    return Geom_BSplineSurface(poles, _array(Array1_double, fit['aroundKnots'], float),
                               _array(Array1_double, fit['alongKnots'], float),
                               _array(Array1_int, fit['aroundMultiplicities'], int),
                               _array(Array1_int, fit['alongMultiplicities'], int),
                               int(fit['aroundDegree']), int(fit['alongDegree']), False, False)

def _thinEdges(shape) -> None:

    '''

    Refit the edges a boolean left heavy with poles, in place.

    The kernel draws the short edge where a channel's side crosses an end face with one to two thousand
    poles and gives it as many again on each of the two faces, which over several hundred channels
    makes a STEP file of gigabytes. A cubic through `edgePoints` points of each curve is the same edge:
    on the SSME's channels it strays 6e-8 mm from the kernel's, whose own tolerance is 5e-6. All three
    curves are fitted at the same parameters, which keeps them in step with one another.

    '''

    from OCP.BRep import BRep_Builder, BRep_Tool
    from OCP.Geom import Geom_BSplineCurve
    from OCP.Geom2d import Geom2d_BSplineCurve, Geom2d_Curve
    from OCP.gp import gp_Pnt, gp_Pnt2d
    from OCP.OCP.collections import Array1_double, Array1_gp_Pnt, Array1_gp_Pnt2d, Array1_int
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
    from OCP.TopoDS import TopoDS
    from scipy.interpolate import make_interp_spline

    def refitted(curve, first: float, last: float):

        flat = isinstance(curve, Geom2d_Curve)
        at = np.linspace(first, last, edgePoints)
        points = [curve.Value(float(value)) for value in at]
        fit = make_interp_spline(at, [(p.X(), p.Y()) if flat else (p.X(), p.Y(), p.Z()) for p in points], k = 3)
        knots, counts = np.unique(fit.t, return_counts = True)
        poles = _array(Array1_gp_Pnt2d if flat else Array1_gp_Pnt, fit.c,
                       lambda pole: (gp_Pnt2d if flat else gp_Pnt)(*map(float, pole)))
        return (Geom2d_BSplineCurve if flat else Geom_BSplineCurve)(
            poles, _array(Array1_double, knots, float), _array(Array1_int, counts, int), 3, False)

    builder, heavy = BRep_Builder(), {}
    for face in map(TopoDS.Face, _shapesOf(shape, TopAbs_FACE)):
        for edge in map(TopoDS.Edge, _shapesOf(face, TopAbs_EDGE)):
            curve = BRep_Tool.Curve_s(edge, 0.0, 1.0)
            if isinstance(curve, Geom_BSplineCurve) and curve.NbPoles() > mostPoles:
                heavy.setdefault(edge.TShape(), (edge, curve, []))[2].append(face)
    for edge, curve, faces in heavy.values():
        first, last = BRep_Tool.Range_s(edge)
        tolerance = BRep_Tool.Tolerance_s(edge)
        onFaces = [refitted(BRep_Tool.CurveOnSurface_s(edge, face, 0.0, 1.0), first, last) for face in faces]
        builder.UpdateEdge(edge, refitted(curve, first, last), tolerance)
        for onFace, face in zip(onFaces, faces):
            builder.UpdateEdge(edge, onFace, face, tolerance)
        builder.Range(edge, first, last)

def _mapped(shape, kind):

    '''The kernel's own index of a shape's distinct sub-shapes of one kind.'''

    from OCP.OCP.collections import IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher as ShapeMap
    from OCP.TopExp import TopExp

    found = ShapeMap()
    TopExp.MapShapes_s(shape, kind, found)
    return found

def _shapesOf(shape, kind) -> list:

    '''The distinct sub-shapes of one kind.'''

    found = _mapped(shape, kind)
    return [found.FindKey(index) for index in range(1, found.Extent() + 1)]

def _isValid(shape) -> bool:

    '''Whether the exact kernel finds a shape sound: no edge left loose in a face, no boundary open or crossing itself.'''

    from OCP.BRepCheck import BRepCheck_Analyzer

    return bool(BRepCheck_Analyzer(shape).IsValid())

def _shows(operations: list, shape, result) -> bool:

    '''

    Whether the result of booleans one after another has a face, or a piece of one, of a shape the first was given.

    The faces are looked for in the result. An operation's own word on which it deleted leaves out those it lost.

    '''

    from OCP.TopAbs import TopAbs_FACE

    held, faces = _mapped(result, TopAbs_FACE), _shapesOf(shape, TopAbs_FACE)
    for operation in operations:
        faces = [image for face in faces for image in (list(operation.Modified(face)) or [face])]
    return any(held.Contains(face) for face in faces)

def sizesOf(shape) -> tuple:

    '''

    The volume an exact shape encloses [mm^3] and its surface area [mm^2].

    Both are sums over the faces. A quick integral of each, at a fixed number of points, tells which
    are copies of one another turned about the axis, and one of each kind is then measured closely.
    The quick integral is no measure itself: it is 2.6 percent off on the shipped engine's part, where
    sixty channels cut one face. Faces taken for different kinds by its scatter only cost time.

    The close integral is asked for to 1e-7. Its error estimate runs far ahead of its error on a face
    many channels cut: asked for 1e-5 the part's volume is 7e-5 low, and at 1e-3 nearly double.

    '''

    from OCP.BRepGProp import BRepGProp_Domain, BRepGProp_Face, BRepGProp_Sinert, BRepGProp_Vinert
    from OCP.gp import gp_Pnt
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopoDS import TopoDS

    # A volume is the faces' flux of the distance from one point, which on the axis is the same for
    # every copy of a face
    onAxis = gp_Pnt(0.0, 0.0, 0.0)

    def integral(kind, face, *tolerance) -> float:

        return float(kind(BRepGProp_Face(face), BRepGProp_Domain(face), onAxis, *tolerance).Mass())

    kinds = []
    for face in map(TopoDS.Face, _shapesOf(shape, TopAbs_FACE)):
        quick = np.array([integral(BRepGProp_Vinert, face), integral(BRepGProp_Sinert, face)])
        for kind in kinds:
            if np.all(np.abs(quick - kind[0]) <= 1e-6 * np.abs(kind[0])):
                kind[2] += 1
                break
        else:
            kinds.append([quick, face, 1])
    return (sum(count * integral(BRepGProp_Vinert, face, 1e-7) for _, face, count in kinds),
            sum(count * integral(BRepGProp_Sinert, face, 1e-6) for _, face, count in kinds))

def _withoutSpecks(shape) -> tuple:

    '''An exact shape of one solid with every hollow under `largestFilled` filled, and the volume of each [mm^3].'''

    from OCP.BRep import BRep_Tool
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeSolid
    from OCP.BRepClass3d import BRepClass3d
    from OCP.BRepGProp import BRepGProp_Domain, BRepGProp_Face, BRepGProp_Vinert
    from OCP.TopAbs import TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID, TopAbs_VERTEX
    from OCP.TopoDS import TopoDS

    solids, shells = (_shapesOf(shape, kind) for kind in (TopAbs_SOLID, TopAbs_SHELL))
    if len(solids) != 1 or len(shells) == 1:
        return shape, []
    outer = BRepClass3d.OuterShell_s(TopoDS.Solid(solids[0]))
    kept, filled = BRepBuilderAPI_MakeSolid(outer), []
    for shell in shells:
        if shell.IsSame(outer):
            continue
        # Measured about a point of its own: about the origin a speck is a small difference of large fluxes
        near = BRep_Tool.Pnt_s(TopoDS.Vertex(_shapesOf(shell, TopAbs_VERTEX)[0]))
        volume = abs(sum(float(BRepGProp_Vinert(BRepGProp_Face(face), BRepGProp_Domain(face), near, 1e-4).Mass())
                         for face in map(TopoDS.Face, _shapesOf(shell, TopAbs_FACE))))
        if volume < largestFilled:
            filled.append(volume)
        else:
            kept.Add(TopoDS.Shell(shell))
    return kept.Solid() if filled else shape, filled

def exactSurfaces(shape) -> list:

    '''

    The Euler characteristic of each closed surface of an exact shape, in ascending order.

    A face cut along its seams is a disk less one hole for every boundary past the first, which
    contributes 2 - (its boundaries), so each shell has chi = V - E + sum(2 - boundaries). An edge of
    no length, at a pole, is not an edge of the surface.

    '''

    from OCP.BRep import BRep_Tool
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL, TopAbs_VERTEX, TopAbs_WIRE
    from OCP.TopoDS import TopoDS

    found = []
    for shell in _shapesOf(shape, TopAbs_SHELL):
        edges = sum(1 for edge in _shapesOf(shell, TopAbs_EDGE) if not BRep_Tool.Degenerated_s(TopoDS.Edge(edge)))
        faces = sum(2 - len(_shapesOf(face, TopAbs_WIRE)) for face in _shapesOf(shell, TopAbs_FACE))
        found.append(len(_shapesOf(shell, TopAbs_VERTEX)) - edges + faces)
    return sorted(found)

def readStep(path: str):

    '''The shape a STEP file holds, through the kernel's own reader.'''

    from OCP.IFSelect import IFSelect_ReturnStatus
    from OCP.STEPControl import STEPControl_Reader

    reader = STEPControl_Reader()
    if reader.ReadFile(path) != IFSelect_ReturnStatus.IFSelect_RetDone:
        raise FusedPartError(f'The exact kernel could not read {os.path.basename(path)} back.', check = 'files')
    reader.TransferRoots()
    return reader.OneShape()

#----------------------------------------------------------------------#
# -- Fusing and checking -- #
#----------------------------------------------------------------------#

def markedVolume(body: Wrapped) -> float:

    '''

    What a mark adds to a part or takes from it [mm^3]: its drawing's area times its depth, with the face's two curvatures
    and its slope counted at the middle of each triangle of the drawing.

    '''

    from manifold3d import triangulate

    total = 0.0
    for piece in drawingOf(body).decompose():
        rings = [np.asarray(ring) for ring in piece.to_polygons()]
        corners = np.vstack(rings)[np.asarray(triangulate(rings))]
        across = corners - corners[:, :1]
        area = 0.5 * np.abs(across[:, 1, 0] * across[:, 2, 1] - across[:, 1, 1] * across[:, 2, 0])
        # Halfway up the mark, which is exact for the part of the stretch that grows with the height
        spline = body.profile(0.5 * (body.depth if body.raised else -body.depth))
        middle = corners[:, :, 1].mean(axis = 1)
        total += float(np.sum(area * np.linalg.norm(spline(middle, 1), axis = 1) * spline(middle)[:, 1] / body.radius))
    return total * body.depth

def markedHeights(shape, body: Wrapped, places: np.ndarray) -> np.ndarray:

    '''

    How far the exact part's surface stands off a mark's face [mm] at places of its drawing, NaN where it is over
    `markReach` off either way: where a line down onto the face first meets the part.

    The kernel's own test of whether a point is inside a solid is not used. On an engine's part it answers wrongly at some
    points a twentieth of a millimeter over a face.

    '''

    from OCP.Bnd import Bnd_Box
    from OCP.BRep import BRep_Builder
    from OCP.BRepBndLib import BRepBndLib
    from OCP.gp import gp_Dir, gp_Lin, gp_Pnt
    from OCP.IntCurvesFace import IntCurvesFace_ShapeIntersector
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopoDS import TopoDS_Compound

    above, below = (body.place(places[:, 0], places[:, 1], np.full(len(places), height)) for height in (markReach, -markReach))
    # Only the faces that come near the lines
    region = Bnd_Box()
    for point in np.vstack([above, below]):
        region.Add(gp_Pnt(*map(float, point)))
    builder, near = BRep_Builder(), TopoDS_Compound()
    builder.MakeCompound(near)
    for face in _shapesOf(shape, TopAbs_FACE):
        box = Bnd_Box()
        BRepBndLib.Add_s(face, box, False)
        if not box.IsOut(region):
            builder.Add(near, face)

    crossing, heights = IntCurvesFace_ShapeIntersector(), []
    crossing.Load(near, 1e-6)
    for start, stop in zip(above, below):
        crossing.Perform(gp_Lin(gp_Pnt(*map(float, start)), gp_Dir(*map(float, stop - start))), 0.0, 2.0 * markReach)
        met = [crossing.WParameter(k) for k in range(1, crossing.NbPnt() + 1)]
        heights.append(markReach - min(met) if met else math.nan)
    return np.array(heights)

def markedOffsets(shape, body: Wrapped) -> tuple:

    '''

    How far the exact part's surface is from its drawn height in the middle of every piece of a mark and of every bare patch
    between them (`flatPoints`) [mm], infinite where there is no surface near, with how many of each there are.

    '''

    pieces, ground = flatPoints(body)
    drawn = np.concatenate([np.full(len(pieces), body.depth if body.raised else -body.depth), np.zeros(len(ground))])
    off = np.abs(markedHeights(shape, body, np.vstack([pieces, ground])) - drawn)
    return np.where(np.isnan(off), np.inf, off), len(pieces), len(ground)

def checkMarking(shape, body: Wrapped, mesh: MeshPart) -> dict:

    '''

    That a mark is whole on both parts: every piece of it and the bare face between them.

    A letter lost from the exact part changes neither its topology nor its size by enough to see, so the height of its
    surface is measured in the middle of every piece and of every bare patch between them (`markedOffsets`).

    Returns:
    --------
    dict
        The pieces and bare patches measured, the farthest any is from its height, and the volume the mark added to the mesh
        against its area times its depth.

    Raises:
    -------
    FusedPartError
        Where either part does not carry the mark as drawn.

    '''

    off, pieces, ground = markedOffsets(shape, body)
    wrong = int(np.count_nonzero(off >= markHeightTolerance))
    if wrong:
        raise FusedPartError(f'The exact part does not carry the {body.name} as drawn: {wrong} of its {pieces} pieces and '
                             f'{ground} bare patches do not stand at their height.', check = 'mark')
    # The mesh's facets stand inside the face by up to a chord round the axis and another along it, which a raised mark
    # fills and a sunk one lacks
    expected = markedVolume(body)
    difference, limit = mesh.markVolume / expected - 1.0, markTolerance + 2.0 * mesh.chord / body.depth
    if abs(difference) > limit:
        raise FusedPartError(f'The {body.name} changed the mesh part by {mesh.markVolume:.1f} mm^3 and is {expected:.1f} mm^3 as '
                             'drawn: something stands in its way, or it hangs off the face.', check = 'mark')
    return {'pieces': pieces, 'barePatches': ground, 'heightError_mm': float(off.max()), 'volume_mm3': mesh.markVolume,
            'drawn_mm3': expected, 'difference': {'value': difference, 'limit': limit}}

def correctedSizes(bodies: PartBodies, mesh: MeshPart, exact: 'ExactPart') -> tuple:

    '''

    The mesh part's volume and area with what its bodies lose to their chords put back.

    Each body's mesh is smaller than the body by an amount the two kernels give for that body alone.
    The metal's losses leave the part's volume short and the passages' leave it over; every surface's
    loss leaves the area short. Surface that a join removes is counted as though it were still there,
    which is the correction's own error.

    Returns:
    --------
    tuple : (volume [mm^3], area [mm^2])

    '''

    def lost(group: list, exactSizes: dict, meshSizes: dict) -> float:

        return sum(exactSizes[body.name] - meshSizes[body.name] for body in group)

    volumes, areas = (exact.bodyVolumes, mesh.bodyVolumes), (exact.bodyAreas, mesh.bodyAreas)
    volume = (mesh.volume + lost(bodies.metal + bodies.supports, *volumes) - lost(bodies.bores, *volumes)
              - bodies.copies * lost(bodies.pitch, *volumes))
    area = (mesh.area + lost(bodies.metal + bodies.supports + bodies.bores, *areas)
            + bodies.copies * lost(bodies.pitch, *areas))
    return volume, area

def shortened(values: list, limit: int = 6) -> str:

    '''A list for a message, cut to its first few entries.'''

    return str(values) if len(values) <= limit else f'[{", ".join(map(str, values[:limit]))}, and {len(values) - limit} more]'

def checkedMesh(bodies: PartBodies, report = lambda step: None, chord: float = chordTolerance) -> MeshPart:

    '''The mesh part, its passages held to the networks and the openings the circuit has.'''

    mesh = MeshPart(bodies, report, chord)
    networks, openings = mesh.networks(), mesh.openings()
    if openings != bodies.openings:
        places = '; '.join(f'x = {axial:.1f} mm, r = {radius:.1f} mm ({volume:.3g} mm^3)'
                           for axial, radius, volume in mesh.leaks())
        raise FusedPartError(
            f'The coolant passages reach the outside in {openings} places where the design leaves {bodies.openings} '
            f'open, its channel mouths and its lines\' ends, so a passage breaks through its wall. The largest lie at {places}.',
            check = 'openings')
    if len(networks) != bodies.networks:
        reason = (' A print support runs the width of its volute, which walls one lobe of it off from the channels: '
                  'switch the volute\'s printability support off.' if bodies.supports else '')
        raise FusedPartError(
            f'The coolant passages fall into {len(networks)} separate networks where the circuit has '
            f'{bodies.networks}, of {", ".join(f"{volume:.4g}" for volume in networks[:4])} mm^3.{reason}',
            check = 'networks')
    return mesh

def refinedUntil(mesh: MeshPart, agrees) -> MeshPart:

    '''

    A mesh part on ever finer meshes until `agrees` holds of it, or `finestChord` is reached.

    Where two surfaces graze each other, as a scroll's wall does the jacket it stands on, chords that
    stray two hundredths of a millimeter can open a sliver between them that neither surface has. A
    topology the surfaces do have is the same on every finer mesh.

    '''

    while not agrees(mesh) and mesh.chord > 1.001 * finestChord:
        mesh = checkedMesh(mesh.bodies, chord = max(0.5 * mesh.chord, finestChord))
    return mesh

def buildPart(bodies: PartBodies, stem: str, report = lambda step: None) -> dict:

    '''

    Fuse the part in both kernels, hold it to every check, and write `<stem>.step` and `<stem>.stl`.

    Parameters:
    -----------
    bodies : PartBodies
        What to fuse.
    stem : str
        Path and name the files take.
    report : callable
        Called with each of `steps` as it starts.

    Returns:
    --------
    dict
        The part's measures and every check's numbers, for the report file.

    Raises:
    -------
    FusedPartError
        At the first check the part fails, naming it. Files written by then are left to the caller.

    '''

    from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID

    from .partAlloys import linerPart, partByAlloy
    from .printPreparation import checkPrint

    started = time.perf_counter()
    stlPath, stepPath = stem + '.stl', stem + '.step'

    # What the bodies make is known from the meshes in seconds, before the exact kernel spends a minute on them
    mesh = checkedMesh(bodies, report)
    datums = None if bodies.datums is None else datumFeatures.measured(mesh, bodies.datums)
    exact = ExactPart(bodies, report, mesh)
    mesh = exact.mesh
    if mesh.metalSurfaces != exact.metalSurfaces:
        raise FusedPartError(
            f'The two kernels did not join the metal bodies alike. The closed surfaces of the exact metal have Euler '
            f'characteristics {shortened(exact.metalSurfaces)} and the mesh metal\'s {shortened(mesh.metalSurfaces)}.',
            check = 'topology')
    exact.cut(mesh.pitchSurfaces)
    report('Writing the STEP file')
    exact.write(stepPath)
    exact.shape = None

    report('Reading the STEP file back')
    shape = readStep(stepPath)
    report('Comparing the two parts')
    exactShape = exactSurfaces(shape)
    mesh = refinedUntil(mesh, lambda each: each.surfaces() == exactShape)
    meshShape, networks = mesh.surfaces(), mesh.networks()
    solids, pieces = len(_shapesOf(shape, TopAbs_SOLID)), len(mesh.part.decompose())
    if solids != 1 or pieces != 1 or exactShape != meshShape:
        raise FusedPartError(
            f'The two kernels did not build the same part. The exact part is {solids} solid{"s" * (solids != 1)} whose '
            f'closed surfaces have Euler characteristics {shortened(exactShape)}; the mesh part is {pieces} with '
            f'{shortened(meshShape)}.', check = 'topology')

    volume, area = sizesOf(shape)
    meshVolume, meshArea = correctedSizes(bodies, mesh, exact)
    volumeError, areaError = meshVolume / volume - 1.0, meshArea / area - 1.0
    if abs(volumeError) > volumeTolerance or abs(areaError) > areaTolerance:
        raise FusedPartError(
            f'The two kernels\' parts differ in size: volume by {100.0 * volumeError:+.4f} % and area by '
            f'{100.0 * areaError:+.4f} %, against {100.0 * volumeTolerance:g} % and {100.0 * areaTolerance:g} %.',
            check = 'size')
    if not _isValid(shape):
        raise FusedPartError('OpenCASCADE finds the exact part invalid.', check = 'validity')
    marking = None if bodies.mark is None else checkMarking(shape, bodies.mark, mesh)

    # What was checked as one solid is divided along the bond, and its STEP file written again as two
    divided = None
    if bodies.bond is not None:
        report(alloyStep)
        divided, mesh = partByAlloy(shape, mesh, bodies, stepPath)

    report('Writing the print mesh')
    mesh.write(stlPath)
    stl = checkStl(stlPath)
    if stl['badEdges'] or abs(stl['volume'] / mesh.volume - 1.0) > readBackTolerance:
        raise FusedPartError(
            f'The STL has {stl["badEdges"]} edges not shared by exactly two facets and encloses '
            f'{stl["volume"]:.6g} mm^3 against the part\'s {mesh.volume:.6g}.', check = 'files')

    # Of two alloys only the liner is printed
    printed = mesh if divided is None else linerPart(mesh, bodies)
    if divided is not None:
        printed.write(stem + 'Liner.stl')

    # How it prints, on the mesh that was written. The facets that need action go beside it
    printing = None
    if bodies.printing is not None:
        report('Checking how it prints')
        printing, corners, passage, columns = checkPrint(printed, bodies.printing)
        printing['body'] = 'part' if divided is None else 'liner'
        if len(corners):
            # The attribute word marks a passage wall's facets with 1, the outside's with 0
            writeFacets(stem + 'Overhangs.stl', corners, f'NOVA {bodies.name} overhangs, mm',
                        passage.astype(np.uint16))
        if len(columns):
            writeFacets(stem + 'Supports.stl', columns, f'NOVA {bodies.name} support envelope, mm')

    mass = None if bodies.density is None else volume * 1e-9 * bodies.density
    if divided is not None:
        mass = sum(solid['mass_kg'] for solid in divided['solids'])
    return {
        'name':                bodies.name,
        'volume_mm3':          volume,
        'mass_kg':             mass,
        'density_kgm3':        bodies.density if divided is None else 1e9 * mass / volume,
        'alloys':              divided,
        'surfaceArea_mm2':     area,
        'coolantVolume_mm3':   float(sum(networks)),
        'filledHollows':       {'count': len(exact.filled), 'volume_mm3': float(sum(exact.filled))},
        'checks': {
            'networks':             {'found': len(networks), 'expected': bodies.networks},
            'openings':             {'found': mesh.openings(), 'expected': bodies.openings},
            'eulerCharacteristics': {'exact': exactShape, 'mesh': meshShape},
            'volumeDifference':     {'value': volumeError, 'uncorrected': mesh.volume / volume - 1.0,
                                     'limit': volumeTolerance},
            'areaDifference':       {'value': areaError, 'uncorrected': mesh.area / area - 1.0,
                                     'limit': areaTolerance},
            'valid':                True,
        },
        'faces':               len(_shapesOf(shape, TopAbs_FACE)),
        'triangles':           stl['triangles'],
        'chordTolerance_mm':   mesh.chord,
        'datums':              datums,
        'instrumentPorts':     bodies.ports,
        'mark':                marking,
        'print':               printing,
        'seconds':             round(time.perf_counter() - started, 1),
    }

#----------------------------------------------------------------------#
# -- The child process -- #
#----------------------------------------------------------------------#

def kernelsInstalled() -> bool:

    '''Whether both kernels of the `cad` extra can be imported, without importing them.'''

    from importlib.util import find_spec

    return all(find_spec(package) is not None for package in kernelPackages)

def _limitProcessors() -> None:

    '''Keep the child to five in eight of the processors, so the machine stays usable for its minutes.'''

    count = os.cpu_count() or 1
    share = max(1, count * 5 // 8)
    if sys.platform == 'win32' and count <= 64:
        import ctypes

        kernel = ctypes.windll.kernel32
        kernel.GetCurrentProcess.restype = ctypes.c_void_p
        kernel.SetProcessAffinityMask(ctypes.c_void_p(kernel.GetCurrentProcess()), ctypes.c_size_t((1 << share) - 1))
    elif hasattr(os, 'sched_setaffinity'):
        os.sched_setaffinity(0, sorted(os.sched_getaffinity(0))[:share])

def _endWithParent() -> None:

    '''End this process when the one that started it goes, which closes the pipe on its input.'''

    def wait() -> None:

        try:
            while os.read(0, 1024):
                pass
        except OSError:
            return
        os._exit(1)

    threading.Thread(target = wait, daemon = True).start()

def runJob(folder: str) -> int:

    '''

    The child: fuse the job a folder holds, and leave the result there.

    `bodies.pkl` is the job. `steps.txt` gets one line as each step starts, `part.step` and `part.stl`
    are the part, and `result.json` is its report, or the failed check and its message.

    '''

    _limitProcessors()
    with open(os.path.join(folder, 'bodies.pkl'), 'rb') as handle:
        bodies = pickle.load(handle)

    def report(step: str) -> None:

        with open(os.path.join(folder, 'steps.txt'), 'a', encoding = 'utf-8', newline = '\n') as handle:
            handle.write(step + '\n')

    try:
        result = buildPart(bodies, os.path.join(folder, 'part'), report)
    except FusedPartError as error:
        result = {'failed': error.check, 'message': error.message}
    except Exception as error:                     # noqa: BLE001 -- a kernel's own failure, carried to the parent
        result = {'failed': 'kernel', 'message': f'{type(error).__name__}: {error}'}
    path = os.path.join(folder, 'result.json')
    with open(path + '.part', 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(result, handle, indent = 2)
    os.replace(path + '.part', path)
    return 0

def childMain() -> None:

    '''The child's entry point, its job's folder the last argument it was started with.'''

    _endWithParent()
    sys.exit(runJob(sys.argv[-1]))

def _childCommand(folder: str) -> list:

    if getattr(sys, 'frozen', False):
        return [sys.executable, childFlag, folder]
    # Not `-m`, which would load this module a second time beside the package's copy, whose classes
    # the pickled bodies are
    return [sys.executable, '-c', 'from NOVA.fusedPart import childMain; childMain()', folder]

def _childSteps(process: subprocess.Popen, folder: str) -> Iterator[str]:

    '''Each step as the child starts it, until the child ends.'''

    path, seen = os.path.join(folder, 'steps.txt'), 0
    while True:
        ended = process.poll() is not None
        if os.path.isfile(path):
            with open(path, encoding = 'utf-8') as handle:
                started = handle.read().splitlines()
            yield from started[seen:]
            seen = len(started)
        if ended:
            return
        time.sleep(0.25)

def fusePart(bodies: PartBodies, stem: str) -> dict:

    '''

    Fuse a part in a child process and write it.

    Parameters:
    -----------
    bodies : PartBodies
        What to fuse.
    stem : str
        Path and name of the files: `<stem>.step`, `<stem>.stl` and `<stem>Report.json`, with `<stem>Liner.stl` where the
        part is of two alloys.

    Returns:
    --------
    dict
        The report, as written.

    Raises:
    -------
    FusedPartError
        If the part fails a check or a kernel fails. Nothing is written at `stem`.

    '''

    if not kernelsInstalled():
        raise FusedPartError("The fused part needs OpenCASCADE and manifold3d, NOVA's cad extra: "
                             'pip install nova-nozzle[cad].', check = 'kernels')

    target = os.path.dirname(os.path.abspath(stem))
    os.makedirs(target, exist_ok = True)
    # Beside the files it will become, so moving them into place is a rename
    with tempfile.TemporaryDirectory(prefix = '.fusedPart', dir = target, ignore_cleanup_errors = True) as folder:
        with open(os.path.join(folder, 'bodies.pkl'), 'wb') as handle:
            pickle.dump(bodies, handle)

        # The child finds this NOVA whether or not it is installed
        package = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        environment = dict(os.environ, PYTHONPATH = os.pathsep.join(
            [package] + ([os.environ['PYTHONPATH']] if os.environ.get('PYTHONPATH') else [])))
        log = open(os.path.join(folder, 'log.txt'), 'w+', encoding = 'utf-8', errors = 'replace')
        process = subprocess.Popen(_childCommand(folder), stdin = subprocess.PIPE, stdout = log, stderr = log,
                                   env = environment, creationflags = getattr(subprocess, 'CREATE_NO_WINDOW', 0))
        try:
            # The print check is the last step, and a part built without one has a step fewer
            total = len(steps) - (bodies.printing is None) + (bodies.bond is not None)
            for step in progress.track(_childSteps(process, folder), total = total, label = 'Fusing the part'):
                print(f'  {step}')
        finally:
            if process.poll() is None:
                process.kill()
            process.wait()
            process.stdin.close()
            log.seek(0)
            said = log.read().strip()
            log.close()

        resultPath = os.path.join(folder, 'result.json')
        if not os.path.isfile(resultPath):
            last = f' It last said: {said.splitlines()[-1]}' if said else ''
            raise FusedPartError(f'The process fusing the part ended without a result, exit code '
                                 f'{process.returncode}.{last}', check = 'kernel')
        with open(resultPath, encoding = 'utf-8') as handle:
            result = json.load(handle)
        if 'failed' in result:
            raise FusedPartError(result['message'], check = result['failed'])
        for extension in ('.step', '.stl'):
            os.replace(os.path.join(folder, 'part' + extension), stem + extension)
        # The overhangs that need action, the supports under them and a second alloy's liner, where there
        # are any; none left from an earlier run
        for kind in ('Overhangs', 'Supports', 'Liner'):
            written = os.path.join(folder, f'part{kind}.stl')
            if os.path.isfile(written):
                os.replace(written, f'{stem}{kind}.stl')
            elif os.path.isfile(f'{stem}{kind}.stl'):
                os.remove(f'{stem}{kind}.stl')

    with open(stem + 'Report.json', 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(result, handle, indent = 2)
    return result

def exportFusedPart(nozzle, stem: str) -> dict:

    '''

    Fuse a generated nozzle into one part and write it as STEP and STL.

    Parameters:
    -----------
    nozzle : Nozzle
        A generated nozzle with a cooling jacket; one read back from its pickle will do.
    stem : str
        Path and name of the files: `<stem>.step`, `<stem>.stl` and `<stem>Report.json`, with `<stem>Mark.json` for a
        marked part, the configuration its identity is the hash of (`partMark.PartMark.record`).

    Returns:
    --------
    dict
        The part's volume, mass and surface area, and every check's numbers.

    Raises:
    -------
    InvalidInputError
        If the nozzle has no jacket.
    FusedPartError
        If the part fails a check or a kernel fails. No part is written.

    '''

    report = fusePart(partBodies(nozzle, os.path.basename(stem)), stem)
    mark, recordPath = getattr(nozzle, 'placedMark', None), stem + 'Mark.json'
    if mark is not None:
        with open(recordPath, 'w', encoding = 'utf-8', newline = '\n') as handle:
            json.dump(mark.record(), handle, indent = 2)
    elif os.path.isfile(recordPath):
        # Left from an earlier run, it would speak for another part
        os.remove(recordPath)
    return report
