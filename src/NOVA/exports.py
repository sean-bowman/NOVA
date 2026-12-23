
# -- NOVA: Data Export -- #

'''

Writing a finished nozzle out in the forms other tools read.

Four kinds of thing come out of a run and each has its own consumer:

    contours      Text files of wall coordinates, which is what a CAD package imports as a
                  sketch.
    geometry      STL of the channels, the return bends, the volutes and their print supports,
                  for print preparation; and STEP of the same bodies, the hot wall and the solid
                  jacket, as the exact surfaces a CAD package can work on (`stepWriter`).
    the profile   The channel size distribution as a JSON profile, which a later run reads back
                  to rebuild the same jacket without the sizing search.
    the run       The pickled nozzle, so a later session can reopen the result without re-solving.

Every contour and geometry file is written in millimeters, in one frame (`exportFrame`), so the
files of a run overlay one another when imported together. Everything is written into the run's own
output directory, which the nozzle resolves through `_getOutputRoot`. Nothing is written beside the
source.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Export transcribes; the STEP fits are validated in `stepWriter`.** Export can lose a field,
change its units or write a file the consumer cannot read. The frame and the units are what the
tests check here: every geometry file of a run lands in the same frame and in millimeters, with the
channel inside the jacket and the volutes at its ends. The STEP surfaces interpolate NOVA's points
and are checked against OpenCASCADE and closed forms in `stepWriter`.

All units are mass base SI on the object.

Author: Sean Bowman

'''

import io
import json
import os
import pickle

import numpy as np

from .channelProfile import profileDocument

def exportData(nozzle, filename: str = 'default'):

    '''

    Wrapper for exporting generated surface geometry and nozzle data.

    '''

    # Check for default inputs or user defined filenames
    if filename == 'default' and nozzle.filename is None:
        filename = 'default'
    elif nozzle.filename is not None:
        filename = nozzle.filename

    if filename == 'default' and nozzle.filename is None:
        filename = os.path.join(nozzle.dataFolder, 'default.stl')
    elif nozzle.filename is not None:
        filename = os.path.join(nozzle.dataFolder, nozzle.filename + '.stl')

    # Nozzle contours, as profiles in the frame's XZ plane
    print('Writing Nozzle Contour(s) and Shell to .txt')
    writeFile(filename[:-4] + 'HotWallRegenContour.txt',
              profileArray(nozzle.xRegenNozzle, nozzle.rRegenNozzle))
    writeFile(filename[:-4] + 'HotWallUntruncatedContour.txt',
              profileArray(nozzle.xNozzleWall, nozzle.rNozzleWall))
    # The shell and channel geometry only exist when cooling channels were
    # generated, so a hot-wall-only run still produces a usable export.
    cooledGeometry = nozzle.makeCoolingChannels != 'off' and len(nozzle.xNozzleShell) > 0
    if cooledGeometry:
        writeFile(filename[:-4] + 'ShellRegenContour.txt',
                  profileArray(nozzle.xNozzleShell, nozzle.rNozzleShell))

    # Channels
    if cooledGeometry:
        print('Writing Channel Centerline to .txt and Surfaces to .stl')
        writeFile(filename[:-4] + 'ChannelCenterline3D.txt',
                  np.stack(exportFrame(nozzle.xChannelCenterline3D, nozzle.yChannelCenterline3D,
                                       nozzle.zChannelCenterline3D), axis = -1))
        writeStl(filename[:-4] + 'Channel.stl', nozzle.xChannel, nozzle.yChannel, nozzle.zChannel)
        # A multi-pass jacket's down channel and the return bend that turns it into the up channel
        if getattr(nozzle, 'xChannelDown', None) is not None:
            writeStl(filename[:-4] + 'ChannelDown.stl', nozzle.xChannelDown, nozzle.yChannelDown,
                     nozzle.zChannelDown)
            writeStl(filename[:-4] + 'ReturnBend.stl', nozzle.xReturnBend, nozzle.yReturnBend,
                     nozzle.zReturnBend)
        # A split channel's two daughters, each patterned with the parent; their union through the
        # transition is the fork
        if getattr(nozzle, 'xChannelSplitA', None) is not None:
            writeStl(filename[:-4] + 'ChannelSplitA.stl', nozzle.xChannelSplitA, nozzle.yChannelSplitA,
                     nozzle.zChannelSplitA)
            writeStl(filename[:-4] + 'ChannelSplitB.stl', nozzle.xChannelSplitB, nozzle.yChannelSplitB,
                     nozzle.zChannelSplitB)

    # The channel size distribution the run built, which a later run rebuilds by naming this
    # file as its manualChannelProfile instead of searching for the sizes again.
    if cooledGeometry and nozzle.channelProfilePoints is not None:
        print('Writing Channel Profile to .json')
        writeChannelProfile(filename[:-4] + 'ChannelProfile.json', nozzle)

    # Estimated and delivered performance, both kinds of number in one place
    if getattr(nozzle, 'performance', None) is not None:
        import json
        print('Writing Performance Summary to .json')
        with open(filename[:-4] + 'Performance.json', 'w', encoding = 'utf-8', newline = '\n') as handle:
            json.dump(nozzle.performance.toDict(), handle, indent = 2)

    # Volutes. A volute is grown onto the cooling channels, so one is built only with them; the
    # volute object, not the flag that asks for it, says whether there is one to write.
    for side in ('Inlet', 'Outlet'):
        volute = getattr(nozzle, f'{side.lower()}Volute', None)
        if volute is None:
            continue
        print(f'Exporting {side} Volute Surface Mesh to .stl')
        writeStl(filename[:-4] + f'{side}Volute.stl', *voluteArrays(nozzle, f'{side}Volute'))
        if volute.wallThickness is not None:
            print(f'Exporting {side} Volute Shell Surface Mesh to .stl')
            writeStl(filename[:-4] + f'{side}VoluteShell.stl', *voluteArrays(nozzle, f'{side}VoluteShell'))
        if volute.circlePrintability in ('thick', 'thin'):
            print(f'Exporting {side} Volute Print Supports to .stl')
            parts = ('Wall', 'Upper', 'Lower') if volute.circlePrintability == 'thick' else ('Wall', 'Upper')
            for part in parts:
                writeStl(filename[:-4] + f'{side}VolutePrintSupports{part}.stl',
                         *voluteArrays(nozzle, f'{side}VoluteSupport{part}'))

    # Each volute's line: its bore, the outside of its wall and the fitting it ends in
    for side in ('Inlet', 'Outlet'):
        line = getattr(nozzle, f'{side.lower()}Line', None)
        if line is None:
            continue
        print(f'Exporting {side} Line to .stl')
        for body, surface in (('Line', line.passage), ('LineShell', line.shell), ('LineFitting', line.surface)):
            if surface is not None:
                writeStl(filename[:-4] + f'{side}{body}.stl', *surface)

    # The shroud round each flare's climb into its volute, revolved
    from .nozzleVolutes import outlineSurface
    for side in ('Inlet', 'Outlet'):
        outline = getattr(nozzle, f'{side.lower()}ShroudOutline', None)
        if outline is not None:
            print(f'Exporting {side} Shroud to .stl')
            writeStl(filename[:-4] + f'{side}Shroud.stl', *outlineSurface(outline))

    # The flanges to the injector and an extension as printed, revolved. The fused part cuts their bolt holes
    for end, flange in (getattr(nozzle, 'interfaceFlanges', None) or {}).items():
        print(f'Exporting {end.capitalize()} Flange to .stl')
        writeStl(filename[:-4] + f'{end.capitalize()}Flange.stl', *outlineSurface(flange.outline))

    # The radiation-cooled extension with its rings, a part of its own alloy, revolved
    ringed = getattr(nozzle, 'extensionRingSolution', None)
    if ringed is not None:
        print('Exporting Extension to .stl')
        writeStl(filename[:-4] + 'Extension.stl', *outlineSurface(ringed.outline, 360))

    # A multi-pass jacket's inlet manifold is the inlet volute's scroll; one down channel's port
    # into it is patterned with the down family, and a collar closes the ports in
    if getattr(nozzle, 'xInletPort', None) is not None:
        print('Exporting Inlet Manifold Port and Collar to .stl')
        writeStl(filename[:-4] + 'InletPort.stl', nozzle.xInletPort, nozzle.yInletPort, nozzle.zInletPort)
        writeStl(filename[:-4] + 'InletCollar.stl', *outlineSurface(nozzle.inletCollarOutline))

    # Each geometry above is written as its own .stl. A single assembly file would be more
    # convenient to open, but py2cad writes one solid per call and a multi-solid STL needs a
    # writer that concatenates the facet lists under one header.

    # The same bodies as exact surfaces, with the hot wall and the solid jacket besides
    exportStep(nozzle, filename[:-4])

#--------------------------------------------------------------------------------------------------------------------------#
# -- The export frame -- #
#--------------------------------------------------------------------------------------------------------------------------#

def exportFrame(x, y, z, scale: float = 1e3) -> tuple:

    '''

    NOVA's (axial, y, z) [m] to the frame every contour and geometry file is written in.

    The frame is NOVA's own turned a half turn about its z axis: (-x, -y, z). That puts the axial
    direction on -X, as the contour files have it, with a revolved profile in the XZ plane. A turn
    rather than a reflection keeps the part's handedness, so a wrapped channel keeps the sense of
    its helix.

    Parameters:
    -----------
    x, y, z : array_like
        Points in NOVA's frame [m]
    scale : float
        Factor onto the file's unit, 1e3 for the millimeters every file is written in

    '''

    return (-np.asarray(x, dtype = float) * scale, -np.asarray(y, dtype = float) * scale,
            np.asarray(z, dtype = float) * scale)

def profileArray(axial, radial) -> np.ndarray:

    '''A wall profile as (n, 3) points [mm] in the export frame's XZ plane.'''

    axial = np.asarray(axial, dtype = float)
    return np.stack(exportFrame(axial, np.zeros_like(axial), radial), axis = -1)

def voluteArrays(nozzle, component: str) -> tuple:

    '''A volute body's x, y and z arrays, named as the nozzle carries them.'''

    return tuple(getattr(nozzle, f'{c}{component}') for c in 'xyz')

def writeStl(filename: str, x, y, z) -> None:

    '''One surface grid [m], written as STL in the export frame [mm].'''

    py2cad(filename, *exportFrame(x, y, z))

#--------------------------------------------------------------------------------------------------------------------------#
# -- STEP -- #
#--------------------------------------------------------------------------------------------------------------------------#

def _sectionDegree(shape: str | None) -> int:

    '''

    Spline degree round a swept body's section, from the shape it is drawn as.

    A circle is fitted cubic. Every other section NOVA draws is straight runs and arcs: the
    rectangular and helical channels' rounded rectangle, the squircle volute's square corner and
    quarter rounds, the print supports. Each join between a run and an arc is a point of the outline
    (`channelGeometry.rectangularProfile`), and a cubic through those points rings near every join:
    by 0.12 mm off a corner whose true sagitta is 15 um on the SSME channel, and by up to 2.3 mm at
    the square corner of a squircle volute drawn with 24 points. A polyline through the same points
    is exact on the runs and stays inside each arc by the arc's sagitta over one interval, the error
    the STL already carries.

    '''

    return 3 if shape == 'circle' else 1

def voluteSectionDegree(nozzle, side: str) -> int:

    '''

    Spline degree round a volute's section (`_sectionDegree`). A roof puts a corner at the apex of a
    section of any family and a skirt one at its foot, so a section with either is a polyline. The
    volute holds the shell as it was before a skirt was drawn on it.

    Parameters:
    -----------
    nozzle : Nozzle
        A nozzle with the volute built.
    side : str
        'Inlet' or 'Outlet'.

    '''

    volute = getattr(nozzle, f'{side.lower()}Volute', None)
    if getattr(nozzle, f'{side.lower()}VolutePrintability', None) == 'roof':
        return 1
    if getattr(nozzle, f'{side.lower()}VoluteSkirt', None) == 'on' \
            and not np.array_equal(getattr(nozzle, f'x{side}VoluteShell'), volute.zShell):
        return 1
    shape = getattr(volute, 'crossSectionType', None) or getattr(nozzle, f'{side.lower()}VoluteCrossSection', None)
    return _sectionDegree(shape)

def exportStep(nozzle, stem: str) -> list:

    '''

    Write every body of a finished nozzle to STEP, one file each, beside its STL.

    The hot wall is a surface of revolution, and the jacket between the hot wall and the shell is
    the solid their two profiles sweep, as are the shroud that carries the jacket along each flare's
    climb into its volute and the collar round an inlet manifold's ports. Every swept body is a solid bounded by a B-spline surface interpolating
    the grid its STL is drawn from, in the same frame. A channel is a tube capped flat at both ends,
    as are a return bend and an inlet manifold's port. Each volute passage and each print support
    close on themselves. Each volute shell holds its passage as a void, so it is the volute's metal. A
    volute's line is its bore and the outside of its wall, a tube each, and its fitting. Nothing
    is joined: each body is its own file (`docs/structuralGeometryRoadmap.md`, S1).

    A body the run did not build is skipped, as its STL is. A body whose points cannot be fitted is
    named and skipped, so one bad grid does not cost the rest of the export.

    Parameters:
    -----------
    nozzle : Nozzle
        A generated nozzle
    stem : str
        Path and name each body's name is appended to

    Returns:
    --------
    list : paths written

    '''

    from . import stepWriter

    written, skipped = [], []

    def present(*arrays) -> bool:

        '''Whether every array exists, is non-empty and is finite.'''

        for value in arrays:
            if value is None:
                return False
            value = np.asarray(value, dtype = float)
            if value.size == 0 or not np.all(np.isfinite(value)):
                return False
        return True

    def attempt(body: str, write) -> None:

        path = f'{stem}{body}.step'
        try:
            write(path)
        except (ValueError, np.linalg.LinAlgError) as error:
            skipped.append(f'{body}: {error}')
            return
        written.append(path)

    def sectionFirst(x, y, z, sectionOnAxis: int) -> np.ndarray:

        '''A body's grid [m] in the export frame, its section turned onto axis 0.'''

        grid = np.stack(exportFrame(x, y, z, scale = 1.0), axis = -1)
        return np.transpose(grid, (1, 0, 2)) if sectionOnAxis == 1 else grid

    def swept(body: str, x, y, z, sectionOnAxis: int, sectionDegree: int, voids: tuple = ()) -> None:

        '''One swept body, a solid closed round its section.'''

        if not present(x, y, z):
            return
        grid = sectionFirst(x, y, z, sectionOnAxis)
        name = f'{os.path.basename(stem)}{body}'
        attempt(body, lambda path: stepWriter.writeSweptSolid(
            path, grid, name = name, sectionDegree = sectionDegree, sweepDegree = 3, voids = voids))

    # -- Revolved: the hot wall, and the jacket between it and the shell -- #
    if present(nozzle.xNozzleWall, nozzle.rNozzleWall):
        attempt('HotWall', lambda path: stepWriter.writeRevolvedContour(
            path, -np.asarray(nozzle.xNozzleWall), nozzle.rNozzleWall,
            name = f'{os.path.basename(stem)}HotWall'))

    # The shroud carrying the jacket along each flare's climb, which shares the jacket's end face,
    # and the collar that closes an inlet manifold's ports in
    for body, key in (('InletShroud', 'inletShroudOutline'), ('OutletShroud', 'outletShroudOutline'),
                      ('InletCollar', 'inletCollarOutline')):
        outline = getattr(nozzle, key, None)
        if outline is not None:
            attempt(body, lambda path, outline = outline, body = body: stepWriter.writeRevolvedSolid(
                path, [(-np.asarray(a), np.asarray(r)) for a, r in outline],
                name = f'{os.path.basename(stem)}{body}'))
    for end, flange in (getattr(nozzle, 'interfaceFlanges', None) or {}).items():
        attempt(f'{end.capitalize()}Flange', lambda path, flange = flange, end = end: stepWriter.writeRevolvedSolid(
            path, [(-np.asarray(a), np.asarray(r)) for a, r in flange.outline],
            name = f'{os.path.basename(stem)}{end.capitalize()}Flange'))
    ringed = getattr(nozzle, 'extensionRingSolution', None)
    if ringed is not None:
        attempt('Extension', lambda path: stepWriter.writeRevolvedSolid(
            path, ringed.stepOutline(), name = f'{os.path.basename(stem)}Extension'))

    wall = (getattr(nozzle, 'xRegenNozzleTrimmed', None), getattr(nozzle, 'rRegenNozzleTrimmed', None))
    shell = (getattr(nozzle, 'xNozzleShell', None), getattr(nozzle, 'rNozzleShell', None))
    if nozzle.makeCoolingChannels != 'off' and present(*wall, *shell):
        attempt('Jacket', lambda path: stepWriter.writeRevolvedSolid(
            path, jacketOutline(*wall, *shell), name = f'{os.path.basename(stem)}Jacket'))

    # -- Channels and the return bend a multi-pass jacket turns in, each grid running round its
    # section on axis 0 -- #
    channelDegree = _sectionDegree(getattr(nozzle, 'channelType', None))
    for body in ('Channel', 'ChannelDown', 'ChannelSplitA', 'ChannelSplitB'):
        swept(body, *(getattr(nozzle, f'{c}{body}', None) for c in 'xyz'), 0, channelDegree)
    swept('ReturnBend', *(getattr(nozzle, f'{c}ReturnBend', None) for c in 'xyz'), 0,
          _sectionDegree('circle'))
    swept('InletPort', *(getattr(nozzle, f'{c}InletPort', None) for c in 'xyz'), 0, _sectionDegree('circle'))

    # -- Volutes, whose grids run round the section on axis 1; the shell holds the passage as a
    # void -- #
    for side in ('Inlet', 'Outlet'):
        if getattr(nozzle, f'{side.lower()}Volute', None) is None:
            continue
        voluteDegree = voluteSectionDegree(nozzle, side)
        passage = voluteArrays(nozzle, f'{side}Volute')
        swept(f'{side}Volute', *passage, 1, voluteDegree)
        swept(f'{side}VoluteShell', *voluteArrays(nozzle, f'{side}VoluteShell'), 1, voluteDegree,
              voids = (sectionFirst(*passage, 1),) if present(*passage) else ())
        # A print support is straight runs and arcs, which `_sectionDegree` fits at degree one
        for part in ('Wall', 'Upper', 'Lower'):
            swept(f'{side}VolutePrintSupports{part}',
                  *voluteArrays(nozzle, f'{side}VoluteSupport{part}'), 1, 1)

    # -- Lines, the bore and the outside of the wall a tube each and the fitting a ring whose section
    # is its outline -- #
    for side in ('Inlet', 'Outlet'):
        line = getattr(nozzle, f'{side.lower()}Line', None)
        if line is None:
            continue
        swept(f'{side}Line', *line.passage, 0, _sectionDegree('circle'))
        swept(f'{side}LineShell', *line.shell, 0, _sectionDegree('circle'))
        if line.surface is not None:
            swept(f'{side}LineFitting', *line.surface, 0, 1)

    if written:
        print(f'Writing {len(written)} bodies to .step')
    for message in skipped:
        print(f'  STEP skipped {message}')

    return written

def jacketOutline(xWall, rWall, xShell, rShell) -> list:

    '''

    The closed meridional outline of the jacket, as pieces in the export frame [m].

    The shell is the hot wall offset along its normal, station by station, so the hot wall and the
    shell span the same stations and their end points pair up. The outline runs along the hot wall,
    out along the last station's normal to the shell, back along the shell and in along the first
    station's normal.

    '''

    wallAxial, wallRadial = -np.asarray(xWall, dtype = float), np.asarray(rWall, dtype = float)
    shellAxial, shellRadial = -np.asarray(xShell, dtype = float), np.asarray(rShell, dtype = float)

    return [(wallAxial, wallRadial),
            (np.array([wallAxial[-1], shellAxial[-1]]), np.array([wallRadial[-1], shellRadial[-1]])),
            (shellAxial[::-1], shellRadial[::-1]),
            (np.array([shellAxial[0], wallAxial[0]]), np.array([shellRadial[0], wallRadial[0]]))]

def writeChannelProfile(filename: str, nozzle) -> None:

    '''

    Write the channel size distribution as a profile a later run can be built from.

    The profile is keyed on the fraction along the jacket, and the stations it was solved at are
    spaced by arc length, so a run at a different station count reads the same distribution. A
    configuration replays it by naming this file as its `manualChannelProfile` with
    `channelSizingMode` set to 'manual', which builds the same jacket at one pass of the thermal
    model per station instead of the sizing search's seven.

    The channel count, the station count and the wall temperatures are recorded beside the
    points. Nothing reads them back; they are there so the file says what engine it came from.

    Parameters:
    -----------
    filename : str
        Destination path, ending in .json.
    nozzle : Nozzle
        A generated nozzle carrying `channelProfilePoints`.

    '''

    document = profileDocument(
        nozzle.channelType, 'jacketFraction',
        nozzle.channelProfilePoints[:, 0], nozzle.channelProfilePoints[:, 1],
        notes = {
            'channelSizingMode':      nozzle.channelSizingMode,
            'nChannel':               int(nozzle.nChannel),
            'numCrossSections':       int(nozzle.numCrossSections),
            'maxWallTemperature':     float(np.max(nozzle.maxWallTemperature)),
            'peakWallTemperature':    float(np.max(nozzle.channelWallTemperature)),
            'coolantExitTemperature': float(nozzle.coolantExitTemperature),
            'coolantExitPressure':    float(nozzle.coolantExitPressure),
        })

    with io.open(filename, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(document, handle, indent = 2)

def pickleNozzle(nozzle, filename: str):

    '''

    Method for pickling the Nozzle class instance for later retrieval.

    Author: Cam'ron Valliere
    Date:   12/17/2025

    '''

    # Handle file names that do not end in '.pkl'
    if not filename.endswith('.pkl'):
        filename += '.pkl'

    pickleObject(nozzle, filename)

#--------------------------------------------------------------------------------------------------------------------------#
# -- File writers -- #
#--------------------------------------------------------------------------------------------------------------------------#

def py2cad(filename: str, xData: np.ndarray | list, yData: np.ndarray | list, zData: np.ndarray | list) -> None:

    '''

    This function takes in arrays containing spatial coordinates of a surface mesh and exports the surface
    as a .stl file. This is useful for exporting geometry out of python CAD design tools and into CAD
    softwares such as NX.

    ---------------------------------------------------------------------------
                                    INPUTS
    ---------------------------------------------------------------------------
    - Filename                                                         [string]

    - X Data, Y Data, Z Data                  [(m,n) shape numpy array or list]

    ***NOTE:
    Numpy arrays are anticipated by default, however if a list is passed in the
    function will convert the list into a numpy array.

    ---------------------------------------------------------------------------
                                    OUTPUTS
    ---------------------------------------------------------------------------
    py2cad does not return anything, however a .stl file is created and saved
    to the 'filename' location specified.

    '''

    from . import progress

    # Helper function to find the facet normal and write the current facet data to the file
    def writeFacet(fileID, point1, point2, point3):

        # Find face normal. A facet with two coincident corners has no normal, which the
        # division would write to the file as NaN, so it is written as zero instead: the format
        # allows it and readers recompute from the vertices.
        vector1 = point2 - point1
        vector2 = point3 - point1
        vector3 = np.cross(vector1, vector2)
        magnitude = np.sqrt(np.sum(vector3**2))
        normal = vector3 / magnitude if magnitude > 0.0 else np.zeros(3)

        # Write data to file, ensure data types are what .stl expects
        fileID.write(np.float32(normal))
        fileID.write(np.float32(point1))
        fileID.write(np.float32(point2))
        fileID.write(np.float32(point3))
        fileID.write(np.int16(0))

        # Declare success flag to count up generated facets
        successFlag = 1

        return successFlag

    # Append file extension if the given name does not contain it
    if '.' not in filename:
        filename += '.stl'

    # Locally re-scope mesh data
    # If passed in arrays are lists, make them numpy arrays
    if type(xData) is list:
        x = np.array(xData)
    else:
        x = xData
    if type(yData) is list:
        y = np.array(yData)
    else:
        y = yData
    if type(zData) is list:
        z = np.array(zData)
    else:
        z = zData

    # Initialize facet counter to 0
    nFacets = 0

    # Open a file for writing in binary mode
    fileID = open(filename, 'wb+')
    # .stl files start with 80 characters of metadata, pre-append a message for our .stl files and fill the rest
    # with spaces to eat up the remaining 80 characters
    metadataString = 'Created by py2cad.py [Sean Bowman]'
    # bytearray() casts the strings as unsigned character bytes so that they can be written to tbe binary file
    metadataTitle = bytearray(b'Created by py2cad.py [Sean Bowman]' + b' '*(80 - len(metadataString)))
    fileID.write(metadataTitle)
    # Placeholder for the number of facets that the model has, cast as a 32-bit integer (0 at the start)
    fileID.write(np.int32(nFacets))

    # Loop over all vertices of the mesh and call write_facet() to write mesh data to the .stl file
    for i in progress.track(range(len(z[:,0]) - 1), label = 'Writing STL facets'):
        for j in range(len(z[0,:]) - 1):

            # Draw a triangle to make a facet
            point1 = np.array([[x[i,j],     y[i,j],     z[i,j]]])
            point2 = np.array([[x[i,j+1],   y[i,j+1],   z[i,j+1]]])
            point3 = np.array([[x[i+1,j+1], y[i+1,j+1], z[i+1,j+1]]])
            # Write that facet to the file
            successFlag = writeFacet(fileID, point1, point2, point3)
            # Count 'em up
            nFacets += successFlag

            # Draw the corresponding triangle to the previous one
            point1 = np.array([[x[i+1,j+1], y[i+1,j+1], z[i+1,j+1]]])
            point2 = np.array([[x[i+1,j],   y[i+1,j],   z[i+1,j]]])
            point3 = np.array([[x[i,j],     y[i,j],     z[i,j]]])
            # Write that facet to the file and count it up
            successFlag = writeFacet(fileID, point1, point2, point3)
            nFacets += successFlag

    # After we've written all the facets, move the pointer in the file back to the beginning
    fileID.seek(0,0)
    # Then move it to the end of the metadata string, now we're at the location we put a placeholder for the number
    # of facets
    fileID.seek(len(metadataTitle),0)
    # Write the actual number of facets to the file
    fileID.write(np.int32(nFacets))
    # Don't forget to close the file
    fileID.close()

def writeFile(filename: str, data: np.ndarray | list, headers: bool = False) -> None:

    '''

    Wrapper for writing .csv and .txt files so that I don't have to remember the 'with open' syntax.

    'filename' input must contain the file extension.

    'data' input is assumed to be a (n,m) matrix.

    Supported filetypes:

    - .csv
    - .txt

    '''

    import csv

    if '.' not in filename:
        raise Exception('You must specify that the written file is either a .txt or a .csv file')

    # Convert the data to a numpy array if it isnt one already
    if isinstance(data, list):
        data = np.array(data)

    whichType = filename[-4:]

    match whichType:

        case '.csv':

            if headers:

                headersRow = ['X', 'Y', 'Z']

            with open(filename, 'w', newline = '') as csvFile:
                writer = csv.writer(csvFile)
                if headers:
                    writer.writerows(headersRow)
                writer.writerows(data)

        case '.txt':

            with open(filename, 'w') as txtFile:
                # Loop over all 'n' rows of the data
                for i, _ in enumerate(data[:,0]):
                    # This looks ridiculous but the list comprehension means the following:
                    # data[each row, all cols] is cast as a list so that the call to 'str()'
                    # doesn't include the array brackets '[]' at the beginning and end of the
                    # array. Next, each value of data[this row, :] is converted to a string individually,
                    # and finally each str converted array element is joined with a 'tab' character.
                    # The line ends with a 'newline' character as well to recreate the (row,col)
                    # appearance of the original data.
                    # In total you get: 'data[this row, first col] \t data[this row, second col] \t ... \n'
                    txtFile.write('\t'.join([str(i) for i in (list(data[i,:]))]) + '\n')

def pickleObject(obj, filePath: str) -> None:

    '''

    This method is responsible for pickling a given object to a specified file path.

    Author: Sean Bowman
    Date:   12/17/2025

    '''

    with open(filePath, 'wb') as file:
        pickle.dump(obj, file)
