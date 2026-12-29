# -- NOVA: The Fused Part's Two Alloys -- #

'''

The fused part of an engine with a jacket of a second alloy (`bimetalJacket`), parted into its liner and its jacket.

The part is fused and checked as one solid first (`fusedPart.buildPart`), since what the bond divides changes none of its
surfaces. It is then divided along the bond, a surface of revolution at the closeout's outer face. Everything nearer the axis is
the liner's alloy and everything outside is the jacket's. Past both ends of the jacketed wall the bond runs on straight, as a
turned face would, so a channel that climbs to its volute leaves the liner through that face and carries on in the jacket. At an
end with a flange on a neck it turns in to the gas side behind the neck (`bimetalJacket.bondTurns`), so the neck and its ring
are the jacket's. The STEP file then holds two solids, each a product named for its alloy, which meet face to face along the bond.

**The checks.** The mesh kernel divides its part along the same surface, and the exact kernel's two solids are held to it:

    count       Each kernel makes one solid of each alloy.
    topology    The closed surfaces of each solid have the same Euler characteristics in both kernels, so a channel that
                leaves the liner in one kernel leaves it in the other.
    size        The two solids fill the part they were divided from, and each kernel gives the liner the same share of it. A
                polygon in a channel's circle leaves metal the circle takes, nearly all of it in the liner. What that adds falls
                as the chord does, so where the shares differ a second mesh on half the chord says what is left with no chord.
    validity    BRepCheck_Analyzer passes each solid.
    files       All of it is read on the solids in the STEP file.

The liner is what is printed, so the print check runs on it alone (`linerPart`), and its mesh is written as `<stem>Liner.stl`.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Validated on a part with closed-form volumes**, a cylinder with straight channels divided along a cylinder, in
tests/testPartAlloys.py. On an engine the two kernels are a cross-check on each other.

Lengths are millimeters in the export frame. Author: Sean Bowman

'''

# Standard library imports
import math
import os
from copy import copy
from dataclasses import replace

# Third-party imports
import numpy as np

# Local imports
from .bimetalJacket import bondTurns, interfaceCurve
from .errors import FusedPartError
from .fusedPart import (ExactPart, PartBodies, Revolved, Swept, _isValid, _segments, _shapesOf, checkedMesh, exactSurfaces,
                        meshSurfaces, readStep, refinedUntil, revolvedMesh, shortened, sizesOf)

__all__ = ['bondBody', 'linerPart', 'partByAlloy']

bondReach = 5.0         # [mm] the bond runs past the metal at either end
bondStep = 1e-3         # [mm] no two points of its line stand closer than this along the axis
seamsTried = 4          # [-] places round the axis the bond's seam is tried at
fillsTolerance = 1e-5   # [-] of the part's volume, between it and the two solids together
shareTolerance = 1e-3   # [-] of each solid's volume, between its share of the part in the two kernels, less what chords account for
mouthStep = 0.05        # [mm] off the bond a channel's mouth in it is looked for

#----------------------------------------------------------------------#
# -- The bond -- #
#----------------------------------------------------------------------#

def bondBody(nozzle, metal: list) -> Revolved:

    '''

    Everything nearer the axis than the bond, as a solid of revolution that reaches past the part's metal at both ends, or as far as
    the bond turns in to the gas.

    Parameters:
    -----------
    nozzle : Nozzle
        With its jacket solved and a second alloy named.
    metal : list
        The part's metal bodies.

    Raises:
    -------
    FusedPartError
        Where the bond's straight run past an end meets the axis' side of the gas before it clears the metal.

    '''

    axial, radius = (1e3 * values for values in interfaceCurve(nozzle))
    line = np.column_stack([-axial, radius])
    line = line[np.argsort(line[:, 0])]
    revolved = [body for body in metal if isinstance(body, Revolved) and body.frame is None]
    places = np.concatenate([*(np.ravel(piece[0]) for body in revolved for piece in body.pieces),
                             *(body.grid[..., 0].ravel() for body in metal if isinstance(body, Swept))])
    low, high = float(places.min()) - bondReach, float(places.max()) + bondReach
    for outward, place in bondTurns(nozzle):
        low, high = (low, 1e3 * place) if outward > 0.0 else (1e3 * place, high)
    line = line[(line[:, 0] > low + bondStep) & (line[:, 0] < high - bondStep)]
    ends = []
    for end, inside, reach in ((line[0], line[1], low), (line[-1], line[-2], high)):
        slope = (end[1] - inside[1]) / (end[0] - inside[0])
        ends.append(np.array([reach, end[1] + slope * (reach - end[0])]))
    # Inside all of the gas's side, so the solid's other faces touch no metal
    bottom = 0.5 * 1e3 * float(np.min(nozzle.rRegenNozzleTrimmed))
    if min(end[1] for end in ends) <= 1.1 * bottom:
        raise FusedPartError('The bond between the two alloys runs into the gas before it clears the part\'s end.', check = 'alloys')
    loop = [ends[0], line, ends[1], np.array([high, bottom]), np.array([low, bottom])]
    corners = [ends[0], line[0], line[-1], ends[1], loop[3], loop[4], ends[0]]
    pieces = [tuple(np.array([a, b]).T) for a, b in zip(corners, corners[1:])]
    pieces[1] = (line[:, 0], line[:, 1])
    return Revolved('bond', pieces)

def _grown(bond: Revolved, by: float) -> Revolved:

    '''The solid with its outer face moved off the axis and its two ends moved out.'''

    bottom, (low, high) = min(float(np.min(radial)) for _, radial in bond.pieces), _reach(bond)
    return replace(bond, pieces = [(axial + by * ((np.asarray(axial) == high) * 1.0 - (np.asarray(axial) == low)),
                                    np.where(np.asarray(radial) > bottom, np.asarray(radial) + by, radial)) for axial, radial in bond.pieces])

def _reach(bond: Revolved) -> tuple:

    '''The stretch of the axis it stands on, (low, high) [mm].'''

    return min(float(np.min(axial)) for axial, _ in bond.pieces), max(float(np.max(axial)) for axial, _ in bond.pieces)

#----------------------------------------------------------------------#
# -- Dividing -- #
#----------------------------------------------------------------------#

def _meshBond(mesh, bond: Revolved):

    '''The bond's solid in the mesh kernel, on the part's own chord.'''

    widest = max(float(np.max(radial)) for _, radial in bond.pieces)
    return mesh._closed(bond.name, *revolvedMesh(bond, _segments(widest, mesh.chord), mesh.chord))

def _exactly(shape, bodies: PartBodies, attempt: int) -> list:

    '''The part's solids divided along the bond by the exact kernel, the liner first, and the shape that holds them.'''

    from OCP.BRepAlgoAPI import BRepAlgoAPI_Splitter
    from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt
    from OCP.TopAbs import TopAbs_SOLID

    kernel = ExactPart.__new__(ExactPart)
    kernel.axis = gp_Ax1(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(1.0, 0.0, 0.0))
    # A seam that runs through a channel's mouth can cost the boolean its crossing, so each try has it elsewhere in a pitch
    seam = 2.0 * math.pi / bodies.copies * (0.5 + 0.217 * attempt)
    tool = kernel._revolved(replace(bodies.bond, seam = seam))
    divided = kernel._boolean(BRepAlgoAPI_Splitter(), [shape], [tool])
    return sorted(_shapesOf(divided, TopAbs_SOLID), key = lambda solid: _over(solid, bodies.bond))

def _over(solid, bond: Revolved) -> float:

    '''How far a solid's corners stand outside the bond, on the mean [mm]: under zero for the liner and over it for the jacket.'''

    from OCP.BRep import BRep_Tool
    from OCP.TopAbs import TopAbs_VERTEX
    from OCP.TopoDS import TopoDS

    points = [BRep_Tool.Pnt_s(TopoDS.Vertex(vertex)) for vertex in _shapesOf(solid, TopAbs_VERTEX)]
    # The outline's first three pieces are the bond itself, and past an end it turns in at everything is the jacket's
    axial, radial = (np.concatenate([piece[k] for piece in bond.pieces[:3]]) for k in (0, 1))
    low, high = _reach(bond)
    return float(np.mean([max(math.hypot(point.Y(), point.Z()) - np.interp(point.X(), axial, radial), point.X() - high, low - point.X())
                          for point in points]))

def _write(solids: list, names: list, path: str) -> None:

    '''Each solid as a product of its own in one STEP file, millimeters.'''

    from OCP.IFSelect import IFSelect_ReturnStatus
    from OCP.STEPCAFControl import STEPCAFControl_Writer
    from OCP.STEPControl import STEPControl_StepModelType
    from OCP.TCollection import TCollection_ExtendedString
    from OCP.TDataStd import TDataStd_Name
    from OCP.TDocStd import TDocStd_Document
    from OCP.XCAFDoc import XCAFDoc_DocumentTool

    # The plain writer numbers the products it names, and this one takes the names as they are
    document = TDocStd_Document(TCollection_ExtendedString('NOVA'))
    shapes = XCAFDoc_DocumentTool.ShapeTool_s(document.Main())
    for solid, name in zip(solids, names):
        TDataStd_Name.Set_s(shapes.AddShape(solid, False), TCollection_ExtendedString(name))
    writer = STEPCAFControl_Writer()
    writer.Transfer(document, STEPControl_StepModelType.STEPControl_AsIs)
    if writer.Write(path) != IFSelect_ReturnStatus.IFSelect_RetDone:
        raise FusedPartError(f'The exact kernel could not write {os.path.basename(path)}.', check = 'files')

def partByAlloy(shape, mesh, bodies: PartBodies, path: str) -> tuple:

    '''

    Divide a checked part into its two alloys, hold the kernels to each other and write the two solids over its STEP file.

    Parameters:
    -----------
    shape : TopoDS_Shape
        The part, read back from its STEP file.
    mesh : fusedPart.MeshPart
        The mesh kernel's.
    bodies : fusedPart.PartBodies
        With `bond` and `alloys`.
    path : str
        Of the STEP file.

    Returns:
    --------
    tuple
        A dict for the report: each alloy's volume and mass and the checks' numbers; and the mesh part, on a finer chord
        where the two kernels first differed.

    Raises:
    -------
    FusedPartError
        At the first check the two solids fail.

    '''

    from OCP.TopAbs import TopAbs_SOLID

    whole, failure = sizesOf(shape)[0], None
    for attempt in range(seamsTried):
        try:
            solids = _exactly(shape, bodies, attempt)
        except FusedPartError as error:
            failure = str(error)
            continue
        if len(solids) != 2:
            failure = f'the exact kernel made {len(solids)} solids of the two alloys'
            continue
        _write(solids, [f'{bodies.name} {role}, {alloy}' for role, (alloy, _) in zip(('liner', 'jacket'), bodies.alloys)], path)
        solids = sorted(_shapesOf(readStep(path), TopAbs_SOLID), key = lambda solid: _over(solid, bodies.bond))
        if len(solids) != 2 or not all(_isValid(solid) for solid in solids):
            failure = 'OpenCASCADE finds one of the two solids invalid'
            continue
        volumes, exact = [sizesOf(solid)[0] for solid in solids], [exactSurfaces(solid) for solid in solids]
        fills = sum(volumes) / whole - 1.0
        if abs(fills) > fillsTolerance:
            failure = f'the two solids fill the part to {100.0 * fills:+.4f} %'
            continue

        def surfaces(each) -> list:

            return [meshSurfaces(each._facets(solid)) for solid in each.part.split(_meshBond(each, bodies.bond))]

        finer = refinedUntil(mesh, lambda each: surfaces(each) == exact)
        meshed = finer.part.split(_meshBond(finer, bodies.bond))
        drawn, pieces = surfaces(finer), [len(solid.decompose()) for solid in meshed]

        def shared(each, parts) -> np.ndarray:

            return np.array([float(solid.volume()) / each.volume * whole / volume - 1.0 for solid, volume in zip(parts, volumes)])

        shares = shared(finer, meshed)
        if pieces != [1, 1] or drawn != exact:
            failure = (f'the closed surfaces of the exact liner and jacket have Euler characteristics {shortened(exact[0])} and '
                       f'{shortened(exact[1])}, and the mesh kernel\'s, in {pieces[0]} and {pieces[1]} pieces, {shortened(drawn[0])} and '
                       f'{shortened(drawn[1])}')
            continue
        if np.abs(shares).max() > shareTolerance:
            half = checkedMesh(finer.bodies, chord = 0.5 * finer.chord)
            shares = 2.0 * shared(half, half.part.split(_meshBond(half, bodies.bond))) - shares
        if np.abs(shares).max() > shareTolerance:
            failure = f'the two kernels\' liner and jacket differ in volume by {100.0 * shares[0]:+.3f} % and {100.0 * shares[1]:+.3f} %'
            continue
        break
    else:
        raise FusedPartError(f'The part could not be divided into its two alloys: {failure}.', check = 'alloys')
    masses = [1e-9 * volume * density for volume, (_, density) in zip(volumes, bodies.alloys)]
    return {'solids': [{'body': role, 'material': alloy, 'density_kgm3': density, 'volume_mm3': volume, 'mass_kg': mass,
                        'eulerCharacteristics': chi, 'volumeDifference': float(share)}
                       for role, (alloy, density), volume, mass, chi, share
                       in zip(('liner', 'jacket'), bodies.alloys, volumes, masses, exact, shares)],
            'fills': {'value': fills, 'limit': fillsTolerance}, 'shareLimit': shareTolerance}, finer

def linerPart(mesh, bodies: PartBodies):

    '''

    The mesh kernel's liner alone, in the form the print check reads a part in (`printPreparation.checkPrint`).

    Its passages are the channels as far as the bond, and the ways out of them are their mouths in it.

    '''

    bond = _meshBond(mesh, bodies.bond)
    liner = copy(mesh)
    liner.bodies = replace(bodies, bores = [], supports = [], trims = [])
    liner.boreSolids = []
    liner.part, liner.metal = mesh.part.split(bond)[0], mesh.metal ^ bond
    # A mouth is where a channel still runs just past the bond
    liner.coolant = mesh.passages ^ _meshBond(mesh, _grown(bodies.bond, mouthStep))
    liner.volume, liner.area = float(liner.part.volume()), float(liner.part.surface_area())
    return liner
