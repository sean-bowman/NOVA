# -- NOVA: Datum Features -- #

'''

The features the fused part is held by for machining and measured from for inspection.

A printed surface is too rough and too far off its drawn place to measure from, so a part carries a
few surfaces made to be machined first and used as datums after. The fused part carries three, each
taking away what the one before leaves free:
- **Datum A**, the plane: the jacket's end face that stands on the plate. It is squared to the axis
  and carries the machining stock (`printPreparation.endFaceRing`). It sets the part's axial place
  and the two tilts of its axis.
- **Datum B**, the axis: a band round the outside of the shell, turned to a cylinder. It centers the
  axis on the plane.
- **Datum C**, the clocking: a flat milled on the band. It sets the angle about the axis the volutes'
  ports are measured from.

**The band** stands proud of the shell by `height` at its finished radius, over a land `width` long.
The height counts from the largest radius the shell reaches under the band, so on a slope the land
still clears the shell. The side toward the plate runs down to the shell at the overhang limit, so it
prints without support; the other side is square to the axis. Its root is buried in the shell. Where
no position is given the band sits in the middle of the longest stretch of the shell that is a
cylinder and clear of the volutes, their skirts and their shrouds, which on an engine with a chamber
barrel is the barrel.

**The flat** is half the band's height deep, so it stays the other half clear of the shell. At a
finished band radius R and a depth d it is 2 sqrt(2 R d - d^2) across. It faces the clocking given, or
where none is given the throat of the outlet volute, the inlet's where there is no outlet volute. It
is below the band's land, so turning the band does not meet it, and it is printed rather than left to
the mill so that the printed part itself says where its ports are.

**Stock.** The part is drawn as it is printed. The plane, the band and the flat each stand
`printMachiningStock` outside their finished place, and the report gives the finished places.

**The datum frame.** Its origin is where the axis meets the finished plane A. X runs along the axis
into the part, Z along the flat's outward normal, and Y completes a right-handed set. The report
places the gas-side throat, the part's far end, each volute's throat and the face of each line's
fitting in it, the positions an inspection reads against.

**The check.** Each datum's area is measured on the fused mesh and held to the closed form of the
surface alone (`measured`). A channel, a volute or a skirt that cut into a datum, or covered it,
would change that area, and the part is refused.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

The geometry is held to closed forms in tests/testDatumFeatures.py: the band's volume by Pappus's
theorem, the flat's width and area, and the datum frame on points placed by hand. The sizes are
choices, not results: no standard consulted sets a datum's width or height on a printed part, so
they are inputs. The three follow ASME Y14.5's scheme of a primary, a secondary and a tertiary datum.

Lengths are millimeters in the export frame (`exports.exportFrame`), the axis on X with the forward
end toward +X, unless a name says otherwise.

Author: Sean Bowman

'''

# Standard library imports
import math
from dataclasses import dataclass

# Third-party imports
import numpy as np

# Local imports
from .errors import FusedPartError

__all__ = ['DatumSettings', 'bandName', 'bandOutline', 'clearStretch', 'datumFrame', 'flatArea', 'flatCut',
           'flatName', 'flatWidth', 'layout', 'measured', 'sideNormal']

barrelSlope = 0.5               # [deg] the steepest the shell runs to the axis where it counts as a cylinder
cutMargin = 1.0                 # [mm] how far the flat's cut runs on past the band it is taken from
areaTolerance = 0.01            # [-] of a datum's closed-form area, on the fused mesh
planeTolerance = 1.0e-3         # [mm] how near datum A's plane a facet's corners lie to be on it
bandName, flatName = 'datum band', 'datum flat' # what the fused part calls the bodies the datums come from

@dataclass
class DatumSettings:

    '''

    Where the band and its flat go, and their sizes.

    Attributes:
    -----------
    position : float | None
        Axial position of the band's middle, in the export frame [mm]; None finds it.
    width : float
        Length of the band's land along the axis [mm].
    height : float
        How far the finished band stands proud of the shell [mm].
    clocking : float | None
        The side the flat faces [deg], about the forward axis from +Z; None faces the volute throat.

    '''

    position: float | None = None
    width:    float = 10.0
    height:   float = 3.0
    clocking: float | None = None

    def __post_init__(self):

        if not self.width > 0.0 or not self.height > 0.0:
            raise ValueError(f'A datum band has a width and a height, not {self.width:g} by {self.height:g} mm.')

def sideNormal(clocking: float) -> np.ndarray:

    '''The outward direction of the side at a clocking [deg], about +X from +Z, a unit vector.'''

    c = math.radians(clocking)
    return np.array([0.0, -math.sin(c), math.cos(c)])

#----------------------------------------------------------------------#
# -- The band and its flat -- #
#----------------------------------------------------------------------#

def clearStretch(axial: np.ndarray, radial: np.ndarray, blocked: list) -> tuple | None:

    '''

    The longest stretch of the shell that is a cylinder and clear of other bodies.

    Parameters:
    -----------
    axial, radial : numpy.ndarray
        The shell's outside, from one end to the other [mm].
    blocked : list
        Axial ranges other bodies take up, (low, high) each [mm].

    Returns:
    --------
    tuple | None
        (low, high) [mm], or None where the shell has no such stretch.

    '''

    order = np.argsort(axial)
    a, r = np.asarray(axial, dtype = float)[order], np.asarray(radial, dtype = float)[order]
    level = np.abs(np.diff(r)) <= math.tan(math.radians(barrelSlope)) * np.diff(a)
    stretches, start = [], None
    for k, flat in enumerate(np.append(level, False)):
        if flat and start is None:
            start = a[k]
        elif not flat and start is not None:
            stretches.append((float(start), float(a[k])))
            start = None
    for low, high in blocked:
        stretches = [piece for first, last in stretches for piece in ((first, min(last, low)), (max(first, high), last))
                     if piece[1] > piece[0]]
    return max(stretches, key = lambda stretch: stretch[1] - stretch[0]) if stretches else None

def bandOutline(axial: np.ndarray, radial: np.ndarray, middle: float, width: float, height: float, stock: float,
                up: float, overhangAngle: float, root: float) -> tuple:

    '''

    The band as a closed meridional outline.

    Parameters:
    -----------
    axial, radial : numpy.ndarray
        The shell's outside, from one end to the other [mm].
    middle : float
        Axial position of the land's middle [mm].
    width, height : float
        Of the finished band: the land's length, and how far it stands proud of the shell [mm].
    stock : float
        Metal on the land to be turned off [mm].
    up : float
        +1 where the part builds toward +X, -1 toward -X.
    overhangAngle : float
        The shallowest angle to the plate the side facing it prints at [deg].
    root : float
        How deep in the shell the band starts [mm].

    Returns:
    --------
    tuple
        The outline as four (axial, radial) pieces in loop order; the finished radius [mm]; and the
        band's axial range at the shell, (low, high) [mm].

    '''

    order = np.argsort(axial)
    a, r = np.asarray(axial, dtype = float)[order], np.asarray(radial, dtype = float)[order]
    slope = math.tan(math.radians(overhangAngle))
    top, bottom = middle + 0.5 * up * width, middle - 0.5 * up * width

    # The side toward the plate reaches down past the land, and on a slope the shell there may be
    # larger than under the land, which raises the band and lengthens the side in turn
    foot = bottom
    for _ in range(50):
        under = np.linspace(min(top, foot), max(top, foot), 201)
        finished = float(np.interp(under, a, r).max()) + height
        reach = finished + stock - (float(np.interp(foot, a, r)) - root)
        moved = bottom - up * slope * reach
        if abs(moved - foot) < 1e-10:
            break
        foot = moved
    low, high = min(top, foot), max(top, foot)
    if low < a[0] or high > a[-1]:
        raise FusedPartError(f'The datum band would run off the jacket: it takes {high - low:.0f} mm of the shell about '
                             f'x = {-middle:.0f} mm. Set datumBandPosition further from the end.', check = 'datums')

    outer = finished + stock
    corners = [(top, float(np.interp(top, a, r)) - root), (top, outer), (bottom, outer),
               (foot, float(np.interp(foot, a, r)) - root)]
    pieces = [(np.array([p[0], q[0]]), np.array([p[1], q[1]])) for p, q in zip(corners, corners[1:] + corners[:1])]
    return pieces, finished, (low, high)

def flatWidth(radius: float, distance: float) -> float:

    '''How wide a flat `distance` from the axis is on a cylinder of `radius`.'''

    return 2.0 * math.sqrt(max(radius**2 - distance**2, 0.0))

def flatArea(radius: float, distance: float, width: float, overhangAngle: float) -> float:

    '''

    The area of a flat cut on the band: its chord over the land's length, and the part of it that
    runs down the sloping side, where the radius falls from the land's to the flat's distance.

    With rho the radius along the side and D the distance, the side's share is tan(limit) times the
    integral of 2 sqrt(rho^2 - D^2) from D to R.

    '''

    chord = flatWidth(radius, distance)
    side = 0.5 * radius * chord - distance**2 * math.log((radius + 0.5 * chord) / distance)
    return width * chord + math.tan(math.radians(overhangAngle)) * side

def flatCut(radius: float, distance: float, clocking: float, axialRange: tuple) -> np.ndarray:

    '''

    The block a flat is cut with, as a grid swept outward along the flat's normal: its first end is
    the flat.

    Parameters:
    -----------
    radius : float
        The band's, as printed [mm].
    distance : float
        From the axis to the flat, as printed [mm].
    clocking : float
        The side it faces [deg].
    axialRange : tuple
        The band's (low, high) along the axis [mm].

    Returns:
    --------
    numpy.ndarray
        (5, 2, 3): round the block's section on axis 0, its first corner repeated, and the two ends
        on axis 1 [mm].

    '''

    normal = sideNormal(clocking)
    along = np.array([1.0, 0.0, 0.0])
    across = np.cross(normal, along)
    half = 0.5 * flatWidth(radius, distance) + cutMargin
    low, high = axialRange
    middle, reach = 0.5 * (low + high), 0.5 * (high - low) + 0.1 * cutMargin
    corners = [(-reach, -half), (reach, -half), (reach, half), (-reach, half), (-reach, -half)]
    ends = (distance, radius + cutMargin)
    return np.array([[(middle + u) * along + v * across + end * normal for end in ends] for u, v in corners])

#----------------------------------------------------------------------#
# -- The three together -- #
#----------------------------------------------------------------------#

def datumFrame(plane: float, outward: float, clocking: float) -> tuple:

    '''

    The datum reference frame in the export frame.

    Parameters:
    -----------
    plane : float
        Where the axis meets the finished plane A [mm].
    outward : float
        +1 where plane A faces +X, -1 where it faces -X.
    clocking : float
        The side the flat faces [deg].

    Returns:
    --------
    tuple
        The origin [mm], and the axes as the rows of a rotation, so `(points - origin) @ axes.T`
        gives places in the datum frame.

    '''

    x = np.array([-outward, 0.0, 0.0])
    z = sideNormal(clocking)
    return np.array([plane, 0.0, 0.0]), np.vstack([x, np.cross(z, x), z]) + 0.0     # no negative zeros

def layout(settings: DatumSettings, face: tuple, outward: float, shell: tuple, blocked: list, throats: list,
           places: list, stock: float, overhangAngle: float, root: float, faces: list = (), openings: float = 0.0) -> dict:

    '''

    The three datums on one part: the bodies that make them and what they measure.

    Parameters:
    -----------
    settings : DatumSettings
        Where the band goes and how large it is.
    face : tuple
        The end face on the plate as printed, (axial, radial) of its two ends [mm].
    outward : float
        +1 where that face looks toward +X, -1 toward -X.
    shell : tuple
        The shell's outside, (axial, radial) from one end to the other [mm].
    blocked : list
        Axial ranges the other bodies on the shell take up, (low, high) each [mm].
    throats : list
        (name, center) of each volute's throat, the one the flat faces first; centers [mm].
    places : list
        (name, axial) of planes square to the axis to place in the datum frame [mm].
    stock : float
        Metal on each datum to be machined off [mm].
    overhangAngle : float
        The shallowest angle to the plate that prints unsupported [deg].
    root : float
        How deep in the shell the band starts [mm].
    faces : list
        (name, center, direction) of each face the rest of the feed system meets, its center [mm] and
        the way it looks.
    openings : float
        Area of the holes cut in the end face, a flange's bolt holes [mm^2].

    Returns:
    --------
    dict
        'band', the band's outline; 'cut', the flat's block; and 'report', the finished datums, the
        datum frame and the places in it, each datum with the closed-form area it should have as
        printed.

    Raises:
    -------
    FusedPartError
        Where the shell has no room for the band.

    '''

    up = -outward
    reach = math.tan(math.radians(overhangAngle)) * (settings.height + stock + root)
    middle = settings.position
    if middle is None:
        stretch = clearStretch(*shell, blocked)
        if stretch is None or stretch[1] - stretch[0] < settings.width + reach:
            length = 0.0 if stretch is None else stretch[1] - stretch[0]
            raise FusedPartError(
                f'The datum band needs {settings.width + reach:.0f} mm of plain cylinder on the shell, clear of the '
                f'volutes, and the longest stretch is {length:.0f} mm. Set datumBandPosition to the axial position it '
                'should stand at.', check = 'datums')
        middle = 0.5 * sum(stretch)
    pieces, finished, (low, high) = bandOutline(*shell, middle, settings.width, settings.height, stock, up,
                                                overhangAngle, root)
    for first, last in blocked:
        if low < last and high > first:
            raise FusedPartError(
                f'The datum band at x = {-high:.0f} to {-low:.0f} mm meets the body on the shell at x = {-last:.0f} to '
                f'{-first:.0f} mm. Set datumBandPosition clear of it.', check = 'datums')

    clocking = settings.clocking
    if clocking is None:
        center = np.array([0.0, 0.0, 1.0]) if not throats else throats[0][1]
        clocking = math.degrees(math.atan2(-center[1], center[2]))
    clocking = float(np.round(clocking, 9) % 360.0)
    depth = 0.5 * settings.height
    radius, distance = finished + stock, finished - depth + stock

    plane = float(outward * max(outward * np.asarray(face[0], dtype = float)))
    inner, outer = sorted(float(value) for value in face[1])
    origin, axes = datumFrame(plane - outward * stock, outward, clocking)

    def inFrame(point: np.ndarray) -> dict:

        x, y, z = axes @ (np.asarray(point, dtype = float) - origin)
        return {'x_mm': float(x), 'radius_mm': float(math.hypot(y, z)),
                'clocking_deg': float(np.round(math.degrees(math.atan2(-y, z)), 6) % 360.0)}

    land = sorted(float(axes[0] @ (np.array([a, 0.0, 0.0]) - origin)) for a in pieces[1][0])
    wrap = 2.0 * math.pi - 2.0 * math.acos(distance / radius)
    return {
        'band': pieces,
        'cut':  flatCut(radius, distance, clocking, (low, high)),
        'report': {
            'A': {'feature': 'end face on the plate', 'axial_mm': -(plane - outward * stock), 'printedAxial_mm': -plane,
                  'innerRadius_mm': inner, 'outerRadius_mm': outer, 'outward': outward,
                  'area_mm2': math.pi * (outer**2 - inner**2) - openings},
            'B': {'feature': 'band on the shell', 'radius_mm': finished, 'height_mm': settings.height,
                  'printedRadius_mm': radius,
                  'fromA_mm': land, 'printedAxial_mm': sorted(-float(a) for a in pieces[1][0]),
                  'area_mm2': wrap * radius * settings.width},
            'C': {'feature': 'flat on the band', 'distance_mm': finished - depth, 'printedDistance_mm': distance,
                  'clocking_deg': clocking, 'width_mm': flatWidth(finished, finished - depth),
                  'area_mm2': flatArea(radius, distance, settings.width, overhangAngle)},
            'stock_mm': stock,
            'frame': {'origin_mm': [float(value) for value in origin], 'axes': axes.tolist()},
            'places': ([{'name': name, 'x_mm': float(axes[0] @ (np.array([axial, 0.0, 0.0]) - origin))}
                        for name, axial in places]
                       + [{'name': f'{name} throat', **inFrame(center)} for name, center in throats]
                       + [{'name': name, **inFrame(center),
                           'direction': [float(value) for value in np.round(axes @ direction, 12) + 0.0]}
                          for name, center, direction in faces]),
        }}

def measured(mesh, report: dict) -> dict:

    '''

    The datum report with each datum's area as the fused mesh has it.

    Parameters:
    -----------
    mesh : fusedPart.MeshPart
        The fused mesh part.
    report : dict
        From `layout`.

    Returns:
    --------
    dict
        The report, each datum with 'measured_mm2'.

    Raises:
    -------
    FusedPartError
        Where a datum's area is off its closed form by more than `areaTolerance`. The flat is given
        more: the mesh's chords cut the band's radius short by up to its tolerance, which narrows a
        flat of depth d by half that over d.

    '''

    vertices, triangles, origins = mesh.facetOrigins()
    corners = vertices[triangles]
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    doubled = np.linalg.norm(normals, axis = 1)
    normals, areas = normals / np.maximum(doubled, 1e-30)[:, None], 0.5 * doubled
    bodies = np.array([mesh.origins[int(key)][0] for key in np.unique(origins)])[np.unique(origins, return_inverse = True)[1]]

    a, middle = report['A'], corners.mean(axis = 1)
    plane = (np.all(np.abs(corners[..., 0] + a['printedAxial_mm']) < planeTolerance, axis = 1)
             & (normals[:, 0] * a['outward'] > 0.999))
    # The band's land is the part of it that looks straight out from the axis, and the cut leaves
    # nothing of itself but the flat
    radial = np.einsum('ij,ij->i', normals[:, 1:], middle[:, 1:]) / np.maximum(np.linalg.norm(middle[:, 1:], axis = 1), 1e-30)
    land, flat = (bodies == bandName) & (radial > 0.99), bodies == flatName
    chords = mesh.chord / (report['B']['printedRadius_mm'] - report['C']['printedDistance_mm'])
    found = {}
    for key, chosen, allowed in (('A', plane, areaTolerance), ('B', land, areaTolerance),
                                 ('C', flat, areaTolerance + chords)):
        area, expected = float(areas[chosen].sum()), report[key]['area_mm2']
        if abs(area / expected - 1.0) > allowed:
            raise FusedPartError(
                f"Datum {key}, the {report[key]['feature']}, has {area:.0f} mm^2 on the fused part where the surface "
                f'alone has {expected:.0f}, so another body cuts into it or covers it.', check = 'datums')
        found[key] = {**report[key], 'measured_mm2': area}
    return {**report, **found}
