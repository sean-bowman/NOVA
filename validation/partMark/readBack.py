# -- Reading the Part's Mark Back -- #

'''

Whether an independent reader makes out the code NOVA draws, on paper and on a part.

Two questions are asked of ZXing-C++, whose authors share nothing with NOVA's encoder:
- does it read back random texts at each of the nine sizes `NOVA.dataMatrix` draws;
- does it read the code off a fused part's print mesh, raised and sunk, on a cylinder, on a 30 degree cone and, where a run's
  part is given, on an engine.

A part is read from its STL alone. The facets round the mark are divided until none is over an eighth of a millimeter, each
is placed on the face's own coordinates, and its height off the face makes a picture that is dark where the face stands
over or under itself by half the mark's depth. The reader gets that picture. It is what a height scanner of the finished
part would see if the print were perfect.

Run from the NOVA root in NOVA's environment with the reader installed (pip install zxing-cpp), three minutes:

    python validation/partMark/readBack.py [<run>.pkl <run>Part.stl]

Writes validation/partMark/results/readBack.json.

Author: Sean Bowman

'''

# Standard library imports
import json
import math
import os
import pickle
import random
import sys
from importlib.metadata import version

# Third-party imports
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', '..', 'src'))

from NOVA import fusedPart, partMark            # noqa: E402
from NOVA.dataMatrix import capacity, codewords, dataMatrix # noqa: E402

resultPath = os.path.join(here, 'results', 'readBack.json')
textsPerSize = 300
pixel = 0.15                    # [mm]
letters = '0123456789ABCDEFGHJKLMNPQRSTUVWXYZ -./'
configuration = {'chamberPressure': 6.0e6, 'coolant': 'Hydrogen'}

def reads(picture: np.ndarray) -> str | None:

    '''The text of the one code in a picture that is True where dark, or None.'''

    import zxingcpp

    found = zxingcpp.read_barcodes(np.where(picture, 0, 255).astype(np.uint8), formats = zxingcpp.BarcodeFormat.DataMatrix)
    return found[0].text if len(found) == 1 else None

def readTexts() -> dict:

    '''How many random texts read back at each size.'''

    chance, counts = random.Random(16022), {}
    for side, (most, _) in capacity.items():
        least = max([data for data, _ in capacity.values() if data < most], default = 0) + 1
        good = 0
        for _ in range(textsPerSize):
            words, text = chance.randint(least, most), ''
            while len(codewords(text or '-')) < words or not text:
                text += chance.choice(letters)
            symbol = dataMatrix(text)
            assert len(symbol) == side
            good += reads(np.kron(np.pad(symbol, 2), np.ones((4, 4), dtype = bool))) == text
        counts[side] = good
    return counts

def ringedPart(slope: float, raised: bool) -> fusedPart.PartBodies:

    '''A ring 80 mm long with six channels through it, its outside a cylinder or a cone, marked.'''

    length, radius = 80.0, 60.0
    drop = length * math.tan(math.radians(slope))
    outline = [(np.array([0.0, length]), np.array([40.0, 40.0])), (np.array([length, length]), np.array([40.0, radius])),
               (np.array([length, 0.0]), np.array([radius, radius + drop])), (np.array([0.0, 0.0]), np.array([radius + drop, 40.0]))]
    angle = np.linspace(0.0, 2.0 * np.pi, 33)
    ring = np.stack([np.zeros_like(angle), 47.0 + 4.0 * np.cos(angle), 4.0 * np.sin(angle)], axis = -1)
    channel = fusedPart.Swept('channel', ring[:, None] + np.linspace(0.0, length, 9)[None, :, None] * np.array([1.0, 0.0, 0.0]),
                              openEnds = (0, 1))
    face = partMark._Face.of(np.array([0.0, length]), np.array([radius + drop, radius]))
    lines, code = partMark.textLines(partMark.identityOf(configuration), '0.1.13', '2026-12-23', '001')
    strokes, cells, size = partMark.layoutOf(lines, code, 0.5)
    middle = 0.5 * face.along[-1]
    near = np.abs(face.along - middle) < 0.5 * size[1] + 2.0
    mark = fusedPart.Wrapped('part mark', strokes, cells, 0.04, face.along[near] - middle, face.points[near], face.normal[near], 0.7,
                             float(np.interp(middle, face.along, face.points[:, 1])), *((-0.5, 0.4) if raised else (-0.4, 0.5)), raised)
    return fusedPart.PartBodies('ring', [fusedPart.Revolved('ring', outline)], [channel], 6, mark = mark), size, code

def picture(corners: np.ndarray, mark: fusedPart.Wrapped, size: tuple) -> np.ndarray:

    '''

    The height of a part's surface off the face round its mark [mm], a row to each `pixel` along the face, from the facets
    of its mesh, (n, 3, 3) [mm].

    '''

    from scipy.interpolate import make_interp_spline
    from scipy.spatial import cKDTree

    halfAround, halfAlong = 0.5 * size[0] + 1.5, 0.5 * size[1] + 1.5
    fine = np.linspace(mark.along[0], mark.along[-1], 4001)
    line, normal = (make_interp_spline(mark.along, values, k = 3)(fine) for values in (mark.line, mark.normal))
    tree = cKDTree(line)

    def onFace(points: np.ndarray) -> tuple:

        flat = np.column_stack([points[:, 0], np.hypot(points[:, 1], points[:, 2])])
        nearest = tree.query(flat)[1]
        around = (np.arctan2(points[:, 2], points[:, 1]) - mark.angle + np.pi) % (2.0 * np.pi) - np.pi
        return around * mark.radius, fine[nearest], np.sum((flat - line[nearest]) * normal[nearest], axis = 1)

    while True:
        center = corners.mean(axis = 1)
        reach = np.linalg.norm(corners - center[:, None], axis = 2).max(axis = 1)
        around, along, height = onFace(center)
        # A large facet's own size counts double round the axis, where its corners lie nearer the axis than the face
        near = (np.abs(around) - 2.0 * reach < halfAround) & (np.abs(along) - reach < halfAlong) & (np.abs(height) - reach < 1.5)
        corners, around, along, height = corners[near], around[near], along[near], height[near]
        sides = np.linalg.norm(corners - np.roll(corners, -1, axis = 1), axis = 2)
        long = sides.max(axis = 1) > 0.8 * pixel
        if not long.any():
            break
        # Each long facet is halved across its longest side
        turned = np.take_along_axis(corners[long], ((sides[long].argmax(axis = 1)[:, None] + np.arange(3)) % 3)[..., None], axis = 1)
        half = 0.5 * (turned[:, 0] + turned[:, 1])
        corners = np.concatenate([corners[~long], np.stack([turned[:, 0], half, turned[:, 2]], axis = 1),
                                  np.stack([half, turned[:, 1], turned[:, 2]], axis = 1)])
    column, row = np.floor((around + halfAround) / pixel).astype(int), np.floor((halfAlong - along) / pixel).astype(int)
    shape = int(2.0 * halfAlong / pixel), int(2.0 * halfAround / pixel)
    kept = (row >= 0) & (row < shape[0]) & (column >= 0) & (column < shape[1])
    total, count = (np.bincount(row[kept] * shape[1] + column[kept], weights = weights, minlength = shape[0] * shape[1])
                    for weights in (height[kept], None))
    return np.where(count > 0, total / np.maximum(count, 1), 0.0).reshape(shape)

def readPart(path: str, mark: fusedPart.Wrapped, size: tuple, code: str) -> dict:

    '''Whether the reader makes out a part's code from its STL.'''

    raw = np.fromfile(path, dtype = np.uint8)[84:].reshape(-1, 50)[:, 12:48].copy()
    seen = picture(raw.view('<f4').reshape(-1, 3, 3).astype(float), mark, size)
    dark = np.abs(seen) > 0.5 * mark.depth
    text = reads(np.pad(dark, 8))
    return {'read': text, 'asDrawn': text == code, 'dark': round(float(dark.mean()), 4)}

if __name__ == '__main__':
    found = {'reader': 'zxing-cpp ' + version('zxing-cpp'), 'textsPerSize': textsPerSize, 'textsRead': readTexts(), 'parts': []}
    print(found['textsRead'])
    scratch = os.path.join(here, 'results', 'scratch.stl')
    for slope in (0.0, 30.0):
        for raised in (True, False):
            bodies, size, code = ringedPart(slope, raised)
            fusedPart.MeshPart(bodies).write(scratch)
            answer = readPart(scratch, bodies.mark, size, code)
            os.remove(scratch)
            found['parts'].append({'part': 'ring', 'slope_deg': slope, 'mark': 'raised' if raised else 'sunk', **answer})
            print(found['parts'][-1])
    if len(sys.argv) == 3:
        with open(sys.argv[1], 'rb') as handle:
            nozzle = pickle.load(handle)
        mark = nozzle.placedMark
        answer = readPart(sys.argv[2], mark.body, mark.size, mark.code)
        found['parts'].append({'part': 'engine', 'mark': mark.kind, 'face': mark.faceName, 'clocking_deg': mark.summary()['clocking_deg'],
                               'axial_mm': mark.summary()['axial_mm'], **answer})
        print(found['parts'][-1])
    with open(resultPath, 'w', encoding = 'utf-8', newline = '\n') as handle:
        json.dump(found, handle, indent = 2)
        handle.write('\n')
