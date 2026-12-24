# -- NOVA: Data Matrix Code -- #

'''

A Data Matrix ECC 200 symbol for a short text (ISO/IEC 16022), the code a printed part carries its identity in.

A square symbol of 10 to 26 cells a side is drawn, the sizes with one data region and one block of error correction. The
text is written in the standard's ASCII encodation, a pair of digits to a codeword and any other character to one, and
filled up to the symbol with its padding. The Reed-Solomon codewords after it let a reader mend cells it misreads: half as
many codewords as there are of them. The codewords' cells are laid out by the standard's Annex F, inside a solid edge on
the left and the bottom and a dotted one on the right and the top.

----------------------------------------------------------------------
                            Validation status
----------------------------------------------------------------------

**Validated against the standard's worked example**: the text 123456 gives the codewords 142 164 186 and the error correction
114 25 5 88 102 (tests/testPartMark.py). **Cross-checked with an independent reader**, ZXing-C++ 3.2.2, which reads back every
text tried at every size, and reads a code off the fused part's own mesh (validation/partMark).

Author: Sean Bowman

'''

# Third-party imports
import numpy as np

# Local imports
from .errors import InvalidInputError

__all__ = ['codewords', 'dataMatrix', 'errorCorrection', 'mostCodewords']

# Cells a side: the codewords of data and of error correction it holds
capacity = {10: (3, 5), 12: (5, 7), 14: (8, 10), 16: (12, 12), 18: (18, 14), 20: (22, 18), 22: (30, 20), 24: (36, 24), 26: (44, 28)}
mostCodewords = capacity[26][0]
fieldPolynomial = 0x12D         # x^8 + x^5 + x^3 + x^2 + 1, the field the error correction works in
padding = 129                   # the codeword that ends the text

def codewords(text: str) -> list:

    '''A text's codewords in the ASCII encodation, not padded.'''

    if not text or any(ord(character) > 127 for character in text):
        raise InvalidInputError(message = 'A Data Matrix code here carries plain ASCII text.', parameterName = 'text', value = text,
                                validRange = 'one or more ASCII characters')
    found, k = [], 0
    while k < len(text):
        pair = text[k:k + 2]
        if len(pair) == 2 and all(character in '0123456789' for character in pair):
            found.append(130 + int(pair))
            k += 2
        else:
            found.append(ord(text[k]) + 1)
            k += 1
    return found

def _padded(words: list, size: int) -> list:

    '''Codewords filled up to a symbol's, each pad after the first scattered by its place so that no pattern repeats.'''

    words = list(words)
    if len(words) < size:
        words.append(padding)
    while len(words) < size:
        value = padding + (149 * (len(words) + 1)) % 253 + 1
        words.append(value if value <= 254 else value - 254)
    return words

def _fieldTables() -> tuple:

    '''Powers of the field's generator and their logarithms.'''

    powers, logs, value = [0] * 255, [0] * 256, 1
    for k in range(255):
        powers[k], logs[value] = value, k
        value <<= 1
        if value > 255:
            value ^= fieldPolynomial
    return powers, logs

def errorCorrection(words: list, count: int) -> list:

    '''The Reed-Solomon codewords that follow some data: the remainder of the data over (x - a)(x - a^2)...(x - a^count).'''

    powers, logs = _fieldTables()

    def times(a: int, b: int) -> int:

        return powers[(logs[a] + logs[b]) % 255] if a and b else 0

    divisor = [1]
    for k in range(1, count + 1):
        divisor = [a ^ times(b, powers[k]) for a, b in zip(divisor + [0], [0] + divisor)]
    rest = [0] * count
    for word in words:
        lead = word ^ rest[0]
        rest = [a ^ times(lead, b) for a, b in zip(rest[1:] + [0], divisor[1:])]
    return rest

def _places(side: int) -> np.ndarray:

    '''Which bit of which codeword each cell of a square data region shows, 8 codeword + bit, by Annex F; -1 shows none.'''

    place = np.full((side, side), -1)

    def cell(row: int, column: int, word: int, bit: int) -> None:

        if row < 0:
            row, column = row + side, column + 4 - (side + 4) % 8
        if column < 0:
            row, column = row + 4 - (side + 4) % 8, column + side
        place[row, column] = 8 * word + bit

    def shape(row: int, column: int, word: int) -> None:

        for bit, (down, across) in enumerate(((-2, -2), (-2, -1), (-1, -2), (-1, -1), (-1, 0), (0, -2), (0, -1), (0, 0))):
            cell(row + down, column + across, word, bit)

    last = side - 1
    corners = [(lambda row, column: row == side and column == 0,
                ((last, 0), (last, 1), (last, 2), (0, last - 1), (0, last), (1, last), (2, last), (3, last))),
               (lambda row, column: row == side - 2 and column == 0 and side % 4 != 0,
                ((last - 2, 0), (last - 1, 0), (last, 0), (0, last - 3), (0, last - 2), (0, last - 1), (0, last), (1, last))),
               (lambda row, column: row == side - 2 and column == 0 and side % 8 == 4,
                ((last - 2, 0), (last - 1, 0), (last, 0), (0, last - 1), (0, last), (1, last), (2, last), (3, last))),
               (lambda row, column: row == side + 4 and column == 2 and side % 8 == 0,
                ((last, 0), (last, last), (0, last - 2), (0, last - 1), (0, last), (1, last - 2), (1, last - 1), (1, last)))]
    word, row, column = 0, 4, 0
    while row < side or column < side:
        for applies, cells in corners:
            if applies(row, column):
                for bit, (down, across) in enumerate(cells):
                    cell(down, across, word, bit)
                word += 1
        while row >= 0 and column < side:
            if row < side and column >= 0 and place[row, column] < 0:
                shape(row, column, word)
                word += 1
            row, column = row - 2, column + 2
        row, column = row + 1, column + 3
        while row < side and column >= 0:
            if row >= 0 and column < side and place[row, column] < 0:
                shape(row, column, word)
                word += 1
            row, column = row + 2, column - 2
        row, column = row + 3, column + 1
    return place

def dataMatrix(text: str) -> np.ndarray:

    '''

    The smallest symbol that holds a text.

    Returns:
    --------
    numpy.ndarray
        (cells, cells) of bool, True where dark, the top row first. It has no quiet zone, which is one cell of light all round.

    Raises:
    -------
    InvalidInputError
        For a text that is not ASCII or needs over `mostCodewords`.

    '''

    words = codewords(text)
    side = next((side for side, (data, _) in capacity.items() if data >= len(words)), None)
    if side is None:
        raise InvalidInputError(message = f'The text needs {len(words)} codewords and the largest symbol here holds {mostCodewords}.',
                                parameterName = 'text', value = text, validRange = f'up to {mostCodewords} codewords')
    data, correction = capacity[side]
    words = _padded(words, data)
    words += errorCorrection(words, correction)

    place = _places(side - 2)
    bits = np.array([(word >> (7 - bit)) & 1 for word in words for bit in range(8)], dtype = bool)
    inside = np.where(place >= 0, bits[np.minimum(np.maximum(place, 0), len(bits) - 1)], False)
    if place[-1, -1] < 0:
        # The corner no codeword reaches has a pattern of its own
        inside[-1, -1] = inside[-2, -2] = True

    symbol = np.zeros((side, side), dtype = bool)
    symbol[1:-1, 1:-1] = inside
    symbol[0, ::2] = symbol[1::2, -1] = True
    symbol[:, 0] = symbol[-1] = True
    return symbol
