"""A four-state scanner implementing a binary feedback shift register."""

from itertools import product
from math import lcm

from local_history_seams import PRICE, SPACING, Parameters, check, execute, size


REGISTER = tuple(tuple(map(int, x)) for x in ("2031101", "112202", "1132001", "121211"))
MARKER = (0, 4, 27432)
LENGTH = 78306395

# Rows 3*c + h. c is the output tap and h is zero except at the last
# exchange, where h - 1 is the feedback tap on the high bit.
GAPS = (
    (8041635, 17976876, 6672554, 550694, 771572, 27714873, 2498370, 13445576, 634237),
    (10870435, 8609068, 12710954, 550694, 771572, 28669695, 3237667, 12708040, 178262),
    (262435, 3925164, 14723754, 550694, 771572, 1706352, 37915954, 18272200, 178262),
    (26428835, 26809331, 16000809, 785718, 771572, 3844323, 2498370, 533192, 634237),
    (10870435, 8073715, 24535081, 785718, 771572, 13392543, 6991021, 12708040, 178262),
    (969635, 8073715, 7466537, 785718, 771572, 28441368, 6638004, 24981576, 178262),
)
IDLE = (25881860, 21822664, 394439, 3233589, 2654465,
        358134, 6149374, 16590967, 1001032, 219862)


def interleave(gaps, letters):
    word = [gaps[0]]
    for symbol, delay in zip(letters, gaps[1:], strict=True):
        word.extend((symbol, delay))
    return tuple(word)


FILLER = interleave(IDLE, (1,)*9)


def port(c, h, x):
    return interleave(GAPS[3*c+h], (1, 1, 1, 1+x, 2-x, 1, 1, 1))


def certificate():
    check(size(MARKER) == (27433, 4))
    check(size(FILLER) == (LENGTH, 9))
    for u, v in product(range(2), repeat=2):
        a = u + 2*v
        for word in (MARKER, FILLER):
            check(execute(a, word, REGISTER, MARKER) == (a, word))
        for c, h, x in product(range(2), range(3), range(2)):
            bit = u ^ (c & v)
            final = x + 2*v if h == 0 else v + 2*(x ^ ((h-1) & v))
            word = port(c, h, x)
            check(size(word) == (LENGTH, 9))
            check(execute(a, word, REGISTER, MARKER) == (final, port(c, h, bit)))
    return True


def instructions(r, polynomial, data=1):
    """Tape at a marker start. Integers store coefficients low bit first."""
    d = polynomial.bit_length()-1
    if not 3 <= d <= r or polynomial % 2 != 1 or not 1 <= data < 1 << d:
        raise ValueError("invalid degree, constant coefficient or initial register")
    yield MARKER
    for j in range(1, d-1):
        h = 1 + (polynomial >> (d-1) & 1) if j == d-2 else 0
        yield port(polynomial >> j & 1, h, data >> j & 1)
    for _ in range(r-d):
        yield FILLER


def parameters(r):
    """Dimensions and orbit bounds for primitive polynomials of degrees 3..r."""
    if type(r) is not int or r < 3:
        raise ValueError("maximum degree must be at least three")
    length = 27433 + LENGTH*(r-2)
    mass = 4 + 9*(r-2)
    i = (SPACING+1)*(length-1)
    n = i + length-1 + mass + 10
    turn = PRICE*length + mass
    period = turn*lcm(*((1 << d)-1 for d in range(3, r+1)))
    cover = ((1 << r)-1)*turn
    return Parameters((r-2)*n, i+13, i+2, turn, period, cover, period//cover)
