"""First simultaneous adjacent balanced cuts from all ones, at all widths."""

from dataclasses import dataclass
from functools import lru_cache

from snaperz import sweep

# Each entry indexes a positive added width, with the last also covering larger ones.
TIMES = {
    1: (2,),
    2: (5, 6),
    3: (6,),
    4: (13, 14, 13, 14),
    6: (5, 16),
    7: (16,),
    8: (31, 32, 31, 34, 31, 32, 31, 32),
    14: (5, 436),
    15: (436,),
    16: (467, 468, 467, 470, 467, 468, 467, 468, 468, 468, 467, 474, 470, 468, 467, 468),
    32: (451, 452, 451, 454, 451, 452, 451, 452, 452, 452, 451, 458, 454, 452, 451, 452),
    48: (451, 1836, 451, 1666, 451, 1836, 451, 1836, 1836, 1376, 451, 3784,
         1666, 1836, 451, 1836),
}
EXCEPTION = tuple(map(int, "130011170011000015000202110031001500005100001111113302110000"))


def clock(m, k):
    """First t>0 when cuts m-1 and m are balanced on A^t of m+k ones."""
    if type(m) is not int or type(k) is not int or min(m, k) < 1:
        raise ValueError("two positive widths required")
    if (m, k) == (48, 12):
        return 1165998
    if m == 16:
        index = 16
    elif m % 16:
        r = m % 16
        index = (0, 1, 2, 3, 4, 1, 6, 7, 8, 1, 2, 3, 4, 1, 14, 15)[r]
    else:
        index = 48 if m % 32 else 32
    row = TIMES[index]
    return row[min(k, len(row))-1]


def reduce_left(sites):
    return sites if sites < 64 else 64 + sites % 32


@lru_cache(maxsize=256)
def _literal(n, t):
    x = (1,)*n
    visits = 0
    for _ in range(t):
        x = sweep(x)
        visits += x[-1]
    return x, visits


def cell(n, t, j):
    """An arbitrary zero-based cell of A^t O_n for 0<=t<=4863."""
    if (type(n) is not int or type(j) is not int or type(t) is not int
            or not 0 <= j < n or not 0 <= t <= 4863):
        raise ValueError("invalid width, site or time")
    a = reduce_left(j)
    x, _ = _literal(a + min(64, n-j), t)
    return x[a]


@dataclass(frozen=True)
class Section:
    width: int
    time: int
    terminal: int

    def entry(self, j):
        if type(j) is not int or not 0 <= j < self.width:
            raise IndexError(j)
        if self.time == 1165998:
            return EXCEPTION[j]
        return cell(self.width, self.time, j)


def first(m, k):
    """Clock, positive-time terminal visit count and endpoint access."""
    t = clock(m, k)
    n = m+k
    if t == 1165998:
        return Section(n, t, 38)
    _, visits = _literal(reduce_left(n-1)+1, t)
    return Section(n, t, visits)
