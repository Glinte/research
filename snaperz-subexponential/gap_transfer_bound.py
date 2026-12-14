"""Exact rational certificate for the cyclic increment transfer."""

from fractions import Fraction
from itertools import product


def matrix(t):
    """Sum over a block and the bridge (b,k,h_next), see gap-transfer.md."""
    z = t*t
    lengths = z/(1-z)-z**2-z**4
    x = z/(1-z-z*z)
    paths = [[x-z**2-3*z**4, x*z-z**2-2*z**4],
             [x*z-z**2-2*z**4, x*(1-z)-z**4]]

    def marks(r, u, v, c, d):
        if r:
            return int(c == u and d == v)
        return (paths[c][d]*(c*v == d*u == 0)
                + lengths*(u == v == c == d == 1))

    def bridge(r, f, b, h):
        # The last bucket in either coordinate represents all values >=4.
        total = t**(b+h)
        if b == 4:
            total /= 1-t
        if h == 4:
            total /= 1-t
        equal = total*(1-t)/(1+t) if b == h == 4 else total*(b == h)

        long_gap = total*(r not in (2, 4))*(f <= 1)
        if f == 0:
            if r == 0:
                unit_gap = total
            elif r+h in (2, 4):
                unit_gap = 0
            elif h == b:
                unit_gap = (total+equal)/2
            else:
                unit_gap = total*(h < b)
        elif f == min(5, r+b+1):
            if r:
                unit_gap = equal
            elif b == h:
                unit_gap = (total+equal)/2
            else:
                unit_gap = total*(b < h)
        else:
            unit_gap = 0
        return (lengths-z)*long_gap + z*unit_gap

    states = list(product(range(6), range(2), range(2)))
    return [[sum(marks(r, b == 1, v, c, d)*bridge(r, f, b, h)
                 for b in range(1, 5) for h in range(1, 5) if w == (h == 1))
             for f, w, d in states] for r, v, c in states]


def verify():
    t = Fraction(6226, 10000)
    vector = (5143340, 1606720, 5143340, 366509,
              2122631, 609209, 606181, 139336,
              2136209, 867711, 380933, 67955,
              2478645, 622875, 731493, 147618,
              2930613, 896769, 629096, 85565,
              3754459, 1396021, 822407, 202711)
    rows = matrix(t)
    return (t**2+t**4 < 1 and 1/t**2 < Fraction(258, 100)
            and len(rows) == len(vector)
            and all(len(row) == len(vector) and min(row) >= 0
                    and sum(a*b for a, b in zip(row, vector)) < x
                    for row, x in zip(rows, vector)))


if __name__ == '__main__':
    if not verify():
        raise ValueError("invalid transfer bound")
    print("verified construction base below 2.58")
