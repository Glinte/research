"""Audit the two-collision decoder on closed inverse orbits."""

import collections
import unittest

from local_history import inverse
from snaperz import states


def orbit(x):
    first = x
    while True:
        yield x
        x = inverse(x)
        if x == first:
            return


def edge(rows, j):
    if not 0 < j < len(rows[0]):
        return (0,)*len(rows)
    return tuple(int(bool(x[j-1] and x[j])) for x in rows)


def starts(b, c):
    """Output (h, gap, candidate) in the clock of the original orbit."""
    n = len(c)
    for h in range(n):
        if not c[h] or c[h-1]:
            continue
        r = 1
        while not c[h-r-1]:
            r += 1
        tail = 0
        while tail < r and not b[h-tail-1]:
            tail += 1
        yield h, r, 0 if tail == r else tail


def marks(a, b, c):
    """One extra bit only on long eligible gaps."""
    out = [0]*len(c)
    for h, _, length in starts(b, c):
        if length >= 6:
            out[h] = a[h-2]
    return out


def decode(b, c, extra, initial):
    """Read from the two edges and the extra bit. No run lengths supplied."""
    if not any(c):
        return [initial]*len(c)
    out = list(c)
    for h, _, length in starts(b, c):
        if length not in (2, 4) and not extra[h]:
            for i in range(h-length, h):
                out[i] = 1
    return out


def check(rows, result=None):
    n = len(rows[0])
    a = b = edge(rows, 0)
    for j in range(1, n):
        c = edge(rows, j)
        extra = marks(a, b, c)
        s = [int(bool(x[j])) for x in rows]
        if decode(b, c, extra, s[0]) != s:
            raise AssertionError((rows[0], j))
        for h, r, d in starts(b, c):
            length = 0
            while length < r and s[h-length-1]:
                length += 1
            if (r > 1 and not b[h-r]) or length not in (0, d):
                raise AssertionError((rows[0], j, h, r, d, length))
            if length in (2, 4) or (r > 1 and not length and d in (0, 1, 3, 5)):
                raise AssertionError((rows[0], j, h, r, d, length))
            if d >= 6 and a[h-2] != (not length):
                raise AssertionError((rows[0], j, h, r, d, length))
            if result is not None:
                result['starts'] += 1
                result['eligible'] += int(d >= 6)
                result['marked'] += extra[h]
                if d >= 6:
                    # An equivalent decision by the preceding site's zero parity.
                    t = h-d-1
                    z = 0
                    while not rows[t+1+z][j-1]:
                        z += 1
                    if z != d-extra[h]:
                        raise AssertionError((rows[0], j, h, r, d, length, z))
        a, b = b, c


class GainTests(unittest.TestCase):
    def test_all_orbits(self):
        for n in range(2, 10):
            seen = set()
            for row in states(n):
                if row not in seen:
                    rows = list(orbit(row))
                    check(rows)
                    seen.update(rows)

    def test_threshold(self):
        rows = list(orbit((29,)+(0,)*28))
        a, b, c, d = [edge(rows, j) for j in (22, 23, 24, 25)]
        for h, value in [(1839, 0), (2761, 1)]:
            self.assertIn((h, 7, 6), starts(b, c))
            self.assertEqual(b[h-8:h+2], (1, 1, 0, 0, 0, 0, 0, 0, 1, 1))
            self.assertEqual(c[h-8:h+1], (1, 0, 0, 0, 0, 0, 0, 0, 1))
            self.assertFalse(any(d[h-8:h+1]))
            self.assertEqual(a[h-2], value)
            self.assertEqual(sum(bool(x[24]) for x in rows[h-7:h]), 6*(1-value))

    def test_packed(self):
        for n in range(2, 30):
            result = collections.Counter()
            check(list(orbit((n,)+(0,)*(n-1))), result)
            if n in (21, 25, 29):
                print(n, dict(result))


if __name__ == '__main__':
    unittest.main()
