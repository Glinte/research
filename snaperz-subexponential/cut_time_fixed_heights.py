"""Native reflection centres as paths of pairs in a light cone."""

from collections import Counter
from functools import cached_property

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from cut_time_native_fixed import NativeFixed
from cut_time_pair_path import Boundary
from frontier_retention import triangle, untriangle
from snaperz import sweep


def _branches(m, r, defect):
    """Source last site, source type, and whether to append a double pile."""
    if defect:
        for p in range(r, -1, -2):
            yield p, False, False
    else:
        yield r, True, False
        for p in range(r-3, -1, -2):
            yield p, False, True
            if r < m-1:
                yield p, False, False


class HeightTable:
    """All cut reflection counts through a supplied even width."""

    def __init__(self, width):
        if type(width) is not int or width < 2 or width % 2:
            raise ValueError("need a positive even width")
        self.width = width
        self.native = {2: Counter({0: 1, 1: 1})}
        self.defect = {2: Counter({0: 1})}
        for m in range(4, width+1, 2):
            a, b = self.native[m-2], self.defect[m-2]
            new = self.native[m] = Counter()
            marked = self.defect[m] = Counter()
            prefix = Counter()
            for r in range(m):
                prefix[r] = prefix[r-2] + a[r]
                if r <= m-2:
                    marked[r] = prefix[r]
                new[r] = b[r] + (2-(r == m-1))*prefix[r-3]

    @cached_property
    def fixed(self):
        return NativeFixed(self.width//2)

    def completions(self, delta, extra_pairs, e):
        """One D-fixed suffix with the given excess, counted over all shapes."""
        if not extra_pairs:
            return int(not e)
        if e > extra_pairs or delta-1+2*e < 0:
            return 0
        return self.fixed.tab[1, extra_pairs-e, delta-1+2*e]

    def _check(self, n, m):
        if (type(n) is not int or type(m) is not int
                or not 2 <= m <= n <= self.width or m % 2 or n % 2):
            raise ValueError("need positive even dimensions within the table")

    def histogram(self, n, m):
        """Count C_m-fixed width-n native rows by sector, site and excess."""
        self._check(n, m)
        counts = Counter()
        j = (n-m)//2
        for flag, table in enumerate((self.native, self.defect)):
            for r, lower in table[m].items():
                d = m-1-r
                s = (d^flag)&1
                for e in range(flag, j+1, 2):
                    c = lower * self.completions(d, j, e)
                    if c:
                        counts[s, r, e] = c
        return counts

    def last(self, n):
        """Count K_n-fixed native rows by zero-based last site."""
        self._check(n, n)
        return +self.native[n]

    def unrank(self, m, r, number, defect=False):
        """Recover one reflection centre of prescribed last position."""
        self._check(m, m)
        if (type(number) is not int or type(r) is not int or
                not 0 <= number < (self.defect if defect else self.native)[m][r]):
            raise ValueError("index outside fixed set")
        path = []
        while m > 2:
            for p, d, double in _branches(m, r, defect):
                size = (self.defect if d else self.native)[m-2][p]
                if number < size:
                    path.append((r, double))
                    m, r, defect = m-2, p, d
                    break
                number -= size
            else:
                raise AssertionError("unreachable branch")
        x = (1, 1) if r else (2, 0)
        for r, double in reversed(path):
            v = list(x) + [0, 0]
            if double:
                v[r-1] += 2
            else:
                v[r] += 1
                v[r+1] += 1
            x = inverse_sweep(v)
        return x

    def crossings(self, n, m):
        """Count J-fixed vertices by lower last site and excess."""
        self._check(n, m)
        if m == n:
            raise ValueError("need a proper even cut")
        counts = Counter()
        k = n-m
        for r, lower in self.defect[m].items():
            for e in range(0, k//2, 2):
                if lower:
                    counts[r, e] = lower * self.fixed.tab[1, k//2-e-1, m-r+2*e]
        return counts

    def crossing_at(self, n, m, r, e, number):
        """Recover a fixed vertex of the crossing involution at rank m."""
        if type(number) is not int or not 0 <= number < self.crossings(n, m)[r, e]:
            raise ValueError("index outside fixed set")
        q, d = (n-m)//2-e-1, m-r+2*e
        i, j = divmod(number, self.fixed.tab[1, q, d])
        v = list(sweep(self.unrank(m, r, i, defect=True)))
        v[r] += 1
        v[r+1] -= 1
        tail = untriangle(self.fixed._forest(1, q, d, j))
        z = retiming_word(triangle((e+2,) + tail))
        return Boundary(tuple(v), e, z)
