"""Four residual cells of a kernel return.

The input to each dynamical operation below is in shifted coordinates.
Use encode/decode to convert to ordinary four-cell tuples. The first
coordinate plus one is the duration of a kernel return.
"""

from dataclasses import dataclass
from math import lcm

from binary_mass_retiming import retiming_word_fast
from snaperz import sweep


@dataclass(frozen=True)
class Passage:
    target: tuple
    clock: int
    returns: int


def _power(x, k):
    """Ordinary sweeps, skipping runs of positive transport."""
    while k:
        if x[0] > 1 and all(x[1:-1]):
            s = min(x[0]-1, k)
            x = (x[0]-s,) + x[1:-1] + (x[-1]+s,)
            k -= s
        else:
            x = sweep(x)
            k -= 1
    return x


def _difference(x, y):
    return tuple(a-b for a, b in zip(x, y))


def _translate(x, delta, k):
    return tuple(a+k*b for a, b in zip(x, delta))


class Four:
    """The conjugate product of two reflections for q >= 4, d >= 2."""

    def __init__(self, d, q):
        if type(d) is not int or type(q) is not int or d < 2 or q < 4:
            raise ValueError("expected integers d >= 2 and q >= 4")
        self.d = d
        self.q = q
        self.n = n = d+q
        self.threshold = n+2
        self.modulus = lcm(d+1, n+d+1)
        self.offset = n-1, 0, 0, d+2

    def encode(self, x):
        a, b, c, e = x
        if min(x) < 0 or a < 1 or a+b < 2 or a+b+c < 3 or sum(x) < 4:
            raise ValueError("four cells must satisfy the prefix inequalities")
        return tuple(v+h for v, h in zip(x, self.offset))

    def decode(self, y):
        return _difference(y, self.offset)

    def direct(self, y):
        """One update by the defining operations, independent of the table."""
        x = self.decode(y)
        s = _power(retiming_word_fast(x), self.q)
        tail = retiming_word_fast(_power(s[1:], self.d))
        return self.encode(s[:1] + tail)

    def core(self, y):
        return min(y) < self.n and sum(x < self.threshold for x in y) >= 2

    def step(self, y):
        """One update, using the rotation and single-small-coordinate rules."""
        n, d = self.n, self.d
        a, b, c, e = y
        if min(y) >= n:
            return e, a, b, c
        if self.core(y):
            return self.direct(y)
        if b == 0:
            return e, n-1, a-n, c+1
        if b == 1:
            return e, d, a-d-1, c+2
        if c == 0:
            return e+1, n-2, a-n+1, b
        if c == 1:
            return e, a, 1, b
        if c <= d:
            return e, d+1-c, a+c-d-2, b+c+1
        if c == d+1:
            return e, a, 0, b+d+1
        if e == n-1:
            return c+n, 0, a-1, b
        if e < n:
            return c+e+1, n+d-e-1, a+e-n-d, b
        return e, a, b, c

    def lap_length(self, y):
        """Length to restore the labels of the three large coordinates."""
        n, d = self.n, self.d
        _, b, c, e = y
        if b in (1, d) or c == d:
            return 3
        if c == 0 or d+1 <= min(b, c, e) <= n-2:
            return 6
        return 12

    def first_core(self, x):
        """First positive core return in at most 37 explicit updates."""
        if not self.core(x):
            raise ValueError("expected a shifted core point")
        y = self.direct(x)
        clock = x[0]+1
        if self.core(y):
            return Passage(y, clock, 1)
        m = self.lap_length(y)
        rows = [y]
        elapsed = [0]
        for j in range(1, 2*m+1):
            elapsed.append(elapsed[-1]+y[0]+1)
            y = self.step(y)
            rows.append(y)
            if self.core(y):
                return Passage(y, clock+elapsed[-1], 1+j)

        # The second lap determines the translation at every intermediate
        # row. The same guard on each decreasing coordinate limits skipping.
        delta = _difference(rows[m], rows[0])
        if not any(delta) or _difference(rows[-1], rows[m]) != delta:
            raise AssertionError("exterior motion has not become a translation")
        if elapsed[-1] != 2*elapsed[m]:
            raise AssertionError("translated lap changed its clock")
        laps = 1+min((a-self.threshold)//(a-b)
                     for j in range(1, m+1)
                     for a, b in zip(rows[j], rows[m+j]) if b < a)
        y = _translate(rows[0], delta, laps)
        clock += laps*elapsed[m]
        for j in range(1, m+1):
            clock += y[0]+1
            y = self.step(y)
            if self.core(y):
                return Passage(y, clock, 1+laps*m+j)
        raise AssertionError("expected a core visit after the complete laps")
