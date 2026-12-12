"""Half-sized labels and weighted zero returns for the even wall recursion."""

from functools import cache
from typing import NamedTuple

from wall_stacks import Count


class Label(NamedTuple):
    mate: tuple
    cost: int
    span: int

    def length(self, m):
        """Half of the positive duration at mass 2m (departure excluded)."""
        return m - self.cost + self.span


class Even:
    """Digits are half the numbers of zeros. All query masses and edge times are halved."""

    def __init__(self):
        self.label = cache(self._label)
        self.inside = cache(self._inside)

    def _label(self, name):
        if not name:
            return Label((), 1, 0)
        x, v = name[:-1], name[-1]
        y, c, span = self.label(x)
        if v < span:
            return Label(y+(span-1-v,), c, 0)
        m = c + v - span
        z, d = self.outside(m, y)
        row = self.label(z)
        return Label(row.mate+(row.length(m),), m+1, d)

    def short(self, m, name):
        x, v = name[:-1], name[-1]
        row = self.label(x)
        return row.mate+(row.length(m)-v,), 1

    def outside(self, m, name):
        """The reflected zero interval at mass 2m."""
        if not name:
            return (), 1
        if name[-1]:
            return self.short(m, name)
        x, d = self.inside(m, name[:-1])
        return x+(0,), d+1

    def _inside(self, m, name):
        """Induce outside on names with positive length at m."""
        if not name:
            return (), 1
        if name[-1]:
            return self.short(m, name)
        x = name[:-1]
        elapsed = 0
        while True:
            y, d = self.inside(m, x)
            if x == y:
                return name, 1 + 2*elapsed + d
            elapsed += d
            z, c, span = self.label(y)
            if c < m:
                return y+(0,), 1 + elapsed
            if y == z:
                return name, 1 + 2*elapsed + span
            elapsed += span
            x = z

    def count(self, n):
        """Packed ordinary period and terminal visits on the even diagonal."""
        if type(n) is not int or n < 2 or n % 2:
            raise ValueError("positive even width required")
        if n == 2:
            return Count(2, 1, 1)
        m = n//2
        x = (0,)*(n-3)
        visits = half = 0
        positive = True
        while True:
            y, _, span = self.label(x)
            z, d = self.inside(m, x)
            visits += span
            half += span+d
            v = y if positive else z
            if x == v:
                return Count(2*half, visits, visits)
            x = v
            positive = not positive
