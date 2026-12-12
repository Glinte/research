"""One stack per old entry in the positive terminal runs at a wider wall."""

from dataclasses import dataclass
from functools import cache


@dataclass(frozen=True)
class Count:
    period: int
    visits: int
    runs: int

    def pulses(self, n):
        """Use only on the diagonal."""
        return (1 + (n > 1 and self.visits % 2))*self.period - n + 1


class Stacks:
    """An address is the zero counts between successive ones of a marker code."""

    def __init__(self):
        # Private caches keep independent counts independent.
        self.birth = cache(self._birth)
        self.turn = cache(self._turn)
        self.outside = cache(self._outside)

    def _birth(self, name):
        """Least mass at this address, and trailing zero count at that mass."""
        if not name:
            return 2, 0
        i, u = name[:-1], name[-1]
        b, g = self.birth(i)
        if u < g:
            return b+1, 0
        mass = b + u - g
        _, d = self.outside(mass, self.turn(i))
        return mass+1, d-1

    def zeros(self, mass, name):
        """Trailing zeros, also the length of the positive run minus one."""
        b, g = self.birth(name)
        return mass-b+g

    def _turn(self, name):
        """Reflection of a positive run, independent of the ambient mass."""
        if not name:
            return ()
        i, u = name[:-1], name[-1]
        b, g = self.birth(i)
        j = self.turn(i)
        if u < g:
            return j + (g-1-u,)
        mass = b + u - g
        z, _ = self.outside(mass, j)
        k = self.turn(z)
        return k + (self.zeros(mass, k),)

    def _outside(self, mass, name):
        """Reflected negative run, including both steps crossing the wall."""
        if not name:
            return (), 2
        i, u = name[:-1], name[-1]
        if u:
            return self.turn(i) + (self.zeros(mass, i)-u,), 2

        # On the base of a stack follow the narrower wall until an old entry.
        start = i
        elapsed = 0
        while True:
            j, d = self.outside(mass, i)
            if j == i:
                return start + (0,), 2+2*elapsed+d
            elapsed += d
            b, g = self.birth(j)
            if b < mass:
                return j + (0,), 2+elapsed
            i = self.turn(j)
            if i == j:
                return start + (0,), 2+2*elapsed+g
            elapsed += g

    def count(self, mass, width=None):
        """Period, positive terminal visits and runs of the packed root."""
        if width is None:
            width = mass
        if not (type(mass) is int and type(width) is int and 1 <= width <= mass):
            raise ValueError("need integer mass >= width >= 1")
        if width == 1:
            return Count(1, 1, 0)
        i = (0,)*(width-2)
        positive = duration = runs = 0
        take_outside = False
        while True:
            j, d = self.outside(mass, i)
            t = self.zeros(mass, i)
            positive += t+1
            duration += t+d
            runs += 1
            k = j if take_outside else self.turn(i)
            if k == i:
                return Count(duration, positive, runs)
            i = k
            take_outside = not take_outside
