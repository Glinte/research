"""Exact fibres of finite and periodic support words under the inverse ring map.

Use Support.frame(bits), concatenate summaries with +, or repeat them
using .repeat(k). See ring-support.md for the horizon and counting proofs.
"""

from dataclasses import dataclass
from math import comb, gcd

from ring_dynamics import occupancy


class Impossible(ValueError):
    """No ring realizes the prescribed support word, at any mass."""


def distributions(mass, slots):
    if mass < 0:
        return 0
    if slots == 0:
        return int(mass == 0)
    return comb(mass + slots - 1, slots - 1)


@dataclass(frozen=True)
class Support:
    """Map source plus independent extras to target plus transported extras.

    An extra at i is allowed precisely when destination[i] is nonnegative.
    Each frame observes the *input* and then advances one ring tick.
    """

    source: tuple[int, ...]
    target: tuple[int, ...]
    destination: tuple[int, ...]

    @classmethod
    def frame(cls, bits):
        s = tuple(bits)
        if not s or any(v not in (0, 1) for v in s):
            raise ValueError("need a nonempty binary support")
        s = tuple(map(int, s))
        n = len(s)
        dest = [-1] * n
        y = [0] * n
        for i, bit in enumerate(s):
            if bit:
                j = (i+1) % n
                dest[i] = i if s[j] else j
                y[i] = s[j] + 1 - s[i-1]
        return cls(s, tuple(y), tuple(dest))

    @classmethod
    def word(cls, history):
        result = None
        for frame in history:
            step = cls.frame(frame)
            result = step if result is None else result + step
        if result is None:
            raise ValueError("need at least one observation")
        return result

    def __add__(self, other):
        """Compose two summaries in chronological order."""
        n = len(self.source)
        if len(other.source) != n:
            raise ValueError("width mismatch")
        start = list(self.source)
        end = list(other.target)
        dest = [-1] * n
        previous = [-1] * n
        for i, j in enumerate(self.destination):
            if j >= 0:
                previous[j] = i
        for j, (b, c) in enumerate(zip(self.target, other.source)):
            i, k = previous[j], other.destination[j]
            if (i < 0 and b < c) or (k < 0 and b > c):
                raise Impossible(f"incompatible seam at site {j}")
            if c > b:
                start[i] += c - b
            if b > c:
                end[k] += b - c
            if i >= 0 and k >= 0:
                dest[i] = k
        return Support(tuple(start), tuple(end), tuple(dest))

    def repeat(self, copies):
        if type(copies) is not int or copies < 1:
            raise ValueError("positive number of copies required")
        result = self
        for bit in bin(copies)[3:]:
            result += result
            if bit == "1":
                result += self
        return result

    def advance(self, x):
        """Check the input and return the final state after all observed ticks."""
        x = occupancy(x)
        if len(x) != len(self.source):
            raise ValueError("width mismatch")
        y = list(self.target)
        for i, j in enumerate(self.destination):
            extra = x[i] - self.source[i]
            if extra < 0 or (extra and j < 0):
                raise ValueError(f"incompatible input at site {i}")
            if extra:
                y[j] += extra
        return tuple(y)

    def count(self, mass):
        """Count allowed initial states at the prescribed mass."""
        if type(mass) is not int or mass < 0:
            raise ValueError("nonnegative mass required")
        return distributions(mass - sum(self.source),
                             sum(j >= 0 for j in self.destination))

    def periodic(self):
        """Restrict the map to inputs matching the word repeated forever."""
        n = len(self.source)
        base = list(self.source)
        delta = [y-x for x, y in zip(self.source, self.target)]
        dest = [-1] * n
        seen = [False] * n
        # Paths include isolated sites. Their offsets are forced.
        for first in set(range(n)).difference(self.destination):
            j = first
            offset = 0
            while j >= 0:
                seen[j] = True
                offset += delta[j]
                if offset < 0 or (self.destination[j] < 0 and offset):
                    raise Impossible(f"inconsistent path at site {j}")
                base[j] += offset
                j = self.destination[j]
        # A cycle has a unique stationary offset with minimum zero.
        for first in range(n):
            if seen[first]:
                continue
            j, offset, low = first, 0, 0
            while not seen[j]:
                seen[j] = True
                dest[j] = self.destination[j]
                offset += delta[j]
                low = min(low, offset)
                base[j] += offset
                j = dest[j]
            if offset:
                raise Impossible(f"cycle with nonzero drift through site {first}")
            while True:
                base[j] -= low
                j = dest[j]
                if j == first:
                    break
        return Support(tuple(base), tuple(base), tuple(dest))

    def closed_count(self, mass, copies=1):
        """Count states realizing the pattern and returning after copies periods."""
        if type(mass) is not int or mass < 0:
            raise ValueError("nonnegative mass required")
        if type(copies) is not int or copies < 1:
            raise ValueError("positive number of copies required")
        try:
            loop = self.periodic()
        except Impossible:
            return 0
        extra = mass - sum(loop.source)
        slots = [j for j in loop.destination if j >= 0]
        if not slots:
            return int(extra == 0)
        # Circular order makes this a rotation on the free sites.
        shift = slots.index(min(slots))
        cycles = gcd(len(slots), copies * shift)
        size = len(slots) // cycles
        if extra % size:
            return 0
        return distributions(extra // size, cycles)
