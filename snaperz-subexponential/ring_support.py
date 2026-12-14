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


def lifetime(width, count):
    """Most frames with count initial marks still alive in a Catalan row."""
    if type(width) is not int or type(count) is not int or not 1 <= count <= width:
        raise ValueError("need a positive count at most the width")
    if count == 1:
        return 2*width - 1
    if (width, count) == (4, 2):
        return 4
    return max(width - count + 1, 2*width - 3*count + 1)


@dataclass(frozen=True)
class Fibre:
    """Add extras at the listed sites in any distribution to get the witnesses."""

    size: int
    base: tuple[int, ...]
    sites: tuple[int, ...]
    extras: int


def largest_fibre(mass, frames):
    """Largest number of mass-M rows with the same first h support masks.

    The base is padded to the ordinary width M. For rings of width N >= M
    append N-M more zeros. The count is exact in either setting.
    """
    from support_wave import background

    if type(mass) is not int or type(frames) is not int or min(mass, frames) < 1:
        raise ValueError("need positive mass and frame count")
    best, choice = 1, None
    for k in range(2, mass+1):
        m = min(frames+k-1, (frames+3*k)//2)
        if (frames, k) == (4, 2):
            m = 4
        if m >= mass:
            break
        size = distributions(mass-m, k)
        if size > best:
            best, choice = size, (m, k)
    if choice is None:
        return Fibre(1, (mass,) + (0,) * (mass-1), (), 0)

    m, k = choice
    if m == frames+k-1:
        base = (1,) * m
        sites = tuple(range(k))
    elif (m, k) == (4, 2):
        base, sites = (1, 2, 0, 1), (0, 1)
    else:
        base = tuple(background(m+1, 0, j) for j in range(m))
        sites = (0,) + tuple(1 + 3*i//2 for i in range(k-1))
    return Fibre(best, base + (0,) * (mass-m), sites, mass-m)


def paired_count(rule, mass):
    """Count even-sector ring inputs for a finite or periodic summary."""
    if type(mass) is not int or mass < 0:
        raise ValueError("nonnegative mass required")
    x = rule.source
    n = len(x)
    if n % 2:
        raise ValueError("need even ring width")
    # Either orientation fixes all parities. The all-occupied and
    # all-empty masks allow both orientations with identical parities.
    patterns = set()
    for parity in (0, 1):
        need = [0] * n
        for i in range(parity, n, 2):
            j = (i+1) % n
            if x[i] and not x[j]:
                break
            need[i] = need[j] = int(x[i] > 0)
        else:
            patterns.add(tuple(need))

    total = 0
    slots = sum(j >= 0 for j in rule.destination)
    for need in patterns:
        extra = mass - sum(x)
        for i, value in enumerate(x):
            if value % 2 != need[i]:
                if rule.destination[i] < 0:
                    break
                extra -= 1
        else:
            if extra % 2 == 0:
                total += distributions(extra//2, slots)
    return total


def paired_bounds(mass, frames):
    """Lower and upper bounds on the largest ordinary even-sector fibre."""
    if (type(mass) is not int or type(frames) is not int or
            min(mass, frames) < 1 or mass % 2):
        raise ValueError("need positive even mass and positive frame count")
    remaining = max(0, mass-frames)
    lower = max(comb(remaining-u, u) for u in range(remaining//2+1))
    order = max(0, (2*mass-frames-1)//4)
    upper = max(lower, comb(order, order//2))
    return lower, upper


def paired_corridor(bits):
    """Return a paired Catalan row, site and number of identical support frames.

    In inverse time the selected site reads bit i as height 2+2*bits[i]
    at tick 12*i. Every bit word of the given length gives the same masks.
    """
    bits = tuple(bits)
    if not bits or any(bit not in (0, 1) for bit in bits):
        raise ValueError("need a nonempty binary message")
    d = len(bits)
    x = [2, 0]
    for i in range(13*d):
        j = 7*d-i
        b = bits[j] if 0 <= j < d else 0
        x.extend((2+2*b, 5-2*b, 3, 0))
    x.extend([0]*(sum(x)-len(x)))
    return tuple(x), 2+28*d, 12*d
