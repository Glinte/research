"""Tail triangle coordinates, exact rotations, and a shell period bound."""

from dataclasses import dataclass
from math import comb

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import injection_power
from frontier_retention import triangle, untriangle
from snaperz import sweep


def _word(state):
    x = tuple(state)
    if any(type(a) is not int or a < 0 for a in x):
        raise ValueError("nonnegative integer occupancies required")
    return x


def encode(tail):
    """The input is z on the ordinary section (1,z), with z[0] positive."""
    z = _word(tail)
    if len(z) < 2 or not z[0]:
        raise ValueError("tail of width at least two with positive head required")
    return (z[0]-1,) + untriangle(sweep(z[1:]))


def decode(code):
    w = _word(code)
    if len(w) < 2:
        raise ValueError("at least two code entries required")
    return (w[0]+1,) + inverse_sweep(triangle(w[1:]))


def carry(a, b):
    """R(a,b), using the general formula even on easy branches."""
    return untriangle(sweep(injection_power((0,) + triangle(b), a)))


def step(code):
    w = _word(code)
    if len(w) < 2:
        raise ValueError("at least two code entries required")
    return (w[1],) + carry(w[0], w[2:])


def _length(word):
    for k in range(1, len(word)+1):
        if len(word) % k == 0 and word[:k]*(len(word)//k) == word:
            return k
    raise AssertionError("no rotation period")


@dataclass(frozen=True)
class Rotation:
    family: str
    labels: tuple
    stride: int = 1

    @property
    def returns(self):
        return self.stride * _length(self.labels)

    @property
    def period(self):
        k = _length(self.labels)
        return sum(self.labels[:k]) + 2*k*self.stride


def classify(code):
    """Return a certified rotation or None outside the supported families."""
    w = _word(code)
    if len(w) < 2:
        raise ValueError("at least two code entries required")
    if len(w) == 2:
        return Rotation("swap", w)
    if all(w):
        return Rotation("positive", w)
    if w.count(0) > 1:
        return None

    i = w.index(0)
    d = len(w)-1
    if i == d:
        return Rotation("terminal", w[:-1])
    if i < 2:
        # At i=1 use the phase one return later, with its zero at 0.
        b = w[1:] if i == 0 else w[2:] + w[:1]
        labels = tuple(a-2*int(0 < j < d-1) for j, a in enumerate(b))
        return Rotation("front", labels, 2) if min(labels) >= 1 else None
    b = w[:i] + w[i+1:]
    labels = b[:i] + (b[i]+2,) + b[i+1:]
    return Rotation("interior", labels) if min(labels) >= 3 else None


@dataclass(frozen=True)
class Count:
    period: int
    terminal_ones: int
    section_returns: int
    family: str


def _visits(w):
    z = decode(w)
    r = len(z)
    total = int(z[-1] == 1)
    y = (0,) + sweep(z[1:])
    for _ in range(min(r, z[0])):
        total += int(y[-1] == 1)
        y = sweep((y[0]+1,) + y[1:])
    # k >= r implies the terminal of J^k(0,v) equals k-r+1.
    return total + int(z[0] > r)


def count(state):
    """Exact lap count, or None outside these rotation families."""
    x = _word(state)
    if not x:
        raise ValueError("nonempty word required")
    while len(x) > 1:
        if not x[0]:
            x = x[1:]
            continue
        if len(x) == 2:
            return Count(sum(x), int(sum(x) >= 2), 1, "two sites")
        z = injection_power(x[1:], x[0]-1)
        if not z[0]:
            x = z[1:]
            continue
        w = encode(z)
        rotation = classify(w)
        if rotation is None:
            return None
        visits = 0
        for _ in range(rotation.returns):
            visits += _visits(w)
            w = step(w)
        return Count(rotation.period, visits, rotation.returns, rotation.family)
    return Count(1, int(x[0] == 1), 0, "fixed")


def period_bound(n, mass):
    """All ordinary states, including leading zeros and zero mass."""
    if type(n) is not int or n < 1 or type(mass) is not int or mass < 0:
        raise ValueError("positive width and nonnegative integer mass required")
    if mass < 2 or n == 1:
        return 1
    if n < 4:
        return mass + 2*n
    bad = 3*(n-1)*(n-2)*comb(mass+n-6, n-4)
    return max(mass + 2*n, mass * bad)
