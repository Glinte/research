"""First decrease of the last prime, found by scanning a reverse erasure."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from crossing_duality import catalan
from frontier_retention import triangle, untriangle
from mass_kernel_carrier import undo, witness
from prime_slices import prime
from reverse_erasure import dual, reverse_step
from snaperz import sweep


def frame(v):
    """Write v = (a, J^b(0, K(T))) as (a,b,T). Width at least two."""
    v = catalan(v)
    if len(v) < 2:
        raise ValueError("two cells required")
    w = v[1:]
    b = 0
    while w[0]:
        w = inverse_sweep(w)
        w = (w[0] - 1,) + w[1:]
        b += 1
    return v[0], b, untriangle(w[1:])


def unframe(a, b, tail):
    """Undo frame on the three fields with (a,b) + tail Catalan."""
    v = catalan((a, b) + tuple(tail))
    w = (0,) + triangle(v[2:])
    for _ in range(b):
        w = sweep((w[0] + 1,) + w[1:])
    return (a,) + w


def read_runs(u, target):
    """Stop when zeros minus ones reaches target. Count zeros between ones."""
    if type(target) is not int or target < 0:
        raise ValueError("nonnegative target required")
    debt = target
    runs = [0]
    while debt:
        if u and u[-1]:
            runs.append(0)
            debt += 1
        else:
            runs[-1] += 1
            debt -= 1
        u = reverse_step(u)
    return u, runs


def _wrap(u):
    return inverse_sweep(u + (1,))


@dataclass(frozen=True)
class Release:
    left: tuple
    inner: tuple
    ticks: int

    @property
    def state(self):
        return self.left + prime(self.inner)

    @property
    def lower_bound(self):
        """Earliest possible terminal visit, measured from the source."""
        v = self.inner
        return self.ticks + (2 * len(v) - v[0] if v else 0)


def birth(u):
    """Source u || 11. Stop at the first decrease of the last prime."""
    u = catalan(u) if u else ()
    z, runs = read_runs(u, 1)
    runs[-1] -= 1
    code = tuple(reversed(runs[1:]))
    v = triangle(code)
    return Release(_wrap(z), v, len(code) + 2)


def release(u, v):
    """Source u || P(v), v nonempty. Stop at the first decrease."""
    u = catalan(u) if u else ()
    v = tuple(v)
    if v == (1,):
        return Release(_wrap(u), (), 1)
    a, b, tail = frame(v)
    z, runs = read_runs(u, b)
    ticks = sum(runs) + 1
    runs[0] += a
    runs[-1] -= 1
    inner = triangle(tuple(reversed(runs)) + tail)
    return Release(_wrap(z), inner, ticks)


def gap(x):
    """First positive inverse terminal visit from any terminal phase."""
    x = catalan(x)
    if not x[-1]:
        raise ValueError("terminal one required")
    if len(x) == 1 or x[-2] == 0:
        return inverse_sweep(x), 1
    y = birth(x[:-2])
    elapsed = y.ticks
    while y.inner:
        y = release(y.left, y.inner)
        elapsed += y.ticks
    return y.state, elapsed


def packed(n):
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    x = (1,) * n
    p = visits = 0
    while True:
        x, t = gap(x)
        p += t
        visits += 1
        if x == (1,) * n:
            epsilon = visits % 2 if n > 1 else 0
            return dict(period=p, epsilon=epsilon, pulses=(1 + epsilon) * p - n + 1)


def record(v):
    """Required prefix D0 of reverse erasure on u for inner v at birth(u)."""
    if v:
        v = catalan(v)
    return tuple(bit for a in untriangle(v)[::-1] for bit in (1,) + (0,) * a) + (0,)


def source(v, paired=False):
    """An erodible source ending in 11 giving inner v, or None if impossible."""
    bits = record(v)
    if paired:
        bits += (0,)
        if bits[::2] != bits[1::2]:
            return None
        bits = bits[::2]
    suffix = witness(bits[::-1], paired)
    if suffix is None:
        return None
    if paired:
        bits = tuple(b for a in bits for b in (a, a))
    u = dual(undo(suffix, bits[::-1]))
    return u + (1, 1)


def full_source(m, index, paired=False):
    """Distinct inner words of width m, or 2m with pairs, at minimum source width.

    The index is a subset of 1 through floor((m-1)/2), little-endian.
    """
    if type(m) is not int or m < 1:
        raise ValueError("positive number of units required")
    size = (m-1)//2
    if type(index) is not int or not 0 <= index < 1 << size:
        raise ValueError("subset index out of range")
    step = 2 if paired else 1
    u = ()
    prev = 0
    for i in range(1, size+1):
        if not (index >> (i-1)) & 1:
            continue
        y = u
        for _ in range(step):
            y = sweep(y)
        amount = 2*(i-prev) - (y[-1] if y else 0)
        u += (1,) * (step*amount)
        for _ in range(step):
            u = sweep(u)
            assert not u[-1]
        prev = i
    return u + (1,) * (step*m - len(u) + 2)
