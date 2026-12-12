"""Large alphabets of erodible terminal intervals with F-fixed centers."""

from itertools import combinations

from cut_time_native import paired, terminal
from cut_time_peaks import extend, gamma, power
from cut_time_transmission import Arc, encode
from snaperz import sweep


def binary(n, slots):
    """The allowed positive indices are 4k-1, k=1,...,floor((n-4)/4)."""
    if type(n) is not int or n < 2:
        raise ValueError("width at least two required")
    q = [0] * n
    for i in slots:
        if type(i) is not int or not 1 <= i <= (n - 4) // 4 or q[4 * i - 1]:
            raise ValueError("distinct in-range slot indices required")
        q[4 * i - 1] = 2
    return tuple(q)


def center(q):
    """Given one of these schedules, return the physical F-fixed state."""
    return power(gamma(q), -sum(q) // 2)


def long_schedules(n):
    """Enumerate the recurrence with letters 0, 2 and 4 for small checks."""
    if type(n) is not int or n < 22:
        raise ValueError("width at least 22 required")

    def visit(q, w, phase):
        if n - len(q) < 14:
            yield q + (0,) * (n - len(q))
            return
        y = w + (1,) * 4
        yield from visit(q + (0,) * 4, y, (phase + 1) % 3)
        z = paired(y)
        yield from visit(q + (0, 0, 0, 2), z, (phase + 2) % 3)
        if phase == 1:
            v = paired(z)
            d = 2 if terminal(paired(v)) else 4
            yield from visit(q + (0, 0, 0, 4) + (0,) * d,
                             v + (1,) * d, (phase + d) % 3)

    yield from visit((0,) * 16, (1,) * 16, 1)


def lower_count(n):
    """Integer lower bound, including the cost of 16+6 fixed cells."""
    if type(n) is not int or n < 22:
        raise ValueError("width at least 22 required")
    a = [1] * 8
    b = [1] * 8
    for k in range(8, n - 21):
        a.append(a[k - 4] + b[k - 4])
        b.append(2 * a[k - 4] + min(a[k - 6], a[k - 8]))
    return b[n - 22]


def short_arc(n, bits):
    """A native reflected interval with radius n/2+O(1) at any even n>=100."""
    bits = tuple(bits)
    if type(n) is not int or n < 100 or n % 2 or len(bits) != (n - 100) // 42:
        raise ValueError("even n>=100 and floor((n-100)/42) bits required")
    m = n - 42 * len(bits)
    r = (16 - m) % 21
    y = extend((), binary(m, range(5, 5 + r)))
    return encode(Arc(y, y, 2 * (m + r - 1)), bits)


def exterior_schedules(d):
    """For the exterior agreement theorem at width 128d."""
    if type(d) is not int or d < 1:
        raise ValueError("positive scale required")
    for choice in combinations(range(21 * d + 1, 29 * d + 1), 4 * d):
        yield binary(128 * d, choice)


def tag(q):
    """Exactly 2d bits determining the rightmost 4d cells over the gap."""
    d = len(q) // 128
    if not d or len(q) != 128 * d or sum(q) != 8 * d or any(q[116 * d:]):
        raise ValueError("expected an exterior agreement schedule")
    w = extend((), q[:116 * d])
    out = []
    for t in range(1, 4 * d + 1):
        w = sweep(w)
        b = int(terminal(w))
        if not t % 2:
            out.append(b)
        if b:
            w = w[:-1]
    return tuple(out)
