"""Finite families of sweep tests and reflection witnesses for ramp-invariants.md."""

from snaperz import sweep


def sufficient_units(dimension, section=16):
    """Sufficient width in cells, or in pairs when testing only paired inputs."""
    if type(dimension) is not int or dimension < 1:
        raise ValueError("positive dimension required")
    if type(section) is not int or section < 0:
        raise ValueError("nonnegative section length required")
    size = dimension**2
    return 3 + max(4, section + 1) + (2 * size - 1) * (size + 5)


def root(n):
    return (n,) + (0,) * (n - 1)


def ramp(t, k):
    """The width t+k root after k-1 forward steps."""
    if t < 0 or k < 1:
        raise ValueError("physical ramps need t >= 0 and k >= 1")
    return (t + 1,) + (1,) * (k - 1) + (0,) * t


def block(side, j, q):
    """Input row and independent output, with q=0 denoting a special block."""
    if j < 3 or q < 0:
        raise ValueError("invalid test parameters")
    if side == "L" and not q:
        return (1,) + root(2 * j + 1), root(2 * j + 2)
    if side == "R" and not q:
        return root(2) + root(2 * j), (1,) + root(2 * j + 1)
    if side == "ordinary" and q:
        t, k = j, q
    elif side == "L":
        t, k = 2 * j, 2 * q
    elif side == "R":
        t, k = 2 * j - 1, 2 * q + 1
    else:
        raise ValueError("expected ordinary, L or R with a legal q")
    return ramp(t, k), ramp(t - 1, k + 1)


def tests_at_width(side, units, tail, section=16):
    """Construct one of the promised equalities. Tail lists (j, q) pairs."""
    tail = tuple(tail)
    if any(q not in (0, 1, 2) for _, q in tail):
        raise ValueError("tail q must be 0, 1 or 2")
    first = units - 3 - sum(j + (q or 1) for j, q in tail)
    if first < max(4, section + 1):
        raise ValueError("insufficient initial ramp")
    pairs = [block(side, 3, first)] + [block(side, j, q) for j, q in tail]
    return tuple(tuple(value for x in pieces for value in x) for pieces in zip(*pairs))


def prepend_reflection(a, v):
    """Attach an H-fixed width-2a ramp. The promises on v are in the note."""
    if type(a) is not int or a < 2:
        raise ValueError("half width must be at least two")
    for _ in range(a):
        v = sweep(v)
    return ramp(a, a) + v


def two_ramps(m, section=16):
    """Explicit width-2m H-fixed candidates with at most one on the packed lap."""
    for b in range(2 * ((m + 3) // 4), (2 * m - 1) // 3 + 1, 2):
        a = m - b
        if a >= 2 and 2 * a >= section + 1:
            yield ramp(a, a) + ramp(b - a, m)
