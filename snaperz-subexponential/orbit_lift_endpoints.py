"""Many erodible native reflection endpoints with a large isolated head.

The certificate is local in alternating rank layers. At the final width
all but at most one constructed word are foreign to the root cycle.
"""

from itertools import product

from facilitated_sweep import layers, scheduled
from paired_layers import lift


BLOCKS = ((0, 2, 0, 2), (1, 0, 2, 4))
HORIZON = 8


def idle_source(bits, tail=()):
    """V-fixed gap state, decoded at alternate-layer bond phase one."""
    bits = tuple(bits)
    if any(b not in (0, 1) for b in bits) or tail not in ((), (0,), (1,)):
        raise ValueError("use binary data and an empty or single-bit tuple tail")
    e = BLOCKS[0]+tuple(v for b in bits for v in BLOCKS[b])+tail
    word = sum(1 << (3*j-a) for j, a in enumerate(e))
    return lift(word, 1)


def positions(z):
    p, at = [], 0
    for gap in z:
        p.append(at)
        at += gap
    return tuple(p)


def local_deadlines(z, horizon=HORIZON):
    """First zero-surplus visit of each rank within the supplied horizon."""
    u, v = layers(len(z))
    if scheduled(z, v) != z:
        raise ValueError("V must be idle")
    deadlines = [None]*len(z)
    for t in range(horizon+1):
        for j, site in enumerate(positions(z)):
            if site == j and deadlines[j] is None:
                deadlines[j] = t
        if t < horizon:
            z = scheduled(scheduled(z, u), v)
    return tuple(deadlines)


def certificate():
    """Check all short windows needed for eight rounds on words of any length."""
    checked, latest = 0, 0
    for length in range(8):
        for bits in product(range(2), repeat=length):
            for tail in ((), (0,), (1,)):
                waits = local_deadlines(idle_source(bits, tail))
                if None in waits:
                    raise AssertionError((bits, tail, waits))
                latest = max(latest, max(waits))
                checked += 1
    return checked, latest


def unretime(z):
    """Return A^m rho^{-1} z on 2m ranks. Clock and space are polynomial."""
    r = len(z)
    if not r or r % 2:
        raise ValueError("positive even width required")
    x = [0]*r
    u, v = layers(r)
    for t in range(r//2+1):
        p = positions(z)
        for i in (2*t-1, 2*t):  # zero-based ranks
            if 0 <= i < r:
                x[p[i]] += 1
        if 2*t < r:
            z = scheduled(scheduled(z, u), v)
    return tuple(x)


def suffix(bits, tail=()):
    """A D-fixed, staggered erodible Catalan word with rapid rank contacts."""
    return unretime(idle_source(bits, tail))


def endpoint(n, bits, tail=()):
    """Return the staggered candidate. No periodicity query is performed."""
    z = suffix(bits, tail)
    h = n-len(z)
    if type(n) is not int or n % 2 or h < max(18, len(z)+2):
        raise ValueError("use even n with enough room for the head")
    return (h,)+(0,)*(h-1)+z


def certified_foreign(n, bits, epsilon):
    """A noncanonical endpoint given the true midpoint bit at even width n."""
    if epsilon not in (0, 1):
        raise ValueError("epsilon must be a bit")
    return endpoint(n, bits, () if epsilon else (0,))
