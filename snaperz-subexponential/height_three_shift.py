"""A critical ring code with spatial step 15 and inverse time step -2."""

from itertools import product
from math import gcd

from bulk_stationary import flux
from height_two_certificate import local_height
from ring_dynamics import ring_inverse


BLOCKS = tuple(tuple(map(int, word)) for word in (
    "01010003020100010002212021100302111111010221202010302211113121120212111212121110101010101",
    "01010002010001000201101110030211101000002120201000221101011102211112211020111121111121110101010101",
))
MARKER = (0, 1, 0, 1, 0, 0)


def certificate():
    """Each radius-15 window and marker in a concatenation lies in a pair."""
    assert tuple(map(len, BLOCKS)) == (89, 98)
    for x in BLOCKS:
        assert min(x) == 0 and max(x) == 3
    count = 0
    for u, v in product(BLOCKS, repeat=2):
        x = u+v
        for j in range(len(u)):
            assert (x[j:j+6] == MARKER) == (j == 0)
        for j in range(15, len(x)-15):
            assert local_height(x[j-15], x[j], x[j+15]) == x[j-2]
            count += 1
    return count


def diagonal(bits):
    bits = tuple(bits)
    if not bits or any(b not in (0, 1) for b in bits):
        raise ValueError("nonempty binary message required")
    return tuple(a for b in bits for a in BLOCKS[b])


def valid(h):
    """Recognize a cyclic concatenation, including rotations."""
    h = tuple(h)
    n = len(h)
    if n < 89:
        return False
    s = h+h
    markers = [i for i in range(n) if s[i:i+6] == MARKER]
    return bool(markers) and all(s[i:j] in BLOCKS for i, j in
                                 zip(markers, markers[1:]+[markers[0]+n]))


def state(h, t=0, width=None):
    """Sample a diagonal at signed inverse time t on a ring."""
    if not valid(h):
        raise ValueError("invalid diagonal")
    n = len(h)
    if width is None:
        width = n//gcd(15, n)
    if width < 1 or 15*width % n:
        raise ValueError("use a width representing the supplied diagonal")
    s = -2*t % n
    return tuple(1+h[(s+15*i) % n]-h[(s+15*(i-1)) % n] for i in range(width))


def decode(x):
    """Recover the diagonal over exactly 15*len(x) sites or reject."""
    x = tuple(x)
    n = len(x)
    m = 15*n
    if sum(x) != n or not n:
        raise ValueError("critical ring required")
    a = [0]*m
    y = x
    for t in range(15):
        for i, v in enumerate(y):
            a[(15*i-2*t) % m] = v
        if t < 14:
            y = ring_inverse(y)
    f = [flux(v, a[(j+15) % m]) for j, v in enumerate(a)]
    h = [0]
    for j in range(m-1):
        diff = a[(j+15) % m]-1-sum(f[(j+15-2*t) % m] for t in range(7))
        h.append(h[-1]+diff)
    lo = min(h)
    h = tuple(b-lo for b in h)
    if not valid(h) or state(h) != x:
        raise ValueError("outside the two-block subsystem")
    return h


def periods(h):
    """Primitive spatial and temporal periods of an encoded state."""
    if not valid(h):
        raise ValueError("invalid diagonal")
    s = bytes(h)
    d = (s+s).find(s, 1)
    return d//gcd(15, d), d//gcd(2, d)


def fixed_count(width, steps=0):
    """Encoded states on a labelled ring fixed at inverse time steps."""
    if width < 1 or steps < 0:
        raise ValueError("positive width and nonnegative steps required")
    m = gcd(15*width, 2*steps)
    counts = [0]*99
    for j in range(1, m+1):
        counts[j % 99] = sum((counts[(j-d) % 99] if j > d else d*(j == d))
                             for d in (89, 98))
    return counts[m % 99]
