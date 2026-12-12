"""Combine independent digit trajectories into a single divider of radix >= 4."""

from functools import cache

from divider_order import _output, _planes, lap
from frontier_divider import Lap


def spacers(q=4):
    if type(q) is not int or q < 4:
        raise ValueError("need a radix of at least four")
    return (q-2,)*7, (q-1, q-1, 0, 0, q-1, 0, q-1, q-2)


TICKS = 64
PASS, RESET = spacers()
FOUR = RESET[:-1]


def block(z, high, q=4):
    """Literal evolution under a constant bit for q^3 steps."""
    out = 0
    z = tuple(z)
    for t in range(q**3):
        out |= int(z[-1] == q-1) << t
        z = tuple((b-int(z[i-1] == q-1 if i else high)) % q for i, b in enumerate(z))
    return z, out


def _check(words, q=4):
    words = tuple(tuple(z) for z in words)
    if not words or any(not z for z in words):
        raise ValueError("need a nonempty list of nonempty vectors")
    if any(type(b) is not int or not 0 <= b < q for z in words for b in z):
        raise ValueError("invalid digits")
    return words


def combine(words, phase=0, close=False, q=4):
    """At phase zero every q^3 steps update all the given vectors once."""
    relay, reset = spacers(q)
    words = _check(words, q)
    if type(phase) is not int or not 0 <= phase < q**3:
        raise ValueError("phase must be in [0,q^3)")
    out = []
    for i, z in enumerate(words):
        for j, b in enumerate(z):
            out.extend(reset if i and not j else relay)
            out.append(b)
    if close:
        out.extend(reset[:-1])
    y = tuple(out)
    for _ in range(phase):
        y = tuple((b-(i == 0 or y[i-1] == q-1)) % q for i, b in enumerate(y))
    return y


def combined_lap(words, close=False):
    """Compute slots and outgoing pulses via the given components."""
    parts = [lap(z) for z in _check(words)]
    p = max(x.slots for x in parts)
    last = parts[-1]
    return Lap(TICKS*p, 4*p if close else TICKS*last.pulses*(p//last.slots))


@cache
def short_spacers(p=TICKS):
    """All single pulses at the last tick, for a high input, with length <= 8.

    Require each input to return the digits and a low input to emit either
    that same single pulse or none. Only p through 64 is needed here.
    """
    if type(p) is not int or not 0 < p <= TICKS or p & (p-1):
        raise ValueError("power of two through 64 required")
    found = []

    def search(x, y, z):
        if z and x == 1 << (p-1) and y in (0, x):
            found.append((z, bool(y)))
        if len(z) < 8 and x.bit_count() % 4 == y.bit_count() % 4 == 0:
            a = _planes(p, x)
            b = _planes(p, y)
            for d in range(4):
                search(_output(d, *a), _output(d, *b), z+(d,))

    search((1 << p)-1, 0, ())
    return tuple(found)
