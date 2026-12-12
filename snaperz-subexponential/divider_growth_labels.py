"""Index cycles in the nine-halves divider construction with free relay labels."""

from functools import cache

from divider_growth_clock import LONG_TAIL, certificate, long_count
from divider_pairs import compress, expand
from frontier_divider import advance


@cache
def _boundary_states():
    return frozenset(state for state, _, _ in certificate(LONG_TAIL, 256))


def _undo(z, bit):
    """Undo one ordinary tick with known input to this tail."""
    out = []
    for a in z:
        x = (a+bit) % 4
        out.append(x)
        bit = int(x == 3)
    return tuple(out)


def cycles(k):
    """Number of distinct cycles in the family after k lifts from one digit."""
    return 3**(long_count(k).length-1-24*k)


def representative(k, index=0):
    """One canonical vector per family cycle, indexed from zero."""
    if type(index) is not int or not 0 <= index < cycles(k):
        raise ValueError("cycle index outside the specified family")
    z = (2,)
    for _ in range(k):
        offset = 0
        for _ in range(4):
            labels = [0]
            for _ in range(1, len(z)):
                index, digit = divmod(index, 3)
                labels.append(digit)
            offset = 4*offset+sum(labels)
            z = expand(z, labels)
        for _ in range(offset):
            z = advance(z)
        z += LONG_TAIL
    return z


def orbit(z):
    """Return (number of lifts, cycle index) from any phase, or None."""
    z = tuple(z)
    if any(type(x) is not int or x not in range(4) for x in z):
        raise ValueError("base-four digits required")
    index = k = 0
    while len(z) > 1:
        n = len(z)-len(LONG_TAIL)
        if n <= 0 or n % 16:
            return None
        z, tail = z[:n], z[n:]
        bit = int(z[-1] == 3)
        offset, scale = 0, 1
        for _ in range(4):
            pair = compress(z)
            if pair is None:
                return None
            for d in reversed(pair.labels[1:]):
                index = 3*index+d
            offset += scale*(pair.phase+sum(pair.labels))
            scale *= 4
            z = pair.digits
        for _ in range(offset % scale):
            tail = _undo(tail, bit)
        if tail not in _boundary_states():
            return None
        k += 1
    return (k, index) if z else None
