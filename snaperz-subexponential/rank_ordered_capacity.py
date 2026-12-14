"""Reversible records for descending covers of a band of ranks."""

from typing import NamedTuple

from arithmetic_return_family import inverse_sweep as inverse
from snaperz import sweep


class Run(NamedTuple):
    left: str
    waits: int
    gaps: tuple[int, ...]
    right: str


class Record(NamedTuple):
    residual: tuple
    suffix: tuple
    unit: int
    runs: tuple[Run, ...]


def compress(bits, unit, trim):
    """Split off single ticks and then group growths with subsequent waits."""
    left, bits = bits[:trim], bits[trim:]
    stop = len(bits) - len(bits) % unit
    bits, right = bits[:stop], bits[stop:]
    waits = 0
    gaps = []
    for i in range(0, stop, unit):
        assert bits[i:i+unit] == bits[i]*unit
        if bits[i] == "1":
            gaps.append(1)
        elif gaps:
            gaps[-1] += 1
        else:
            waits += 1
    return Run(left, waits, tuple(gaps), right)


def encode(row, a, j, h, *, paired=False):
    """Input is Catalan, in an even sector if paired. Return None on timeout."""
    n = len(row)
    if not 1 <= a < j <= n:
        raise ValueError("use one-based ranks a < j")
    if h < j-a:
        return None
    k = 0
    mass = 0
    while mass + row[k] < j:
        mass += row[k]
        k += 1
    v = row[:k]
    events = []
    while mass >= a:
        if len(events) == h:
            return None
        v = sweep(v)
        z = v[-1]
        if z:
            mass -= 1
            v = v[:-1] if z == 1 else v[:-1] + (z-1,)
        events.append("01+"[min(z, 2)])

    phase = (1 - row[0] % 2 + len(events)) % 2
    excess = mass - len(v)
    runs = []
    for bits in "".join(reversed(events)).split("+"):
        assert not bits or bits.startswith("1")
        trim = int(paired and phase == excess % 2)
        runs.append(compress(bits, 1 + paired, trim))
        phase ^= (len(bits)+1) % 2
        excess += 1
    return Record(v, row[k:], 1 + paired, tuple(runs))


def decode(record):
    v, suffix, unit, runs = record
    for i, (left, waits, gaps, right) in enumerate(runs):
        if i:
            assert v[-1] > 0
            v = inverse(v[:-1] + (v[-1]+1,))
            assert v[-1] > 0
        middle = "0"*waits + "".join("1" + "0"*(g-1) for g in gaps)
        for bit in left + "".join(b*unit for b in middle) + right:
            if bit == "1":
                v = inverse(v + (1,))
            else:
                assert v[-1] == 0
                v = inverse(v)
    return v + suffix
