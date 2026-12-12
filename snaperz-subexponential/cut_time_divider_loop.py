"""Minimum base-four divider periods and the 64-slot pulse loop."""

from collections import Counter
from functools import cache
from itertools import product

from divider_order import _output, _planes, pulses


BASE = 64
LAP = 256
LENGTH = 9
PACKET = 15*((1 << LAP)-1)//((1 << BASE)-1)


def _delay(word, ticks, p):
    ticks %= p
    return ((word << ticks) & ((1 << p)-1)) | (word >> (p-ticks))


@cache
def fixed_counts(p):
    """Count digit vectors with period dividing p, until the first empty layer."""
    if p not in (1, 2, 4, 8, 16, 32, 64, 128):
        raise ValueError("the terminating tables cover powers of two through 128")
    row = Counter({(1 << p)-1: 1})
    counts = []
    while row:
        counts.append(sum(row.values()))
        new = Counter()
        for word, n in row.items():
            if word.bit_count() % 4:
                continue
            planes = _planes(p, word)
            for b in range(4):
                new[_output(b, *planes)] += n
        row = new
    return tuple(counts)


def minimum(r):
    """Smallest primitive period in slots at each digit length."""
    if type(r) is not int or r < 0:
        raise ValueError("nonnegative length required")
    for limit, period in ((0, 1), (1, 4), (3, 16), (8, 64), (16, 128)):
        if r <= limit:
            return period
    return LAP


@cache
def seeds():
    """Six digits with a single four-slot pulse run on a lap of 64."""
    targets = {_delay(15, d, BASE): d for d in range(BASE)}
    out = []
    for z in product(range(4), repeat=6):
        p, w = list(pulses(z))[-1]
        if p == BASE and w in targets:
            out.append((z, targets[w]))
    return tuple(out)


@cache
def loops():
    """All nine-digit returns on a 256-slot lap, with the input run at zero."""
    targets = {_delay(PACKET, d, LAP): d for d in range(BASE)}
    out = []

    def search(w, z):
        if len(z) == LENGTH:
            if w in targets:
                out.append((z, targets[w]))
            return
        if w.bit_count() % 4 == 0:
            planes = _planes(LAP, w)
            for b in range(4):
                search(_output(b, *planes), z+(b,))

    search(PACKET, ())
    return tuple(out)


def retime(z, ticks):
    """Delay a block and all its pulse histories by the specified number of slots."""
    w = PACKET
    ticks %= LAP
    out = []
    for b in z:
        out.append((b+(w >> (LAP-ticks)).bit_count()) % 4)
        w = _output(b, *_planes(LAP, w))
    return tuple(out)


@cache
def prefixes(j):
    """Distinct length-j prefixes of complete nine-digit loops."""
    if type(j) is not int or not 0 <= j <= LENGTH:
        raise ValueError("length outside one block")
    return tuple(sorted({z[:j] for z, _ in loops()}))


def count(r):
    """Number of vectors in the family, including a possible final partial loop."""
    if type(r) is not int or r < 6:
        raise ValueError("need the six-digit initial segment")
    k, j = divmod(r-6, LENGTH)
    return len(seeds()) * len(loops())**k * len(prefixes(j))


def unrank(r, index=0):
    """Read a family member from its zero-based index."""
    if type(index) is not int or not 0 <= index < count(r):
        raise ValueError("index outside family")
    k, j = divmod(r-6, LENGTH)
    index, a = divmod(index, len(seeds()))
    seed, d = seeds()[a]
    out = list(seed)
    for _ in range(k):
        index, a = divmod(index, len(loops()))
        z, e = loops()[a]
        out.extend(retime(z, d))
        d = (d+e) % BASE
    out.extend(retime(prefixes(j)[index], d))
    return tuple(out)


def witness(r):
    """One minimizer at every length."""
    minimum(r)
    if r <= 8:
        return tuple(map(int, "00300000"[:r]))
    if r <= 16:
        return tuple(map(int, "0030103113211100"[:r]))
    return unrank(r)


if __name__ == "__main__":
    for i in range(8):
        p = 1 << i
        print(p, fixed_counts(p))
    print("seeds", len(seeds()))
    print("loops", len(loops()), sorted(Counter(d for _, d in loops()).items()))
    print("prefixes", [len(prefixes(j)) for j in range(10)])
