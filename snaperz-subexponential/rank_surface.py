"""Static counting by the binary nullspace of a sparse alternating matrix.

Rows are commuting squares in the particle graph. A row and its interval
data can be obtained without enumeration. The reference counter does
enumerate the rows. See rank-surface.md.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, pairwise

from depth_layers import depths
from rank_contour import Tour, move, parent
from snaperz import states


def down(d):
    return [i for i in range(1, len(d)) if d[i] == 1+d[i-1]
            and (i+1 == len(d) or d[i+1] <= d[i])]


def squares(n):
    for x in states(n):
        v = depths(x)
        for i, j in pairwise(down(v)):
            yield v, i, j


def corners(square):
    """Corner signs of an oriented square, on the edge of lower rank."""
    v, i, j = square
    x, y = move(v, i), move(v, j)
    return ((v, 1), (x, -1), (y, -1), (move(x, j), 1))


def incident(d):
    """All selected squares containing one vertex and their signs there."""
    active = {i: move(d, i) for i in range(1, len(d))}
    for i, j in combinations([i for i, u in active.items() if u != d], 2):
        if j == i+1:
            continue
        v, sign = d, 1
        if active[i][i] > d[i]:
            v, sign = active[i], -sign
        if active[j][j] > d[j]:
            v, sign = move(v, j), -sign
        if (i, j) in pairwise(down(v)):
            yield (v, i, j), sign


def row(square, at=incident):
    """One integer row. Costs polynomial in n even for implicit graphs."""
    _, i, j = square
    twice = Counter()
    for v, sign in corners(square):
        for other, t in at(v):
            _, k, l = other
            twice[other] += sign*t*((i < k <= j)-(i < l <= j)
                                   -(k < i <= l)+(k < j <= l))
    assert all(abs(x) in (0, 2) for x in twice.values())
    return {s: x//2 for s, x in twice.items() if x}


def chords(tour, square):
    """At most four signed chord intervals (a,b], with origin the packed mark."""
    v, i, j = square
    w = tour.n-1
    shift = (tour.size-w)*w
    for x, k, sign in ((v, i, 1), (move(v, i), j, 1),
                       (v, j, -1), (move(v, j), i, -1)):
        if parent(x) == k:
            continue
        a = (tour.locate(x, k).slot-shift) % tour.slots
        b = (tour.locate(move(x, k), k).slot-shift) % tour.slots
        if b < a:
            a, b, sign = b, a, -sign
        yield a, b, sign


def intervals(tour, square):
    """The column on marked points as signed half-open intervals."""
    w = tour.n-1
    for a, b, sign in chords(tour, square):
        yield a//w+1, b//w+1, sign


def cross(first, second):
    """Independent evaluation via endpoints on the tree contour."""
    return sum(s*t*((a < c < b)-(a < d < b))
               for a, b, s in first for c, d, t in second)


def _indices(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length()-1
        bits ^= low


def _labels(size, rows):
    """Images of unit vectors in the binary quotient by the row span."""
    pivots = {}
    for value in rows:
        while value:
            j = value.bit_length()-1
            if j not in pivots:
                pivots[j] = value
                break
            value ^= pivots[j]
    labels, free = [], 0
    for j in range(size):
        if j not in pivots:
            x = 1 << free
            free += 1
        else:
            x = 0
            for k in _indices(pivots[j] ^ (1 << j)):
                x ^= labels[k]
        labels.append(x)
    return labels, free


def classes(n):
    """Return maximal constant-label intervals and number of ordinary cycles."""
    tour = Tour(n)
    index = {s: i for i, s in enumerate(squares(n))}

    @lru_cache(None)
    def at(v):
        return tuple(incident(v))

    rows = (sum(1 << index[s] for s in row(q, at)) for q in index)
    labels, free = _labels(len(index), rows)
    events = defaultdict(int)
    for square, bits in zip(index, labels):
        if bits:
            for a, b, _ in intervals(tour, square):
                events[a] ^= bits
                events[b] ^= bits
    start, label, runs = 0, 0, []
    for pos, change in sorted(events.items()):
        if change:
            runs.append((start, pos, label))
            label ^= change
            start = pos
    if start < tour.size:
        runs.append((start, tour.size, label))
    assert not label
    return runs, free+1


def count(n):
    """Count by static intervals and the binary quotient, using no orbit data."""
    if n == 1:
        return {'period': 1, 'epsilon': 0, 'pulses': 1}
    tour = Tour(n)
    ranges, _ = classes(n)
    first, end = n-1, n-1+tour.cat[n-1]
    period = terminal = 0
    for a, b, label in ranges:
        if not label:
            period += b-a
            terminal += max(0, min(b, end)-max(a, first))
    epsilon = terminal % 2
    return {'period': period, 'epsilon': epsilon, 'pulses': (1+epsilon)*period-n+1}
