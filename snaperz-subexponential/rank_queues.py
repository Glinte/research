"""Sorted transposition endpoints, rank/select and exact nesting depth.

Slots start at the all-one configuration. See rank-queues.md.
"""

from rank_contour import _corners, child, mate, parent, switches


def _bounds(d):
    """Coordinate bounds for the subtree anchored at d."""
    p = parent(d)
    return tuple((v, j if v >= d[p]-(j < p) else v) for j, v in enumerate(d))


def _ways(bounds, prev, cap):
    """Valid continuations with a given incoming depth and height cap."""
    counts = [0]*prev+[1]
    for lo, hi in bounds:
        top = min(hi, cap, len(counts))
        if top < lo:
            return 0
        nxt = [0]*(top+1)
        total = sum(counts[top:])
        for k in range(top, lo-1, -1):
            if k:
                total += counts[k-1]
            nxt[k] = total
        counts = nxt
    return sum(counts)


def endpoints(d, i, upper):
    """Count upper or lower endpoints of gate i throughout a subtree."""
    n = len(d)
    limits = _bounds(d)
    lo, hi = limits[i-1]
    left, right = limits[:i-1], limits[i+1:]
    total = 0
    for a in range(max(lo, limits[i][0]-upper), min(hi, limits[i][1]-upper)+1):
        # The changed depth is a or a+1. Both neighbors must permit both.
        head = left+((a, a),)
        total += (_ways(head, 0, n)*_ways(right, a, n)
                  - _ways(head, 0, a)*_ways(right, a, a+1))
    return total


def _hit(d, i, upper):
    other = mate(d, i)
    return other != d and (other[i] < d[i]) == upper


class Queue:
    """All nontree chords of one rank, with zero-based pair indices."""

    def __init__(self, tour, i):
        if not 1 <= i < tour.n:
            raise ValueError('bad rank')
        self.tour = tour
        self.i = i
        self.size = endpoints(tour.one, i, False)

    def select(self, index):
        """Absolute slot numbers of both ends of a chord."""
        if not 0 <= index < self.size:
            raise ValueError('bad chord number')
        d = self.tour.one
        while True:
            for j in _corners(d):
                if j == self.i and _hit(d, j, False):
                    if not index:
                        return (self.tour.locate(d, j).slot,
                                self.tour.locate(mate(d, j), j).slot)
                    index -= 1
                u = child(d, j)
                if u is not None:
                    size = endpoints(u, self.i, False)
                    if index < size:
                        d = u
                        break
                    index -= size
            else:
                raise AssertionError('missing endpoint')

    def prefix(self, cut):
        """Numbers of lower and upper endpoints in [0,cut)."""
        if cut == self.tour.slots:
            return self.size, self.size
        target, k = self.tour.slot(cut)
        path = iter(switches(target))
        d = self.tour.one
        result = [0, 0]
        while True:
            step = next(path, 0)
            for j in _corners(d):
                if not step and j == k:
                    return tuple(result)
                if j == self.i:
                    other = mate(d, j)
                    if other != d:
                        result[other[j] < d[j]] += 1
                u = child(d, j)
                if j == step:
                    assert u is not None
                    d = u
                    break
                if u is not None:
                    for side in (0, 1):
                        result[side] += endpoints(u, self.i, side)
            else:
                raise AssertionError('missing slot')

    def crossings(self, a, b):
        """Signed index ranges giving the interlacement row on this queue."""
        start = self.prefix(a+1)
        end = self.prefix(b)
        for h in (0, 1):
            if start[h] < end[h]:
                yield start[h], end[h], 1-2*h

    def inside(self, a, b):
        """Half-open range of pair indices strictly inside (a,b)."""
        first = self.prefix(a+1)[0]
        return first, max(first, self.prefix(b)[1])


def nested(n):
    """A largest family of strictly nested chords, outermost first."""
    for k in range(1, (n-2)//2+1):
        yield (tuple(range(k))+(k-1, k)+(k+1,)*(n-2*k-1)
               + tuple(range(k-1, 0, -1))), k
        if n >= 2*k+3:
            yield (tuple(range(k+1))+(k+1,)*(n-2*k-2)+(k,)
                   + tuple(range(k, 0, -1))), n-k
