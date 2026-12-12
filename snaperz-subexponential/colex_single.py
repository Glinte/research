"""Last correction alone on a wall and conjugacy at a power of two."""

from bisect import bisect_right
from itertools import accumulate

from colex_sweep import ballot
from snaperz import catalan_number


def _rank(x):
    s = list(accumulate(x, initial=0))
    return sum(catalan_number(j)+ballot(j, s[j+1])-ballot(j, s[j])
               for j in range(1, len(x)) if s[j] > j)


def _unrank(m, k, index):
    y = [0]*k
    t = m
    for j in range(k-1, 0, -1):
        for s in (j, *range(t, j, -1)):
            b = ballot(j-1, s)
            if index < b:
                y[j] = t-s
                t = s
                break
            index -= b
    y[0] = t
    return tuple(y)


def chords(i, k):
    """Pairs of contiguous intervals as first start, second start, length."""
    m = i+1
    for a in range(1, k-1):
        # Both endpoints have a prefix of length a and mass r<i.
        # r=a gives the balanced group, with the initial O_a deleted.
        for r, skip, count in (
            (a, 1, catalan_number(a)-1),
            (i-1, 0, ballot(a, i-1)-catalan_number(a) if a < i-1 else 0),
        ):
            if not count:
                continue
            v = (1,)*(a-1)+(r-a+1,)
            tail = (0,)*(k-a-2)
            x = _rank(v+(i-r, 1)+tail)+skip
            y = _rank(v+(m-r, 0)+tail)+skip
            yield min(x, y), max(x, y), count


class Single:
    """A weighted permutation with O(i) entries for N_i D at mass i+1."""

    def __init__(self, i, k=None):
        k = i+1 if k is None else k
        if not (i >= 1 and 1 <= k <= i+1):
            raise ValueError('bad rank or wall')
        self.size = ballot(k-1, i+1)
        self.i = i
        self.k = k
        edges = {}
        for a, b, d in chords(i, k):
            edges[a] = (b, d)
            edges[b] = (a, d)
        self.matched = edges
        points = {0, self.size, *edges}
        points.update(x+d for x, (_, d) in edges.items())
        self.cuts = sorted(points)
        self.blocks = {x: edges.get(x, (x, y-x))
                       for x, y in zip(self.cuts, self.cuts[1:])}
        self.locate = {}
        self.cycles = []
        for x in self.cuts[:-1]:
            if x in self.locate:
                continue
            t = 0
            times, starts = [], []
            while x not in self.locate:
                times.append(t)
                starts.append(x)
                self.locate[x] = len(self.cycles), t
                y, d = self.blocks[x]
                t += d
                x = ((y if d % 2 else x)+d) % self.size
            self.cycles.append((times, starts, t))
        assert len(self.cycles) == 1+sum(bool(a & i) for a in range(1, k-1))

    def at(self, t, cycle=0):
        """Index at time t for N_i D from this cycle's designated start."""
        times, starts, period = self.cycles[cycle]
        t %= period
        j = bisect_right(times, t)-1
        x, h = starts[j], t-times[j]
        return (self.blocks[x][0] if h % 2 == 0 else x)+h

    def phase(self, index):
        """Inverse of at. Cycle zero starts at rank zero."""
        if not 0 <= index < self.size:
            raise ValueError('out of range')
        x = self.cuts[bisect_right(self.cuts, index)-1]
        h = index-x
        cycle, start = self.locate[self.blocks[x][0] if h % 2 == 0 else x]
        return cycle, start+h

    @property
    def period(self):
        return self.cycles[0][-1]


def conjugate(x, i, inverse=False):
    """Conjugate a scan omitting the early gates to one with N_i restored."""
    if not (1 <= i < len(x) and not i & (i-1)):
        raise ValueError('rank must be a power of two below width')
    m = i+1
    k = next((h for h, s in enumerate(accumulate(x), 1) if s > m), m)
    k = min(m, k)
    head = x[:k-1]+(m-sum(x[:k-1]),)
    p = Single(i, k)
    t = _rank(head)
    y = _unrank(m, k, p.phase(t)[1] if inverse else p.at(t))
    return y[:-1]+(x[k-1]-head[-1]+y[-1],)+x[k:]


def alone(n, i):
    """Period under a single correction at any width."""
    if not 1 <= i < n:
        raise ValueError('bad rank')
    if not i & (i-1):
        return catalan_number(n)
    period = catalan_number(i)
    if not (i-1) & (i-2):
        period += ballot(i-3, i)+(i == 5)
    return period*catalan_number(n-i)


def visits(n, i):
    """Terminal visits on this orbit."""
    if not 1 <= i < n:
        raise ValueError('bad rank')
    if n > i+1:
        return alone(n-1, i)
    if not i & (i-1):
        return catalan_number(i)
    return catalan_number(i-1)//2


def count_cycles(i):
    """Number of cycles with N_i alone at width i+1."""
    return i+1-(1 << (i.bit_length()-i.bit_count()))
