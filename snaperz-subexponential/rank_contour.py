"""One-cycle tree sweep, polynomial ranking, and the missing transpositions.

Depth coordinates are indexed from zero. The gate at i changes d[i].
See rank-contour.md.
"""

from itertools import groupby, pairwise
from typing import NamedTuple

from snaperz import catalan_number


def move(d, i):
    """The i-th involution, including the idle case."""
    h = d[i-1]+1
    if d[i] not in (h, h-1) or (i+1 < len(d) and d[i+1] > h):
        return d
    return d[:i]+(2*h-1-d[i],)+d[i+1:]


def parent(d):
    """The edge to the preceding tree vertex. Zero at the all-one state."""
    return d.index(max(d))


def child(d, i):
    x = move(d, i)
    return x if x[i] > d[i] and parent(x) == i else None


def switches(d):
    """The path from all zeroes, in chronological order."""
    for h in range(1, max(d)+1):
        for i in range(len(d)-1, h-1, -1):
            if d[i] >= h:
                yield i


def tree_step(d, i):
    """The rank gate with the nontree transpositions omitted."""
    x = move(d, i)
    if x == d:
        return x
    return x if parent(x if x[i] > d[i] else d) == i else d


def tree_sweep(d):
    for i in range(1, len(d)):
        d = tree_step(d, i)
    return d


def mate(d, i):
    """Swap exactly the two inputs of a nontree edge."""
    return move(d, i) if tree_step(d, i) == d else d


def _corners(d):
    w = len(d)-1
    p = parent(d)
    yield from range(p+1, w+1)
    yield from range(1, p+1)


class Place(NamedTuple):
    """Numbers of slots and distinguished marks strictly before this point."""

    slot: int
    marks: int


class Tour:
    def __init__(self, n):
        if type(n) is not int or n < 2:
            raise ValueError('width must be at least two')
        self.n = n
        self.one = (0,)*n
        self.root = tuple(range(n))
        self.cat = tuple(catalan_number(i) for i in range(n+1))
        self.size = self.cat[n]
        self.slots = (n-1)*self.size

    def subtree(self, d):
        """Number of vertices below d including d, from Catalan convolutions."""
        h, p = max(d), parent(d)
        if not h:
            return self.size
        left = p
        while left > 0 and d[left-1] == h-1:
            left -= 1
        right = p
        while right < self.n and d[right] == h:
            right += 1
        s, t = p-left, right-p
        total = sum(self.cat[q]*self.cat[s+t-1-q] for q in range(s))
        for values, target in ((d[:left], h-1), (d[right:], h)):
            for key, group in groupby(values):
                if key == target:
                    total *= self.cat[sum(1 for _ in group)]
        return total

    def locate(self, d, i=1):
        """Rank a slot and count all complete marked points before it."""
        if (len(d) != self.n or d[0] or not 1 <= i < self.n
                or any(not 0 <= b <= a+1 for a, b in pairwise(d))):
            raise ValueError('invalid depth word or slot')
        path = iter(switches(d))
        v = self.one
        slot = marks = 0
        while True:
            k = next(path, 0)
            for j in _corners(v):
                if not k and j == i:
                    assert v == d
                    return Place(slot, marks)
                slot += 1
                marks += j == 1
                z = child(v, j)
                if j == k:
                    assert z is not None
                    v = z
                    break
                if z is not None:
                    b = self.subtree(z)
                    marks += b
                    slot += b*(self.n-1)
            else:
                raise AssertionError('missing tree edge')

    def _select(self, rank, marks):
        if type(rank) is not int or not 0 <= rank < (self.size if marks else self.slots):
            raise ValueError('rank out of range')
        v = self.one
        while True:
            for j in _corners(v):
                if j == 1 or not marks:
                    if not rank:
                        return v, j
                    rank -= 1
                z = child(v, j)
                if z is not None:
                    size = self.subtree(z)*(1 if marks else self.n-1)
                    if rank < size:
                        v = z
                        break
                    rank -= size
            else:
                raise AssertionError('missing slot')

    def slot(self, rank):
        return self._select(rank, False)

    def state(self, rank):
        return self._select(rank, True)[0]

    def successor(self, rank):
        """Restore the actual rank step by one chord correction."""
        v, i = self.slot(rank)
        return (self.locate(mate(v, i), i).slot+1) % self.slots
