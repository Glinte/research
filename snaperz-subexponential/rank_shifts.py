"""Compute forbidden alignments of two compressed masks with a common word."""

from math import lcm
from typing import NamedTuple

from local_history_words import Progression
from rank_alignment import Separation, symbol
from rank_separation import AlignedRanks, Verify


class BudgetExceeded(Exception):
    """The shift word needs too many pieces at the current period limit."""


class Piece(NamedTuple):
    stop: int
    pattern: bytes  # indexed by absolute ordinal modulo length


class Shifts(NamedTuple):
    matches: Progression
    bad: list[Piece]


def _prefix(pieces, start, pattern):
    """End of the longest match from start, with both patterns in absolute phase."""
    for stop, other in pieces:
        if start >= stop:
            continue
        p, q = len(pattern), len(other)
        # Equality for one common period gives the entire piece.
        for i in range(start, min(stop, start+lcm(p, q))):
            if pattern[i % p] != other[i % q]:
                return i
        start = stop
    return start


def _pack(pieces, bound):
    """Greedy longest prefix with a period at most bound, then repeat."""
    size = pieces[-1].stop
    result = []
    start = 0
    while start < size:
        if len(result) == bound:
            raise BudgetExceeded
        best = start
        j = 0
        prefix = bytearray()
        for i in range(start, min(size, start+bound)):
            while pieces[j].stop <= i:
                j += 1
            base = pieces[j].pattern
            prefix.append(base[i % len(base)])
            offset = -start % len(prefix)
            candidate = bytes(prefix[offset:] + prefix[:offset])
            end = _prefix(pieces, start, candidate)
            if end > best:
                best, pattern = end, candidate
            if end == size:
                break
        result.append(Piece(best, pattern))
        start = best
    return result


def _union(streams, bound):
    """Take a Boolean union of at most four full streams before repacking."""
    if not streams:
        return []
    size = streams[0][-1].stop
    indices = [0]*len(streams)
    result = []
    start = 0
    while start < size:
        current = [stream[j] for stream, j in zip(streams, indices)]
        stop = min(piece.stop for piece in current)
        period = lcm(*(len(p.pattern) for p in current))
        pattern = bytes(any(p.pattern[i % len(p.pattern)] for p in current)
                        for i in range(period))
        result.append(Piece(stop, pattern))
        start = stop
        for i, piece in enumerate(current):
            if piece.stop == stop:
                indices[i] += 1
    return _pack(result, bound)


def _sample(parent, child, offset, low, high):
    """Pull a child word back to the parent's ordinals, padding by zero."""
    active = parent.clip(low-offset, high-offset)
    if active is None:
        return []
    h, pieces = child
    first = (active.first-parent.first)//parent.step
    end = first+active.count_terms()
    base, rem = divmod(active.first+offset-h.first, h.step)
    assert rem == 0 and base >= 0
    stride = 1
    if end-first > 1:
        stride, rem = divmod(parent.step, h.step)
        assert not rem and stride > 0
    assert base+(end-first-1)*stride < h.count_terms()
    result = []
    if first:
        result.append(Piece(first, b'\0'))
    start = first
    for stop, pattern in pieces:
        # base + (i-first)*stride < stop
        hi = min(end, first+(stop-base+stride-1)//stride)
        if hi > start:
            new = bytes(pattern[(base+(j-first)*stride) % len(pattern)]
                        for j in range(len(pattern)))
            result.append(Piece(hi, new))
            start = hi
        if start == end:
            break
    if end < parent.count_terms():
        result.append(Piece(parent.count_terms(), b'\0'))
    return result


def _context(w, root, start, length, margin):
    """Slice the original projection and retain the distance to its left edge."""
    lo = max(0, start-margin)
    hi = min(w.size[root], start+length+margin)
    return w.slice(root, lo, hi), start-lo


class ShiftCheck(Separation):
    """Positive answers are exact. A size overflow is inconclusive."""

    def certify(self, left, right, scale):
        if type(scale) is not int or scale < 1:
            raise ValueError("positive integral budget required")
        w = self.w
        x, y = self.image(left, symbol), self.image(right, symbol)
        if not w.equal(x, y):
            return False
        if self._marks(left).isdisjoint(self._marks(right)):
            return True
        try:
            root = self._table(left, right, scale)
        except BudgetExceeded:
            return False
        # The root sees the left end marker. Only shift zero can match.
        return root is None or not root.bad[0].pattern[0]

    def _table(self, left, right, bound):
        w = self.w
        n = w.size[left]
        shared = self.image(left, symbol)
        second = self.image(right, symbol)
        cache = {}

        def parts(word, k):
            if w.size[word] < k:
                return [(word, 0)]
            a, b = w.children[word]
            return [(a, 0), (b, w.size[a])]

        def visit(x, i, y, j):
            a, b = w.size[x], w.size[y]
            k = max(a, b)
            key = (x, y, _context(w, shared, i, a, k),
                   _context(w, second, j, b, 2*k))
            if key not in cache:
                self.groups += 1
                cache[key] = compare(x, i, y, j, a, b, k)
            return cache[key]

        def compare(x, i, y, j, a, b, k):
            if self._marks(x).isdisjoint(self._marks(y)):
                return None
            # Map position t of x to position t+delta of y. Require that
            # the whole x window with both margins of k agrees in S.
            if i < k or i+a+k > n:
                # A margin crosses an end, unique in the common word.
                h = Progression(i-j, i-j).clip(1-a, b-1)
            else:
                lo = max(j+1-a-k, 0)
                hi = min(j+b-1-k, n-a-2*k)
                if lo > hi:
                    return None
                hits = w.near(w.slice(shared, i-k, i+a+k), shared, lo, hi)
                h = hits.shift(k-j) if hits else None
            if h is None:
                return None
            if k == 1:
                return Shifts(h, [Piece(1, b'\1')])

            streams = []
            for u, s in parts(x, k):
                for v, t in parts(y, k):
                    offset = s-t
                    low, high = 1-w.size[u], w.size[v]-1
                    if h.clip(low-offset, high-offset) is None:
                        continue
                    child = visit(u, i+s, v, j+t)
                    if child is None:
                        continue
                    stream = _sample(h, child, offset, low, high)
                    streams.append(stream)
            if not streams:
                return None
            bad = _union(streams, bound)
            return Shifts(h, bad) if any(any(p.pattern) for p in bad) else None

        return visit(left, 0, right, 0)


class ShiftVerify(ShiftCheck, Verify):
    """Use the exact shift table inside the adaptive prefix verifier."""


class ShiftRanks(AlignedRanks):
    def checker(self, words):
        self.verify = ShiftVerify(words)
        return self.verify
