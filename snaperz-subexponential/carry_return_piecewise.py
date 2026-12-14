"""Join intervals with different time strides. See carry-return-strides.md."""

from bisect import bisect_right
from math import isqrt, lcm

from carry_return_strides import History, Model, Strides, candidates, count
from local_history_words import Progression, combine


def anchor_matches(sample, x, left, y, right, length, width):
    """Find shifts 0..width of a length-long x anchor inside one y block."""
    assert 0 <= width <= length and length > 0
    step = lcm(x.stride, y.stride)
    groups = []
    for a in range(min(step, width+1)):
        limit = (width-a)//step
        part = Progression(0, limit)
        for i in range(min(length, step)):
            size = count(length, i, step)
            needle = sample.extract(x, left+i, step, size)
            text = sample.extract(y, right+a+i, step, size+limit)
            part = part.intersect(sample.w.near(needle, text, 0, limit))
            if part is None:
                break
        if part:
            groups.append(Progression(a+step*part.first, a+step*part.last, step*part.step))
    return combine(groups)


class Segments:
    def __init__(self, sample, blocks):
        self.sample = sample
        self.blocks = [b for b in blocks if b.length]
        self.length = 0
        self.starts = []
        for b in self.blocks:
            self.starts.append(self.length)
            self.length += b.length

    def locate(self, index):
        assert 0 <= index < self.length
        i = bisect_right(self.starts, index)-1
        return self.blocks[i], index-self.starts[i]

    def at(self, w, index):
        block, start = self.locate(index)
        return block.at(w, start)

    def equal(self, left, right, length):
        assert 0 <= length <= self.length-max(left, right) and min(left, right) >= 0
        while length:
            x, i = self.locate(left)
            y, j = self.locate(right)
            take = min(length, x.length-i, y.length-j)
            if not anchor_matches(self.sample, x, i, y, j, take, 0):
                return False
            left, right, length = left+take, right+take, length-take
        return True

    def common(self, x, y, cap, direction):
        """Common extension starting at x,y or ending immediately before them."""
        lo, hi = 0, cap+1
        while hi-lo > 1:
            mid = (lo+hi)//2
            delta = -mid if direction < 0 else 0
            if self.equal(x+delta, y+delta, mid):
                lo = mid
            else:
                hi = mid
        return lo

    def extend(self, hits, u, v, h):
        """Retain full matches among the matches of prefix segment [u,v)."""
        if hits is None:
            return None
        a, b, d = hits
        if a != b:
            # [u,v) and [u+a,v+b) are d-periodic. Compute maximal
            # extensions of these intervals in the prefix and in the text.
            assert d <= v-u
            p = self.common(v, v-d, h-v, 1)
            t = self.common(v+b, v+b-d, self.length-v-b, 1)
            stop = b+t-p
            hits = hits.clip(stop if p < h-v else a, stop)
            if hits is None:
                return None
            p = self.common(u, u+d, u, -1)
            t = self.common(u+a, u+a+d, u+a, -1)
            start = a+p-t
            hits = hits.clip(start, start if p < u else b)
            if hits is None:
                return None
        if hits.first == hits.last and not self.equal(0, hits.first, h):
            return None
        return hits

    def matches(self, w):
        """All starts 1..h matching the length-h prefix in this length-2h word."""
        if len(self.blocks) == 1:
            return self.blocks[0].matches(w)
        h = self.length//2
        assert self.length == 2*h and h > 0
        span = max(1, h//(4*len(self.blocks)))
        groups = []
        for low in range(1, h+1, span):
            high = min(h, low+span-1)
            if low == high:
                if self.equal(0, low, h):
                    groups.append(Progression(low, low))
                continue
            # Overlay the block boundaries for the first shift. Trim the
            # longest common piece so it also fits the last shift.
            cuts = [0, h]
            for i in self.starts:
                if 0 < i < h:
                    cuts.append(i)
                if low < i < low+h:
                    cuts.append(i-low)
            cuts.sort()
            u, end = max(zip(cuts, cuts[1:]), key=lambda pair: pair[1]-pair[0])
            width = high-low
            v = end-width
            x, i = self.locate(u)
            y, j = self.locate(u+low)
            hits = anchor_matches(self.sample, x, i, y, j, v-u, width)
            if hits:
                groups.append(self.extend(hits.shift(low), u, v, h))
        return combine(groups)


def schedule(initial, fixed=None):
    if fixed is not None:
        yield from candidates(initial, fixed)
        return
    budget = initial
    while True:
        for _ in range(budget):
            for stride in range(1, isqrt(budget)+1):
                yield stride, budget
        budget *= 2


class Pieces(History):
    """Keep earlier models frozen and learn a fresh stride on each new segment."""

    def __init__(self, sample, initial, fixed):
        self.sample = sample
        self.start = 0
        self.closed = []
        self.options = schedule(initial, fixed)
        self.model = Model(sample.w, *next(self.options))

    def data(self, ticks):
        tail = self.model.data(ticks-self.start)
        return Segments(self.sample, self.closed+[tail])

    def accept(self, ticks, trials, good, literal):
        self.model.accept(ticks-self.start, trials, good, literal)
        if self.model.budget is None or self.model.charges <= self.model.budget:
            return
        end = ticks+good+int(literal is not None)
        self.closed.append(self.model.data(end-self.start))
        self.start = end
        self.model = Model(self.sample.w, *next(self.options))


class Piecewise(Strides):
    history = Pieces
