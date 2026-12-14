"""Build the prefix event graph with random access to rows and last contacts."""

import argparse
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from typing import NamedTuple

from carry_return_activation import TimedMerge, positions
from local_history import Local
from rank_gap_root import Event


class Sample(NamedTuple):
    row: tuple
    last: tuple

    def floor(self, width):
        return min(self.last[1:width])


def from_sites(row, last):
    """Last contact through the current output, with cut zero unused."""
    cuts = [0]
    for x, y in zip(row, row[1:]):
        cuts.append(min(last[x:y+1]))
    return Sample(row, tuple(cuts))


class Merged:
    """Lazy ordinary powers. No period is needed to set the upper limit."""

    def __init__(self, n):
        self.table = TimedMerge()
        self.start = (0,)*n
        self.limit = 4**n

    def __call__(self, t):
        part = self.table.advance(self.start, t)
        return from_sites(part.end, part.last)


class Sites:
    """Independent inverse occupancy grammars, with next-positive queries."""

    def __init__(self, n):
        self.table = Local()
        self.limit = self.table.packed(n)["period"]
        # For a support node store the leading zero count, including
        # the whole node when zero. Only support nodes will be queried.
        w = self.table.words
        zero = [0]
        for j in range(1, len(w.size)):
            if w.children[j]:
                a, b = w.children[j]
                zero.append(zero[a]+(zero[b] if zero[a] == w.size[a] else 0))
            else:
                zero.append(int(w.value[j] == 0))
        self.zero = zero

    def __call__(self, t):
        size = len(self.table.histories)
        if not t:
            return Sample((0,)*size, (0,)*size)
        if t == self.limit:
            return Sample((0,)*size, (0,)+(t,)*(size-1))
        w = self.table.words
        offset = self.limit-t-1
        x, last = [], []
        for h in self.table.histories:
            x.append(w.at(h.data, offset)//2)
            # Count zeros starting at offset, without constructing a slice.
            j, pos, tail = h.own, offset, 0
            while w.children[j]:
                a, b = w.children[j]
                if pos < w.size[a]:
                    tail = self.zero[b]+(tail if self.zero[b] == w.size[b] else 0)
                    j = a
                else:
                    pos -= w.size[a]
                    j = b
            last.append(t-(1+tail) if self.zero[j] else t)
        return from_sites(positions(x), last)


@dataclass
class Work:
    probes: int = 0
    high: int = 0
    intervals: int = 0
    levels: int = 0
    reused: int = 0


class Lists:
    """Parents sharing an incoming list refer to the same list index."""

    def __init__(self):
        self.groups = [()]
        self.index = {}
        self.sinks = ()

    def children(self):
        return {v: self.groups[k] for v, k in self.index.items()}

    def prune(self):
        out = Lists()
        copies = {0: 0}
        for v in sorted(self.index, key=lambda x: len(x.row)):
            g = self.index[v]
            if g not in copies:
                kids = tuple(x for x in self.groups[g] if x in out.index)
                copies[g] = len(out.groups) if kids else 0
                if kids:
                    out.groups.append(kids)
            if copies[g] or v.cut == 1:
                out.index[v] = copies[g]
        out.sinks = tuple(v for v in self.sinks if v in out.index)
        return out

    def counts(self):
        """One propagation per shared list, in descending child width."""
        pending = [0]*len(self.groups)
        hits = Counter(self.sinks)
        for v in self.sinks:
            pending[self.index[v]] += 1
        for g in sorted(range(1, len(self.groups)),
                        key=lambda i: -len(self.groups[i][0].row)):
            for child in self.groups[g]:
                hits[child] += pending[g]
                pending[self.index[child]] += pending[g]
        return hits


class Builder:
    """Probe only jumps of prefix minima in a representative of each gap."""

    def __init__(self, source):
        self.work = Work()

        @lru_cache(maxsize=None)
        def read(t):
            self.work.probes += 1
            self.work.high = max(self.work.high, t)
            return source(t)

        self.read = read
        self.limit = source.limit

    def interval(self, b, s, end, root=False):
        """Yield unpruned width-b events on (s,end], with last contact >=s."""
        self.work.intervals += 1
        read = self.read
        t = s
        while t < end:
            level = max(s, read(t).floor(b))
            lo, hi = t, t+1
            while read(hi).floor(b) <= level:
                if hi == end:
                    return
                lo, hi = hi, min(end, t+2*(hi-t))
            while lo+1 < hi:
                mid = (lo+hi)//2
                if read(mid).floor(b) > level:
                    hi = mid
                else:
                    lo = mid
            t = hi
            self.work.levels += 1
            row, last = read(t)
            old = read(t-1).last
            new = min(last[1:b])
            for a in range(1, b):
                if s <= old[a] < new:
                    assert last[a] == t
                    yield Event(a, row[:b]), t
            if root and not row[-1]:
                return

    def build(self, n):
        result = Lists()
        at = {}
        by_width = [[] for _ in range(n+1)]
        shared = {}

        def add(v, t):
            if v not in at:
                at[v] = t
                by_width[len(v.row)].append(v)
            return v

        result.sinks = tuple(add(v, t) for v, t in self.interval(n, 0, self.limit, True))
        if not result.sinks or result.sinks[-1].row[-1] != 0:
            raise ValueError("the time limit did not reach a packed return")
        for width in range(n, 1, -1):
            for v in by_width[width]:
                u, b = at[v], v.cut
                s = self.read(u-1).last[b]
                if u-s == 1:
                    result.index[v] = 0
                    continue
                key = v.row[:b]
                if key in shared:
                    self.work.reused += 1
                else:
                    kids = tuple(add(x, t) for x, t in self.interval(b, s, u-1))
                    shared[key] = len(result.groups) if kids else 0
                    if kids:
                        result.groups.append(kids)
                result.index[v] = shared[key]
        return result


def packed(n, source=Merged):
    if type(n) is not int or n < 2:
        raise ValueError("graph requires at least two particles")
    index = source(n)
    builder = Builder(index)
    full = builder.build(n)
    graph = full.prune()
    hits = graph.counts()
    p = sum(v for x, v in hits.items() if x.cut == 1)
    epsilon = int(p % 2 == 0 and builder.read(p//2).row[-1] == n-1)
    answer = dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)
    return answer, graph, builder.work


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    parser.add_argument("--sites", action="store_true")
    args = parser.parse_args()
    print("n period nodes lists stored edges probes high intervals levels reused")
    for n in args.width:
        answer, graph, work = packed(n, Sites if args.sites else Merged)
        print(n, answer["period"], len(graph.index), len(graph.groups)-1,
              sum(map(len, graph.groups)), sum(map(len, graph.children().values())),
              *vars(work).values(), flush=True)
