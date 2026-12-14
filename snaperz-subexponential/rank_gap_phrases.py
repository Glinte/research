"""Prune first contacts to the fresh phrases at one site of a packed lap."""

import argparse
from array import array
from bisect import bisect_right
from collections import Counter, defaultdict
from functools import cached_property
from itertools import groupby
import sys

from rank_gap_forest import Link, normalize
from rank_gap_profiles import Label, band
from rank_gap_root import Event
from rank_window_arcs import packed


class Lap:
    """One-based outputs. Record contact times to find ancestors on demand."""

    def __init__(self, n):
        if not 2 <= n <= 256:
            raise ValueError("use widths 2 to 256")
        self.n = n
        self.rows = [bytes(n)]
        self.hits = [array('Q', [0]) for _ in range(n+1)]
        for t, row in enumerate(packed(n), 1):
            self.rows.append(bytes(row))
            for i in range(1, n):
                if row[i]-row[i-1] <= 1:
                    self.hits[i].append(t)
        self.period = len(self.rows)-1

    def component(self, start, end, rank):
        """Ranks around zero-based rank on outputs (start,end]."""
        def active(c):
            times = self.hits[c]
            return times[bisect_right(times, end)-1] > start

        a, b = rank, rank+1
        while active(a):
            a -= 1
        while active(b):
            b += 1
        return a, b

    def parent(self, a, b, end):
        """The contact selected by the earlier exterior, if either exists."""
        options = []
        for c in (a, b):
            if 0 < c < self.n:
                times = self.hits[c]
                i = bisect_right(times, end)
                options.append((times[i], c, times[i-1]))
        if options:
            return min(options)


class Pruned:
    """Only real marks occur in children. Direct counts the new phrase leaves."""

    def __init__(self, lap, site, ends):
        self.n = lap.n
        self.first = {}
        self.span = {}
        self.children = {None: []}
        self.direct = Counter()
        self.parents = []
        self.ranks = []
        start = 0

        def ascend(a, b, end):
            contact = lap.parent(a, b, end)
            if contact is None:
                return None
            t, c, s = contact
            lo, hi = lap.component(s, t, c-1)
            row = lap.rows[t]
            v = Event(c-lo, normalize(row[lo:hi]))
            if v in self.first:
                assert self.first[v][:2] == (t, lo)
                return v
            self.first[v] = t, lo, row[c-1]
            self.span[v] = t-s
            self.children[v] = []
            parent = ascend(lo, hi, t)
            u, left = self.first[parent][:2] if parent else (0, 0)
            self.children[parent].append(Link(u-t, lo-left, v))
            return v

        for end in ends:
            if not start < end <= lap.period:
                raise ValueError("invalid phrase ends")
            for t in range(start+1, end+1):
                rank = lap.rows[t].find(bytes([site]))
                if rank >= 0:
                    break
            else:
                raise ValueError("phrase has no occupied tick")
            self.ranks.append(rank)
            v = ascend(*lap.component(start, end, rank), end)
            self.parents.append(v)
            self.direct[v] += 1
            start = end
        for group in self.children.values():
            group.sort()

    @cached_property
    def order(self):
        return sorted(self.span, key=lambda v: len(v.row))+[None]

    @cached_property
    def weights(self):
        z = {}
        for v in self.order:
            z[v] = self.direct[v]+sum(z[e.event] for e in self.children[v])
        return z

    def degree(self):
        return max(self.direct[v]+len(self.children[v]) for v in self.order)

    def rectangles(self, lap, ends):
        """Largest number of disjoint complete phrase blocks in one free rectangle."""
        m = len(ends)
        nxt = [m]*(lap.n+1)
        groups = {}
        best = (0, 0, 0)
        for i in reversed(range(m)):
            start = ends[i-1] if i else 0
            for cut in range(1, lap.n):
                times = lap.hits[cut]
                if times[bisect_right(times, ends[i])-1] > start:
                    nxt[cut] = i
            a = self.ranks[i]
            b, k = a+1, i
            while k < m:
                while nxt[a] <= k:
                    a -= 1
                while nxt[b] <= k:
                    b += 1
                exterior = min(nxt[a], nxt[b])
                key = a, b, exterior
                limit, count = groups.get(key, (m, 0))
                # k is the earliest possible last phrase from this start.
                # From right to left, accept the latest disjoint start.
                if k < limit:
                    groups[key] = i, count+1
                    best = max(best, (count+1, a, b))
                k = exterior
        return best

    def splits(self):
        """Yield each binary profile once per actual top with its best score."""
        at = {}
        for v in self.order[:-1]:
            t, a, site = self.first[v]
            label = Label(a, a+v.cut, a+len(v.row), site, self.span[v].bit_length()-1)
            options = {}
            second = Counter()
            for e in self.children[v]:
                for suffix, score in at.pop(e.event).items():
                    old = options.get(suffix, 0)
                    second[suffix] = max(second[suffix], min(score, old))
                    options[suffix] = max(score, old)
            options[((label, 0),)] = self.weights[v]
            for suffix, score in second.items():
                if score:
                    profile = ((label, 2),)+suffix
                    if band(profile):
                        options[profile] = score
                        yield v, profile, score
            at[v] = options

    def scores(self):
        single = Counter()
        common = Counter()
        near = 0
        groups = defaultdict(list)
        for v, p, score in self.splits():
            groups[p].append(score)
        for p, values in groups.items():
            depth = len(p)-1
            single[depth] = max(single[depth], max(values))
            repeated = max(min(i, x) for i, x in enumerate(sorted(values, reverse=True), 1))
            common[depth] = max(common[depth], repeated)
            top, bottom = p[0][0], p[-1][0]
            if depth == 1 and 2*(top.right-bottom.cut+top.scale-bottom.scale) < bottom.scale:
                near = max(near, repeated)
        return single, common, near


def census(lap, sites):
    z = degree = leaves = marks = retained = 0
    near = 1
    rectangle = (0, 0, 0, 0)
    local = Counter()
    repeated = Counter()
    for j, ends in sites:
        tree = Pruned(lap, j, ends)
        z = max(z, tree.weights[None])
        degree = max(degree, tree.degree())
        leaves = max(leaves, max(tree.direct.values(), default=0))
        marks = max(marks, max(map(len, tree.children.values())))
        retained = max(retained, len(tree.first))
        single, common, p = tree.scores()
        near = max(near, p)
        rectangle = max(rectangle, (*tree.rectangles(lap, ends), j))
        local |= single
        repeated |= common
    return (z, degree, leaves, marks, retained, max(1, local[1]), max(1, local[2]),
            max(1, repeated[1]), max(1, repeated[2]), near, *rectangle)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=argparse.FileType("r"),
                        default=sys.stdin, help="output of rank_gap_novel --phrases")
    args = parser.parse_args()
    print("n p Z E direct real max_retained V_1 V_2 P_1 P_2 P aligned a b site")
    records = (list(map(int, line.split())) for line in args.input)
    for n, rows in groupby(records, key=lambda r: r[0]):
        sites = {j: ends for _, j, *ends in rows}
        if set(sites) != set(range(n)):
            raise ValueError("expected one phrase list for each site")
        lap = Lap(n)
        print(n, lap.period, *census(lap, sites.items()), flush=True)
