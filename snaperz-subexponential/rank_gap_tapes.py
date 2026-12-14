"""Recover the independent right components on productive leaf intervals."""

import argparse
from math import comb
from typing import NamedTuple

from rank_cover import contacts, step
from rank_gap_extract import Builder, Merged, Sample
from rank_gap_leaves import ordered
from rank_gap_root import graph


class Piece(NamedTuple):
    """Fixed site offset and first normalized output of an autonomous part."""
    site: int
    row: tuple

    def rows(self, cap):
        """One copy up to cap, stopping before a repeated initial row."""
        x = self.row
        for _ in range(cap):
            yield x
            x = step(x)
            if x == self.row:
                return

    def bound(self, length):
        w = len(self.row)
        return min(length, comb(2*w, w)//(w+1))


class Layout:
    """One representative time window per type, using only ordered lists."""

    def __init__(self, children, sinks):
        self.children = children
        self.sinks = sinks
        lengths = {}
        self.span = {}
        by_width = sorted(children, key=lambda x: len(x.row))
        for v in by_width:
            kids = children[v]
            k = id(kids)
            if k not in lengths:
                lengths[k] = sum(self.span[x] for x in kids) or 1
            self.span[v] = lengths[k]
        self.start = {}

        def place(group, tick):
            for x in group:
                self.start.setdefault(x, tick)
                tick += self.span[x]
            return tick

        self.period = place(sinks, 1)-1
        used = set()
        for v in reversed(by_width):
            kids = children[v]
            if kids and id(kids) not in used:
                used.add(id(kids))
                place(kids, self.start[v])

    def times(self):
        return {t for v, s in self.start.items() if v.cut > 1
                for t in (s, s+self.span[v]-1)}

    def pieces(self, read):
        """Sample endpoints only. Split even the right strip at its free cuts."""
        result = {}
        for v, s in self.start.items():
            a, b = v.cut, len(v.row)
            if a == 1:
                continue
            begin = read(s).row
            last = read(s+self.span[v]-1).last
            assert begin[a] == v.row[a-1]+1 and last[a] < s
            assert b == len(begin) or last[b] < s
            group = []
            left = a
            for i in range(a+1, b+1):
                if i == b or last[i] < s:
                    q = begin[left]
                    row = tuple(x-q for x in begin[left:i])
                    assert all(x <= j for j, x in enumerate(row))
                    group.append(Piece(q, row))
                    left = i
            result[v] = tuple(group)
        return result

    def expand(self, pieces):
        """Small-instance check. Materialize distinct tapes, then expand the lap."""
        words = {}
        for v in sorted(self.children, key=lambda x: len(x.row)):
            if v.cut == 1:
                words[v] = (v.row,)
                continue
            left = (row for x in self.children[v] for row in words[x])
            blocks = [(piece.site, tuple(piece.rows(self.span[v]))) for piece in pieces[v]]
            words[v] = tuple(row+tuple(q+x for q, cycle in blocks
                                       for x in cycle[i % len(cycle)])
                             for i, row in enumerate(left))
        return tuple(row for v in self.sinks for row in words[v])


def indexed(n):
    source = Builder(Merged(n))
    lists = source.build(n).prune()
    layout = Layout(*ordered(lists.children(), n, lists.sinks))
    return layout, layout.pieces(source.read)


def scanned(n):
    """For measurements use two linear scans with space independent of p."""
    layout = Layout(*ordered(graph(n)[0], n))
    wanted = layout.times()
    samples = {}
    row = (0,)*n
    last = [0]*n
    for t in range(1, max(wanted, default=0)+1):
        row = step(row)
        mask = contacts(row)
        for a in range(1, n):
            if mask >> a & 1:
                last[a] = t
        if t in wanted:
            samples[t] = Sample(row, tuple(last))
    return layout, layout.pieces(samples.__getitem__)


def statistics(layout, pieces):
    peak, rows, width, length = 1, 0, 0, 0
    bound = 1
    for v, group in pieces.items():
        size = layout.span[v]
        for piece in group:
            bound = max(bound, piece.bound(size))
            cost = sum(1 for _ in piece.rows(size))
            rows += cost
            if cost > peak:
                peak, width, length = cost, len(piece.row), size
    return (layout.period, len(layout.span), len(layout.times()), bound,
            peak, width, length, rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    parser.add_argument("--indexed", action="store_true")
    args = parser.parse_args()
    print("n period M samples bound peak width length rows")
    for n in args.width:
        method = indexed if args.indexed else scanned
        print(n, *statistics(*method(n)), flush=True)
