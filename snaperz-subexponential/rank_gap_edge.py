"""Retarget first covers away from the edge or project their penultimate rows."""

import argparse
from collections import defaultdict
from typing import NamedTuple

from rank_cover import contacts, step
from rank_gap_forest import Forest, normalize
from rank_gap_root import Event
from rank_gap_word import previous


class Projection(NamedTuple):
    left: tuple
    right: tuple
    rows: tuple


def groups(forest, d):
    """Groups for G with a designated cut in the first or last d cuts."""
    if d < 1:
        raise ValueError("use a positive edge size")
    for links in forest.children.values():
        local = defaultdict(list)
        for link in links:
            v = link.event
            w = len(v.row)
            if w >= 2*d+2 and min(v.cut, w-v.cut) <= d:
                _, a, site = forest.first[v]
                scale = forest.span[v].bit_length()-1
                local[a, w, v.cut, site, scale].append(v)
        for label, members in local.items():
            yield label, tuple(sorted(members, key=forest.first.get))


def project(v, span, d):
    """Return all late interior cuts, otherwise a proper central history."""
    w = len(v.row)
    if d < 1 or w < 2*d+2 or span < 1:
        raise ValueError("need a nonempty interior and positive span")
    x = v.row
    late = contacts(x)
    backward = []
    for _ in range(span-1):
        x = previous(x)
        backward.append(x)
        late &= ~contacts(x)
    assert late >> v.cut & 1
    inside = tuple(i for i in range(d+1, w-d) if late >> i & 1)
    if inside:
        return inside, None
    l = max((i for i in range(1, d+1) if late >> i & 1), default=0)
    k = next((i for i in range(w-d, w) if late >> i & 1), w)
    rows = tuple(normalize(row[l:k]) for row in reversed(backward))
    return (), Projection(backward[0][:l], normalize(backward[0][k:]), rows)


def split(forest, members, d):
    """Skip the first witness. Check all retargetings and group projections."""
    retargeted = defaultdict(list)
    projected = defaultdict(dict)
    start = forest.first[members[0]][0]-forest.span[members[0]]
    for v in members[1:]:
        t, a, _ = forest.first[v]
        inside, piece = project(v, forest.span[v], d)
        if inside:
            for c in inside:
                other = Event(c, v.row)
                assert forest.first[other][:2] == (t, a)
                assert forest.span[v] <= forest.span[other] < t-start
                retargeted[c].append(other)
        else:
            projected[piece.left, piece.right][v] = piece.rows
    return retargeted, projected


def packing(table):
    """Greedy disjoint sets of projected rows."""
    seen = set()
    for v, history in table.items():
        if seen.isdisjoint(history):
            yield v
            seen.update(history)


def cycles(table):
    """Partition a packing by isolated orbit. Traverses each such orbit once."""
    pending = {table[v][-1]: v for v in packing(table)}
    while pending:
        start, vertex = pending.popitem()
        group = [vertex]
        row = step(start)
        period = 1
        while row != start:
            if row in pending:
                group.append(pending.pop(row))
            row = step(row)
            period += 1
        yield period, tuple(group)


def report(forest, d):
    best = None
    for label, members in groups(forest, d):
        if len(members) <= 1:
            continue
        moved, cohorts = split(forest, members, d)
        remaining = sum(map(len, cohorts.values()))
        single = max((len(tuple(packing(tab))) for tab in cohorts.values()), default=0)
        record = remaining, single, len(members), label, max(map(len, moved.values()), default=0)
        if best is None or record > best:
            best = record
    return best


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    parser.add_argument("--edges", type=int, nargs="+", default=[1, 2, 4])
    parser.add_argument("--prefix", action="store_true")
    args = parser.parse_args()
    for n in args.width:
        graph = Forest(n, prefix=args.prefix)
        for depth in args.edges:
            print(n, depth, report(graph, depth))
