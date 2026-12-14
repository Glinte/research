"""Measure the cycles in the extension graphs of two periodic words."""

from argparse import ArgumentParser
from collections import defaultdict
from typing import NamedTuple

from snaperz import sweep


class Growth(NamedTuple):
    depth: int
    joint: int
    incoming: int
    extra: int
    cycles: int
    disconnected: int


def graph_counts(edges):
    """Count excess edges over a forest and components beyond the first."""
    # Connect next letters sharing a left vertex, using one star per vertex.
    parents = {}

    def find(a):
        while a != parents[a]:
            parents[a] = parents[parents[a]]
            a = parents[a]
        return a

    cycles = 0
    for letters in edges:
        it = iter(letters)
        a = next(it)
        parents.setdefault(a, a)
        for b in it:
            parents.setdefault(b, b)
            x, y = find(a), find(b)
            if x == y:
                cycles += 1
            else:
                parents[x] = y
    return cycles, sum(a == b for a, b in parents.items())-1


def growth(incoming, total, limit=None):
    """Yield counts for d < limit, stopping when joint words stop branching."""
    period = len(incoming)
    if not period or period != len(total):
        raise ValueError("Both readings must have the same positive length")
    prefix = [0]*period
    joint = [0]*period
    for d in range(period if limit is None else min(period, limit)):
        prefixes = {}
        pairs = {}
        edges = defaultdict(lambda: defaultdict(set))
        p_next = []
        j_next = []
        for t, (a, u) in enumerate(zip(prefix, joint, strict=True)):
            v = (t+d) % period
            b = incoming[v]
            edges[a][u].add(b)
            p_next.append(prefixes.setdefault((a, b), len(prefixes)))
            j_next.append(pairs.setdefault((u, b, total[v]), len(pairs)))
        n_edges = cycles = disconnected = 0
        for by_joint in edges.values():
            n_edges += sum(map(len, by_joint.values()))
            if len(by_joint) > 1:
                c, loss = graph_counts(by_joint.values())
                cycles += c
                disconnected += loss
        row = Growth(d, len(pairs)-len(set(joint)), len(prefixes)-len(edges),
                     len(pairs)-n_edges, cycles, disconnected)
        assert row.joint == row.incoming + row.extra + row.cycles - row.disconnected
        yield row
        if not row.incoming and not row.joint:
            break
        prefix, joint = p_next, j_next


def packed(n, l, r, reverse=False):
    """Return endpoint and total on one oriented packed lap."""
    if not 0 <= l < r <= n:
        raise ValueError("Expected 0 <= left < right <= width")
    a, u = [], []
    x = root = (n,) + (0,)*(n-1)
    while True:
        a.append(sum(x[:r if reverse else l]))
        u.append(sum(x[l:r]))
        x = sweep(x)
        if x == root:
            break
    if not reverse:
        a = a[:1] + a[:0:-1]
        u = u[:1] + u[:0:-1]
    return a, u


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("width", type=int)
    parser.add_argument("left", type=int)
    parser.add_argument("right", type=int)
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    readings = packed(args.width, args.left, args.right, args.reverse)
    rows = list(growth(*readings, args.limit))
    print("depths", len(rows), "period", len(readings[0]))
    print("cycles", sum(row.cycles for row in rows),
          "last", max((row.depth for row in rows if row.cycles), default=None))
    print("peak", max(rows, key=lambda row: row.cycles, default=None))


if __name__ == "__main__":
    main()
