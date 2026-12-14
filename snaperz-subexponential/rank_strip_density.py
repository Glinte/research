"""Audit repeated prefix copies on a marked subset of a literal packed lap."""

from collections import defaultdict
from dataclasses import dataclass, field
from math import prod

from rank_gap_root import Event


@dataclass
class Group:
    """One bottom type with fixed right head and dyadic mark count inside Z."""

    top: Event
    start: int
    top_marks: int
    bottom: Event
    head: int
    level: int
    copies: dict[int, int] = field(default_factory=dict)

    @property
    def label(self):
        return self.top, self.bottom, self.head, self.level

    @property
    def marks(self):
        return sum(self.copies.values())


def paths(layout, rows, marks, d):
    """Yield (marked output, descending tuple of (group, copy start)).

    rows is indexed by outputs 1 through p, with the packed row at 0.
    layout is the ordered productive graph from rank_gap_tapes.
    This check expands the forest, so it can take exponential work.
    """
    n = len(rows[0])
    if not 1 <= d <= n or len(rows) != layout.period + 1:
        raise ValueError("invalid bin width or trajectory length")
    counts = [0] * len(rows)
    for t in marks:
        if not 1 <= t <= layout.period:
            raise ValueError("mark outside lap")
        counts[t] = 1
    for t in range(1, len(counts)):
        counts[t] += counts[t - 1]

    def mass(v, s):
        return counts[s + layout.span[v] - 1] - counts[s - 1]

    def children(group, s):
        for v in group:
            if mass(v, s):
                yield v, s
            s += layout.span[v]

    def choices(v, s, floor):
        if not layout.children[v] or v.cut < floor:
            yield v, s
            return
        for child, start in children(layout.children[v], s):
            yield from choices(child, start, floor)

    def visit(z, t, path):
        floor = ((len(z.row) - 1) // d) * d + 1
        groups = {}
        for x, s in choices(z, t, floor):
            q = rows[s][len(x.row)] if len(x.row) < n else n
            count = mass(x, s)
            key = x, q, count.bit_length() - 1
            if key not in groups:
                groups[key] = Group(z, t, mass(z, t), *key)
            groups[key].copies[s] = count
        for group in groups.values():
            kids = layout.children[group.bottom]
            for s in group.copies:
                current = (*path, (group, s))
                if not kids:
                    yield s, current
                for child, start in children(kids, s):
                    yield from visit(child, start, current)

    for sink, tick in children(layout.sinks, 1):
        yield from visit(sink, tick, ())


def audit(layout, rows, marks, d):
    """Return each endpoint record's exact success probability and largest groups."""
    from fractions import Fraction

    success = defaultdict(Fraction)
    largest = {}
    peak = 0
    for _, path in paths(layout, rows, marks, d):
        record = tuple(g.label for g, _ in path)
        success[record] += Fraction(1, prod(len(g.copies) for g, _ in path))
        for g, _ in path:
            size = len(g.copies)
            if size > peak:
                largest.clear()
                peak = size
            if size == peak:
                largest[id(g)] = g
    return dict(success), list(largest.values())
