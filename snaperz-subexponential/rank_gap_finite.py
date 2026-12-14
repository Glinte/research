"""Chronological prefix graphs of finite connected particle histories."""

import argparse
from typing import NamedTuple

from rank_cover import contacts
from rank_gap_root import Event
from rank_gap_tapes import Layout, Piece, scanned


class Vertex(NamedTuple):
    cut: int
    row: tuple
    kind: str  # first contact, ordinary contact, or final queue


def finite(first, length):
    """Scan once, stopping before a repeated initial row.

    The returned layout expands to this shortened word. Repeat it up to
    length to recover the input. All cuts must meet within the input.
    """
    return _scan(first, length, pooled=False)[:3]


def _scan(first, length, *, pooled):
    n = len(first)
    if (length < 1 or n < 2 or first[0] != 0
            or any(not first[i-1] <= first[i] <= i for i in range(1, n))):
        raise ValueError("need a Catalan start of width at least two and positive length")
    pending = [[] for _ in range(n+1)]
    last = [0]*(n+1)
    rows = list(Piece(0, first).rows(length))
    if pooled and len(rows) < length:
        rows += rows[:length-len(rows)]
    masks = []
    rules = {}
    prefixes = set()
    ages = {}
    latest = [0]*(n+1)
    for t, row in enumerate(rows, 1):
        mask = contacts(row)
        masks.append(mask)
        before = last.copy()
        for a in range(1, n):
            if mask >> a & 1:
                last[a] = t
        old = now = t
        for a in range(1, n):
            old = min(old, before[a])
            now = min(now, last[a])
            if max(old, last[a+1]) < now:
                prefixes.add(row[:a+1])
        for a in range(n-1, 0, -1):
            if last[a] != t or (a != 1 and not pending[a]):
                continue
            b = a+1
            while last[b] > before[a]:
                b += 1
            v = Vertex(a, row[:b], "ordinary" if before[a] else "first")
            group = tuple(pending[a])
            if rules.setdefault(v, group) != group:
                raise AssertionError("children depend on occurrence")
            latest[b] = t if a == 1 else latest[a]
            event = Event(a, v.row)
            if ages.setdefault(event, t-latest[b]) != t-latest[b]:
                raise AssertionError("leaf age depends on clipping")
            pending[a] = []
            pending[b].append(v)
    if min(last[1:n]) == 0:
        raise ValueError("not connected on this interval")
    for a in range(n-1, 1, -1):
        if pending[a]:
            v = Vertex(a, rows[-1], "final")
            rules[v] = tuple(pending[a])
            pending[n].append(v)

    layout = Layout(rules, tuple(pending[n]))
    pieces = {}
    boundary = n
    tails = set()
    for v, s in layout.start.items():
        if v.cut == 1:
            continue
        left, b = v.cut, len(v.row)
        length = layout.span[v]
        if pooled and v.kind == "final":
            # Final vertices occur in decreasing rank order among sinks.
            b, boundary = boundary, left
            length = len(rows)-s+1
        seen = 0
        for mask in masks[s-1:s-1+length]:
            seen |= mask
        assert not seen & (1 << left | 1 << b)
        row = rows[s-1]
        group = []
        for right in range(left+1, b+1):
            if not (seen >> right & 1):
                q = row[left]
                group.append(Piece(q, tuple(x-q for x in row[left:right])))
                left = right
        if pooled and v.kind == "final":
            tails.update((p.row, length) for p in group if len(p.row) > 1)
        else:
            pieces[v] = tuple(group)
    return layout, pieces, prefixes, ages, tails


def descendants(layout, pieces):
    """Distinct nonsingleton inputs to the next level of the partition."""
    return {(p.row, layout.span[v])
            for v, group in pieces.items() for p in group if len(p.row) > 1}


def levels(layout, pieces):
    """Report one row for each nonempty level below a supplied graph."""
    frontier = descendants(layout, pieces)
    while frontier:
        below = set()
        width = size = events = prefixes = 0
        for row, length in frontier:
            child, blocks, endpoints = finite(row, length)
            below.update(descendants(child, blocks))
            width = max(width, len(row))
            size = max(size, child.period)
            events = max(events, len(child.children))
            prefixes = max(prefixes, len(endpoints))
        yield len(frontier), width, size, events, prefixes
        frontier = below


def pool(layout, pieces):
    """Pool true marks over normalized histories, largest width first.

    Start at the ordinary packed root. The root needs no terminal grouping.
    """
    n = len(layout.sinks[0].row)
    marks = [{} for _ in range(n+1)]
    inputs = [set() for _ in range(n+1)]

    def remember(v, size, group):
        y = Event(v.cut, v.row)
        table = marks[len(v.row)]
        if y not in table or size > table[y][0]:
            table[y] = size, group

    for v, size in layout.span.items():
        remember(v, size, pieces.get(v, ()))
    for width in range(n, 1, -1):
        for row, cap in inputs[width]:
            child, blocks, _, _, tails = _scan(row, cap, pooled=True)
            for v, size in child.span.items():
                if v.kind != "final":
                    remember(v, size, blocks.get(v, ()))
            for x, length in tails:
                inputs[len(x)].add((x, length))
        for length, group in marks[width].values():
            for item in group:
                if len(item.row) > 1:
                    inputs[len(item.row)].add((item.row, length))
    return {v for table in marks for v in table}, sum(map(len, inputs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    parser.add_argument("--pool", action="store_true")
    args = parser.parse_args()
    print("n M Y inputs" if args.pool else
          "n depth inputs max_width max_rows max_events max_prefixes")
    for n in args.width:
        root, groups = scanned(n)
        if args.pool:
            alphabet, count = pool(root, groups)
            print(n, len(root.span), len(alphabet), count, flush=True)
        else:
            for depth, stats in enumerate(levels(root, groups), 1):
                print(n, depth, *stats, flush=True)
