"""Discover a weighted decision diagram for the static phase of each row.

An accepted state has cost t exactly when its first occurrence is I^t R.
All missing states have cost infinity. See phase-rows.md.
"""

from dataclasses import dataclass, field
from functools import cache
from math import inf
from typing import NamedTuple


@dataclass(eq=False)
class Node:
    arcs: dict = field(default_factory=dict)


END = Node()


class Edge(NamedTuple):
    cost: int
    node: Node


def normalize(arcs):
    """Make the least cost of an accepted suffix zero at this node."""
    m = min(e.cost for e in arcs.values())
    return Edge(m, Node({a: Edge(e.cost-m, e.node) for a, e in arcs.items()}))


def evaluate(start, row):
    price = 0
    for symbol in row:
        if start is None:
            return inf
        price += start.cost
        start = start.node.arcs.get(symbol)
    if start is None or start.node is not END:
        return inf
    return price + start.cost


def differences():
    """Least cost on either side at a suffix on which two diagrams disagree."""
    @cache
    def diff(a, b):
        if a is b:
            return inf
        best = inf
        for symbol in a.arcs.keys() | b.arcs.keys():
            x = a.arcs.get(symbol)
            y = b.arcs.get(symbol)
            if x is None:
                d = y.cost
            elif y is None:
                d = x.cost
            elif x.cost != y.cost:
                d = min(x.cost, y.cost)
            else:
                d = x.cost + diff(x.node, y.node)
            best = min(d, best)
        return best
    return diff


def learn(start, cutoff):
    """Use only the events strictly before cutoff.

    On this prefix each time must belong to at most one word. All accepted
    words have the same length. At each depth keep the earliest prefix for
    each class distinguished so far. The last layer goes to END.
    """
    if start is None or start.cost >= cutoff:
        return None
    if start.node is END:
        return start
    result = Edge(start.cost, Node())
    current = [(start.cost, start.node, result.node)]
    diff = differences()
    while current:
        grid = []
        for m, source, copy in current:
            for symbol, e in source.arcs.items():
                if m + e.cost < cutoff:
                    grid.append((m+e.cost, e, copy, symbol))
        following = []
        for time, e, copy, symbol in sorted(grid, key=lambda a: a[0]):
            if e.node is END:
                dest = END
            else:
                for _, other, dest in following:
                    if diff(e.node, other) >= cutoff-time:
                        break
                else:
                    dest = Node()
                    following.append((time, e.node, dest))
            copy.arcs[symbol] = Edge(e.cost, dest)
        current = following
    diff.cache_clear()
    return result


def advance(start, root):
    """Return G(root)=0 and G(x)=1+H(Ax) otherwise, for H given by start."""
    @cache
    def tails(node):
        # Map each possible incoming sweep carrier c to a diagram for
        # the unread cells to its right. Invert each gate at its output.
        layer = {}
        for a, e in node.arcs.items():
            if e.node is END:
                return node.arcs
            for d, tail in tails(e.node).items():
                if a == 0:
                    c, b = 0, d
                elif d == 0:
                    c, b = 1, a-1
                else:
                    c, b = a+1, d-1
                layer.setdefault(c, {})[b] = Edge(e.cost + tail.cost, tail.node)
        return {c: normalize(arcs) for c, arcs in layer.items()}

    def reset(i, edge):
        if i == len(root):
            return Edge(0, END)
        arcs = {} if edge is None else {
            a: Edge(edge.cost+e.cost, e.node) for a, e in edge.node.arcs.items()
        }
        arcs[root[i]] = reset(i+1, arcs.get(root[i]))
        return Edge(0, Node(arcs))

    moved = None
    if start is not None:
        e = normalize(tails(start.node))
        moved = Edge(1 + start.cost + e.cost, e.node)
        tails.cache_clear()
    return reset(0, moved)


def widths(start):
    sizes = []
    layer = set() if start is None else {start.node}
    while layer:
        sizes.append(len(layer))
        layer = {e.node for u in layer for e in u.arcs.values()}
    return tuple(sizes)


def totals(start):
    """Count accepted paths and paths with last symbol one."""
    @cache
    def visit(node):
        length = hits = 0
        for symbol, e in node.arcs.items():
            if e.node is END:
                length += 1
                hits += symbol == 1
            else:
                d, m = visit(e.node)
                length += d
                hits += m
        return length, hits

    answer = visit(start.node)
    visit.cache_clear()
    return answer


class Result(NamedTuple):
    period: int
    visits: int
    epsilon: int
    pulses: int
    corrections: tuple
    diagram: Edge


def packed(n):
    if n < 1:
        raise ValueError("positive width required")
    root = (n,) + (0,)*(n-1)
    current = None
    errors = []
    while True:
        candidate = advance(current, root)
        if current is None:
            t = 0
        else:
            diff = differences()
            t = diff(current.node, candidate.node)
            diff.cache_clear()
        if t == inf:
            period, visits = totals(current)
            eps = visits % 2 if n > 1 else 0
            return Result(period, visits, eps, (1+eps)*period-n+1, tuple(errors), current)
        errors.append(t)
        current = learn(candidate, t+1)
