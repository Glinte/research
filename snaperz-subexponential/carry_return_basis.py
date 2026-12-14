"""Cheapest phase discrepancies for unambiguous weighted acyclic automata."""

from dataclasses import dataclass, field
from functools import cache
from math import gcd
from typing import NamedTuple

from snaperz import sweep


@dataclass(eq=False)
class Node:
    """Forward and reverse arcs are indexed by letter and then by neighbor."""

    prefix: tuple | None
    birth: int
    out: dict = field(default_factory=dict)
    back: dict = field(default_factory=dict)

    def connect(self, a, dest, cost):
        if dest in self.out.setdefault(a, {}):
            raise ValueError("parallel arcs")
        self.out[a][dest] = cost
        dest.back.setdefault(a, {})[self] = cost


def conflict(start, end):
    """Return a node and letter admitting two continuations of a common word."""
    @cache
    def overlap(u, v):
        if u is v:
            return True
        return any(overlap(x, y) for a in u.out.keys() & v.out.keys()
                   for x in u.out[a] for y in v.out[a])

    seen = {start}
    pending = [start]
    while pending:
        u = pending.pop()
        if u is end:
            continue
        for a, arcs in u.out.items():
            previous = []
            for v in arcs:
                if any(overlap(v, w) for w in previous):
                    overlap.cache_clear()
                    return u, a
                previous.append(v)
                if v not in seen:
                    seen.add(v)
                    pending.append(v)
    overlap.cache_clear()
    return None


def path(start, end, word):
    """The unique accepting path, with its cost, or None."""
    paths = {start: (0, (start,))}
    for a in word:
        paths = {v: (t+d, p+(v,)) for u, (t, p) in paths.items()
                 for v, d in u.out.get(a, {}).items()}
    return paths.get(end)


def totals(start, end):
    """Number of paths and paths with final letter one."""
    @cache
    def visit(u):
        size = hits = 0
        for a, arcs in u.out.items():
            for v in arcs:
                p, h = (1, int(a == 1)) if v is end else visit(v)
                size += p
                hits += h
        return size, hits

    answer = visit(start)
    visit.cache_clear()
    return answer


def independent(basis, vec):
    """Sparse integer elimination, dividing by content after each pivot."""
    v = vec.copy()
    for col, row in basis.items():
        b = v.get(col, 0)
        if b:
            a = row[col]
            v = {k: a*x for k, x in v.items()}
            for k, x in row.items():
                v[k] = v.get(k, 0)-b*x
            d = gcd(*v.values())
            if not d:
                return False
            v = {k: x//d for k, x in v.items() if x}
    if not v:
        return False
    basis[next(iter(v))] = v
    return True


def gate(c, a, reverse):
    """New carrier and the emitted letter when scanning in either direction."""
    if c is None:
        return a, None
    if reverse:
        if a == 0:
            return 0, c
        return (1, a-1) if c == 0 else (a+1, c-1)
    if c == 0:
        return a, 0
    return (0, a+1) if c == 1 else (a+1, c-1)


def push(vec, letter, price, reverse):
    """Advance counts and summed target minus source costs, retaining a one."""
    result = {None: 1}
    for key, count in vec.items():
        if key is None or key[1]:
            continue
        u = key[0]
        delta = vec.get((u, 1), 0)-price*count
        arcs = u.back if reverse else u.out
        steps = ((u, 0),) if letter is None else arcs.get(letter, {}).items()
        for v, cost in steps:
            result[v, 0] = result.get((v, 0), 0)+count
            result[v, 1] = result.get((v, 1), 0)+delta+cost*count
    return {k: x for k, x in result.items() if x}


class Error(NamedTuple):
    phase: int
    word: tuple
    excess: bool


def first_side(start, end, root, reverse):
    """Compare x and y=A(x), minimizing price(x)+1 or price(y), skipping y=root."""
    if reverse:
        start, end = end, start
    initial = {None: 1, (start, 0): 1, (start, 1): 1 if reverse else -1}
    current = {(start, None, False): [(0, (), initial)]}
    for i in range(len(root)):
        next_layer = {}
        for (u, carrier, different), attempts in current.items():
            basis = {}
            arcs = u.back if reverse else u.out
            for t, word, vec in sorted(attempts, key=lambda x: x[0]):
                if not independent(basis, vec):
                    continue
                for a, options in arcs.items():
                    c, b = gate(carrier, a, reverse)
                    mismatch = a != root[-1-i] if reverse else i > 0 and b != root[i-1]
                    for v, cost in options.items():
                        key = v, c, different or mismatch
                        record = t+cost, word+(a,), push(vec, b, cost, reverse)
                        next_layer.setdefault(key, []).append(record)
        current = next_layer

    best = None
    for (_, carrier, different), attempts in current.items():
        if not different and (reverse or carrier == root[-1]):
            continue
        for t, word, vec in attempts:
            cost = t+int(not reverse)
            if best is not None and best.phase <= cost:
                continue
            final = push(vec, carrier, 0, reverse)
            if final.get((end, 0)) != 1 or final.get((end, 1), 0):
                best = Error(cost, word[::-1] if reverse else sweep(word), reverse)
    return best


def discrepancy(start, end, root):
    """First error of an unambiguous prediction containing the root at time zero."""
    missing = first_side(start, end, root, False)
    excess = first_side(start, end, root, True)
    if missing is None or excess is not None and excess.phase <= missing.phase:
        return excess
    return missing
