"""Chronological grammar and intrinsic retiming of productive prefix events."""

import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import groupby

from rank_cover import contacts, step
from rank_gap_root import Event, graph


def ordered(children, n):
    """The root scanner emits simultaneous contacts in ascending cut order.

    Equal row labels coincide in time within one list, and also among sinks.
    """
    def reorder(nodes):
        return tuple(v for _, group in groupby(nodes, key=lambda x: x.row)
                     for v in reversed(list(group)))
    sinks = reorder(x for x in children if len(x.row) == n)
    return {x: reorder(kids) for x, kids in children.items()}, sinks


class Grammar:
    """Retime each event to its last leaf, keeping the highest one there.

    Each segment stores (full word, word without its final letter).
    Terminals are Event objects, 0 is empty, positive integers are joins.
    """
    def __init__(self, children, sinks):
        self.joins = [None]
        self.expansions = {}
        by_cut = defaultdict(list)
        for node in children:
            by_cut[node.cut].append(node)
        for cut in sorted(by_cut):
            owner = {}
            for v in sorted(by_cut[cut], key=lambda v: len(children[v])):
                kids = children[v]
                parts = []
                i = 0
                while i < len(kids):
                    child = kids[i]
                    length, segment = owner.get(child, (1, self.expansions[child]))
                    parts.append(segment)
                    i += length
                joined = self.combine(parts)
                for child in kids:
                    owner[child] = (len(kids), joined)
                prefix = joined[1]
                self.expansions[v] = self.join(prefix, v), prefix
        self.start, _ = self.combine(self.expansions[x] for x in sinks)

    def join(self, left, right):
        if not (left and right):
            return left or right
        self.joins.append((left, right))
        return len(self.joins)-1

    def combine(self, parts):
        full = short = 0
        for word, prefix in parts:
            short = self.join(full, prefix)
            full = self.join(full, word)
        return full, short

    def letters(self):
        stack = [self.start]
        while stack:
            symbol = stack.pop()
            if isinstance(symbol, Event):
                yield symbol
            else:
                left, right = self.joins[symbol]
                stack.extend((right, left))


@lru_cache(maxsize=32)
def cycle(row):
    """A literal isolated orbit. Each internal cut must meet somewhere."""
    data = [row]
    x = step(row)
    while x != row:
        data.append(x)
        x = step(x)
    return tuple(data)


def leaf_path(orbit, t):
    """Return pairs of (cut, absolute output time) along one leaf's path."""
    n = len(orbit[0])
    p = len(orbit)
    past, future = {}, {}
    for sign, times in ((-1, past), (1, future)):
        for i in range(p):
            s = t + sign*i
            mask = contacts(orbit[s % p])
            for a in range(1, n):
                if mask >> a & 1:
                    times.setdefault(a, s)
            if len(times) == n-1:
                break
        if len(times) < n-1:
            raise ValueError("the isolated cycle is disconnected")
    path = [(1, t)]
    start = end = t
    for a in range(2, n):
        if past[a] < start and future[a] > end:
            path.append((a, future[a]))
            start, end = past[a]+1, future[a]
    return path


def retimed(orbit, t):
    """Last event on the t-path not shared with the following leaf."""
    path = leaf_path(orbit, t)
    following = set(leaf_path(orbit, t+1))
    for i in range(len(path)-1, -1, -1):
        a, u = path[i]
        if (a, u) not in following:
            width = path[i+1][0] if i+1 < len(path) else len(orbit[0])
            return Event(a, orbit[u % len(orbit)][:width])
    raise AssertionError("cut-one events never coincide")


@lru_cache(maxsize=16384)
def leaf_row(event):
    """Return the prefix row at the final leaf using just the event type."""
    a, y = event
    if a == 1:
        return y
    orbit = cycle(y)
    for age in range(1, len(orbit)):
        x = orbit[-age]
        if contacts(x) >> a & 1:
            break
        if (a, 0) in leaf_path(orbit, -age):
            return x
    raise AssertionError("event has no leaf")


def replay(segment):
    """Use only the first widest letter, its offset, and the length."""
    i = max(range(len(segment)), key=lambda j: len(segment[j].row))
    orbit = cycle(leaf_row(segment[i]))
    return tuple(retimed(orbit, j-i) for j in range(len(segment)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="+", type=int)
    parser.add_argument("--cap", type=int, default=2_000_000)
    args = parser.parse_args()
    print("n period nodes joins letters")
    for n in args.widths:
        children, hits = graph(n, args.cap)
        grammar = Grammar(*ordered(children, n))
        p = sum(k for v, k in hits.items() if v.cut == 1)
        print(n, p, len(children), len(grammar.joins)-1, len(set(grammar.letters())), flush=True)
