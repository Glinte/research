"""Repeated copies of one prefix with periodic strips in a larger leaf interval."""

import argparse
from collections import defaultdict
from math import lcm
from typing import NamedTuple

from rank_cover import step
from rank_gap_tapes import scanned


class Copy(NamedTuple):
    offset: int
    period: int


def period(parts, limit):
    """Primitive period of independent pieces, or zero if it exceeds limit."""
    joint = 1
    for part in parts:
        for i, row in enumerate(part.rows(limit), 1):
            if step(row) == part.row:
                joint = lcm(joint, i)
                break
        else:
            return 0
        if joint > limit:
            return 0
    return joint


def copies(layout, pieces, repeats=1):
    """All (x,z) with at least two x copies and full strip periods fitting.

    Each occurrence starts at the given offset inside z. Only visit a
    narrower child if even the strips already seen fit in its leaf span.
    """
    if type(repeats) is not int or repeats < 1:
        raise ValueError("positive repetition threshold required")
    span = layout.span
    clocks = {z: period(parts, span[z]//repeats) for z, parts in pieces.items()
              if span[z] >= repeats}
    for z in pieces:
        todo = [(z, 0, 1)]
        seen = defaultdict(list)
        while todo:
            u, start, base = todo.pop()
            joint = lcm(base, clocks.get(u, 0))
            if not joint or joint*repeats > span[u]:
                continue
            offset = start
            for x in layout.children[u]:
                if joint*repeats <= span[x]:
                    seen[x].append(Copy(offset, joint))
                    if x in pieces:
                        todo.append((x, offset, joint))
                offset += span[x]
        for x, paths in seen.items():
            if len(paths) >= 2:
                yield (x, z), tuple(sorted(paths))


def outside(layout, pieces):
    """Largest number of distinct right rows at any strict ancestor."""
    best = dict.fromkeys(layout.span, 0)
    for z in reversed(layout.span):
        if z in pieces:
            p = period(pieces[z], layout.span[z]) or layout.span[z]
            for x in layout.children[z]:
                best[x] = max(best[x], best[z], p)
    return best


def align(lower, upper, cap):
    """Find a two by two product with all four strip periods dividing q <= cap."""
    for j, a in enumerate(upper):
        for b in upper[:j]:
            q = lcm(a.period, b.period)
            if q > cap:
                continue
            buckets = defaultdict(list)
            for x in lower:
                options = buckets[x.offset % q]
                for y in options:
                    clock = lcm(q, x.period, y.period)
                    if clock <= cap:
                        return (y, x), (b, a), clock
                options.append(x)
    return None


def products(layout, pairs, repeats=1):
    """One synchronized square per eligible triple of nested vertex types."""
    above = defaultdict(list)
    for (u, z), paths in pairs.items():
        above[u].append((z, paths))
    for (x, u), lower in pairs.items():
        for z, upper in above[u]:
            square = align(lower, upper, layout.span[x]//repeats)
            if square:
                yield (x, u, z), square


def replay(n, cuts, starts, length, clock):
    """Verify a square against the occupancy sweep without building the graph.

    Inputs list one-based output times, changing the first strip fastest.
    """
    from carry_return_activation import positions
    from snaperz import sweep

    a, b, c = cuts
    s, t, u, v = starts
    if not (1 < a < b < c <= n and s > 0 and s+v == t+u
            and 1 <= clock <= length and min(t-s, u-t, v-u) >= length):
        return False
    root = state = (n,)+(0,)*(n-1)
    tick = 0
    prefix = []
    strips = [{}, {}]
    for k, start in enumerate(starts):
        while tick < start-1:
            state = sweep(state)
            tick += 1
            if state == root:
                return False
        words = [[], []]
        for j in range(length):
            state = sweep(state)
            tick += 1
            row = positions(state)
            if any(i < n and row[i]-row[i-1] < 2 for i in cuts):
                return False
            if not k:
                prefix.append(row[:a])
            elif prefix[j] != row[:a]:
                return False
            words[0].append(row[a:b])
            words[1].append(row[b:c])
        for i, word in enumerate(words):
            option = (k >> i) & 1
            if strips[i].setdefault(option, word) != word:
                return False
            if any(step(word[j]) != word[(j+1) % clock] for j in range(length)):
                return False
    return len(set(prefix)) == length and all(w[0][0] != w[1][0] for w in strips)


def census(layout, pieces, repeats=1):
    pairs = dict(copies(layout, pieces, repeats))
    degree = max(map(len, pairs.values()), default=1)
    span = max((layout.span[x] for x, _ in pairs), default=0)
    laps = max((layout.span[x]//sorted(c.period for c in paths)[1]
                for (x, _), paths in pairs.items()), default=0)
    squares = sum(1 for _ in products(layout, pairs, repeats))
    return len(pairs), degree, span, laps, squares


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", type=int, nargs="+")
    parser.add_argument("--repeats", type=int, default=1)
    args = parser.parse_args()
    print("n p pairs max_copies max_span max_laps squares")
    for n in args.widths:
        layout, pieces = scanned(n)
        print(n, layout.period, *census(layout, pieces, args.repeats), flush=True)
