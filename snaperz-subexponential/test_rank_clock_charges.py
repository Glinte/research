"""Compare intervals sharing the seven charges and the initial state."""

from collections import Counter, defaultdict
from itertools import pairwise

from snaperz import states
from test_rank_clock_predict import adjusted, cycle, quiet


def check(orbits, r):
    # Pool all the orbits. Index a position by the offset in the pooled list.
    groups = defaultdict(list)
    counts, charges, successor = [], [], []
    for rows in orbits:
        start = len(counts)
        sites = range(r - 6, r + 1)
        masses = [adjusted(rows, i) for i in sites]
        for t, row in enumerate(rows):
            nxt = (t + 1) % len(rows)
            y = tuple(w[t] - sum(row[:i]) for w, i in zip(masses, sites, strict=True))
            c = tuple(v[t] - u[t] for u, v in pairwise(masses))
            groups[c, y].append(start + t)
            counts.append(y)
            charges.append(tuple(w[nxt] - w[t] for w in masses))
            successor.append(start + nxt)

    # Given equal counts at the rightmost site so far, refine by one more
    # charge vector. A repeated set of positions has the same continuations
    # even if it is reached from a different group or after more turns.
    seen = set()
    queue = [frozenset(group) for group in groups.values() if len(group) > 1]
    stats = Counter()
    while queue:
        positions = queue.pop()
        if positions in seen:
            continue
        seen.add(positions)
        children = defaultdict(list)
        for t in positions:
            children[charges[t]].append(successor[t])
        for u, child in children.items():
            if len(child) < 2:
                continue
            assert len({counts[t][-1] for t in child}) == 1
            ambiguous = any(counts[t] != counts[child[0]] for t in child[1:])
            stats[any(u), ambiguous] += 1
            queue.append(frozenset(child))
    return stats


def test_catalan():
    stats = Counter()
    for n in range(8, 11):
        seen, orbits = set(), []
        for x in states(n):
            if x not in seen:
                orbit = cycle(x)
                seen.update(orbit)
                orbits.append(orbit)
        for r in range(7, n):
            stats.update(check(orbits, r))
    assert stats[False, True] and stats[True, True]


def test_packed():
    stats = Counter()
    for n in (16, 21, 22, 27, 28):
        orbit = cycle((n,) + (0,) * (n - 1))
        for r in range(7, n):
            stats.update(check([orbit], r))
    assert stats[True, True]


def test_six_sites():
    a, b = quiet["block"](3), quiet["block"](7)
    histories = [a + b, b + a]
    assert histories[0][0] == histories[1][0]
    for i in range(2, 8):
        assert len({m for rows in histories for m in adjusted(rows, i)}) == 1
    assert len({tuple(sum(x[:7]) for x in rows) for rows in histories}) == 2
