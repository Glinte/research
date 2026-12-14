"""Check agreement after a visible birth without any common initial counts."""

from collections import Counter, defaultdict
from itertools import pairwise

from snaperz import states
from test_rank_clock_predict import adjusted, cycle


def compare(orbits):
    groups = defaultdict(list)
    counts, charges, successor, outputs = [], [], [], []
    for rows in orbits:
        n = len(rows[0])
        masses = [None] + [adjusted(rows, i) for i in range(1, n)]
        for r in range(7, n):
            start = len(counts)
            strip = masses[r - 6 : r + 1]
            for t, x in enumerate(rows):
                nxt = (t + 1) % len(rows)
                after = rows[nxt]
                c = tuple(b[t] - a[t] for a, b in pairwise(strip))
                u = tuple(w[nxt] - w[t] for w in strip)
                y = tuple(w[t] - sum(x[: r - 6 + i]) for i, w in enumerate(strip))
                if not x[r - 2] and after[r - 2]:
                    groups[2, c, u].append(len(counts))
                if not x[r - 3] and after[r - 3] and (after[r - 3] > 1 or after[r - 2]):
                    second = tuple(w[(nxt + 1) % len(rows)] - w[nxt] for w in strip)
                    groups[3, c, u, second].append(len(counts))
                counts.append(y)
                charges.append(u)
                successor.append(start + nxt)
                outputs.append(y[-1])

    stats = Counter()
    seen, pending = set(), []
    for key, positions in groups.items():
        distance = key[0]
        if len(positions) < 2:
            continue
        if len({counts[t] for t in positions}) > 1:
            stats[distance, "varying"] += 1
        if len({counts[successor[t]][6 - distance] for t in positions}) > 1:
            stats[distance, "unequal"] += 1
        for _ in range(distance - 1):
            assert len({outputs[t] for t in positions}) == 1
            positions = [successor[t] for t in positions]
        pending.append(frozenset(positions))
    while pending:
        group = pending.pop()
        if group in seen:
            continue
        seen.add(group)
        assert len({outputs[t] for t in group}) == 1
        split = defaultdict(list)
        for t in group:
            split[charges[t]].append(successor[t])
        pending.extend(frozenset(part) for part in split.values() if len(part) > 1)
    return stats


def sample():
    for n in range(8, 11):
        seen = set()
        for x in states(n):
            if x not in seen:
                orbit = cycle(x)
                seen.update(orbit)
                yield orbit
    for n in (12, 16, 21, 22, 27, 28):
        yield cycle((n,) + (0,) * (n - 1))


def test_visible_births():
    stats = compare(sample())
    for distance in (2, 3):
        assert stats[distance, "varying"]
        assert stats[distance, "unequal"]


def test_second_transition_needed():
    rows = cycle((16,) + (0,) * 15)
    strip = [adjusted(rows, i) for i in range(3, 10)]
    for t, value in ((21, 1), (151, 3)):
        assert tuple(b[t] - a[t] for a, b in pairwise(strip)) == (6, -4, 2, 0, 2, 4)
        assert tuple(w[t + 1] - w[t] for w in strip) == (0, 0, 0, 2, 0, 0, 0)
        assert strip[-1][t] - sum(rows[t][:9]) == value
