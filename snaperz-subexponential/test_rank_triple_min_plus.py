"""Planar propagation and translated reflected triple factors."""

from itertools import accumulate, combinations, pairwise, product
from math import inf
from random import Random

from rank_triple_stream import crossing
from test_rank_block_mass import lap


def heights(x):
    return [
        p + bool(x[i]) - i - 1
        for i, p in enumerate(accumulate(x, initial=0))
        if i < len(x)
    ]


def update(values, left, triples, parity):
    result = [values[0] + left]
    for j, bit in enumerate(triples, 1):
        height = values[j] + bit
        if not bit and (parity + j) % 2:
            height = min(height, result[-1])
        result.append(height)
    return result


def test_native_recurrence():
    for n in range(4, 29, 2):
        rows = lap(n)
        old = heights(rows[0])[1:]
        for t, (x, y) in enumerate(pairwise([*rows, rows[0]])):
            triples = [crossing(x, i) == 1 for i in range(2, n)]
            old = update(old, crossing(x, 1), triples, t + 1)
            assert old == heights(y)[1:]


def comparisons(row, bound):
    return (
        [x < inf for x in row],
        [
            (delta > level) - (delta < level)
            for x, y in combinations(row, 2)
            if x < inf and y < inf
            for delta in (x - y,)
            for level in range(-bound, bound + 1)
        ],
    )


def test_common_exceptional_ticks():
    # Allow arbitrary gate schedules, including those with no physical row.
    random = Random(838)
    width, bound = 4, 2
    pairs = list(combinations(range(width), 2))
    clean = dirty = 0
    for _ in range(20):
        states = [[0 if j == i else inf for j in range(width)] for i in range(width)]
        costs = [row[-1] for row in states]
        for t in range(120):
            left = random.randrange(-1, 2)
            triples = [random.randrange(2) for _ in range(width - 1)]
            states = [update(row, left, triples, t) for row in states]
            new = [row[-1] for row in states]
            for i, j in pairs:
                if costs[i] < inf:
                    assert costs[j] < inf
                    assert new[i] - new[j] <= costs[i] - costs[j]
            changes = set()
            for initial in product(range(bound + 1), repeat=width):
                before = min(costs[i] + initial[i] for i in range(width))
                after = min(new[i] + initial[i] for i in range(width))
                changes.add(after - before)
            if comparisons(costs, bound) == comparisons(new, bound):
                assert len(changes) == 1
                clean += 1
            dirty += len(changes) > 1
            costs = new
    assert clean and dirty


def test_reflected_translation():
    different = 0
    for n in (16, 20, 24, 28):
        rows = lap(n)
        p = len(rows)
        margin = n + 3
        k = 3
        for i in range(2, n - 1):
            v = bytes(crossing(x, i) + n for x in rows)
            doubled = v * 2
            seen = {}
            for start, x in enumerate(rows):
                key = doubled[start : start + margin + k]
                mass = sum(x[:i]) + bool(x[i])
                t = start + margin
                s, base = seen.setdefault(key, (t, mass))
                c = mass - base
                if c:
                    for u in range(k):
                        bit = v[(-s - u) % p] == n + 1
                        assert bit == (v[(-t - u + c) % p] == n + 1)
                        different += bit != (v[(-t - u) % p] == n + 1)
    assert different > 0
