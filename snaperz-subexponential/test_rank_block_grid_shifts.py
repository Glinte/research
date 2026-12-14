"""Recover the target from each of the five allowed pairs of delayed readings."""

from functools import cache
from itertools import combinations, pairwise
from random import Random
from unittest import TestCase

from test_rank_block_mass import lap


def recover(n, offsets, edges, initial, target, k):
    boundaries = sorted({i for e in edges for i in e})
    l, r = boundaries[0], boundaries[-1]
    # Two incident readings give the third side by subtraction.
    if len(boundaries) == 3:
        (a, b), (c, d) = edges
        left, right = edges[a, b], edges[c, d]
        edges = edges.copy()
        if a == c:
            edges[b, d] = {t: right[t]-left[t] for t in left}
        else:
            assert b == d
            edges[a, c] = {t: left[t]-right[t] for t in left}
    m, q = boundaries[-2], boundaries[1]

    @cache
    def mass(i, t):
        if t <= 0:
            return initial[i, t]
        if i == l:
            u = t-offsets[i]
            return mass(m, u+offsets[m]) - edges[l, m][u]
        if i == r:
            u = t-offsets[i]
            return mass(q, u+offsets[q]) + edges[q, r][u]
        if not i % n:
            return i
        a, b, c = (mass(j, t-1) for j in (i-1, i, i+1))
        return b + (a < b) - (b-a)*(b == c)

    return [mass(target+1, t)-mass(target, t) for t in range(k)]


class DelayedGridTests(TestCase):
    def test_all_pairs(self):
        rng = Random(765)
        for n in range(4, 17):
            rows = lap(n)
            for _ in range(35):
                start, t0 = rng.randrange(n), rng.randrange(len(rows))
                cuts = sorted(rng.sample(range(start, start+n), 4))
                a, b, c, d = cuts
                clock = [0]
                for i, j in pairwise(cuts):
                    clock.append(clock[-1] + rng.randrange(i-j+1, j-i))
                offsets = {j: t-min(clock) for j, t in zip(cuts, clock, strict=True)}
                h = max(offsets.values())
                target = rng.randrange(b, c)
                k = rng.randrange(1, 21)

                def prefix(j, t, n=n, rows=rows, t0=t0):
                    cycles, i = divmod(j, n)
                    return cycles*n + sum(rows[(t0+t) % len(rows)][:i])

                initial = {(j, t): prefix(j, t) for j in range(a, d+1) for t in range(-h, 1)}
                expected = [rows[(t0+t) % len(rows)][target % n] for t in range(k)]
                obs = {}
                for i, j in ((a, c), (a, d), (b, c), (b, d)):
                    obs[i, j] = {t: prefix(j, t+offsets[j])-prefix(i, t+offsets[i])
                                 for t in range(-h, k+h)}
                for x, y in combinations(obs, 2):
                    if (x, y) == ((a, d), (b, c)):
                        continue
                    edges = {x: obs[x], y: obs[y]}
                    self.assertEqual(recover(n, offsets, edges, initial, target, k), expected)
