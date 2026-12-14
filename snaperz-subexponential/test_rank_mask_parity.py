"""Check finite-window inversion of the separate binary delay readings."""

import unittest
from functools import reduce
from itertools import combinations
from math import gcd
from operator import xor
from random import Random

from test_rank_block_mass import lap


def powers(p):
    """Set bit positions are exponents of a polynomial over F_2."""
    while p:
        yield (p & -p).bit_length() - 1
        p &= p - 1


def eliminate(rows, pivot, lower):
    """Polynomial division by row additions, including the identity columns."""
    while rows[lower][pivot]:
        r, s = rows[pivot], rows[lower]
        shift = r[pivot].bit_length() - s[pivot].bit_length()
        if shift < 0:
            rows[pivot], rows[lower] = s, r
        else:
            rows[pivot] = [p ^ (q << shift) for p, q in zip(r, s)]


def triangular(delays):
    b = (len(delays) + 1) // 2
    rows = [
        [1 << (j * h) for j in range(b)] + [int(h == d) for d in delays] for h in delays
    ]
    for j in range(b):
        for k in range(j + 1, len(rows)):
            eliminate(rows, j, k)
    assert not any(any(row[:b]) for row in rows[b:])
    return rows[:b]


def probes_at(x, delays, t):
    return tuple(
        reduce(xor, (word[(t - j * h) % len(word)] for j, word in enumerate(x)))
        for h in delays
    )


def check_window(x, delays, expected_bits, start, k):
    rows = triangular(delays)
    b = len(rows)
    m = max(p.bit_length() - 1 for row in rows for p in row)
    ticks = range(start - b * m, start + k + b * m)
    w = {t: probes_at(x, delays, t) for t in ticks}
    known = [{} for _ in range(b)]
    bits = 0
    for j in reversed(range(b)):
        first = start - j * m
        row = rows[j]
        u = next(powers(row[j]))
        s = row[j].bit_length() - 1 - u
        bits += s
        for t in range(first - s, first):
            known[j][t] = x[j][t % len(x[j])]
        terms = [(i, u - v) for i, p in enumerate(row) for v in powers(p)]
        terms.remove((j, 0))
        for t in range(first, start + k + j * m):
            known[j][t] = reduce(
                xor,
                (known[i][t + a] if i < b else w[t + a][i - b] for i, a in terms),
                0,
            )
    assert bits == expected_bits
    for j, word in enumerate(x):
        assert all(known[j][t] == word[t % len(word)] for t in range(start, start + k))


def strip_delays(a):
    return (0, a, 2 * a, 3 * a + 1, 4 * a + 2)


class ParityTests(unittest.TestCase):
    def test_packed(self):
        for n in range(2, 14):
            rows = lap(n)
            p = len(rows)
            masks = (
                [(0,) * p]
                + [
                    tuple(int(row[j - 1] > 0 and row[j] > 0) for row in rows)
                    for j in range(1, n)
                ]
                + [(0,) * p]
            )
            for l, r in combinations(range(n + 1), 2):
                left = masks[l]
                triple = (left, left[:1] + left[:0:-1], masks[r])
                check_window(triple, strip_delays(1 + l % 2), 4, p - r, p + 1)

    def test_irregular_lags(self):
        random = Random(829)
        x = tuple(tuple(random.randrange(2) for _ in range(809)) for _ in range(3))
        for i, j, k in [(0, 1, 2), (3, 10, 24), (52, 124, 249)]:
            check_window(x[:2], (i, j, k), gcd(j - i, k - i), -3, 57)
        for a in (1, 2, 7, 18, 83):
            check_window(x, strip_delays(a), 4, 17, 47)

    def test_first_disagreements(self):
        # Choose an impulse in the last input. Use the other inputs to
        # annihilate exactly b-1 rows, attaining the bound on forced rows.
        for delays in [(1, 5, 9), strip_delays(2)]:
            b = (len(delays) + 1) // 2
            d = b * (b - 1) * max(delays)
            for silent in combinations(delays, b - 1):
                x = [[0] * (10 * d) for _ in range(b)]
                x[-1][2 * d] = 1
                x[0][2 * d + sum(silent)] = 1
                if b == 3:
                    for h in silent:
                        x[1][2 * d + h] = 1
                seen = [probes_at(x, delays, t) for t in range(5 * d)]
                assert not any(
                    any(probes_at(x, delays, t)) for t in range(5 * d, 10 * d)
                )
                first = next(i for i, row in enumerate(seen) if any(row))
                assert d <= first < 4 * d
                changed = tuple(map(any, zip(*seen[first : first + d + 1])))
                assert changed == tuple(h not in silent for h in delays)
