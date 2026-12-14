"""Backward strip replay and one-distance geometry."""

from itertools import accumulate, pairwise
from random import Random

from rank_triple_backward import groups, replay, undo
from rank_triple_stream import crossing
from test_rank_birth_mixed import catalan_cycles
from test_rank_block_mass import lap


def test_arbitrary_adjustments():
    branches = set()
    for n in range(3, 10):
        for rows in catalan_cycles(n):
            for x, y in pairwise([*rows, rows[0]]):
                a, b = list(accumulate(x)), list(accumulate(y))
                for r in range(2, n):
                    for l in {1, r - 1}:
                        old = x[r] ** 2
                        new = 7 * y[r]
                        diff = b[r - 1] + new - a[r - 1] - old
                        left = int(x[l] > 0 and x[l - 1] > 0)
                        row, before, flux = undo(y[l:r], bool(x[l]), left, new, diff)
                        assert row == x[l:r]
                        assert before == old
                        assert flux == a[r - 1] - b[r - 1]
                        branches.add((bool(x[r - 1]), bool(x[r])))
    assert len(branches) == 4


def test_adjusted_replay():
    random = Random(541)
    for n in (*range(5, 15), 21, 22, 25, 27, 28, 29):
        rows = lap(n)
        p = len(rows)
        for _ in range(120):
            l = random.randrange(3, n)
            r = random.randrange(l + 1, n + 1)
            k = random.randrange(1, n * 4)
            t = random.randrange(p)
            block = [rows[(t + i) % p] + (0,) for i in range(-2, k + 1)]
            masks = [
                tuple(int(bool(x[i - 1] and x[i])) for i in range(l - 2, l + 1))
                for x in block[:-1]
            ]
            changes = [crossing(x, r) for x in block[2:-1]]
            waiting = bool(block[-2][l] and not block[-2][l - 1])
            actual = replay(block[-1][l:r], bool(block[-1][r]), masks, changes, waiting)
            assert actual == [(x[l:r], bool(x[r])) for x in block[2:]]


def test_groups():
    for m in range(32, 129):
        for h in (2 * m, 5 * m + 3):
            for u in range(m // 4, m // 2):
                first, second = groups(h, m, u)
                for i in first + second:
                    assert m <= i <= h < i + m
                    assert i + m - min(second) < 2 * m
                for i in first:
                    for j in second:
                        assert m // 8 <= i - j <= m // 2
