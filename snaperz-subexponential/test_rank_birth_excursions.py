"""Cross-check rank erasure, the adjoint clock and seven-site prediction."""

from itertools import accumulate

import pytest

from rank_birth_excursions import excursions, peel
from rank_birth_positive import episodes
from rank_birth_tail import replay_clock, tail
from test_rank_birth_mixed import check
from test_rank_block_mass import lap


def deepest(t, h, b):
    return min(h, b)


def shallow(t, h, b):
    return 1


def varied(t, h, b):
    return 1 + (t + 3 * h + b) % min(h, b)


def test_by_rank():
    for n in range(2, 25):
        rows = lap(n)
        for i in range(1, n):
            q, w, reverse = peel(rows, i, deepest)
            bit, mass = tail(rows, i)
            assert bit == w == reverse[::-1]
            assert mass == [v + a for v, a in zip(q, w, strict=True)]
            changes = [0] * (len(rows) + 1)
            marked = [0] * len(rows)
            for rank, first, last, keep in excursions(rows, i):
                if keep:
                    changes[first] += 1
                    changes[last + 1] -= 1
                    assert not marked[last]
                    marked[last] = 1
                    assert q[last] == rank - 1
            assert marked == w
            assert q + [n] == [n - x for x in accumulate(changes)]
            assert min(q) >= i + 1


def test_reaches_far_but_erased():
    rows = lap(12)
    assert any(
        not keep and any(rows[t][11] > 0 for t in range(a, b + 1))
        for rank, a, b, keep in excursions(rows, 8)
        if rank == 12
    )


def test_shallow_is_triple():
    for n in range(2, 23):
        rows = lap(n)
        previous = [0] * len(rows)
        for i in range(1, n):
            q, w, reverse = peel(rows, i, shallow)
            assert w == reverse[::-1]
            for t, row in enumerate(rows):
                assert w[t] == (i + 1 < n and all(rows[t - 1][i - 1 : i + 2]))
                assert q[t] + w[t] == sum(row[:i]) + bool(row[i])
                assert previous[t] <= q[t] <= sum(row[: i + 1])
            previous = q


def test_adjoint():
    asymmetric = False
    for n in range(2, 23):
        rows = lap(n)
        p = len(rows)
        for i in range(1, n):
            q, w, reverse = peel(rows, i, varied)
            choices = {
                (q[t] - n - e - 1 + b - h) % p: varied(t, h, b)
                for t, e, h, b in episodes(rows, i)
            }
            dual, v, swapped = peel(rows, i, lambda t, h, b, lookup=choices: lookup[t])
            asymmetric |= q != dual
            assert v == reverse[::-1] and swapped == w[::-1]
            assert replay_clock(n, n, w, reverse + reverse[:n]) == q + [n]
            for t, value in enumerate(q):
                for rank in range(i + 1, n + 1):
                    assert (value < rank) == (dual[(rank - n - t) % p] < rank)
    assert asymmetric


def test_selection():
    with pytest.raises(ValueError):
        peel(lap(6), 1, lambda t, h, b: 0)
    with pytest.raises(ValueError):
        peel(lap(6), 1, lambda t, h, b: 1 + min(h, b))


def test_prediction_across_choices():
    def measure(rows, prefix, i, stats, packed):
        choose = (deepest, shallow, varied)[stats["rows"] // len(rows) % 3]
        q, w, _ = peel(rows, i, choose)
        return [v + b for v, b in zip(q, w, strict=True)]

    for n in range(8, 21):
        stats = check(n, [lap(n)] * 3, packed=True, measure=measure)
        assert stats["classes"] > 0
