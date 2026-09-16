from itertools import permutations

import pytest

from interval_order import (
    completions, eco_labels, from_eco_labels, isometry_pieces, rank,
    replicated_break_bound, unrank,
)
from snaperz import catalan_number, height, states, sweep


@pytest.mark.parametrize("n", range(1, 9))
def test_rank_against_independent_enumeration(n):
    domain = list(states(n))
    assert completions(n, n) == catalan_number(n)
    for by_height in (False, True):
        ordered = sorted(domain, key=lambda s: (height(s), s)) if by_height else domain
        for i, state in enumerate(ordered):
            assert rank(state, by_height=by_height) == i
            assert unrank(n, i, by_height=by_height) == state
        assert sum(completions(n, n, h) for h in range(1, n + 1)) == len(domain)
    assert sorted(domain, key=eco_labels) == domain
    for state in domain:
        assert from_eco_labels(eco_labels(state)) == state
        word = "".join("U" * a + "D" for a in state)
        removed = []
        while word:
            pos = word.rindex("U")
            removed.append(len(word) - pos - 2)
            word = word[:pos] + word[pos + 2:]
        assert tuple(reversed(removed)) == eco_labels(state)


def brute_pieces(p):
    best = len(p)
    for mask in range(1 << (len(p) - 1)):
        cuts = [0] + [i + 1 for i in range(len(p) - 1) if mask >> i & 1] + [len(p)]
        if all(len(p[a:b]) < 2 or
               len(set(p[i + 1] - p[i] for i in range(a, b - 1))) == 1
               and abs(p[a + 1] - p[a]) == 1
               for a, b in zip(cuts, cuts[1:])):
            best = min(best, len(cuts) - 1)
    return best


def test_minimum_partition_against_all_cuts():
    for p in permutations(range(5)):
        assert isometry_pieces(p) == brute_pieces(p)


def test_composition_bound_exhaustively():
    for p in permutations(range(4)):
        for q in permutations(range(4)):
            composed = tuple(q[i] for i in p)
            assert isometry_pieces(composed) <= isometry_pieces(p) + isometry_pieces(q) - 1


@pytest.mark.parametrize("m", range(2, 8))
@pytest.mark.parametrize("by_height", (False, True))
def test_replicated_witnesses(m, by_height):
    s, t = ((1, 2, 0, 1), (2, 0, 1, 1)) if by_height else ((1, 1, 1), (1, 2, 0))
    z = (2, 0, 1, 1) if by_height else (2, 1, 0)
    count = 0
    for prefix in states(m):
        image = sweep(prefix)
        if image[-1] != 0:
            continue
        count += 1
        assert sweep(prefix + s) == image + sweep(s)
        assert sweep(prefix + t) == image + sweep(t)
        assert rank(prefix + t, by_height=by_height) - rank(prefix + s, by_height=by_height) == 1
        endpoints = sorted((rank(image + sweep(s), by_height=by_height),
                            rank(image + sweep(t), by_height=by_height)))
        assert endpoints[0] < rank(image + z, by_height=by_height) < endpoints[1]
    assert count == catalan_number(m) - catalan_number(m - 1)
    assert replicated_break_bound(m + len(s), by_height=by_height) == count + 1


def test_invalid_ranks():
    for state in ((), (0,), (0, 2), (2, -1, 2)):
        with pytest.raises(ValueError):
            rank(state)
    for n, i in ((0, 0), (3, -1), (3, 5)):
        with pytest.raises(ValueError):
            unrank(n, i)
