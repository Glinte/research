"""Conflicts inside a context and the exact cost of predicting one field."""

from itertools import combinations, product

from rank_mask_conflicts import predict


def test_minimum_deletions():
    for seq in product(tuple(product((1, 2), (36, 37, 38))), repeat=5):
        _, cost = predict((None, a, b) for a, b in seq)
        best = max(
            k for k in range(6)
            if any(all(a == c or b == d for (a, b), (c, d) in combinations(subset, 2))
                   for subset in combinations(seq, k))
        )
        assert cost == 5-best
