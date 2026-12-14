"""Joint leaves, four corners and conditioned lag heights."""

from itertools import product
from math import log2

from rank_mask_lags import full_counts, heights, rectangles, weight, windows
from rank_strip_entropy import collisions
from test_rank_block_mass import lap


def factors(word, k):
    return {u[:k] for u in windows(word, k)}


def score(word):
    return max(len(factors(word, k)) / k for k in range(1, len(word) + 1))


def test_binary():
    p = 5
    k = p
    for x, y in product(product(range(2), repeat=p), repeat=2):
        joint = tuple(zip(x, y, strict=True))
        original = rectangles(x, y, [0] * p, k)
        h = heights(original)
        assert all(
            bool(original[i, j]) == (min(i, j) < h[i - j])
            for i, j in product(range(k), repeat=2)
        )
        assert weight(h) <= 3 * score(joint) * log2(p)
        for labels in ([0] * p, [0, 0, 0, 0, 1]):
            r = rectangles(x, y, labels, k)
            assert full_counts(x, y, labels) == r
            side = [tuple(zip(w, labels, strict=True)) for w in (x, y, joint)]

            def leaves(w):
                return len(
                    {(u[0][1], tuple(x for x, _ in u[:k])) for u in windows(w, k)}
                )

            both = leaves(side[2])
            assert (
                both <= leaves(side[0]) + leaves(side[1]) - len(set(labels)) + r.total()
            )
            assert r.total() <= both * log2(p)
            assert weight(heights(r)) <= weight(h)


def test_period_product():
    # A pulse of period 7 and another of period 11 realize every phase pair.
    x = (1, 0, 0, 0, 0, 0, 0) * 11
    y = (1,) + (0,) * 10
    y *= 7
    r = rectangles(x, y, [0] * 77, 12)
    assert r == {(i, j): 1 for i in range(6) for j in range(10)}
    assert weight(heights(r)) == 3.75
    assert not rectangles(x, y, x, 1)


def test_packed():
    m = list(map(collisions, lap(24)))
    x, y = ([row >> j & 1 for row in m] for j in (12, 13))
    r = full_counts(x, y, [0] * len(m))
    h = heights(r)
    assert (len(m), r.total(), max(h.values()), weight(h)) == (942, 209, 10, 4.5)
