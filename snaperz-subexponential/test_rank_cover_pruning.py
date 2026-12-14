"""Finite checks for the simultaneous pebble deletions in rank-cover-pruning.md."""

from fractions import Fraction
from itertools import pairwise


def prune(pebbles, d):
    """Perform one round from the gaps before any deletion."""
    return {0} | {j for i, j in pairwise(sorted(pebbles)) if j - i > d}


def intervals(smaller, x):
    """Check all rounds until the two pruned sets first agree."""
    assert 0 in smaller and x not in smaller and x - 1 in smaller
    before = smaller
    after = original = smaller | {x}
    left, right = x - 1, x
    yield left, right
    for d in range(1, max(original) + 1):
        assert right - left >= d
        old = before
        before = prune(before, d)
        after = prune(after, d)
        different = before ^ after
        if not different:
            return
        if max(different) > right:
            assert max(different) - right <= d
            right = max(different)
            yield left, right
        while left not in before:
            previous = max(i for i in old if i < left)
            assert left - previous <= d
            left = previous
            yield left, right
        assert left in after and right in original
        assert left < min(different) <= max(different) <= right
        assert right - left > d
    raise AssertionError("a difference survived the largest possible gap")


def test_all_toggles():
    m = 11
    for mask in range(1 << m):
        state = {0} | {i + 1 for i in range(m) if mask & (1 << i)}
        survivors = state
        for d in range(1, m + 1):
            survivors = prune(survivors, d)
            if survivors == {0}:
                assert all(j - i <= d for i, j in pairwise(sorted(state)))
                break
        for x in range(1, m + 1):
            if x in state or x - 1 not in state:
                continue
            for (a, b), (u, v) in pairwise(intervals(state, x)):
                assert u in state and v in state | {x}
                assert (a == u and b < v) or (a > u and b == v)
                assert v - u <= 2 * (b - a)


def selections(chain, x, scale, h):
    """Test threshold extraction with a rational ratio 2 + 1/scale."""
    left = right = x
    omitted = False
    last = chain[-1][1] - chain[-1][0]
    while (target := h * (2 + Fraction(1, scale))) <= last:
        a, b = next((a, b) for a, b in chain if b - a >= h)
        u, v = next((u, v) for u, v in chain if v - u >= target)
        assert b - a < 2 * h and a <= left <= right <= b
        if a - u >= v - b:
            gap = left - u
            if u:
                left = u
            else:
                assert not omitted
                omitted = True
        else:
            gap = v - right
            right = v
        assert gap >= h / (2 * scale)
        assert gap - 1 >= h / (4 * scale)
        h = target
    return omitted


def test_exact_doublings():
    state = {0} | {1 << i for i in range(1, 15)}
    chain = list(intervals(state, 1))
    assert chain == [(0, 1 << i) for i in range(15)]
    assert not selections(chain, 1, 4, Fraction(64))


def test_left_deletions():
    state = set(range(1024)) | {1025}
    chain = list(intervals(state, 1024))
    assert chain[1:] == [(a, 1025) for a in range(1023, -1, -1)]
    # Choose the last threshold exactly at the permanent pebble.
    h = Fraction(1025, 1) / Fraction(9, 4) ** 3
    assert selections(chain, 1024, 4, h)
