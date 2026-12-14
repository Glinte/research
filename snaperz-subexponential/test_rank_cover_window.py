"""Verify the duration and disjointness arguments in rank-cover-window.md."""

from collections import defaultdict
from itertools import pairwise

from carry_return_activation import piles, positions
from defect_front import front
from rank_cover import contacts, step
from rank_gap_band_tests import witnesses
from rank_release_images import Lap
from snaperz import states


def covers(start):
    """First full coverage, starting with the input itself as an output."""
    x = start
    seen = 0
    d = 0
    while True:
        d += 1
        seen |= contacts(x)
        if seen == (1 << len(x)) - 2:
            return x, d
        x = step(x)
        if x == start:
            return None


def last_cut(previous, y, d):
    """A cut meeting only on the last output and the rows preceding it."""
    fresh = contacts(y)
    all_seen = fresh
    earlier = []
    x = y
    for _ in range(d - 1):
        x = previous[x]
        earlier.append(x)
        hits = contacts(x)
        fresh &= ~hits
        all_seen |= hits
    assert all_seen == (1 << len(y)) - 2
    assert fresh and len(set(earlier)) == d - 1
    return (fresh & -fresh).bit_length() - 1, earlier


def test_pooled_charges():
    disconnected = multiple = False
    for w in range(2, 10):
        previous = {}
        durations = defaultdict(set)
        covered = set()
        for row in states(w):
            x = positions(row)
            previous[step(x)] = x
            result = covers(x)
            if result is None:
                disconnected = True
                continue
            y, d = result
            covered.add(x)
            assert d not in durations[y]
            durations[y].add(d)
        charged = set()
        for y, lengths in durations.items():
            shortest, longest = min(lengths), max(lengths)
            multiple |= shortest != longest
            assert lengths == set(range(shortest, longest + 1))
            i, earlier = last_cut(previous, y, longest)
            for x in earlier:
                assert x in covered
                assert (i, x) not in charged
                charged.add((i, x))
                if front(piles(y)) is None:
                    assert front(piles(x)) is None
        assert sum(map(len, durations.values())) == len(covered)
        assert len(charged) <= (w - 1) * len(covered)
    assert disconnected and multiple


def test_packed_charges():
    nested = False
    for n in range(2, 19):
        lap = Lap(n)
        longest = {}
        for start, stop, a, b, y in witnesses(lap):
            if y not in longest or longest[y][0] < stop - start:
                longest[y] = stop - start, stop, a, b
        intervals = defaultdict(set)
        charges = {}
        total = 0
        for y, (d, stop, a, b) in longest.items():
            fresh = ((1 << b) - (1 << (a + 1))) & lap.masks[stop - 1]
            for t in range(stop - d, stop - 1):
                fresh &= ~lap.masks[t]
            assert fresh and b - a == len(y)
            i = (fresh & -fresh).bit_length() - 1
            intervals[i, stop].add((a, b))
            for t in range(stop - d, stop - 1):
                assert charges.setdefault((i, t), stop) == stop
            total += d - 1
        for ranges in intervals.values():
            by_width = sorted(ranges, key=lambda x: x[1] - x[0])
            nested |= len(ranges) > 1
            for (a, b), (c, e) in pairwise(by_width):
                assert c <= a < b <= e
        assert total <= n * len(charges) <= n * (n - 1) * len(lap.rows)
    assert nested
