"""Compare every reconstructed tick to the reversed forward-sweep orbit."""

from itertools import accumulate, cycle, pairwise
from random import Random

import pytest

from rank_block_snapshots import Snapshot, replay
from test_rank_block_mass import lap


def read(row, first, width, reference, size, gap):
    n = len(row)
    prefix = list(accumulate(row, initial=0))

    def cuts(left):
        return tuple(
            prefix[i % n] - prefix[reference] for i in range(left, left + size + 1)
        )

    return Snapshot(gap, cuts(first - size), cuts(first + width))


def verify(rows, first, width, reference, size, times):
    n = len(rows[0])

    def strip(t):
        return (rows[t % len(rows)] * 2)[first : first + width]

    snapshots = (
        read(rows[a % len(rows)], first, width, reference, size, b - a)
        for a, b in pairwise(times)
    )
    actual = replay(n, first, strip(times[0]), snapshots)
    expected = [strip(t) for t in range(times[0] + 1, times[-1] + 1)]
    assert list(actual) == expected


def test_all_strips_and_gaps():
    for n in range(3, 14):
        rows = lap(n)
        for first in range(n):
            for width in range(1, n - 1):
                for size in range(1, (n - width) // 2 + 1):
                    times = [0]
                    steps = cycle(range(size, 0, -1))
                    while times[-1] < len(rows):
                        times.append(times[-1] + next(steps))
                    verify(rows, first, width, (first + 1) % n, size, times)


def test_irregular_sampling():
    rng = Random(107)
    for n in (16, 17, 18, 19, 20, 21, 25):
        rows = lap(n)
        for _ in range(20):
            size = rng.randrange(1, (n + 1) // 2)
            width = rng.randint(1, n - 2 * size)
            times = [rng.randrange(len(rows))]
            for _ in range(24):
                times.append(times[-1] + rng.randint(1, size))
            verify(rows, rng.randrange(n), width, rng.randrange(n), size, times)


def test_short_observation():
    sample = Snapshot(2, (0, 0), (1, 1, 2))
    with pytest.raises(ValueError, match="insufficient boundary data"):
        list(replay(5, 0, (5,), [sample]))
