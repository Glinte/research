from collections import Counter
from functools import lru_cache
from itertools import product

import pytest

from short_cycle_count import (column_choices, fixed_counts,
                               period_three_cycle_count,
                               period_three_fixed_count,
                               period_three_graph_certificate,
                               primitive_cycle_counts, transfer_graph)
from snaperz import states, sweep


@lru_cache(maxsize=None)
def exhaustive_cycles(width):
    remaining = set(states(width))
    counts = Counter()
    while remaining:
        start = remaining.pop()
        state = sweep(start)
        period = 1
        while state != start:
            remaining.remove(state)
            state = sweep(state)
            period += 1
        counts[period] += 1
    return counts


@pytest.mark.parametrize("period", range(1, 9))
def test_transfer_against_complete_cycle_decomposition(period):
    actual = fixed_counts(10, period)
    primitive = primitive_cycle_counts(10, period)
    for width in range(1, 11):
        cycles = exhaustive_cycles(width)
        assert actual[width] == sum(p * count for p, count in cycles.items()
                                    if period % p == 0)
        assert primitive[width] == cycles[period]


@pytest.mark.parametrize("period", range(1, 6))
def test_temporal_walk_generator_against_full_column_enumeration(period):
    _, _, frontiers = transfer_graph(period)
    for incoming, required in frontiers:
        expected = Counter()
        for occupancy in product(range(period + 1), repeat=period):
            if any(r not in (-1, x) for r, x in zip(required, occupancy)):
                continue
            before = tuple(x + f for x, f in zip(occupancy, incoming))
            outgoing = tuple(before[r] - occupancy[(r + 1) % period]
                             for r in range(period))
            if any(a < 0 or (a == 0 and f != 0) or (a == 1 and f > 0)
                   or (a >= 2 and f != 1) for a, f in zip(before, outgoing)):
                continue
            next_required = tuple(-f if a == 1 else -1
                                  for a, f in zip(before, outgoing))
            expected[outgoing, next_required, occupancy[0]] += 1
        assert Counter(column_choices(period, incoming, required)) == expected


def test_complete_period_three_graph_identity():
    assert period_three_graph_certificate() == {
        "expanded_states": 14, "maximum_height": 2,
        "numerator": [1, 0, -1], "denominator": [1, -1, 0, 0, -3],
        "initial_counts": [1, 1, 0, 0],
    }


def test_period_four_unbounded_height_certificate():
    rows, _, frontiers = transfer_graph(4)
    index = {state: i for i, state in enumerate(frontiers)}
    initial = ((0, 0, 0, 0), (-1, -1, -1, -1))
    path = [initial,
            ((-3, 1, 1, 1), (3, -1, -1, -1)),
            ((0, -2, 1, 1), (-1, 2, -1, -1)),
            ((-1, 0, 0, 1), (1, -1, 0, -1)),
            ((0, 0, 0, 0), (-1, -1, -1, 0)), initial]
    for source, target, increment in zip(path, path[1:], (0, 2, 0, 0, -1)):
        assert (index[target], increment, 1) in rows[index[source]]
    assert (index[initial], -1, 1) in rows[index[initial]]
    for repetitions in (1, 2, 5, 20, 100):
        start = (1, 3, 1, 1, 0) * repetitions + (0,) * repetitions
        assert sum(start) == len(start)
        assert all(sum(start[:i]) >= i for i in range(1, len(start) + 1))
        state = start
        for _ in range(4):
            state = sweep(state)
        assert state == start


def test_fast_recurrence_at_growing_width():
    previous = [1, 1, 0, 0]
    for width in range(4, 10001):
        previous.append(previous[-1] + 3 * previous[-4])
    for width in (0, 1, 2, 3, 4, 12, 100, 1000, 10000):
        assert period_three_fixed_count(width) == previous[width]
        assert period_three_cycle_count(width) == (previous[width] - int(width < 2)) // 3
    assert fixed_counts(200, 3) == previous[:201]


def test_known_small_period_cycle_counts_and_boundaries():
    assert [period_three_cycle_count(width) for width in range(4, 11)] == [1, 2, 2, 2, 5, 11, 17]
    assert fixed_counts(100, 1) == [1, 1] + [0] * 99
    assert fixed_counts(100, 2) == [1, 1, 2] + [0] * 98
    with pytest.raises(ValueError):
        fixed_counts(-1, 3)
    with pytest.raises(ValueError):
        transfer_graph(0)
    with pytest.raises(ValueError):
        period_three_fixed_count(-1)
