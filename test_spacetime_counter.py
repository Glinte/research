import random

import pytest

from snaperz import reference_count, states, sweep
from spacetime_counter import (BudgetExceeded, SpacetimeCounter, WALL,
                               conjugate, gate, parallel_sweep, sink_schedule)


@pytest.mark.parametrize("n", range(1, 9))
def test_conjugacy_on_all_catalan_states(n):
    root = (n,) + (0,) * (n - 1)
    assert conjugate(root) == root
    for x in states(n):
        assert conjugate(conjugate(x), inverse=True) == x
        assert conjugate(sweep(x)) == parallel_sweep(conjugate(x))


@pytest.mark.parametrize("n", range(1, 31))
def test_sink_rotations_are_legal(n):
    word = list(range(n - 1))
    for i in sink_schedule(n):
        position = word.index(i)
        assert all(abs(j - i) > 1 for j in word[position + 1:])
        word.remove(i)
        word.insert(0, i)
    for i in range(n - 2):
        assert (word.index(i) < word.index(i + 1)) == (i % 2 == 0)


def flatten(counter, node):
    a = counter.nodes[node]
    return [a.state] if a.level == 0 else (flatten(counter, a.left)
                                          + flatten(counter, a.right))


def direct_pair_step(row):
    # Expand to individual coordinates, use the independent two-layer
    # sweep, and retain the stationary observation marker.
    x = tuple(a for state in row for a in state[:2])
    after = parallel_sweep(x)
    return [(after[2 * j], after[2 * j + 1], state[2])
            for j, state in enumerate(row)]


@pytest.mark.parametrize("seed", range(12))
def test_overlapping_blocks_and_observation_cropping(seed):
    rng = random.Random(seed)
    counter = SpacetimeCounter(3)
    for level in range(2, 7):
        size = 1 << level
        # Include marker locations outside the output, exactly on a crop
        # boundary, and in every first/second-stage output interval.
        positions = [None, 0, size // 4 - 1, size // 4,
                     size // 2 - 1, size // 2, 3 * size // 4 - 1, size - 1]
        for marker in positions:
            row = [(*rng.choice([(WALL, WALL), (0, 0), (1, 1), (3, 0), (0, 3)]),
                    j == marker) for j in range(size)]
            ids = [counter.leaf(s) for s in row]
            while len(ids) > 1:
                ids = [counter.join(a, b) for a, b in zip(ids[::2], ids[1::2])]
            for exponent in range(level - 1):
                current = row
                hits = []
                for t in range(1 << exponent):
                    if any(marked and a == 3 for a, _, marked
                           in current[size // 4:3 * size // 4]):
                        hits.append(t)
                    current = direct_pair_step(current)
                result = counter.jump(ids[0], exponent)
                assert flatten(counter, result.output) == current[size // 4:3 * size // 4]
                assert result.visits == len(hits)
                assert result.hits == tuple(hits[:2])


@pytest.mark.parametrize("n", range(1, 27))
def test_complete_pulse_count(n):
    got = SpacetimeCounter(n).count()
    assert {key: got[key] for key in ("period", "epsilon", "pulses")} == reference_count(n)


@pytest.mark.parametrize("n", range(1, 13))
def test_random_access_and_packing(n):
    counter = SpacetimeCounter(n)
    x = (n,) + (0,) * (n - 1)
    current = x
    for t in range(81):
        assert counter.advance(x, t) == current
        current = parallel_sweep(current)
    for exponent in (0, 1, 5, 20):
        assert counter.unpack(counter.pack(x, exponent)) == x


def test_large_time_uses_exact_integer_summaries():
    counter = SpacetimeCounter(2)
    summary = counter.power((2, 0), 100)
    assert summary.hits == (0, 2)
    assert summary.visits == 1 << 99
    assert counter.unpack(summary.output) == (2, 0)
    assert counter.misses < 1000


def test_budget_exhaustion_is_not_a_count():
    counter = SpacetimeCounter(20, max_queries=20)
    with pytest.raises(BudgetExceeded):
        counter.count()
    assert counter.misses == 20


def test_walls_block_both_layer_directions():
    for a in range(5):
        assert gate(WALL, a) == (WALL, a)
        assert gate(a, WALL) == (a, WALL)
