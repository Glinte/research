from collections import Counter, defaultdict

import pytest

from canonical_period_bounds import (alternating_checkpoint, completion_count, exclude_short_cycles,
                                     prefix_bounds, prefix_successors)
from snaperz import reference_count, states, sweep


@pytest.mark.parametrize("n", range(1, 9))
def test_completion_counts_and_abstract_edges_against_full_states(n):
    all_states = list(states(n))
    assert completion_count(n, ()) == len(all_states)
    for width in range(1, n + 1):
        completions = Counter(x[:width] for x in all_states)
        edges = defaultdict(set)
        for x in all_states:
            edges[x[:width]].add(sweep(x)[:width])
        for prefix, count in completions.items():
            assert completion_count(n, prefix) == count
            assert set(prefix_successors(n, prefix)) == edges[prefix]


@pytest.mark.parametrize("n", range(1, 10))
def test_bounds_and_refinement_monotonicity(n):
    expected = reference_count(n)
    last_lower, last_upper = 0, 10**100
    for width in range(1, n + 1):
        result = prefix_bounds(n, width)
        assert result["status"] == "closed"
        assert last_lower <= result["period_lower"] <= expected["period"]
        assert expected["period"] <= result["period_upper"] <= last_upper
        assert result["pulses_lower"] <= expected["pulses"] <= result["pulses_upper"]
        last_lower, last_upper = result["period_lower"], result["period_upper"]
        if width >= n - 1:
            assert last_lower == last_upper == expected["period"]
        if width < n:
            assert result["period_upper"] >= completion_count(n - width, ())
            assert result["abstract_shortest_return"] <= (n + 1)**width


def test_budget_exhaustion_preserves_sound_bounds():
    for budgets in ({"max_nodes": 1}, {"max_nodes": 10}, {"max_edges": 7}):
        result = prefix_bounds(10, 3, **budgets)
        assert result["status"].endswith("limit")
        assert result["period_lower"] <= reference_count(10)["period"] <= result["period_upper"]
        assert result["period_upper"] == result["catalan_bound"]


@pytest.mark.parametrize("n", range(3, 9))
def test_excluded_cycles_using_literal_periodic_point_counts(n):
    fixed = [0] * (n + 1)
    for x in states(n):
        current = x
        for t in range(1, n + 1):
            current = sweep(current)
            fixed[t] += current == x
    result = exclude_short_cycles(n, fixed)
    assert result["period_lower"] <= reference_count(n)["period"] <= result["period_upper"]
    if n >= 4:
        assert result["excluded_states"] > 0


def test_invalid_prefixes_have_no_completions():
    for prefix in ((0,), (1, 0), (5,), (2, -1), (1, 1, 1, 1, 1)):
        assert completion_count(4, prefix) == 0


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 12, 31, 64, 101])
def test_alternating_checkpoint_and_its_large_completion_fibers(n):
    current = (n,) + (0,) * (n - 1)
    for _ in range(n):
        current = sweep(current)
    assert current == alternating_checkpoint(n)
    for width in range(1, n):
        assert completion_count(n, current[:width]) == completion_count(n - width, ())
