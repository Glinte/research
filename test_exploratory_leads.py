from itertools import permutations
from random import Random

import pytest

from arithmetic_return_family import Family, exchange, tail_power
from exploratory_leads import (
    GateTables, apply_word, driven_inverse_front, end_zero_lift, explicit_cycle,
    family_cycle, inverse_gate, mixed_sweep, order_conjugator, signed_family_step,
    reduced_negative_family_count, subset_atlas,
)
from snaperz import reference_count, states, sweep
from whirling_recognition import local_gate, ordinary_sweep


@pytest.mark.parametrize("width", range(2, 8))
def test_gate_tables_and_modified_actions_match_direct_state_updates(width):
    table = GateTables(width)
    for j, state in enumerate(table.states):
        for position in range(width - 1):
            assert inverse_gate(local_gate(state, position), position) == state
            assert table.states[table.inverse[position][j]] == inverse_gate(state, position)
        assert mixed_sweep(state) == sweep(state)
        assert mixed_sweep(state, guards=()) == ordinary_sweep(state)
    root = (width,) + (0,) * (width - 1)
    for guards in [(), (1,) if width >= 3 else (), tuple(range(width - 1))]:
        direct = explicit_cycle(lambda x: mixed_sweep(x, guards), root)
        assert table.root_period(guards) == direct["period"]
    assert table.root_period() == reference_count(width)["period"]


@pytest.mark.parametrize("width", range(2, 7))
def test_constructive_order_conjugacy_on_every_small_catalan_state(width):
    domain = tuple(states(width))
    root = (width,) + (0,) * (width - 1)
    for order in permutations(range(width - 1)):
        word = order_conjugator(order)
        assert len(word) <= (width - 1) * (width - 2) // 2
        assert all(position >= 1 for position in word)
        assert apply_word(root, word) == root
        for state in domain:
            assert sweep(apply_word(state, word)) == apply_word(
                mixed_sweep(state, order=order), word)


def test_reordered_midpoint_requires_the_conjugacy_for_physical_observables():
    state = (4, 0, 0, 0)
    order = (2, 1, 0)
    for _ in range(3):
        state = mixed_sweep(state, order=order)
    assert state == (1, 2, 1, 0)
    assert apply_word(state, order_conjugator(order)) == (1, 1, 1, 1)


@pytest.mark.parametrize("d", range(8))
def test_parameter_uniform_zero_and_one_exponent_reductions(d):
    rng = Random(d)
    for _ in range(40):
        reduced = (rng.randrange(1, 200),) + tuple(
            rng.randrange(12) for _ in range(rng.randrange(7)))
        old = (reduced[0] + 1, 0) + reduced[1:]
        for q, returns, new_q in [(0, 2, d), (1, 1, 0)]:
            current, elapsed = old, 0
            for i in range(returns):
                if i:
                    assert current[0] == 1 and current[1] > 0
                current, duration = Family(d, q).step(current)
                elapsed += duration
            assert current[1] == 0
            new = Family(d + 2, new_q)
            actual, weight = new.step(tail_power(reduced, 1))
            assert actual == tail_power((current[0] - 1,) + current[2:], 1)
            assert elapsed == weight


@pytest.mark.parametrize("amount", range(1, 5))
def test_negative_exponent_dimension_reduction_exhaustively(amount):
    for width in range(1, 7):
        for state in states(width):
            for d in (-2, 0, 3):
                assert signed_family_step(end_zero_lift(state, amount), d, -amount) == (
                    end_zero_lift(signed_family_step(state, d, 0), amount))


def test_apparent_parameter_reflection_has_a_concrete_counterexample():
    first, second = family_cycle(3, 0, 2), family_cycle(3, 4, -2)
    assert first["family_period"] == 3
    assert second["family_period"] == 1


def test_reduced_negative_family_count_preserves_actual_formal_weights():
    for width in range(3, 10):
        for amount in range(1, width):
            d = width + 2
            result = reduced_negative_family_count(width, d, amount)
            root = (width,) + (0,) * (width - 1)
            state, duration = root, 0
            while True:
                duration += state[0] + d - amount
                state = signed_family_step(state, d, -amount)
                if state == root:
                    break
            assert result["weighted_root_period"] == duration
            assert "pulses" not in result


def test_factor_two_pattern_and_false_power_of_two_extension():
    for width in range(2, 17):
        assert family_cycle(width, 0, 0)["family_period"] == 2 * family_cycle(
            width, 0, 1)["family_period"]
    assert family_cycle(13, 1, 0)["family_period"] == 48


def test_guard_atlas_is_complete_and_not_monotone_in_guard_count():
    table = GateTables(8)
    atlas = subset_atlas(table, "guards")
    assert atlas["cases"] == 64
    assert atlas["canonical_period"] == 30
    first_guard = next(row for row in atlas["rows"] if row["selected_positions"] == [1])
    assert first_guard["period"] == 153


def test_driven_front_matches_a_sufficiently_wide_literal_zero_suffix():
    state = (0,) * 102
    piles = []
    for time in range(1, 101):
        state = inverse_gate((state[0] + 1,) + state[1:], 0)
        for i in range(1, len(state) - 1):
            state = local_gate(state, i)
        assert sum(state) == time
        assert state[-1] == 0
        if state[0] == time:
            piles.append(time)
    result = driven_inverse_front(100)
    assert result["pile_times"] == piles == [1, 3, 7]
    assert result["snapshots"][-1]["head"] == state[0]
    assert result["snapshots"][-1]["support_length"] == max(
        i + 1 for i, value in enumerate(state) if value)


def test_experiment_limits_do_not_produce_periods():
    with pytest.raises(ValueError):
        GateTables(20)
    result = family_cycle(20, 0, 0, max_gates=1)
    assert result["status"] == "gate_limit"
    assert "family_period" not in result
    result = explicit_cycle(sweep, (3, 0, 0), max_steps=1)
    assert result == {"status": "step_limit", "executed_steps": 1}
