from random import Random

import pytest

from arithmetic_return_family import (CANONICAL_FAMILIES, Family, canonical_count,
    exchange, inverse_sweep, section_return, tail_power,
    work_ledger)
from prefix_return_induction import octet_return
from root_flux_relations import paired_return, triple_return
from return_family_certificate import SymbolicGates, certify, discover
from return_family_table import table_count
from snaperz import reference_count, states, sweep


@pytest.mark.parametrize("dimension", range(1, 8))
def test_exchange_and_tail_actions_preserve_the_complete_catalan_domain(dimension):
    domain = set(states(dimension))
    assert {exchange(x) for x in domain} == domain
    assert {tail_power(x, 3) for x in domain} == domain
    for state in domain:
        assert inverse_sweep(sweep(state)) == state


@pytest.mark.parametrize("dimension", range(1, 7))
def test_seed_and_octet_normal_forms_against_independent_return_maps(dimension):
    for state in states(dimension):
        for removed, old_map in ((2, paired_return), (3, triple_return), (8, octet_return)):
            normalized = tail_power(state, removed - 1)
            after, weight = CANONICAL_FAMILIES[removed].step(normalized)
            expected, duration = old_map(state)
            assert after == tail_power(expected, removed - 1)
            assert weight == duration


@pytest.mark.parametrize("d,q,k,heads", [
    (3, 1, 1, []),
    (5, 0, 1, [1]),
    (5, 0, 5, [1, 3, 1]),
    (15, 15, 8, [2, 2, 2, 4, 2, 4, 6, 4, 2, 4, 2, 2, 2]),
])
def test_all_suffix_certificates_and_numeric_induced_maps(d, q, k, heads):
    certificate = certify(d, q, k, heads)
    new = Family(certificate["new_d"], certificate["new_q"])
    assert new.constant == certificate["new_weight_constant"]
    rng = Random(d * 101 + q + k)
    for _ in range(100):
        reduced = (rng.randrange(1, 1000),) + tuple(
            rng.randrange(20) for _ in range(rng.randrange(8)))
        old_state = (reduced[0] + k,) + (0,) * k + reduced[1:]
        elapsed = 0
        for j in range(len(heads) + 1):
            if j:
                assert old_state[0] == heads[j - 1]
                assert not (old_state[0] >= k + 1 and not any(old_state[1:k + 1]))
            old_state, weight = Family(d, q).step(old_state)
            elapsed += weight
        assert old_state[0] >= k + 1 and old_state[1:k + 1] == (0,) * k
        expected = tail_power((old_state[0] - k,) + old_state[k + 1:], k)
        got, weight = new.step(tail_power(reduced, k))
        assert got == expected
        assert weight == elapsed


def test_exact_expression_ids_are_sound_for_unknown_gate_branches():
    c = SymbolicGates()
    x, y = c.variable("x"), c.variable("y")
    left, right = c.gate(x, y)
    assert c.gate(x, y) == (left, right)
    assert c.gate((0, 1), y) == (c.add(y, 1), (0, 0))
    assert c.gate(c.add(x, 2), y) == (c.add(x, 1), c.add(y, 1))
    assert c.gate(y, x) != (left, right)


def test_bad_schedules_and_discovery_budgets_do_not_certify():
    with pytest.raises(ValueError):
        certify(15, 15, 8, [2, 2])
    assert discover(31, 435, 1)["status"] == "variable_intermediate_head"
    assert discover(31, 435, 64, max_interval_gates=100)["status"] == "interval_work_limit"


@pytest.mark.parametrize("removed", [2, 3, 4, 8, 16])
def test_canonical_period_midpoint_and_real_gate_work(removed):
    for width in range(removed + 1, min(removed + 8, 25)):
        result = canonical_count(width, removed)
        assert result["status"] == "complete"
        assert all(result[key] == value for key, value in reference_count(width).items())
        m = width - removed
        if m >= 3:
            work = result["period_statistics"]
            ordinary = work["full_sweeps"] + work["tail_sweeps"] + work["injection_sweeps"]
            assert ordinary == result["period"] - 1
            assert work["gate_evaluations"] == (m - 1) * ordinary - CANONICAL_FAMILIES[removed].d * work["family_steps"]


def test_next_uniform_weight_family_has_an_exact_same_head_counterexample():
    first = section_return(Family(31, 435), (1, 1, 1), 1)
    second = section_return(Family(31, 435), (1, 2, 0), 1)
    assert first["steps"] == second["steps"] == 2
    assert first["duration"] == 936
    assert second["duration"] == 935


@pytest.mark.parametrize("removed,state", [(1, (2, 0, 1)), (2, (1, 1, 1)), (3, (1, 1))])
def test_allowing_a_dynamic_exponent_still_gives_the_wrong_endpoint(removed, state):
    result = section_return(Family(31, 435), state, removed)
    assert result["candidate_q"] >= 0
    assert not result["dynamic_exponent_identity"]


@pytest.mark.parametrize("dimension", range(1, 8))
def test_table_power_variant_against_direct_family_cycles(dimension):
    for d, q in ((5, 0), (15, 15), (31, 435)):
        result = table_count(dimension, d, q)
        domain = list(states(dimension))
        expected_gates = len(domain) * (dimension - 1 + max(0, dimension - 2))
        expected_gates += (dimension - 1) * sum(min(x[0], dimension - 1) for x in domain)
        assert result["statistics"]["transition_gate_evaluations"] == expected_gates
        root = (dimension,) + (0,) * (dimension - 1)
        state, period = root, 0
        while True:
            state, weight = Family(d, q).step(state)
            period += weight
            if state == root:
                break
        assert result["weighted_root_period"] == period


def test_huge_exponents_use_counted_tables_and_exponential_state_cost_is_visible():
    result = table_count(8, 10**80 + 31, 10**100 + 435)
    assert result["status"] == "exact_family_cycle"
    assert result["statistics"]["states_constructed"] == 1430
    assert result["statistics"]["permutation_entry_updates"] < 2000000
    for dimension in (15, 19, 34):
        refused = table_count(dimension, 31, 435)
        assert refused["status"] == "state_budget"
        assert "weighted_root_period" not in refused


def test_canonical_work_limit_is_honest():
    result = canonical_count(50, 16, max_steps=1)
    assert result["status"] == "step_limit"
    assert "period" not in result and "pulses" not in result
