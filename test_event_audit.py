from collections import Counter

import pytest

from event_audit import (
    balance_residuals, balanced_root_word, carry_processor,
    commutativity_witness, drain_processor, execute, gate,
)
from snaperz import reference_count, states, sweep


def is_catalan(state):
    total = 0
    for i, a in enumerate(state, 1):
        if a < 0:
            return False
        total += a
        if total < i:
            return False
    return total == len(state)


@pytest.mark.parametrize("n", range(2, 9))
def test_gate_implementation_and_mass_balance(n):
    for state in states(n):
        trace, counts = execute(state, range(n - 1))
        assert trace[-1] == sweep(state)
        assert all(is_catalan(x) for x in trace)
        for i, (transfer, calls) in enumerate(balance_residuals(n, counts)):
            assert calls == 1
            assert sum(state[:i + 1]) - sum(trace[-1][:i + 1]) == transfer


@pytest.mark.parametrize("n", (3, 4, 5, 8, 16, 32, 64))
def test_all_length_balanced_return_family(n):
    root = (n,) + (0,) * (n - 1)
    word = balanced_root_word(n)
    trace, counts = execute(root, word)
    assert word[:n - 1] == tuple(range(n - 1))
    assert len(word) == n * (n - 1)
    assert trace[-1] == root
    assert root not in trace[1:-1]
    assert all(is_catalan(x) for x in trace)
    assert balance_residuals(n, counts) == [(0, n)] * (n - 1)
    expected = Counter({(0, "forward", 0): n - 1,
                        (0, "reset", n - 1): 1,
                        (1, "reset", 0): n})
    expected.update({(i, "zero", 0): n for i in range(2, n - 1)})
    assert counts == expected


@pytest.mark.parametrize("n", (3, 4, 5, 8, 16, 32, 64))
def test_canonical_period_is_greater_than_n_without_orbit_enumeration(n):
    root = (n,) + (0,) * (n - 1)
    x = root
    for t in range(1, n):
        x = sweep(x)
        assert x[:2] == (n - t, 1)
        assert x != root
    x = sweep(x)
    assert x[0] == 2
    assert x != root


def test_small_period_counterexample():
    root = (3, 0, 0)
    word = balanced_root_word(3)
    assert word == (0, 1, 1, 1, 0, 0)
    assert execute(root, word)[0][-1] == root
    assert reference_count(3)["period"] == 5


def test_carry_processor_obstruction():
    for b in range(12):
        first, second = commutativity_witness(carry_processor, b, 1, 2)
        assert first == (1, Counter({0: 1, b + 2: 1}))
        assert second == (2, Counter({0: 1, b + 1: 1}))


def test_drain_processor_obstruction():
    for b in range(12):
        first, second = commutativity_witness(drain_processor, b, "chip", "drain")
        assert first == (0, +Counter({"left_chip": b + 1}))
        assert second == (1, +Counter({"left_chip": b}))


def test_nonmonotone_unary_gate_output():
    small = (1, 1)
    large = (2, 1)
    assert all(a <= b for a, b in zip(small, large))
    assert gate(small, 0)[0] == (2, 0)
    assert gate(large, 0)[0] == (1, 2)


def test_raw_gate_expansion_obstruction():
    root = (3, 0, 0)
    x = sweep(sweep(root))
    assert x == (1, 1, 1)
    assert execute(x, (0, 1))[0][-1] == (2, 0, 1)
    assert execute(x, (1, 0))[0][-1] == (3, 0, 0)


def test_event_guard_is_not_persistent():
    x = (2, 1, 0)
    after, event = gate(x, 0)
    assert event == (0, "forward", 0)
    assert gate(x, 1)[1] == (1, "reset", 0)
    assert gate(after, 1)[1] == (1, "forward", 0)
