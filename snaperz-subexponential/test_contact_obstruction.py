import pytest

from contact_obstruction import (coherent_reentry, cycle_catalog, extinction,
                                 terminal_wait, zero_delay)
from cut_reflection import inverse_opposite, opposite
from snaperz import states
from test_transposed_caps import admissible_lassos
from transposed_caps import Lasso, extend, is_catalan, scan


def test_contact_boundary_rules_on_all_small_admissible_lassos():
    births = losses = reversals = 0
    for parent in admissible_lassos():
        child = extend(parent).child
        for n in range(1, parent.mu + 2 * parent.rho + 1):
            p = tuple(parent.at(i) for i in range(n))
            q = tuple(child.at(i) for i in range(n))
            if is_catalan(p):
                expected = inverse_opposite(p)
                if expected[-1] == 0:
                    assert q == expected
                else:
                    assert sum(q) == n + 1
                    losses += 1
            if is_catalan(q):
                if q[-1] == 0:
                    assert p == opposite(q)
                    reversals += 1
                elif not is_catalan(p):
                    births += 1
    assert min(births, losses, reversals) > 100


@pytest.mark.parametrize('n', range(1, 8))
def test_cycle_waits_against_independent_sweep(n):
    for seed, (wait, period) in cycle_catalog(n).items():
        x = seed
        first = None
        for t in range(1, period + 1):
            x = inverse_opposite(x)
            if x[-1] == 1 and first is None:
                first = t
        assert x == seed
        assert first == wait
        if seed[-1] == 1:
            assert wait is not None and 1 <= wait <= period


def test_zero_delay_and_extinction_against_full_lasso_evolution():
    outcomes = set()
    for parent in admissible_lassos():
        step = extend(parent)
        assert zero_delay(parent) == (step.sync_delay == 0)
        assert extinction(parent) == (step.child.mu == 0)
        last = max(i for i, a in enumerate(parent.cycle) if a)
        q = parent.cycle[last] - (parent.rho - last - 1)
        if step.entry_carry not in (max(q - 1, 0), max(q, 0)):
            assert step.child.mu >= parent.mu
        outcomes.add((parent.mu == 1, step.sync_delay == 0))
    assert len(outcomes) == 4


def test_extinction_geometry_for_all_primitive_rooted_cycles_through_size_eight():
    cycles = {x[i:] + x[:i] for n in range(1, 9) for x in states(n) for i in range(n)}
    extinctions = nonextinctions_at_terminal_minimum = 0
    for cycle in cycles:
        k = Lasso((), cycle).cycle_depth + 1
        parent = Lasso((k,), cycle)
        if parent.normalized() != parent:
            continue
        last = max(i for i, a in enumerate(cycle) if a)
        z = len(cycle) - last - 1
        q = cycle[last] - z
        assert q <= k
        dies = extend(parent).child.mu == 0
        assert dies == extinction(parent)
        if dies:
            assert parent.cap == (k,) + (0,) * (k - 1)
            assert k <= parent.rho and z >= 1 and q == k
            extinctions += 1
        elif z >= 1 and q == k:
            nonextinctions_at_terminal_minimum += 1
    assert extinctions > 100 and nonextinctions_at_terminal_minimum > 10


def test_terminal_minimum_is_not_sufficient():
    parent = Lasso((2,), (1, 0, 1, 3, 0))
    assert scan(2, parent.cycle)[1] == scan(1, parent.cycle)[1] == 1
    assert not extinction(parent)
    assert extend(parent).child.mu > 0


def test_coherent_reentry_has_a_positive_front_for_105_steps():
    trace = coherent_reentry()
    assert all(row['rho'] == 8 for row in trace)
    assert [row['step'] for row in trace if row['mu'] == 0] == [0, 1, 107]
    for row in trace:
        parent = Lasso(tuple(row['prefix']), tuple(row['cycle']))
        assert parent == parent.normalized()
        assert is_catalan(parent.cap) and parent.h == parent.cycle_depth
    penultimate = trace[-2]
    assert extinction(Lasso(tuple(penultimate['prefix']), tuple(penultimate['cycle'])))


def test_search_budget_is_not_reported_as_a_proof_of_infinite_lifetime():
    assert terminal_wait((1, 3, 0, 0), 2)['status'] == 'budget exhausted'
    assert terminal_wait((1, 3, 0, 0), 3)['status'] == 'zero-terminal cycle'
    assert terminal_wait((1, 1, 1, 1), 2)['status'] == 'budget exhausted'
    assert terminal_wait((1, 1, 1, 1), 10)['status'] == 'hit'
