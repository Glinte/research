import pytest

from arrival_threshold import SwitchGraph
from rotor_pair import fixed_mass_gate
from rotor_period import (audit_small_graphs, mass_period_lower_bound,
                          recurrent_call_period)


def test_every_graph_through_three_switches():
    rows = audit_small_graphs()
    assert [row['graphs'] for row in rows] == [4, 81, 4096]
    assert all(row['stopping'] + row['nonstopping'] == row['graphs'] for row in rows)


@pytest.mark.parametrize('mass', range(2, 129))
def test_fixed_mass_gadgets_have_the_prescribed_primitive_period(mass):
    assert recurrent_call_period(fixed_mass_gate(mass).graph) == mass


def test_unreachable_trap_has_no_effect():
    # Switch 1 loops forever if entered, but is never reached from switch 0.
    assert recurrent_call_period(SwitchGraph((-1, 1), (-1, 1))) == 2
    with pytest.raises(ValueError, match='must reach the exit'):
        recurrent_call_period(SwitchGraph((-1, 1), (-1, 1), start=1))


def test_initial_escape_does_not_suffice_for_reuse():
    # The first token exits, the second enters the permanent trap at 1.
    with pytest.raises(ValueError, match='must reach the exit'):
        recurrent_call_period(SwitchGraph((-1, 1), (1, 1)))


def test_multiple_exits_require_an_explicit_interface():
    with pytest.raises(ValueError, match='single exit'):
        recurrent_call_period(SwitchGraph((-1,), (-2,)))


def test_lcm_bound_is_linear_without_asymptotic_fits():
    from math import comb

    for b in range(1, 257):
        period, bits = mass_period_lower_bound(b)
        assert all(period % s == 0 for s in range(1, b + 1))
        assert all(period % comb(b, k) == 0 for k in range(b + 1))
        assert period * (b + 1) >= 1 << b
        assert 1 << bits >= period
        assert bits == 0 or 1 << (bits - 1) < period
    assert mass_period_lower_bound(8) == (840, 10)


@pytest.mark.parametrize('bound', [0, -1, 2.5, True])
def test_invalid_mass_bound(bound):
    with pytest.raises(ValueError):
        mass_period_lower_bound(bound)
