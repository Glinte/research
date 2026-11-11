from fractions import Fraction
from math import lcm

import pytest

from arrival_threshold import SwitchGraph
from recurrent_rotor_audit import graph_audit, paid_canonical_control, trace_invocation
from recurrent_rotor_counting import (PortObservable, clock_period_filter,
                                     count_if_faithful, pair_with_autonomous_clock,
                                     required_clock_part)
from rotor_period import recurrent_call_period, recurrent_port_rates


def test_actual_recurrent_edge_traffic_for_every_graph_through_three_switches():
    rows = graph_audit()
    assert [r['graphs'] for r in rows] == [4, 81, 4096]
    assert all(r['port_equalities'] == 2*r['switches']*r['recurrent_cycles'] for r in rows)


def test_unreachable_memory_and_first_hit_information():
    assert recurrent_port_rates(SwitchGraph((-1, 1), (-1, 1))) == (Fraction(1, 2), 0)
    with pytest.raises(ValueError, match='must reach'):
        recurrent_port_rates(SwitchGraph((-1, 1), (1, 1)))
    graph = SwitchGraph((-1, -1), (1, -1))
    assert recurrent_port_rates(graph) == (Fraction(1, 2), Fraction(1, 4))
    assert [trace_invocation(graph, r)[3] for r in (0, 1)] == [1, 2]
    assert [trace_invocation(graph, r)[2][0] for r in (0, 1)] == [0, 1]


def test_complete_paid_canonical_readout_and_signed_markers():
    rows = [paid_canonical_control(n) for n in range(1, 13)]
    assert rows[0]['period'] == 1 and rows[0]['complete_memory_period'] == 2
    assert rows[0]['epsilon'] == 0 and rows[0]['section_visits'] == 1
    assert rows[2]['period'] == 5 and rows[2]['section_visits'] == 2
    assert all(r['source_sweeps'] == r['period'] and not r['fast_constructor'] for r in rows)
    with pytest.raises(RuntimeError, match='source sweep cap'):
        paid_canonical_control(3, max_sweeps=4)


def test_markers_up_to_a_telescoping_correction_have_the_same_rates():
    graph = SwitchGraph((-1, -1), (1, -1))
    rates = recurrent_port_rates(graph)
    # The difference even_v - odd_v is the change in rotor bit v.
    original = PortObservable((1, 0), (0, 0))
    corrected = PortObservable((1, 7), (0, -7))
    assert original.rate(rates) == corrected.rate(rates)
    for phase in range(4):
        after, evens, odds, _ = trace_invocation(graph, phase)
        residual = corrected.evaluate(evens, odds)-original.evaluate(evens, odds)
        assert residual == 7*(((after >> 1) & 1)-((phase >> 1) & 1))


def test_readout_does_not_mislabel_a_consistent_rate_as_verified():
    graph = SwitchGraph((-1,), (-1,))
    marker = PortObservable((1,), (1,))
    answer = count_if_faithful(1, graph, marker, marker)
    assert answer['status'] == 'conditional_on_faithfulness'
    assert not answer['faithfulness_verified']
    assert (answer['period'], answer['section_visits'], answer['pulses']) == (1, 1, 1)
    with pytest.raises(ValueError, match='positive'):
        count_if_faithful(1, graph, PortObservable((0,), (0,)), marker)
    with pytest.raises(ValueError, match='integral'):
        count_if_faithful(1, graph, PortObservable((1,), (2,)), marker)
    with pytest.raises(ValueError, match='between'):
        count_if_faithful(1, graph, marker, PortObservable((2,), (2,)))
    with pytest.raises(ValueError, match='lower bounds'):
        count_if_faithful(3, graph, marker, marker)
    with pytest.raises(ValueError, match='dimensions'):
        count_if_faithful(1, graph, PortObservable((1, 1), (1, 1)), marker)


def test_clock_divisor_saturates_full_prime_powers_without_factoring():
    for n in range(1, 31):
        for p in range(1, 101):
            q = required_clock_part(n, p)
            assert p % q == 0 and lcm(n, q) % p == 0
            for m in range(1, 41):
                assert (m % q == 0) == (lcm(n, m) % p == 0)
    assert required_clock_part(10, 32) == 32
    assert required_clock_part(28, 7520) == 7520
    assert required_clock_part(50, 439822) == 219911
    assert required_clock_part(1 << 255, 1 << 256) == 1 << 256
    assert required_clock_part(6**500, (2**501)*(3**499)*(5**256)) == (2**501)*(5**256)
    assert not clock_period_filter(3, 5, (1 << 1000,))['passes_necessary_condition']
    assert clock_period_filter(3, 5, (5, 8))['passes_necessary_condition']
    assert not clock_period_filter(3, 5, (5, 8))['simulation_constructed']


def test_pair_clock_products_attain_the_lcm_bound():
    for n in (2, 3, 4, 5, 8, 10, 16):
        for m in (1, 2, 3, 5, 8, 12):
            assert recurrent_call_period(pair_with_autonomous_clock(n, m)) == lcm(n, m)


def test_invalid_inputs_do_not_silently_become_clock_claims():
    for n, p in ((0, 1), (1, 0), (True, 5), (3, 2.5)):
        with pytest.raises(ValueError):
            required_clock_part(n, p)
    with pytest.raises(ValueError):
        clock_period_filter(3, 5, (0,))
    with pytest.raises(ValueError):
        pair_with_autonomous_clock(3, True)
    with pytest.raises(ValueError):
        PortObservable((True,), (0,))
