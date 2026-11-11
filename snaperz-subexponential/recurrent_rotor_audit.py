"""Paid controls for recurrent rotor readout and autonomous clock bounds."""

import hashlib
import itertools
import json
from math import gcd, lcm
from pathlib import Path

from arrival_threshold import SwitchGraph
from recurrent_rotor_counting import (PortObservable, clock_period_filter,
                                     count_if_faithful, pair_with_autonomous_clock)
from rotor_pair import invoke
from rotor_period import recurrent_call_period, recurrent_port_rates
from rotor_register import path_register, register_value
from snaperz import height, sweep


def trace_invocation(graph, phase, max_steps=1000000):
    """Independent literal reference with port counts and an explicit cap."""
    counts = [[0]*len(graph.even), [0]*len(graph.even)]
    vertex, steps, seen = graph.start, 0, set()
    while vertex >= 0:
        if (vertex, phase) in seen:
            raise ValueError('nonterminating reference invocation')
        if steps >= max_steps:
            raise RuntimeError('reference step cap reached')
        seen.add((vertex, phase))
        port = (phase >> vertex) & 1
        counts[port][vertex] += 1
        phase ^= 1 << vertex
        vertex = (graph.even, graph.odd)[port][vertex]
        steps += 1
    assert vertex == -1
    return phase, tuple(counts[0]), tuple(counts[1]), steps


def graph_audit(max_switches=3):
    """Check actual recurrent port totals, extending the old period audit."""
    records = []
    for size in range(1, max_switches+1):
        totals = dict(switches=size, graphs=0, stopping=0, nonstopping=0,
                      initial_memories=0, recurrent_cycles=0, rotor_steps=0,
                      independent_reference_steps=0, port_equalities=0)
        for edges in itertools.product(range(-1, size), repeat=2*size):
            graph = SwitchGraph(edges[:size], edges[size:])
            totals['graphs'] += 1
            try:
                rates = recurrent_port_rates(graph)
            except ValueError:
                totals['nonstopping'] += 1
                continue
            totals['stopping'] += 1
            expected_period = lcm(*(f.denominator for f in rates))
            calls = []
            for phase in range(1 << size):
                call = trace_invocation(graph, phase)
                assert invoke(graph, phase) == (-1, call[0])
                calls.append(call)
                totals['initial_memories'] += 1
                totals['rotor_steps'] += call[3]
                totals['independent_reference_steps'] += call[3]
            finished = set()
            for phase in range(1 << size):
                positions, sequence = {}, []
                while phase not in finished and phase not in positions:
                    positions[phase] = len(sequence)
                    sequence.append(phase)
                    phase = calls[phase][0]
                if phase in positions:
                    cycle = sequence[positions[phase]:]
                    assert len(cycle) == expected_period
                    for v, rate in enumerate(rates):
                        for port in (0, 1):
                            assert sum(calls[r][port+1][v] for r in cycle) == len(cycle)*rate
                            totals['port_equalities'] += 1
                    totals['recurrent_cycles'] += 1
                finished.update(positions)
        records.append(totals)
    return records


def paid_canonical_control(n, max_sweeps=10000):
    """Compile an ALREADY ENUMERATED lap into a unary phase graph.

    This pays p sweeps, O(np) state storage, and p-1 switches. It is solely
    an end-to-end readout control; its section marker also uses the paid
    lap's section total. It is not an efficient Snaperz constructor.
    """
    if type(n) is not int or n < 1:
        raise ValueError('positive integer width required')
    root = (n,)+(0,)*(n-1)
    rows, state = [], root
    while True:
        if len(rows) >= max_sweeps:
            raise RuntimeError('source sweep cap reached')
        rows.append(state)
        state = sweep(state)
        if state == root:
            break
    p, v = len(rows), sum(x[-1] for x in rows)
    if p == 1:
        graph = SwitchGraph((-1,), (-1,))
        root_marker = section_marker = PortObservable((1,), (1,))
        initial, calls = 0, 2
    else:
        path = path_register(p)
        graph = SwitchGraph(path.even, tuple(-1 if q < 0 else q for q in path.odd))
        root_marker = PortObservable((0,)*(p-1), (0,)*(p-2)+(1,))
        word = [rows[(j+1) % p][-1] for j in range(p)]
        odd = [-w for w in word[:-1]]
        odd[-1] += v
        section_marker = PortObservable(tuple(word[:-1]), tuple(odd))
        initial, calls = (1 << (p-1))-1, p
    phase, rotor_steps = initial, 0
    for t in range(calls):
        decoded_index = 0 if p == 1 else (register_value(phase, p)+1) % p
        assert rows[decoded_index] == rows[t % p]
        next_phase, evens, odds, steps = trace_invocation(graph, phase)
        assert root_marker.evaluate(evens, odds) == (t % p == 0)
        assert section_marker.evaluate(evens, odds) == rows[t % p][-1]
        phase, rotor_steps = next_phase, rotor_steps+steps
    assert phase == initial
    answer = count_if_faithful(n, graph, root_marker, section_marker)
    epsilon = int(p % 2 == 0 and height(rows[p//2]) == 1)
    assert (answer['period'], answer['section_visits'], answer['epsilon']) == (p, v, epsilon)
    return {'width': n, 'period': p, 'section_visits': v,
            'epsilon': epsilon, 'pulses': answer['pulses'],
            'root_rate': str(answer['root_rate']), 'section_rate': str(answer['section_rate']),
            'switches': len(graph.even), 'complete_memory_period': answer['complete_memory_period'],
            'source_sweeps': p, 'source_gate_evaluations': p*(n-1),
            'stored_source_coordinates': n*p, 'source_section_sum_terms': p,
            'marker_word_section_reads': p if p > 1 else 0,
            'literal_section_checks': calls,
            'literal_rotor_invocations': calls, 'literal_rotor_steps': rotor_steps,
            'rational_system_dimension': len(graph.even),
            'marker_faithfulness': 'checked literally for this paid periodic control',
            'fast_constructor': False}


def audit():
    small_graphs = graph_audit()
    canonical = [paid_canonical_control(n) for n in range(1, 13)]
    products = []
    for mass in (2, 3, 4, 5, 8, 10, 16):
        for m in (1, 2, 3, 5, 8, 12):
            graph = pair_with_autonomous_clock(mass, m)
            D = recurrent_call_period(graph)
            assert D == lcm(mass, m)
            phase, seen, steps, calls = 0, {}, 0, 0
            while phase not in seen:
                seen[phase] = calls
                value = register_value(phase & ((1 << (mass-1))-1), mass)
                phase, _, _, work = trace_invocation(graph, phase)
                after = register_value(phase & ((1 << (mass-1))-1), mass)
                assert after == (value-1) % mass
                steps, calls = steps+work, calls+1
            assert calls-seen[phase] == D
            products.append({'pair_mass': mass, 'clock_period': m,
                             'switches': len(graph.even), 'memory_period': D,
                             'transient_calls': seen[phase], 'literal_calls': calls,
                             'literal_rotor_steps': steps, 'canonical_sweep_simulator': False})

    here = Path(__file__).resolve().parent
    prior_name = 'results/support-history.json'
    prior = json.loads((here/prior_name).read_text())
    clock_bounds = []
    parameters = [(r['width'], r['period'], 'paid canonical control above') for r in canonical]
    parameters += [(r['width'], r['reference_period'], prior_name)
                   for r in prior['canonical_grammar_bounds']['bounds']]
    for n, p, source in parameters:
        required = clock_period_filter(n, p)['required_clock_divisor']
        odd_excess = required
        while odd_excess % 2 == 0:
            odd_excess //= 2
        clock_bounds.append({'width': n, 'period': p, 'source': source,
                             'new_sweeps_for_bound': 0, 'required_clock_divisor': required,
                             'weaker_quotient': p//gcd(p, n),
                             'some_power_of_two_clock_can_pass': odd_excess == 1,
                             'condition_scope': 'affine data charge and autonomous clock modules'})

    transient_graph = SwitchGraph((-1, -1), (1, -1))
    transient = {'rates': [str(f) for f in recurrent_port_rates(transient_graph)],
                 'initial_memories': [0, 1],
                 'first_invocation_lengths': [trace_invocation(transient_graph, r)[3] for r in (0, 1)],
                 'first_uses_of_port_0_odd': [trace_invocation(transient_graph, r)[2][0] for r in (0, 1)],
                 'purpose': 'recurrent rates do not determine first-hit counts'}
    names = ('recurrent_rotor_counting.py', 'recurrent_rotor_audit.py',
             'test_recurrent_rotor_counting.py', 'rotor_period.py', 'rotor_pair.py',
             'rotor_register.py', 'arrival_threshold.py', 'snaperz.py', prior_name)
    return {'scope': 'Conditional recurrent readout and autonomous-clock obstruction',
            'small_graph_traffic_audit': small_graphs, 'paid_canonical_controls': canonical,
            'sharp_pair_clock_controls': products, 'canonical_clock_requirements': clock_bounds,
            'first_hit_counterexample': transient,
            'source_sha256': {s: hashlib.sha256((here/s).read_bytes()).hexdigest() for s in names},
            'limitations': [
                'No uniformly efficient canonical simulator or marker constructor is supplied',
                'Canonical controls pay the entire orbit and use its section word and total',
                'Flow readout checks arithmetic only; the faithfulness promise needs separate proof',
                'The clock obstruction requires affine data charge and autonomous module calls',
                'Joint nonlinear encodings and data-dependent clock activations remain open',
                'No first-hit ARRIVAL algorithm or unconditional canonical-period bound follows']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
