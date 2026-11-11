"""Paid audits of streaming order independence and nonlinear query witnesses."""

from dataclasses import replace
from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path

from arrival_threshold import SwitchGraph
from pair_charge_clock import lifted_state, pair_cancellation
from pair_marginal_obstruction import INTEGER_DELTA, initial_history
from rotor_pair import invoke
from snaperz import sweep
from streaming_rotor import (aggregate_input, aggregate_signature, dual_rail_and_graph,
                             dual_rail_code, input_capacity, run_word,
                             timestamp_inner_product, total_input_capacity)


def graph_audit(max_switches=2):
    records = []
    for size in range(1, max_switches+1):
        stats = dict(switches=size, graphs=0, stream_pairs=0, completed_pairs=0,
                     nonterminating_pairs=0, literal_rotor_steps=0, independent_invocations=0)
        units = [tuple(int(i == j) for i in range(size)) for j in range(size)]
        for edges in product(range(-2, size), repeat=2*size):
            graph = SwitchGraph(edges[:size], edges[size:])
            stats['graphs'] += 1
            for initial in range(1 << size):
                for a, b in product(range(size), repeat=2):
                    frames = (units[a], units[b])
                    forward = run_word(graph, initial, frames)
                    backward = run_word(graph, initial, frames[::-1])
                    combined = run_word(graph, initial, (aggregate_input(frames),))
                    runs = (forward, backward, combined)
                    assert all(r['status'] != 'inconclusive' for r in runs)
                    assert forward['status'] == backward['status'] == combined['status']
                    if forward['status'] == 'complete':
                        assert aggregate_signature(forward) == aggregate_signature(backward) == aggregate_signature(combined)
                        stats['completed_pairs'] += 1
                    else:
                        stats['nonterminating_pairs'] += 1
                    phase, exits = initial, []
                    for entry in (a, b):
                        sink, phase = invoke(replace(graph, start=entry), phase)
                        stats['independent_invocations'] += 1
                        if sink is None:
                            assert forward['status'] == 'nonterminating'
                            break
                        exits.append(sink)
                    else:
                        assert forward['status'] == 'complete'
                        assert phase == forward['phase_after_completed_frames']
                        assert (exits.count(-1), exits.count(-2)) == forward['exit_counts']
                    stats['stream_pairs'] += 1
                    stats['literal_rotor_steps'] += sum(r['rotor_steps'] for r in runs)
        records.append(stats)
    return records


def and_control():
    graph = dual_rail_and_graph()
    single = []
    for a, b in product((0, 1), repeat=2):
        result = run_word(graph, 0, (dual_rail_code(a, b),))
        assert result['status'] == 'complete' and result['exit_counts'][1] == a*b
        single.append({'bits': (a, b), 'signals': result['exit_counts'][1],
                       'literal_rotor_steps': result['rotor_steps']})
    words = (((0, 0), (1, 1)), ((0, 1), (1, 0)))
    codes = [tuple(dual_rail_code(*bits) for bits in word) for word in words]
    runs = [run_word(graph, 0, code) for code in codes]
    assert aggregate_input(codes[0]) == aggregate_input(codes[1])
    assert aggregate_signature(runs[0]) == aggregate_signature(runs[1])
    return {'graph_even': graph.even, 'graph_odd': graph.odd, 'one_shot_controls': single,
            'streams': [{'inputs': word, 'desired_signals': [a*b for a, b in word],
                         'actual_signals': [frame['exit_counts'][1] for frame in run['frames']],
                         'aggregate_code': aggregate_input(code), 'run': run}
                        for word, code, run in zip(words, codes, runs)],
            'scope': 'one-shot correct, stateless reuse fails at query two'}


def audit():
    small = graph_audit()
    and_case = and_control()
    base = initial_history(16, 435)
    canonical = []
    consecutive = []
    for width in (16, 17, 18, 32, 33, 34, 64, 65, 66, 128, 129, 130):
        rows = {t: lifted_state(width, t, base) for t, _ in INTEGER_DELTA}
        check = pair_cancellation(rows, INTEGER_DELTA)
        assert check['cancels']
        query_words, output_words = [], []
        for sign in (1, -1):
            times = [t for t, c in INTEGER_DELTA if c == sign]
            outputs = []
            for t in times:
                after = sweep(rows[t])
                assert after == lifted_state(width, t+1, base)
                outputs.append(after[11])
            query_words.append(times)
            output_words.append(outputs)
        assert list(map(sum, output_words)) == [5, 9]
        canonical.append({'width': width, 'query_times_from_all_ones': query_words,
                          'updated_coordinate': 11, 'updated_values': output_words,
                          'output_totals': list(map(sum, output_words)),
                          'prefix_aware_pair_code_certificate': check,
                          'literal_successor_sweeps': 8, 'literal_successor_gates': 8*(width-1),
                          'query_order_is_canonical_execution': False})
        # A separate, weaker encoding class has a witness consisting of
        # two actual consecutive canonical arcs, with arbitrary start phase.
        q, remainder = divmod(width, 16)
        arcs = [tuple(lifted_state(width, start+j, base) for j in range(4)) for start in (174, 278)]

        def split(state):
            left = tuple(value for b in range(q) for value in state[16*b:16*b+8])+state[16*q:]
            right = tuple(value for b in range(q) for value in state[16*b+8:16*b+16])
            return left, right

        parts = [[split(state) for state in arc] for arc in arcs]
        assert [pair[0] for pair in parts[0]] == [pair[0] for pair in parts[1]]
        assert Counter(pair[1] for pair in parts[0]) == Counter(pair[1] for pair in parts[1])
        values = []
        for start, arc in zip((174, 278), arcs):
            after = [sweep(state) for state in arc]
            assert all(state == lifted_state(width, start+j+1, base) for j, state in enumerate(after))
            values.append([state[7] for state in after])
        assert values == [[0, 0, 0, 5], [0, 0, 0, 3]]
        consecutive.append({'width': width, 'arc_starts_from_all_ones': [174, 278], 'queries_per_arc': 4,
                            'query_order_is_canonical_execution': True,
                            'first_group_cells': 8*q+remainder, 'second_group_cells': 8*q,
                            'encoding_scope': 'arbitrary separate functions on the two entire groups',
                            'updated_coordinate': 7, 'updated_values': values, 'output_totals': [5, 3],
                            'literal_successor_sweeps': 8, 'literal_successor_gates': 8*(width-1),
                            'initial_memory_independent_of_start_phase_required': True})

    affine = []
    for n in (3, 4, 8, 16, 32, 64, 256):
        root, next_state, previous = (n,)+(0,)*(n-1), (n-1, 1)+(0,)*(n-2), (1, n-1)+(0,)*(n-2)
        coeff = (n-2, -(n-1), 1)
        states = (root, next_state, previous)
        assert sum(coeff) == 0
        assert all(sum(c*x[i] for c, x in zip(coeff, states)) == 0 for i in range(n))
        outputs = tuple(sweep(x) for x in states)
        assert outputs[0] == next_state and outputs[2] == root
        contrast = sum(c*y[0] for c, y in zip(coeff, outputs))
        assert contrast == n
        affine.append({'width': n, 'coefficients': coeff, 'states': states,
                       'successor_heads': [x[0] for x in outputs], 'output_contrast': contrast,
                       'queries_per_witness_word': n-1, 'literal_sweeps': 3, 'literal_gates': 3*(n-1)})

    timed_small = dict(cases=0, literal_rotor_steps=0, encoder_iterations=0, decoder_iterations=0)
    graph = SwitchGraph((-1,), (-1,))
    for H in range(1, 5):
        for bits in product((0, 1), repeat=2*H):
            a, b = bits[:H], bits[H:]
            encoded = timestamp_inner_product(a, b)
            frames = tuple((3**t*(u+v),) for t, (u, v) in enumerate(zip(a, b)))
            actual = run_word(graph, 0, frames)
            assert actual['status'] == 'complete'
            total = actual['exit_counts'][0]
            assert total == encoded['encoded_tokens']
            decoded = sum((total//3**t) % 3 == 2 for t in range(H))
            assert decoded == encoded['decoded_inner_product'] == sum(u*v for u, v in zip(a, b))
            timed_small['cases'] += 1
            timed_small['literal_rotor_steps'] += actual['rotor_steps']
            timed_small['encoder_iterations'] += H
            timed_small['decoder_iterations'] += H
    timed_large = []
    for H in (16, 64, 256):
        a, b = tuple(t % 2 for t in range(H)), tuple((t//3) % 2 for t in range(H))
        record = timestamp_inner_product(a, b)
        assert record['decoded_inner_product'] == sum(u*v for u, v in zip(a, b))
        timed_large.append(record)
    capacities = []
    for log_H in (4, 8, 16, 32, 64, 256):
        H = 1 << log_H
        for N in sorted({min(log_H, 256), min(2*log_H, 256)}):
            for per_frame in (False, True):
                T = (H if per_frame else 1)*(1 << N)
                bound = total_input_capacity(H, N, T)
                box = input_capacity(H, (T,)*N)
                assert bound['floor_log2_input_capacity'] <= box['floor_log2_input_capacity']
                capacities.append({'log2_horizon': log_H, 'switches': N,
                                   'token_budget_per_frame': per_frame,
                                   'exact_total_capacity': bound,
                                   'box_capacity_bits': box['floor_log2_input_capacity']})
    here = Path(__file__).resolve().parent
    names = ('streaming_rotor.py', 'streaming_rotor_audit.py', 'test_streaming_rotor.py',
             'arrival_threshold.py', 'rotor_pair.py', 'pair_charge_clock.py',
             'pair_marginal_obstruction.py', 'snaperz.py')
    return {'scope': 'Universal stateless query interfaces, not closed canonical simulations',
            'all_small_graphs': small, 'dual_rail_and': and_case,
            'canonical_prefix_pair_query_obstruction': canonical,
            'consecutive_canonical_block_query_obstruction': consecutive,
            'consecutive_base_arcs': {start: base[start:start+4] for start in (174, 278)},
            'base_history_cost': {'sweeps': 435, 'gates': 435*15},
            'all_width_affine_query_obstruction': affine,
            'literal_timestamp_controls': timed_small, 'arithmetic_timestamp_controls': timed_large,
            'time_dependent_code_capacity_bounds': capacities,
            'source_sha256': {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            'limitations': [
                'Correctness on arbitrary query words is stronger than correctness on the canonical schedule',
                'Input-dependent resets, coupled nonlinear encoders, and ordered external readouts change the interface',
                'The timestamp construction pays linear input bit capacity and external decoding work in its horizon',
                'Passing an injection-capacity test is not a compiler construction',
                'No growth assumption on p_n or unrestricted Snaperz counting lower bound is used']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
