from itertools import product
from collections import Counter
from math import comb

import pytest

from arrival_threshold import SwitchGraph
from pair_charge_clock import lifted_state, pair_cancellation
from pair_marginal_obstruction import INTEGER_DELTA, initial_history
from snaperz import sweep
from streaming_rotor import (aggregate_input, aggregate_signature, dual_rail_and_graph,
                             dual_rail_code, input_capacity, run_word,
                             timestamp_inner_product, total_input_capacity)
from streaming_rotor_audit import and_control, graph_audit


def test_all_graphs_through_two_switches_have_order_independent_complete_traffic():
    rows = graph_audit()
    assert [row['graphs'] for row in rows] == [9, 256]
    assert sum(row['stream_pairs'] for row in rows) == 4114
    assert all(row['completed_pairs']+row['nonterminating_pairs'] == row['stream_pairs'] for row in rows)


def test_one_shot_dual_rail_and_does_not_become_a_reusable_gate():
    record = and_control()
    first, second = record['streams']
    assert first['desired_signals'] == first['actual_signals'] == [0, 1]
    assert second['desired_signals'] == [0, 0] and second['actual_signals'] == [0, 1]
    assert first['aggregate_code'] == second['aggregate_code'] == (2, 2)
    assert aggregate_signature(first['run']) == aggregate_signature(second['run'])
    # A completely arbitrary potential on these four memories still has
    # equal endpoint corrections on the two streams.
    potential = (0, 17, -9, 31)
    corrected = []
    for word in record['streams']:
        corrected.append(sum(frame['exit_counts'][1]+potential[frame['after']]-potential[frame['before']]
                             for frame in word['run']['frames']))
    assert corrected[0] == corrected[1]


def test_affine_readout_and_an_explicitly_nonlinear_encoder_are_valid_controls():
    linear = SwitchGraph((-2, -1, -1), (-2, -1, -1))
    nonlinear = SwitchGraph((-2, -1), (-2, -1))
    alphabet = tuple(product((0, 1), repeat=2))
    for word in product(alphabet, repeat=4):
        for initial in (0, 7):
            frames = tuple((a, b, 2-a-b) for a, b in word)
            result = run_word(linear, initial, frames)
            assert [r['exit_counts'][1] for r in result['frames']] == [a for a, _ in word]
        # The input encoder performs AND here; routing only reports it.
        frames = tuple((a*b, 1-a*b) for a, b in word)
        result = run_word(nonlinear, 0, frames)
        assert [r['exit_counts'][1] for r in result['frames']] == [a*b for a, b in word]


def test_canonical_pair_feature_input_words_have_different_successor_totals():
    base = initial_history(16, 435)
    for n in (16, 17, 18, 32, 33, 34):
        rows = {t: lifted_state(n, t, base) for t, _ in INTEGER_DELTA}
        assert pair_cancellation(rows, INTEGER_DELTA)['cancels']
        totals = [sum(sweep(rows[t])[11] for t, c in INTEGER_DELTA if c == sign) for sign in (1, -1)]
        assert totals == [5, 9]


def test_consecutive_canonical_arcs_alias_under_separate_whole_block_codes():
    base = initial_history(16, 435)
    for n in (16, 17, 18, 32, 33, 34):
        q, _ = divmod(n, 16)
        arcs = [[lifted_state(n, start+t, base) for t in range(4)] for start in (174, 278)]

        def split(x):
            return (tuple(a for b in range(q) for a in x[16*b:16*b+8])+x[16*q:],
                    tuple(a for b in range(q) for a in x[16*b+8:16*b+16]))

        for group in (0, 1):
            assert Counter(split(x)[group] for x in arcs[0]) == Counter(split(x)[group] for x in arcs[1])
        for arc in arcs:
            assert all(sweep(x) == y for x, y in zip(arc, arc[1:]))
        assert [[sweep(x)[7] for x in arc] for arc in arcs] == [[0, 0, 0, 5], [0, 0, 0, 3]]


def test_exact_capacity_checks_avoid_building_two_to_a_huge_horizon():
    for m in range(1, 5):
        for T in range(9):
            vectors = sum(sum(x) <= T for x in product(range(T+1), repeat=m))
            assert vectors == comb(T+m, m)
            for H in range(1, 6):
                assert total_input_capacity(H, m, T)['passes_necessary_condition'] == (vectors >= 1 << H)
    assert not input_capacity(1 << 256, ((1 << 256),)*16)['passes_necessary_condition']
    assert input_capacity(3, (7,))['passes_necessary_condition']
    assert not input_capacity(3, (6,))['passes_necessary_condition']
    assert not total_input_capacity(3, 2, 1)['encoding_constructed']


def test_timestamp_escape_pays_for_the_input_bits_and_external_decoder():
    graph = SwitchGraph((-1,), (-1,))
    for bits in product((0, 1), repeat=6):
        a, b = bits[:3], bits[3:]
        encoded = timestamp_inner_product(a, b)
        actual = run_word(graph, 0, tuple((3**t*(x+y),) for t, (x, y) in enumerate(zip(a, b))))
        assert actual['exit_counts'][0] == encoded['encoded_tokens']
        assert encoded['decoded_inner_product'] == sum(x*y for x, y in zip(a, b))
    large = timestamp_inner_product((1,)*256, (1,)*256)
    assert large['encoded_token_bits'] == large['worst_case_token_bits'] > 256
    assert large['external_decoder_iterations'] == 256 and large['literal_rotor_steps'] == 0
    assert large['decoded_inner_product'] == 256


def test_reference_caps_keep_only_completed_frames_and_reject_invalid_inputs():
    trap = SwitchGraph((-1, 1), (-1, 1))
    result = run_word(trap, 0, ((1, 0), (0, 1)))
    assert result['status'] == 'nonterminating' and result['frames_completed'] == 1
    assert result['phase_after_completed_frames'] == 1 and result['even_counts'] == (1, 0)
    assert run_word(dual_rail_and_graph(), 0, ((1, 1),), max_tokens=1)['status'] == 'inconclusive'
    assert run_word(dual_rail_and_graph(), 0, ((1, 1),), max_steps=0)['frames_completed'] == 0
    with pytest.raises(ValueError):
        aggregate_signature(result)
    with pytest.raises(ValueError):
        run_word(trap, 0, ((-1, 0),))
    with pytest.raises(ValueError):
        dual_rail_code(True, 0)
    with pytest.raises(ValueError):
        timestamp_inner_product((1, 0), (1,))
