"""A known-time first deletion can contain an arbitrary powered sweep.

The guard has linear width and is constructed without a powered-sweep
oracle. These witnesses concern general Catalan inputs with a finite first
deletion, not inputs promised to erode completely or lie on a root cycle.
"""

from itertools import product
import json
from pathlib import Path

from binary_power_rank import rank_witness, signatures
from binary_sweep_transducer import (
    cascade_feed, decode_composition, encode_catalan, is_dyck, witness,
)
from scalar_counter import _advance


def guard(state, delay):
    if type(delay) is not int or delay < 1:
        raise ValueError("positive integer delay required")
    state = tuple(state)
    if not is_dyck(encode_catalan(state)):
        raise ValueError("Catalan state required")
    return ((delay+3,) + (0,)*(delay+1) + state + (0,)
            + (delay+1,) + (0,)*delay)


def guarded_phase(state_after, delay, elapsed):
    """The proved full state, given the smaller system's elapsed image."""
    if not 0 <= elapsed <= delay:
        raise ValueError("phase outside the guard's proved horizon")
    left = (delay+3-elapsed,) + (1,)*elapsed + (0,)*(delay+1-elapsed)
    timer = (delay+1-elapsed,) + (1,)*elapsed + (0,)*(delay-elapsed)
    return left + tuple(state_after) + (0,) + timer


def contexts(delay, delete=False):
    """Fixed binary contexts before/at the first event."""
    before_left = "1"*(delay+3) + "0"*(delay+2)
    before_right = "0" + "1"*(delay+1) + "0"*(delay+1)
    after_left = "1110" + "10"*delay + "0"
    after_right = "0" + "10"*(delay if delete else delay+1)
    assert len(before_left) == len(after_left) == 2*delay+5
    return before_left, before_right, after_left, after_right


def literal_event(state, bound):
    """Independent physical first-event evaluator; never assumes its time."""
    state = list(state)
    for elapsed in range(1, bound+1):
        _advance(state)
        if state[-1] == 1:
            return elapsed, tuple(state)
    raise TimeoutError("no first deletion within the supplied bound")


def common_prefix_length(left, right):
    for i, (a, b) in enumerate(zip(left, right)):
        if a != b:
            return i
    return min(len(left), len(right))


def deterministic_audit(delay, padding=0):
    """Check fixed-LCP residual witnesses for 2^k distinct machine states."""
    in_left, in_right, out_left, out_right = contexts(delay, delete=True)
    residuals = set()
    literal_steps = literal_gates = 0
    input_suffixes = [set(), set()]
    for signature in product("SR", repeat=delay):
        base = witness(signature, padding)
        _, emitted = cascade_feed(("N",)*delay, base['prefix'])
        images = []
        for i, key in enumerate(('zero_suffix', 'one_suffix')):
            word = in_left + base['prefix'] + base[key] + in_right
            original = decode_composition(base['prefix']+base[key])[:-1]
            source = guard(original, delay)
            assert encode_catalan(source) == word and is_dyck(word)
            elapsed, endpoint = literal_event(source, delay)
            assert elapsed == delay
            image = encode_catalan(endpoint[:-1])
            target_inner = list(original)
            for _ in range(delay):
                _advance(target_inner)
            assert image == out_left + encode_catalan(target_inner) + out_right
            literal_steps += 2*delay
            literal_gates += delay*(len(source)+len(original)-2)
            images.append(image)
            input_suffixes[i].add(base[key]+in_right)
        boundary = len(out_left)+len(emitted)
        assert common_prefix_length(*images) == boundary
        assert images[0][boundary] == '0' and images[1][boundary] == '1'
        residuals.add(images[0][boundary:])
    assert len(residuals) == 2**delay
    assert all(len(suffixes) == 1 for suffixes in input_suffixes)
    return {'delay': delay, 'width': 9*delay+6+padding,
            'input_cut': 13*delay+6, 'output_common_prefix_length': 12*delay+6,
            'distinct_residuals': len(residuals), 'literal_event_checks': 2**(delay+1),
            'literal_sweep_evaluations': literal_steps,
            'literal_gate_evaluations': literal_gates}


def rank_audit(delay, padding=0):
    """Identity submatrix entirely inside the finite-first-event promise."""
    in_left, in_right, out_left, out_right = contexts(delay)
    records = [rank_witness(s, padding) for s in signatures(delay, delay//2)]
    actual = []
    for record in records:
        original = decode_composition(record['input_head']+record['input_tail'])[:-1]
        source = guard(original, delay)
        assert encode_catalan(source) == in_left+record['input_head']+record['input_tail']+in_right
        elapsed, target = literal_event(source, delay)
        assert elapsed == delay
        expected = out_left+record['output_head']+record['output_tail']+out_right
        assert encode_catalan(target) == expected
        actual.append(expected)
    for i, row in enumerate(records):
        for j, column in enumerate(records):
            candidate = out_left+row['output_head']+column['output_tail']+out_right
            assert is_dyck(candidate)
            assert (candidate == actual[i]) == (i == j)
    n = 10*delay+6+padding
    return {'delay': delay, 'width': n, 'cut': 13*delay+6,
            'identity_submatrix_size': len(records),
            'literal_event_checks': len(records),
            'literal_sweep_evaluations': delay*len(records),
            'literal_gate_evaluations': delay*len(records)*(n-1),
            'valid_cross_pairs_checked': len(records)**2,
            'inner_witness_constructor': 'binary_power_rank.rank_witness (separately verified)'}


def audit():
    return {
        'embedding': 'width m+2k+4; first deletion exactly k; endpoint contains A_m^k x',
        'deterministic_state_bound': 'at least 2^k for n>=9k+6',
        'spatial_rank_bound': 'at least binomial(k,floor(k/2)) for n>=10k+6, every field',
        'additional_input_promises': {
            'joint_root_colors': 'chi=eta=0 for every witness when k>=2',
            'sixteen_zero_section': 'every witness starts exactly in the certified section when k>=15',
            'reason': 'the input begins (k+3, 0^(k+1)); no orbit search or extra width is needed',
        },
        'deterministic_controls': [deterministic_audit(k) for k in range(1, 8)],
        'rank_controls': [rank_audit(k) for k in range(1, 9)],
        'padded_controls': [deterministic_audit(4, 5), rank_audit(5, 4)],
        'limitations': [
            'general Catalan finite-first-deletion promise; not canonical-only or erodible-only',
            'endpoint compilation, not a bound on computing the elapsed time alone',
            'literal evaluation at these known linear delays is polynomial',
            'no general counting lower bound or canonical period growth claim',
        ],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
