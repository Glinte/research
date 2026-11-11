"""Exponential first-event relation rank with erodible input and output.

A prefix whose first event is at time two delays an appended root beyond
its width. A second root is then an independent, exact event timer. The
construction preserves erodibility without searching an erasure orbit.
"""

from itertools import product
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from binary_sweep_transducer import (
    cascade_feed, cascade_final, encode_catalan, is_dyck,
)
from cubic_boolean_invariants import second_color
from erodible_power_obstruction import construct
from erodible_power_rank import append_root_certificate
from scalar_counter import _advance
from template_synthesis import prefix_color


def root(width):
    return (width,)+(0,)*(width-1)


def rank_witness(bits, power=None, padding=0):
    """Construct one witness in polynomial work, without an event search."""
    base = construct(bits, power=power, padding=padding)
    prefix, k = base['prefix'], base['power']
    m, q = len(prefix), k+padding
    input_head = encode_catalan(prefix)
    input_tail = '1'*q+'0'*q+'1'*(k+1)+'0'*(k+1)

    configuration, emitted = cascade_feed(('N',)*k, input_head)
    assert emitted == '1'*(2*m-k+1)
    configuration, ones = cascade_feed(configuration, '1'*k)
    assert ones == '1'*(k-1)
    output_head = emitted+ones
    configuration, response = cascade_feed(configuration, '1'*(q-k)+'0'*q)
    output_tail = response+cascade_final(configuration)+'10'*(k+1)
    width = m+q+k+1
    assert output_head == '1'*(2*m)
    for word in (input_head+input_tail, output_head+output_tail):
        assert len(word) == 2*width and is_dyck(word)
    return {'bits': tuple(bits), 'power': k, 'full_fibre_size': 2*k, 'middle_root_width': q,
            'width': width, 'cut': 2*m, 'prefix': prefix,
            'input_head': input_head, 'input_tail': input_tail,
            'output_head': output_head, 'output_tail': output_tail,
            'constructor_work': base['construction_work']}


def verify(record):
    """Replay every phase, the first-event test, and root-closure identities."""
    y, k, q = record['prefix'], record['power'], record['middle_root_width']
    m = len(y)
    prefix = list(y)
    _advance(prefix)
    assert prefix[-1] == 0
    _advance(prefix)
    assert prefix[-1] == 1
    inner_initial = y+root(q)
    inner = list(inner_initial)
    source = inner_initial+root(k+1)
    state = list(source)
    assert encode_catalan(source) == record['input_head']+record['input_tail']
    assert prefix_color(source[:3]) == second_color(source) == 0
    for time in range(1, k+1):
        _advance(inner)
        assert inner[-1] == 0
        _advance(state)
        timer = (k+1-time,)+(1,)*time+(0,)*(k-time)
        assert tuple(state) == tuple(inner)+timer
        assert state[-1] == int(time == k)
    assert encode_catalan(state) == record['output_head']+record['output_tail']
    assert prefix_color(state[:3]) == second_color(state) == 0
    backward = tuple(state)
    for time in range(1, 2*k+1):
        backward = inverse_sweep(backward)
        assert backward[-1] == int(time == 2*k)
        if time == k:
            assert backward == source
    first = append_root_certificate(y, q)
    second = append_root_certificate(inner_initial, k+1)
    return {
        'physical_sweeps': 2+2*k,
        'physical_gate_evaluations': 2*(m-1)+k*(len(inner_initial)+len(source)-2),
        'fibre_inverse_sweeps': 2*k,
        'fibre_inverse_gates': 2*k*(len(source)-1),
        'root_membership_inverse_sweeps': first['inverse_sweeps']+second['inverse_sweeps'],
        'root_membership_inverse_gates': (first['inverse_gate_evaluations']
                                          +second['inverse_gate_evaluations']),
    }


def audit_width(r, power=None, padding=0, all_crosses=True):
    records = [rank_witness(bits, power, padding) for bits in product((0, 1), repeat=r)]
    work = {}
    for row in records:
        for ledger in (row['constructor_work'], verify(row)):
            for key, value in ledger.items():
                work[key] = work.get(key, 0)+value
    assert len({r['input_head'] for r in records}) == 2**r
    assert len({r['input_tail'] for r in records}) == 1
    assert len({r['output_head'] for r in records}) == 1
    assert len({r['output_tail'] for r in records}) == 2**r
    crosses = 0
    if all_crosses:
        for i, row in enumerate(records):
            for j, column in enumerate(records):
                source = row['input_head']+column['input_tail']
                target = row['output_head']+column['output_tail']
                assert source == row['input_head']+row['input_tail']
                assert target == column['output_head']+column['output_tail']
                assert is_dyck(source) and is_dyck(target)
                assert (target == row['output_head']+row['output_tail']) == (i == j)
                crosses += 1
    return {'bits': r, 'width': records[0]['width'], 'delay': records[0]['power'],
            'full_fibre_size': records[0]['full_fibre_size'],
            'middle_root_width': records[0]['middle_root_width'],
            'spatial_cut': records[0]['cut'], 'identity_submatrix_size': 2**r,
            'valid_cross_pairs_checked': crosses, 'work': work}


def audit():
    large = []
    for bits in ((0, 1)*32, (1, 0, 0, 1)*32):
        record = rank_witness(bits, padding=5)
        large.append({**record, 'verification_work': verify(record),
                      'proved_rank_bound': str(1 << len(bits))})
    return {
        'theorem': 'For 5r+9<=k<=8r+16 and n>=4r+2k+9, the first-event relation has spatial rank at least 2^r on erodible input AND output pairs with both root colors zero',
        'clock_promise': 'every witness has first-event time exactly k; supplying k does not remove the rank bound',
        'scalar_control': 'every target has full endpoint fibre size exactly 2k; the relation-rank bound does not force complicated scalar fibre counts on this family',
        'all_width_corollary': 'For every n>=41, rank is at least 2^floor((n-27)/14)',
        'cut': '8r+16 aligned binary input/output positions',
        'controls': [audit_width(r) for r in range(1, 9)],
        'padded_controls': [audit_width(3, padding=1), audit_width(5, padding=11)],
        'maximum_power_controls': [audit_width(r, power=8*r+16) for r in (2, 5)],
        'large_single_certificates': large,
        'work_scope': 'constructor inverse gates, physical phase replays, and root-membership certificate replays are charged; binary cascade and cross-word verification are additional polynomial work',
        'limitations': [
            'a bound for exact explicit linear representations in aligned binary order',
            'does not establish a counting-time or canonical-only lower bound',
            'the first-event time is linear in width and one witness is evaluated in polynomial time',
            'other encodings, variable orders, nonlinear implicit evaluators, and scalar fibre counts are outside the theorem',
            'no exponential canonical-period growth assumption is used',
        ],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2)+'\n')
