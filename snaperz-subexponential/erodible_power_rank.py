"""Identity submatrices for powered sweeps on erodible root-color inputs.

The input suffix is a root block, whose addition preserves the erasure
core. Every row has the SAME output prefix, so every cross-spliced output
is a genuine erodible diagonal image. No common-weight restriction is used.
"""

from itertools import product
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from binary_sweep_transducer import (
    cascade_feed, cascade_final, decode_composition, encode_catalan, is_dyck,
)
from erodible_power_obstruction import construct
from scalar_counter import _advance


def append_root_certificate(parent, root_width):
    """Check I^j(parent || R_k)=B^j(parent) || R_(k-j), 0<=j<=k.

    B(z)=I(z||1). This identity proves c(parent||R_k)=c(parent)
    using the previously proved inverse-sweep and append-one invariance.
    It is a certificate replay, not a necessary part of the constructor.
    """
    if type(root_width) is not int or root_width < 1:
        raise ValueError('positive root width required')
    parent = tuple(parent)
    state = parent+(root_width,)+(0,)*(root_width-1)
    growing, gates = parent, 0
    for remaining in range(root_width-1, -1, -1):
        gates += len(state)-1+len(growing)
        state = inverse_sweep(state)
        growing = inverse_sweep(growing+(1,))
        root = (remaining,)+(0,)*(remaining-1) if remaining else ()
        assert state == growing+root
    return {'inverse_sweeps': 2*root_width, 'inverse_gate_evaluations': gates}


def rank_witness(bits, power=None, padding=0):
    bits = tuple(bits)
    base = construct(bits, power=power, padding=padding)
    prefix, k = base['prefix'], base['power']
    m = len(prefix)
    input_head = encode_catalan(prefix)
    input_tail = '1'*k+'0'*k+'10'*padding
    configuration, emitted = cascade_feed(('N',)*k, input_head)
    assert emitted == '1'*(2*m-k+1)
    after, ones = cascade_feed(configuration, '1'*k)
    assert ones == '1'*(k-1)
    output_head = emitted+ones
    assert output_head == '1'*len(input_head)
    after, response = cascade_feed(after, '0'*k+'10'*padding)
    output_tail = response+cascade_final(after)
    source, target = input_head+input_tail, output_head+output_tail
    assert is_dyck(source) and is_dyck(target)
    assert len(source) == len(target) == 2*(m+k+padding)
    return {
        'bits': tuple(bits), 'power': k, 'width': m+k+padding,
        'cut': 2*m, 'prefix': prefix,
        'input_head': input_head, 'input_tail': input_tail,
        'output_head': output_head, 'output_tail': output_tail,
        'constructor_work': base['construction_work'],
    }


def verify(record):
    source = decode_composition(record['input_head']+record['input_tail'])[:-1]
    state = list(source)
    for _ in range(record['power']):
        _advance(state)
    assert encode_catalan(state) == record['output_head']+record['output_tail']
    membership = append_root_certificate(record['prefix'], record['power'])
    return {'physical_sweeps': record['power'],
            'physical_gate_evaluations': record['power']*(record['width']-1),
            'root_append_certificate': membership}


def audit_width(r, power=None, padding=0, all_crosses=True):
    records = [rank_witness(bits, power, padding)
               for bits in product((0, 1), repeat=r)]
    work = {'constructor_inverse_gates': 0, 'physical_sweeps': 0,
            'physical_gate_evaluations': 0, 'membership_inverse_gates': 0}
    assert len({row['input_head'] for row in records}) == 2**r
    assert len({row['input_tail'] for row in records}) == 1
    assert len({row['output_head'] for row in records}) == 1
    assert len({row['output_tail'] for row in records}) == 2**r
    for row in records:
        checked = verify(row)
        work['constructor_inverse_gates'] += row['constructor_work']['inverse_gates']
        work['physical_sweeps'] += checked['physical_sweeps']
        work['physical_gate_evaluations'] += checked['physical_gate_evaluations']
        work['membership_inverse_gates'] += checked['root_append_certificate']['inverse_gate_evaluations']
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
    return {'bits': r, 'power': records[0]['power'], 'width': records[0]['width'],
            'spatial_cut': records[0]['cut'], 'identity_submatrix_size': len(records),
            'valid_cross_pairs_checked': crosses, 'work': work}


def audit():
    large = []
    for bits in ((0, 1)*32, (1, 0, 0, 1)*32):
        record = rank_witness(bits, padding=3)
        large.append({**record, 'verification_work': verify(record),
                      'proved_rank_bound': str(1 << len(bits))})
    dyadic = []
    for n in (32, 64, 128):
        k = 1 << ((n//2).bit_length()-1)
        r = (k-9)//5
        dyadic.append(audit_width(r, k, n-(4*r+8+k), all_crosses=r <= 8))
    return {
        'theorem': 'For 5r+9<=k<=8r+16 and n>=4r+8+k, the spatial rank of the A_n^k relation on c=chi=eta=0 input AND output pairs is at least 2^r over every field',
        'cut': '8r+16 aligned binary positions',
        'root_append_identity': 'A^-j(x||R_k)=B^j(x)||R_(k-j), B(x)=A^-1(x||1), 0<=j<=k',
        'doubling_corollary': 'For n>=32 and the largest dyadic k<=n/2, rank >=2^floor((k-9)/5) >=2^(n/20-3)',
        'controls': [audit_width(r) for r in range(1, 9)],
        'padded_controls': [audit_width(3, padding=1), audit_width(5, padding=7)],
        'maximum_power_controls': [audit_width(r, power=8*r+16) for r in (3, 5)],
        'dyadic_controls': dyadic,
        'large_single_certificates': large,
        'work_scope': 'inverse construction, physical powers, and root-append certificate replays are charged; binary cascade and cross-word comparison overhead are separate verifier work',
        'limitations': [
            'spatial linear representations in the natural aligned binary order',
            'not a bound for canonical-only inputs, nonlinear circuits, or scalar counting',
            'the exponent is linear in width; literal evaluation is polynomial',
            'no first-deletion endpoint rank bound on erodible inputs is inferred',
            'the constructor does not enumerate erasure paths; full erasure times of the completed inputs are not bounded here',
        ],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2)+'\n')
