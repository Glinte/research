"""Exponential one-pass event-selection tables on erodible root-color inputs.

The two completions have first deletion times one and two. The lower
bound concerns deterministic subsequential representation size when the
clock is not supplied in advance, not evaluation time or linear memory.
"""

from collections import Counter
from itertools import product
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from binary_sweep_transducer import binary_power, encode_catalan, is_dyck
from cubic_boolean_invariants import second_color
from eroding_prefix import decode_erodible_witness, erodible_witness
from first_deletion_obstruction import common_prefix_length, literal_event
from snaperz import sweep
from template_synthesis import prefix_color


SUFFIXES = ((2, 1, 0), (2, 0, 1))


def construct(bits, padding=0):
    bits = tuple(bits)
    if not bits or any(bit not in (0, 1) for bit in bits):
        raise ValueError('nonempty binary signature required')
    if type(padding) is not int or padding < 0:
        raise ValueError('nonnegative integer padding required')
    inner = erodible_witness(bits)
    parent = inner+(1,)*(padding+2)
    first_inverse = inverse_sweep(parent+(1,))
    prefix = inverse_sweep(first_inverse)
    return {'bits': bits, 'padding': padding, 'inner': inner, 'parent': parent,
            'prefix': prefix, 'suffixes': SUFFIXES,
            'width': 2*len(bits)+10+padding, 'input_cut': 2*len(prefix),
            'construction_work': {
                'inverse_sweeps': sum(bits)+2,
                'inverse_gates': sum((5+2*i)*bit for i, bit in enumerate(bits))+2*len(parent),
                'construction_uses_erasure_search': False}}


def verify(record):
    """Check closure certificates and independently replay both first events."""
    prefix, parent = record['prefix'], record['parent']
    assert decode_erodible_witness(record['inner'], len(record['bits'])) == (
        (4, 0, 0, 0), record['bits'])
    middle = sweep(prefix)
    assert middle[-1] == 0 and middle == inverse_sweep(parent+(1,))
    # Erodibility of prefix||201 follows from this identity and append-one.
    assert inverse_sweep(middle+(1, 1)) == prefix+(2, 0)
    expected = (middle+(1, 1), parent+(2, 0, 1))
    assert expected[0][0] != expected[1][0]
    images, endpoints, waits = [], [], []
    for index, suffix in enumerate(SUFFIXES):
        source = prefix+suffix
        assert len(source) == record['width'] and is_dyck(encode_catalan(source))
        assert prefix_color(source[:3]) == second_color(source) == 0
        elapsed, before_deletion = literal_event(source, 2)
        assert elapsed == index+1
        endpoint = before_deletion[:-1]
        assert endpoint == expected[index]
        assert encode_catalan(before_deletion) == binary_power(encode_catalan(source), elapsed)
        endpoints.append(endpoint)
        images.append(encode_catalan(endpoint))
        waits.append(elapsed)
    ell = common_prefix_length(*images)
    assert ell == min(endpoint[0] for endpoint in endpoints)
    assert images[0][:ell] == images[1][:ell] == '1'*ell
    return {'waits': waits, 'endpoints': endpoints, 'common_prefix_length': ell,
            'normalized_pair': tuple(image[ell:] for image in images),
            'work': {'literal_event_sweeps': 3,
                     'literal_event_gates': 3*(record['width']-1),
                     'identity_sweeps': 3,
                     'identity_gates': 3*len(prefix)-1,
                     'branch_decode_forward_sweeps': sum(record['bits']),
                     'branch_decode_forward_gates': sum((5+2*i)*bit for i, bit in enumerate(record['bits']))}}


def audit_width(r, padding=0):
    pairs, prefixes, common_lengths = set(), set(), Counter()
    work = {}
    for bits in product((0, 1), repeat=r):
        record = construct(bits, padding)
        checked = verify(record)
        pairs.add(checked['normalized_pair'])
        prefixes.add(record['prefix'])
        common_lengths[checked['common_prefix_length']] += 1
        for group in (record['construction_work'], checked['work']):
            for key, value in group.items():
                if type(value) is int:
                    work[key] = work.get(key, 0)+value
    assert len(pairs) == len(prefixes) == 2**r
    return {'bits': r, 'width': record['width'], 'padding': padding,
            'input_cut': record['input_cut'], 'distinct_prefixes': len(prefixes),
            'distinct_normalized_output_pairs': len(pairs),
            'completed_inputs_checked': 2**(r+1),
            'common_prefix_length_counts': dict(sorted(common_lengths.items())),
            'first_deletion_times': [1, 2], 'work': work}


def audit():
    large = []
    for bits, padding in (((0, 1)*32, 0), ((1, 0, 0, 1)*32, 1), ((1, 0)*128, 3)):
        record = construct(bits, padding)
        checked = verify(record)
        large.append({**record, 'waits': checked['waits'], 'endpoints': checked['endpoints'],
                      'common_prefix_length': checked['common_prefix_length'],
                      'proved_state_bound': str(2**len(bits)), 'verification_work': checked['work']})
    return {
        'theorem': 'At width n>=12, any deterministic subsequential transducer for the first-deletion endpoint on erodible inputs with chi=eta=0 and tau in {1,2} needs at least 2^floor((n-10)/2) states',
        'clock_interface': 'tau is not supplied before the input word',
        'controls': [audit_width(r) for r in range(1, 13)],
        'padded_controls': [audit_width(5, p) for p in (1, 2, 7)],
        'large_single_certificates': large,
        'work_scope': 'physical construction, inverse identities, branch decoding, and first events are charged; binary verifier overhead and tuple allocation are not counted',
        'limitations': [
            'explicit deterministic one-way subsequential state count, not computation time',
            'known-clock input interfaces and input rereading are outside the lower bound',
            'ordinary two-sweep evaluation uses linear work and linear state storage',
            'erodible joint-color witnesses need not belong to canonical root cycles',
            'no spatial-rank, known-time erodible, or canonical counting lower bound is inferred',
        ],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2)+'\n')
