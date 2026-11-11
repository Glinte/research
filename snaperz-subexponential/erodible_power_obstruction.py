"""Exponential deterministic power-transducer witnesses inside the erodible domain.

Every input also has both known root colors zero. Membership follows from
append-one and inverse-sweep identities; no erasure classifier is used by
the constructor. The encoded prefixes, not necessarily their completed
inputs, have linear erasure time. This is a representation-size bound.
"""

from collections import Counter
from itertools import product
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from binary_sweep_transducer import (
    binary_power, cascade_feed, encode_catalan, is_dyck,
)
from cubic_boolean_invariants import second_color
from eroding_prefix import erase_step
from first_deletion_obstruction import common_prefix_length, literal_event
from snaperz import sweep
from template_synthesis import prefix_color


SEED = (1, 3, 0, 0, 1, 1, 1)  # U_7: seven consecutive G deletions.


def construct(bits, padding=0, power=None):
    bits = tuple(bits)
    if not bits or any(bit not in (0, 1) for bit in bits):
        raise ValueError('nonempty binary signature required')
    if type(padding) is not int or padding < 0:
        raise ValueError('nonnegative integer padding required')
    r = len(bits)
    power = 5*r+9 if power is None else power
    if type(power) is not int or not 5*r+9 <= power <= 8*r+16:
        raise ValueError('power must lie between 5r+9 and 8r+16')
    work = {'inverse_sweeps': 0, 'inverse_gates': 0}

    def inverse(state):
        work['inverse_sweeps'] += 1
        work['inverse_gates'] += len(state)-1
        return inverse_sweep(state)

    def birth(state):
        return inverse(state+(1,))

    state, code = SEED, '1'*7
    for bit in bits:
        state = birth(state)
        if bit:
            assert state[-1] == 0
            state = inverse(state)
        for _ in range(3):
            state = birth(state)
        assert state[-2:] == (1, 1)
        code = ('11101' if bit else '1111')+code
    # This adds one deletion behind an initial idle sweep. Its first ordinary
    # image ends in zero, making BOTH fixed two-cell completions erodible.
    prefix = inverse(birth(state))
    code = '01'+code
    return {'bits': bits, 'prefix': prefix, 'erasure_word': code,
            'power': power, 'width': 4*r+10+padding,
            'input_cut': 8*r+16, 'output_common_prefix_length': 8*r+18-power,
            'suffixes': ((1, 1)+(1,)*padding, (2, 0)+(1,)*padding),
            'construction_work': work}


def verify(record):
    """Independent physical replays plus exact binary prefix/response checks."""
    prefix, code, power = record['prefix'], record['erasure_word'], record['power']
    assert is_dyck(encode_catalan(prefix))
    assert prefix_color(prefix[:3]) == second_color(prefix) == 0
    assert sweep(prefix)[-1] == 0
    # The second completion is an inverse sweep of an erodible state formed
    # using only append-one closure. This checks the concrete certificate.
    assert inverse_sweep(sweep(prefix)+(1, 1)) == prefix+(2, 0)
    state, actual_code, erasure_gates = prefix, '', 0
    while state and len(actual_code) <= len(code):
        erasure_gates += len(state)-1
        after = erase_step(state)
        actual_code += str(int(len(after) < len(state)))
        state = after
    assert not state and actual_code == code
    padded_code = code+'0'*(power-len(code))
    expected_configuration = ('N',)+tuple('R' if bit == '1' else 'S'
                                         for bit in padded_code[1:])
    configuration, emitted = cascade_feed(('N',)*power, encode_catalan(prefix))
    assert configuration == expected_configuration
    assert emitted == '1'*(record['output_common_prefix_length']-1)
    images, literal_gates = [], 0
    for suffix in record['suffixes']:
        source = prefix+suffix
        assert len(source) == record['width']
        assert is_dyck(encode_catalan(source))
        state = source
        for _ in range(power):
            state = sweep(state)
        literal_gates += power*(len(source)-1)
        image = encode_catalan(state)
        assert image == binary_power(encode_catalan(source), power)
        images.append(image)
    cut = record['output_common_prefix_length']
    assert common_prefix_length(*images) == cut
    assert images[0][:cut] == images[1][:cut] == '1'*cut
    assert images[0][cut] == '1' and images[1][cut] == '0'
    return {'zero_completion_residual': images[0][cut:],
            'work': {'prefix_erasure_sweeps': len(code),
                     'prefix_erasure_gates': erasure_gates,
                     'literal_power_sweeps': 2*power,
                     'literal_power_gates': literal_gates,
                     'membership_certificate_sweeps': 3,
                     'membership_certificate_gates': 3*len(prefix)-1}}


def audit_width(r, padding=0, power=None):
    prefixes, residuals, codes = set(), set(), set()
    work = {}
    for bits in product((0, 1), repeat=r):
        record = construct(bits, padding, power)
        checked = verify(record)
        prefixes.add(record['prefix'])
        codes.add(record['erasure_word'])
        residuals.add(checked['zero_completion_residual'])
        for group in (record['construction_work'], checked['work']):
            for key, value in group.items():
                work[key] = work.get(key, 0)+value
    assert len(prefixes) == len(codes) == len(residuals) == 2**r
    return {'bits': r, 'width': record['width'], 'power': record['power'],
            'input_cut': record['input_cut'],
            'output_common_prefix_length': record['output_common_prefix_length'],
            'distinct_erodible_prefixes': len(prefixes),
            'distinct_output_residuals': len(residuals),
            'completed_input_checks': 2**(r+1),
            'work': work}


def first_event_probe(r, wait_limit=100000):
    """Finite stopping-event witnesses; no all-r injectivity claim is made."""
    pairs, delays, common_lengths = set(), Counter(), Counter()
    sweeps = gates = constructor_sweeps = constructor_gates = 0
    delay_identity = True
    nonconstant_prefix_example = None
    for bits in product((0, 1), repeat=r):
        record = construct(bits)
        prefix, images, waits = record['prefix'], [], []
        constructor_sweeps += record['construction_work']['inverse_sweeps']
        constructor_gates += record['construction_work']['inverse_gates']
        for suffix in record['suffixes']:
            elapsed, endpoint = literal_event(prefix+suffix, wait_limit)
            images.append(encode_catalan(endpoint[:-1]))
            waits.append(elapsed)
            sweeps += elapsed
            gates += elapsed*(record['width']-1)
        assert waits[1] == 1  # Equation (6), independently replayed here.
        delays[waits[0]] += 1
        delay_identity &= waits[0] == len(record['erasure_word'])+len(prefix)+1
        ell = common_prefix_length(*images)
        common_lengths[ell] += 1
        pairs.add(tuple(image[ell:] for image in images))
        if images[0][:ell] != '1'*ell and nonconstant_prefix_example is None:
            nonconstant_prefix_example = {'bits': bits, 'prefix': prefix,
                                         'waits': waits, 'endpoint_words': images,
                                         'common_prefix': images[0][:ell]}
    assert len(pairs) == 2**r  # Finite certificate, not an extrapolated theorem.
    return {'bits': r, 'width': 4*r+10, 'distinct_normalized_output_pairs': len(pairs),
            'certified_finite_transducer_state_bound': len(pairs),
            'first_completion_wait_counts': dict(sorted(delays.items())),
            'output_common_prefix_length_counts': dict(sorted(common_lengths.items())),
            'observed_delay_equals_prefix_H_plus_width_plus_one': delay_identity,
            'first_non_all_one_common_prefix': nonconstant_prefix_example,
            'work': {'literal_event_sweeps': sweeps, 'literal_event_gates': gates,
                     'constructor_inverse_sweeps': constructor_sweeps,
                     'constructor_inverse_gates': constructor_gates}}


def audit():
    large = []
    for bits in ((0, 1)*32, (1, 0, 0, 1)*32):
        record = construct(bits, padding=3)
        checked = verify(record)
        large.append({**record, 'verification_work': checked['work'],
                      'proved_state_bound': str(2**len(bits))})
    return {
        'theorem': 'For 5r+9<=k<=8r+16 and n>=4r+10, every deterministic subsequential transducer for A_n^k on erodible inputs with chi=eta=0 needs at least 2^r states',
        'doubling_corollary': 'For n>=16 and the largest power of two k<=n, the bound is at least 2^floor((k-9)/5), hence at least 2^(n/10-3)',
        'seed': SEED,
        'controls': [audit_width(r) for r in range(1, 11)],
        'padded_controls': [audit_width(4, 1), audit_width(6, 7)],
        'maximum_power_controls': [audit_width(r, power=8*r+16) for r in (3, 5, 7)],
        'doubling_controls': [audit_width((k-9)//5, padding=k-(4*((k-9)//5)+10), power=k)
                              for k in (16, 32, 64)],
        'large_single_certificates': large,
        'first_event_finite_controls': [first_event_probe(r) for r in range(1, 13)],
        'work_scope': 'inverse construction, physical powers, prefix erasure, and concrete membership identities are charged; binary verifier overhead is not included',
        'limitations': [
            'deterministic exact one-way transducers; arbitrary output delays and terminal emissions are allowed',
            'erodible and joint-color input promises, not canonical-only membership',
            'linear erasure bound concerns the encoded prefixes, not the completed inputs',
            'fixed-power endpoints, not a first-deletion endpoint theorem or a spatial linear-rank bound',
            'first-event probes certify only the displayed finite sizes; all-r normalized-pair injectivity is open',
            'k is linear in n and literal evaluation is polynomial; no general counting-time lower bound',
        ],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2)+'\n')
