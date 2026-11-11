"""Power-relation identity matrices inside erodibility AND section promises.

Each individual witness has polynomial construction and verification work.
Family enumeration is an explicit small audit, not a counting algorithm.
"""

from itertools import product
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from binary_sweep_transducer import (
    cascade_feed, cascade_final, decode_composition, encode_catalan, is_dyck,
)
from cubic_boolean_invariants import second_color
from eroding_prefix import erase_step
from scalar_counter import _advance
from template_synthesis import prefix_color


SEED = (17,)+(0,)*16+(1, 1)
SEED_WORD = '0'+'11'+'0'*12+'1'+'0'*435+'1'*16
BUFFER = 448


def seed_certificate():
    """Bounded physical verification of the sole finite seed certificate."""
    state, word, gates, deletions, deficit = SEED, '', 0, 0, 0
    for expected in SEED_WORD:
        assert state
        gates += len(state)-1
        after = erase_step(state)
        bit = int(len(after) < len(state))
        assert str(bit) == expected
        word += str(bit)
        deletions += bit
        deficit = max(deficit, len(word)-2*deletions)
        state = after
    assert not state
    assert len(word) == 467 and deletions == 19 and deficit == 445
    return {'seed': list(SEED), 'erasure_word': word,
            'erasure_sweeps': len(word), 'erasure_gates': gates,
            'deletions': deletions, 'maximum_run_deficit': deficit}


def construct_prefix(bits):
    bits = tuple(bits)
    if not bits or any(type(bit) is not int or bit not in (0, 1) for bit in bits):
        raise ValueError('a nonempty binary integer signature is required')
    work = {'inverse_sweeps': 0, 'inverse_gates': 0}

    def inverse(state):
        work['inverse_sweeps'] += 1
        work['inverse_gates'] += len(state)-1
        return inverse_sweep(state)

    def birth(state):
        return inverse(state+(1,))

    state = SEED
    for _ in range(BUFFER):
        state = birth(state)
    assert state[-2:] == (1, 1)
    code = '1'*BUFFER+SEED_WORD
    for bit in bits:
        state = birth(state)
        if bit:
            assert state[-1] == 0
            state = inverse(state)
        for _ in range(3):
            state = birth(state)
        assert state[-2:] == (1, 1)
        code = ('11101' if bit else '1111')+code
    state = inverse(birth(state))
    code = '01'+code
    r = len(bits)
    assert len(state) == 4*r+468
    assert len(code) == 4*r+917+sum(bits)
    return {'bits': bits, 'prefix': state, 'erasure_word': code,
            'section_time': 4*r+450+sum(bits), 'construction_work': work}


def rank_witness(bits, power=None, padding=0):
    base = construct_prefix(bits)
    r = len(base['bits'])
    k = 5*r+917 if power is None else power
    if type(k) is not int or not 5*r+917 <= k <= 8*r+936:
        raise ValueError('power must lie between 5r+917 and 8r+936')
    if type(padding) is not int or padding < 0:
        raise ValueError('nonnegative integer padding required')
    prefix = base['prefix']
    m = len(prefix)
    input_head = encode_catalan(prefix)
    input_tail = '1'*k+'0'*k+'10'*padding
    configuration, emitted = cascade_feed(('N',)*k, input_head)
    assert configuration[:2] == ('N', 'R')
    assert set(configuration[2:]) <= {'S', 'R'}
    assert emitted == '1'*(2*m-k+1)
    after, more = cascade_feed(configuration, '1'*k)
    assert more == '1'*(k-1)
    after, response = cascade_feed(after, '0'*k+'10'*padding)
    output_head = emitted+more
    output_tail = response+cascade_final(after)
    assert output_head == '1'*(2*m)
    assert is_dyck(input_head+input_tail) and is_dyck(output_head+output_tail)
    return {**base, 'power': k, 'width': m+k+padding, 'cut': 2*m,
            'input_head': input_head, 'input_tail': input_tail,
            'output_head': output_head, 'output_tail': output_tail}


def verify(record):
    """Replay ancestry and physical powers, independently of the cascade."""
    state, erasure_gates = record['prefix'], 0
    h = record['section_time']
    for elapsed, bit in enumerate(record['erasure_word'], 1):
        assert state
        erasure_gates += len(state)-1
        after = erase_step(state)
        assert int(bit) == int(len(after) < len(state))
        state = after
        if elapsed == h:
            assert state == SEED
    assert not state
    source = decode_composition(record['input_head']+record['input_tail'])[:-1]
    state = list(source)
    for elapsed in range(1, record['power']+1):
        _advance(state)
        if elapsed == h:
            assert tuple(state[:len(SEED)]) == SEED
            assert state[0] >= 17 and not any(state[1:17])
    assert encode_catalan(state) == record['output_head']+record['output_tail']
    for item in (source, state):
        assert prefix_color(item[:3]) == second_color(item) == 0
    return {'prefix_erasure_sweeps': len(record['erasure_word']),
            'prefix_erasure_gates': erasure_gates,
            'physical_sweeps': record['power'],
            'physical_gates': record['power']*(record['width']-1),
            'section_checkpoint_checks': 1}


def audit_width(r, power=None, padding=0):
    if type(r) is not int or not 1 <= r <= 8:
        raise ValueError('exhaustive audit supports one to eight bits only')
    records = [rank_witness(bits, power, padding)
               for bits in product((0, 1), repeat=r)]
    assert len({row['input_head'] for row in records}) == 2**r
    assert len({row['input_tail'] for row in records}) == 1
    assert len({row['output_head'] for row in records}) == 1
    assert len({row['output_tail'] for row in records}) == 2**r
    work = {}
    for row in records:
        for group in (row['construction_work'], verify(row)):
            for key, value in group.items():
                work[key] = work.get(key, 0)+value
    crosses = 0
    for i, row in enumerate(records):
        for j, column in enumerate(records):
            source = row['input_head']+column['input_tail']
            target = row['output_head']+column['output_tail']
            assert source == row['input_head']+row['input_tail']
            assert target == column['output_head']+column['output_tail']
            assert (target == row['output_head']+row['output_tail']) == (i == j)
            crosses += 1
    return {'bits': r, 'width': records[0]['width'], 'power': records[0]['power'],
            'cut': records[0]['cut'], 'identity_submatrix_size': len(records),
            'valid_cross_pairs_checked': crosses, 'work': work}


def audit():
    samples = []
    for bits, power in (((0, 1)*32, None), ((1, 0, 0, 1)*32, None),
                        ((0, 1)*10+(0,), 1024)):
        record = rank_witness(bits, power=power, padding=3)
        samples.append({'bits': list(bits), 'width': record['width'],
                        'power': record['power'], 'cut': record['cut'],
                        'section_time': record['section_time'],
                        'proved_rank_bound': str(1 << len(bits)),
                        'construction_work': record['construction_work'],
                        'verification_work': verify(record)})
    return {
        'theorem': 'For r>=1, 5r+917<=k<=8r+936 and n>=4r+468+k, the A_n^k relation has aligned binary spatial rank >=2^r on erodible chi=eta=0 input AND output states in I_16',
        'other_section_promises': [2, 3, 4, 8],
        'seed_certificate': seed_certificate(),
        'buffer_deletions': BUFFER,
        'controls': [audit_width(r) for r in range(1, 6)],
        'padding_control': audit_width(2, padding=7),
        'maximum_power_controls': [audit_width(r, power=8*r+936) for r in (1, 3)],
        'large_single_certificates': samples,
        'work_scope': 'Construction inverse gates, complete prefix erasure, and physical powers are charged. Binary-cascade processing and string comparisons are additional verifier work. Section checkpoints share the physical power replay. No erasure search of completed inputs is performed.',
        'limitations': [
            'The representation is universal on the stated promise, not canonical-only.',
            'No scalar counting-time lower bound is proved.',
            'Other variable orders, encodings, and nonlinear representations are unrestricted.',
            'The general finite-section extension fixes the maximum section width independently of n.',
            'Large signatures are individual certificates, not enumeration of their exponential families.',
        ],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2)+'\n')
