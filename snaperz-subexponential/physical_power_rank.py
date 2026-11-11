"""Whole-physical-cell rank witnesses from ballistic inverse-sweep holes.

The endpoints are evaluated in polynomial time. The exponential lower
bound is for an explicit separated linear relation, not evaluation time.
Erodibility of these witnesses is not asserted.
"""

from itertools import product
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from cubic_boolean_invariants import second_color
from snaperz import sweep
from template_synthesis import prefix_color


def local_inverse(state):
    """Simultaneous radius-one flux rule, equal to the inverse gate sweep."""
    state = tuple(state)
    flux = [0]+[a*(b == 0)-(a > 0) for a, b in zip(state, state[1:])]+[0]
    return tuple(a+flux[i]-flux[i+1] for i, a in enumerate(state))


def is_catalan(state):
    total = 0
    for i, value in enumerate(state, 1):
        if value < 0:
            return False
        total += value
        if total < i:
            return False
    return total == len(state)


def source(bits, power=None, padding=0):
    """Construct a fixed-mass data word followed by twice as many holes."""
    bits = tuple(bits)
    if not bits or any(type(bit) is not int or bit not in (0, 1) for bit in bits):
        raise ValueError('a nonempty binary signature is required')
    r = len(bits)
    power = 6*r+2 if power is None else power
    if type(power) is not int or power < 6*r+1:
        raise ValueError('power must be at least 6r+1')
    if type(padding) is not int or padding < 0:
        raise ValueError('nonnegative integer padding required')
    buffer = power+3
    data = tuple(value for bit in bits for value in ((2, 3) if bit == 0 else (3, 2)))
    active = ((4, 0, 0, 0)+(2,)*buffer+data
              +(2, 2, 0)*(2*r)+(2,)*buffer)
    width = sum(active)
    state = active+(0,)*(width-len(active))+(1,)*padding
    start = 4+buffer
    assert width == 4*power+13*r+16
    assert is_catalan(state)
    return {'bits': bits, 'power': power, 'width': len(state),
            'data_start': start, 'cut': start+2*r,
            'data': data, 'source': state}


def witness(bits, power=None, padding=0):
    record = source(bits, power, padding)
    state = record['source']
    for _ in range(record['power']):
        state = local_inverse(state)
    cut, r = record['cut'], len(record['bits'])
    assert state[cut:cut+2*r] == record['data']
    assert is_catalan(state)
    for x in (record['source'], state):
        assert prefix_color(x[:3]) == second_color(x) == 0
    return {**record, 'target': state,
            'work': {'local_inverse_sweeps': record['power'],
                     'edge_flux_evaluations': record['power']*(record['width']-1)}}


def verify(record):
    """Independent tuple gates in both directions, including the data readout."""
    state = record['source']
    for _ in range(record['power']):
        state = inverse_sweep(state)
    assert state == record['target']
    for _ in range(record['power']):
        state = sweep(state)
    assert state == record['source']
    return {'inverse_gate_sweeps': record['power'],
            'forward_gate_sweeps': record['power'],
            'gate_evaluations': 2*record['power']*(record['width']-1)}


def audit_width(r, power=None, padding=0, all_crosses=True):
    records = [witness(bits, power, padding) for bits in product((0, 1), repeat=r)]
    cut = records[0]['cut']
    assert len({row['source'][:cut] for row in records}) == 2**r
    assert len({row['source'][cut:] for row in records}) == 1
    assert len({row['target'][:cut] for row in records}) == 1
    assert len({row['target'][cut:] for row in records}) == 2**r
    for row in records:
        verify(row)
    crosses = 0
    if all_crosses:
        for i, row in enumerate(records):
            for j, column in enumerate(records):
                x = row['source'][:cut]+column['source'][cut:]
                y = row['target'][:cut]+column['target'][cut:]
                assert x == row['source'] and y == column['target']
                assert (y == row['target']) == (i == j)
                crosses += 1
    power, width = records[0]['power'], records[0]['width']
    return {'bits': r, 'power': power, 'width': width, 'physical_cut': cut,
            'identity_submatrix_size': 2**r, 'cross_pairs_checked': crosses,
            'work': {'local_inverse_sweeps': power*len(records),
                     'edge_flux_evaluations': power*len(records)*(width-1),
                     'inverse_gate_sweeps': power*len(records),
                     'forward_gate_sweeps': power*len(records),
                     'gate_evaluations': 2*power*len(records)*(width-1)}}


def dyadic_parameters(width):
    if type(width) is not int or width < 64:
        raise ValueError('width at least 64 required')
    cap = (6*width-83)//37
    power = 1 << (cap.bit_length()-1)
    r = (power-1)//6
    minimum = 4*power+13*r+16
    assert r >= 1 and minimum <= width
    return r, power, width-minimum


def audit():
    large = []
    for bits in ((0, 1)*32, (0, 1, 1, 0)*32):
        row = witness(bits, padding=3)
        large.append({**row, 'independent_verification': verify(row),
                      'proved_rank_bound': str(1 << len(bits))})
    dyadic = []
    for width in (64, 128, 256):
        r, power, padding = dyadic_parameters(width)
        dyadic.append(audit_width(r, power, padding, all_crosses=r <= 8))
    return {
        'theorem': 'For r>=1, k>=6r+1 and n>=4k+13r+16, both A_n^k and A_n^-k have whole-cell spatial relation rank at least 2^r at cut k+2r+7, over every field',
        'promise': 'all cross inputs and outputs are Catalan with chi=eta=0; erodibility is not asserted',
        'linear_power': 'n>=61 permits r=floor((n-24)/37), k=6r+2 and rank>=2^r',
        'dyadic_power': 'n>=64 permits a dyadic power with rank>=2^(n/74-2)',
        'controls': [audit_width(r) for r in range(1, 9)],
        'padded_controls': [audit_width(3, padding=5), audit_width(5, power=41, padding=7)],
        'minimum_power_control': audit_width(4, power=25),
        'dyadic_controls': dyadic,
        'large_single_witnesses': large,
        'limitations': ['not an erodible-only or canonical-only rank bound',
                        'not a scalar clock or counting-time lower bound',
                        'literal evaluation at these powers is polynomial',
                        'nonlinear implicit representations and other contraction orders remain open'],
    }


if __name__ == '__main__':
    import sys
    output = json.dumps(audit(), indent=2)+'\n'
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(output)
    else:
        print(output, end='')
