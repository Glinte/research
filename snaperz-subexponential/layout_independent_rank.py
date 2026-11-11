"""Whole-cell power witnesses chosen after an arbitrary balanced layout cut.

Separated holes route constant-weight data across the supplied cut. The
constructor is polynomial; the identity submatrix has exponential size.
Erodibility of these full-Catalan witnesses is not asserted.
"""

from math import comb

from arithmetic_return_family import inverse_sweep
from cubic_boolean_invariants import second_color
from first_deletion_obstruction import guard, guarded_phase
from physical_power_rank import is_catalan, local_inverse
from snaperz import sweep
from template_synthesis import prefix_color


def select_shift(m, mask):
    """Choose one translation and orientation crossing a balanced 2m-cell cut."""
    if type(m) is not int or m < 1:
        raise ValueError('positive integer corridor length required')
    if type(mask) is not int or not 0 <= mask < 1 << (2*m):
        raise ValueError('mask must describe exactly the 2m-cell window')
    count = mask.bit_count()
    if not 2*m <= 3*count <= 4*m:
        raise ValueError('between one third and two thirds of the window required')
    best = None
    for shift in range(1, 2*m):
        groups = [[], []]
        for i in range(max(0, m-shift), min(m, 2*m-shift)):
            source_side, target_side = (mask >> i) & 1, (mask >> (i+shift)) & 1
            if source_side != target_side:
                groups[source_side].append(i)
        for side, sites in enumerate(groups):
            if best is None or len(sites) > len(best['sites']):
                best = {'shift': shift, 'source_side': side, 'sites': tuple(sites)}
    assert 9*len(best['sites']) > m
    return {'corridor': m, 'mask': mask, 'window_members': count, **best}


def source(m, mask, signature=None, power=None, padding=0):
    route = select_shift(m, mask)
    power = 5*m+1 if power is None else power
    if type(power) is not int or power < 5*m+1:
        raise ValueError('power at least 5m+1 required')
    if type(padding) is not int or padding < 0:
        raise ValueError('nonnegative integer padding required')
    e = len(route['sites'])
    if signature is None:
        signature = (1,)*(e//2) + (0,)*(e-e//2)
    signature = tuple(signature)
    if (len(signature) != e or any(type(bit) is not int or bit not in (0, 1) for bit in signature)
            or sum(signature) != e//2):
        raise ValueError('a binary signature of the prescribed length and half weight is required')
    data = [2]*m
    for site, bit in zip(route['sites'], signature):
        data[site] += bit
    buffer = power+3
    active = ((4, 0, 0, 0) + (2,)*buffer + tuple(data)
              + (2, 2, 0)*route['shift'] + (2,)*buffer)
    mass = sum(active)
    width = 4*power+11*m+16+padding
    assert mass <= width
    state = active + (0,)*(mass-len(active)) + (1,)*(width-mass)
    assert is_catalan(state)
    return {**route, 'power': power, 'width': width, 'window_start': power+7,
            'signature': signature, 'data': tuple(data), 'source': state,
            'identity_size': comb(e, e//2), 'signature_sites': e}


def witness(m, mask, signature=None, power=None, padding=0):
    record = source(m, mask, signature, power, padding)
    state = record['source']
    for _ in range(record['power']):
        state = local_inverse(state)
    start = record['window_start'] + record['shift']
    assert state[start:start+m] == record['data']
    assert is_catalan(state)
    assert prefix_color(state[:3]) == second_color(state) == 0
    return {**record, 'target': state,
            'work': {'constructor_inverse_sweeps': record['power'],
                     'constructor_flux_evaluations': record['power']*(record['width']-1)}}


def verify(record):
    state = record['source']
    for _ in range(record['power']):
        state = inverse_sweep(state)
    assert state == record['target']
    for _ in range(record['power']):
        state = sweep(state)
    assert state == record['source']
    return {'inverse_gate_sweeps': record['power'], 'forward_gate_sweeps': record['power'],
            'verification_gates': 2*record['power']*(record['width']-1)}


def event_witness(record):
    """Embed the same matrix in a first-event relation with supplied delay."""
    k = record['power']
    before = guard(record['target'], k)
    after = guarded_phase(record['source'], k, k)
    return {'input': before, 'output': after, 'delay': k, 'width': len(before),
            'window_start': record['window_start']+k+2, 'mask': record['mask'],
            'corridor': record['corridor'], 'identity_size': record['identity_size']}


def dyadic_parameters(width, event=False):
    overhead, coefficient = (32, 71) if event else (24, 51)
    if type(width) is not int or width < overhead+coefficient:
        raise ValueError('width too small for this dyadic family')
    m = (width-overhead)//coefficient
    power = 1 << ((5*m+1)-1).bit_length()
    inner = 4*power+11*m+16
    minimum = inner + (2*power+4 if event else 0)
    assert minimum <= width
    return {'corridor': m, 'power': power, 'inner_padding': width-minimum,
            'minimum_width': minimum, 'guaranteed_sites': m//9+1,
            'guaranteed_identity_binomial': (m//9+1, (m//9+1)//2)}
