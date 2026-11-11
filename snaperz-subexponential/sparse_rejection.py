"""Exact minimum-arity rejection certificates against supplied positives.

This is a diagnostic for feature selection. Building its phase bitsets
reads the entire positive set; it is not an orbit-free membership oracle.
"""

import hashlib
from itertools import combinations
import json
from math import comb


def matching_masks(positives, negative, include_prefix_mass=False):
    positives, negative = list(positives), tuple(negative)
    if not positives or not negative or type(include_prefix_mass) is not bool:
        raise ValueError('nonempty positives, target, and boolean mode required')
    n, count = len(negative), len(positives)
    if any(len(x) != n or any(type(v) is not int or v < 0 for v in x)
           for x in positives+[negative]):
        raise ValueError('equal-width nonnegative integer words required')
    buffers = [bytearray((count+7)//8) for _ in range(n)]
    target_mass, target_prefix = 0, []
    for value in negative:
        target_mass += value
        target_prefix.append(target_mass)
    for phase, state in enumerate(positives):
        mass, byte, bit = 0, phase//8, 1 << (phase % 8)
        for i, value in enumerate(state):
            mass += value
            if value == negative[i] and (not include_prefix_mass or mass == target_prefix[i]):
                buffers[i][byte] |= bit
    return {'masks': tuple(int.from_bytes(buffer, 'little') for buffer in buffers),
            'positive_states': count, 'width': n,
            'include_prefix_mass': include_prefix_mass,
            'coordinate_comparisons': count*n,
            'packed_mask_bytes': n*((count+7)//8)}


def minimum_rejection(encoded, max_arity=None, scope_cap=None):
    masks, count = encoded['masks'], encoded['positive_states']
    n = len(masks)
    if (type(count) is not int or count < 1 or not masks
            or any(type(value) is not int or value < 0 or value.bit_length() > count for value in masks)):
        raise ValueError('valid nonempty phase masks required')
    max_arity = n if max_arity is None else max_arity
    if (type(max_arity) is not int or not 1 <= max_arity <= n
            or scope_cap is not None and (type(scope_cap) is not int or scope_cap < 1)):
        raise ValueError('valid arity and positive optional scope cap required')
    full = (1 << count)-1
    for mask in masks:
        full &= mask
    if full:
        return {'status': 'positive', 'matching_phase': (full & -full).bit_length()-1}
    order = sorted(range(n), key=lambda i: (masks[i].bit_count(), i))
    checked, bitlength_work, covers = 0, 0, []
    for arity in range(1, max_arity+1):
        digest, at_arity = hashlib.sha256(), 0
        for scope in combinations(order, arity):
            if scope_cap is not None and checked >= scope_cap:
                return {'status': 'scope_cap', 'scope_checks': checked,
                        'completed_cover_certificates': covers,
                        'minimum_arity_lower_bound': arity,
                        'intersection_bitlength_upper_work': bitlength_work}
            common = masks[scope[0]]
            for i in scope[1:]:
                bitlength_work += max(common.bit_length(), masks[i].bit_length())
                common &= masks[i]
            checked += 1
            at_arity += 1
            ordered_scope = tuple(sorted(scope))
            if not common:
                return {'status': 'rejected', 'minimum_arity': arity, 'scope': ordered_scope,
                        'scope_checks': checked, 'checks_at_minimum_arity': at_arity,
                        'completed_cover_certificates': covers,
                        'intersection_bitlength_upper_work': bitlength_work}
            phase = (common & -common).bit_length()-1
            digest.update((json.dumps([ordered_scope, phase], separators=(',', ':'))+'\n').encode())
        assert at_arity == comb(n, arity)
        covers.append({'arity': arity, 'scope_count': at_arity,
                       'matching_phase_sha256': digest.hexdigest()})
    return {'status': 'no_rejection_through_arity', 'max_arity': max_arity,
            'minimum_arity_lower_bound': max_arity+1, 'scope_checks': checked,
            'completed_cover_certificates': covers,
            'intersection_bitlength_upper_work': bitlength_work}
