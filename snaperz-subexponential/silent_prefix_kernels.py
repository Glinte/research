"""Recognize known silent blocks, including every phase of cap-four waves."""

from collections import Counter
from math import lcm

from bounded_three import TAIL_INDEX, shield_block
from bounded_four_wave import wave_period, wave_state


def _charge(charge, key, amount=1):
    if charge is not None:
        charge(key, amount)


def wave_phase(state, charge=None):
    """Return its wave phase or None, with O(width) coordinate work.

    A positive answer is certified by one of the exact wave formulas.
    The input may be any integer word; no orbit is traversed.
    """
    state = tuple(state)
    n = len(state)
    if n < 5 or state[-1] != 0:
        return None
    _charge(charge, 'wave_validation_coordinates', n)
    if any(type(x) is not int for x in state):
        return None
    k, period = n - 1, wave_period(n)
    backgrounds = [shield_block(k, s) for s in range(3)]
    _charge(charge, 'wave_background_coordinates', 3 * k)
    for s, background in enumerate(backgrounds):
        differences = []
        for j in range(k):
            _charge(charge, 'wave_difference_coordinates')
            if state[j] != background[j]:
                differences.append(j)
        if len(differences) == 1:
            j = differences[0]
            if state[j] == background[j] + 1:
                if j == k - 1 and s == (k - 3) % 3:
                    return k - 2
                for t in (period - 2 * j, period - 2 * j - 1):
                    if k - 1 <= t < period and (t - 1) % 3 == s:
                        return t
        prefix = 0
        while prefix < k:
            _charge(charge, 'wave_agreement_coordinates')
            if state[prefix] != background[prefix]:
                break
            prefix += 1
        following = backgrounds[(s + 1) % 3]
        suffix = k
        while suffix:
            _charge(charge, 'wave_agreement_coordinates')
            if state[suffix - 1] != following[suffix - 1]:
                break
            suffix -= 1
        lower, upper = max(1, suffix), min(k - 2, prefix)
        split = lower + ((s + 2 - lower) % 3)
        if split <= upper:
            return split - 1
    return None


def silent_prefix(state, charge=None):
    """Maximal initial concatenation of recognized three-cycle blocks/waves.

    This is not claimed to find every silent prefix or the full erasure core.
    Each returned block is an independently verified silent witness.
    """
    state = tuple(state)
    blocks, start = [], 0
    while len(state) - start >= 4:
        _charge(charge, 'silent_head_coordinates', 3)
        a, b, c = state[start:start + 3]
        chi = (b >= 2 and c > 0) if a == 1 else ((a >= 3 and c > 0) if b == 0 else b >= 2)
        if not chi:
            break
        height, end = 0, start
        for end in range(start, len(state)):
            _charge(charge, 'silent_prefix_scan_coordinates')
            height += state[end] - 1
            if end - start >= 2 and height == 0:
                break
        else:
            break
        width = end - start + 1
        if width < 4:
            break
        block = state[start:end + 1]
        _charge(charge, 'silent_block_copy_coordinates', width)
        phase = {2: 0, 1: 1, 3: 2}.get(a)
        if phase is not None:
            _charge(charge, 'silent_background_coordinates', width)
            background = shield_block(width, phase)
            _charge(charge, 'silent_comparison_coordinates', width)
            if block == background:
                blocks.append(('three', width, phase))
                start += width
                continue
        phase = wave_phase(block, charge)
        if phase is None:
            break
        blocks.append(('wave', width, phase))
        start += width
    return tuple(blocks), start


def recognized_plan(source, charge):
    _charge(charge, 'kernel_recognition_calls')
    if len(source) <= 5:
        _charge(charge, 'kernel_tail_lookup_coordinates', len(source))
        tail = TAIL_INDEX.get(source)
        if tail is not None:
            return (), 0, tail
    blocks, width = silent_prefix(source, charge)
    return (blocks, width, None) if blocks else None


def prefix_profile(blocks, steps, charge):
    """Endpoint and all initial balanced-marker events of known silent blocks."""
    endpoint, events, offset = [], {0: ()}, 0
    for kind, width, phase in blocks:
        _charge(charge, 'kernel_shield_blocks')
        if kind == 'three':
            after = shield_block(width, phase + steps)
            first_contact = phase == 1
        else:
            after = wave_state(width, phase + steps)
            # In the primitive phase interval, the head is one exactly at
            # phases 2 modulo 3; the last phase has head four instead.
            first_contact = phase % 3 == 2
        _charge(charge, 'kernel_endpoint_coordinates', width)
        endpoint.extend(after)
        if first_contact:
            events[offset + 1] = (1,) if steps else ()
        offset += width
        events[offset] = ()
    return tuple(endpoint), events


def known_silent_power(state, steps):
    """Recognize and power the complete known silent-product family, or return None.

    Recognition failure is not a claim that the input is nonsilent. Positive
    answers include the primitive period and all balanced-prefix marker events.
    """
    if type(steps) is not int or steps < 0:
        raise ValueError('nonnegative integer horizon required')
    state, work = tuple(state), Counter()
    if any(type(value) is not int or value < 0 for value in state):
        raise ValueError('nonnegative integer word required')
    work['silent_input_coordinates'] += len(state)

    def charge(key, amount=1):
        work[key] += amount

    blocks, cut = silent_prefix(state, charge)
    if cut != len(state):
        return None
    endpoint, events = prefix_profile(blocks, steps, charge)
    period = 1
    for kind, width, _ in blocks:
        period = lcm(period, 3 if kind == 'three' else wave_period(width))
        work['period_lcm_operations'] += 1
    return {'endpoint': endpoint, 'clock': steps, 'terminal_visits': 0,
            'events': events, 'primitive_period': period,
            'blocks': blocks, 'literal_sweeps': 0, 'work': dict(work)}
