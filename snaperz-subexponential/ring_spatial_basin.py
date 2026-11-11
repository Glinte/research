"""Spatial-period reduction and rotation-quotient all-one basin powers.

Compilation is fully charged and may be capped. A missing catalogue entry
is negative evidence only after reverse closure has actually completed.
See ring-spatial-basin.md.
"""

from collections import Counter
from dataclasses import dataclass

from ring_dynamics import occupancy, predecessors


def primitive_word(state, work=None):
    state = occupancy(state)
    if work is None:
        work = Counter()
    failure = [0] * len(state)
    for i in range(1, len(state)):
        j = failure[i - 1]
        while j and state[i] != state[j]:
            work['period_comparisons'] += 1
            j = failure[j - 1]
        work['period_comparisons'] += 1
        if state[i] == state[j]:
            j += 1
        failure[i] = j
    p = len(state) - failure[-1]
    if len(state) % p:
        p = len(state)
    work['period_scan_coordinates'] += len(state)
    return state[:p]


def least_rotation(state, work=None):
    """Return (lexicographically least rotation, its left-rotation offset)."""
    state = occupancy(state)
    if work is None:
        work = Counter()
    n, i, j, k = len(state), 0, 1, 0
    while i < n and j < n and k < n:
        a, b = state[(i + k) % n], state[(j + k) % n]
        work['rotation_comparisons'] += 1
        if a == b:
            k += 1
            continue
        if a > b:
            i += k + 1
            if i == j:
                i += 1
        else:
            j += k + 1
            if i == j:
                j += 1
        k = 0
    offset = min(i, j) % n
    work['rotation_coordinates_written'] += n
    return state[offset:] + state[:offset], offset


def dyadic_part(n):
    if type(n) is not int or n < 1:
        raise ValueError('positive integer width required')
    return n & -n


@dataclass
class Basin:
    width: int
    complete: bool
    records: list
    index: dict
    processed: int
    work: Counter

    def summary(self):
        result = dict(width=self.width, status='complete' if self.complete else 'capped',
                    rotation_classes=len(self.records), processed_classes=self.processed,
                    pending_classes=len(self.records) - self.processed,
                    represented_states=sum(r['period'] for r in self.records),
                    maximum_recorded_depth=max(r['depth'] for r in self.records),
                    work=dict(self.work))
        if self.complete:
            result['maximum_depth'] = result['maximum_recorded_depth']
        return result


def compile_basin(width, *, node_cap=10000, work=None):
    """Reverse-close the width-2^a basin modulo rotations, with power tables."""
    if dyadic_part(width) != width:
        raise ValueError('compile only a power-of-two width; reduce the odd factor first')
    if node_cap is not None and (type(node_cap) is not int or node_cap < 1):
        raise ValueError('positive integer node cap or None required')
    if work is None:
        work = Counter()
    root = (1,) * width
    # A jump is (ancestor record, left rotation, per-coordinate one visits).
    records = [dict(state=root, period=1, depth=0,
                    quiet_mask=(1 << width) - 1,
                    jumps=[(0, 0, (1,) * width)])]
    index, cursor = {root: 0}, 0
    work['catalogue_classes'] += 1
    work['stored_state_coordinates'] += width
    work['stored_observation_coordinates'] += width
    while cursor < len(records):
        target = records[cursor]
        incoming = predecessors(target['state'], work)
        target['predecessor_count'] = len(incoming)
        for raw in incoming:
            state, shift = least_rotation(raw, work)
            if state in index:
                old = records[index[state]]
                if old['depth']:
                    assert old['depth'] == target['depth'] + 1
                    assert old['jumps'][0][0] == cursor
                    assert (old['jumps'][0][1] - shift) % target['period'] == 0
                continue
            if node_cap is not None and len(records) == node_cap:
                return Basin(width, False, records, index, cursor, work)
            depth = target['depth'] + 1
            counts = tuple(int(target['state'][(k + shift) % width] == 1)
                           for k in range(width))
            jumps = [(cursor, shift, counts)]
            work['stored_observation_coordinates'] += width
            for level in range(1, depth.bit_length()):
                middle, first_shift, first_counts = jumps[level - 1]
                ancestor, second_shift, second_counts = records[middle]['jumps'][level - 1]
                counts = tuple(first_counts[k] + second_counts[(k + first_shift) % width]
                               for k in range(width))
                jumps.append((ancestor, (first_shift + second_shift) % width, counts))
                work['observation_additions'] += width
                work['stored_observation_coordinates'] += width
            index[state] = len(records)
            mask = target['quiet_mask']
            rotated_mask = ((mask >> shift) | (mask << (width - shift))) & ((1 << width) - 1)
            zero_mask = sum(1 << k for k, a in enumerate(state) if a == 0)
            records.append(dict(state=state, period=len(primitive_word(state, work)),
                                depth=depth, quiet_mask=zero_mask & rotated_mask, jumps=jumps))
            work['catalogue_classes'] += 1
            work['stored_state_coordinates'] += width
        cursor += 1
    return Basin(width, True, records, index, cursor, work)


def initial_terminal_clock(width, basin):
    """Certify the ordinary first terminal return from O_width, or a lower bound.

    A full finite basin with empty quiet masks at every leaf stops all
    future spatial doublings. Width one has a separate root exception.
    """
    m = dyadic_part(width)
    lower = 1 + max(r['depth'] for r in basin.records
                    if r['quiet_mask'] and width % r['period'] == 0)
    stable = (basin.complete and basin.width >= 2 and
              all(r['predecessor_count'] or not r['quiet_mask'] for r in basin.records))
    if basin.complete and (m <= basin.width or stable):
        return dict(status='complete', clock=lower)
    return dict(status='unresolved', clock_lower_bound=lower)


def query(state, basin, *, time=None, work=None):
    """Membership, first all-one time, and optional compressed endpoint/count.

    The observed coordinate is the last cell of the caller's full ring.
    Positive-time observations t=1,...,time are counted exactly.
    """
    return query_repeated(state, 1, basin, time=time, work=work)


def query_repeated(block, copies, basin, *, time=None, work=None):
    """The same exact query for a binary-supplied number of repeated blocks."""
    state = occupancy(block)
    if type(copies) is not int or copies < 1:
        raise ValueError('positive integer repetition count required')
    if time is not None and (type(time) is not int or time < 0):
        raise ValueError('nonnegative integer time or None required')
    if work is None:
        work = Counter()
    n = len(state) * copies
    if sum(state) != len(state):
        return dict(status='outside', reason='mass differs from all-one mass')
    word = primitive_word(state, work)
    p = len(word)
    if dyadic_part(p) != p:
        return dict(status='outside', reason='primitive spatial period has an odd factor',
                    primitive_period=p)
    if p > basin.width:
        return dict(status='unresolved', reason='primitive period exceeds catalogue width',
                    primitive_period=p)
    lifted = word * (basin.width // p)
    rep, offset = least_rotation(lifted, work)
    if rep not in basin.index:
        return dict(status='outside' if basin.complete else 'unresolved',
                    reason='absent from complete basin' if basin.complete else 'catalogue capped',
                    primitive_period=p)
    node = basin.index[rep]
    depth = basin.records[node]['depth']
    answer = dict(status='member', primitive_period=p, collapse_clock=depth)
    if time is None:
        return answer
    remaining, phase, visits = min(time, depth), -offset, max(time - depth, 0)
    level = 0
    while remaining:
        if remaining & 1:
            target, shift, counts = basin.records[node]['jumps'][level]
            visits += counts[(n - 1 + phase) % basin.width]
            phase = (phase + shift) % basin.width
            node = target
            work['jump_queries'] += 1
        level += 1
        remaining >>= 1
    endpoint = basin.records[node]['state']
    phase %= basin.width
    endpoint = primitive_word(endpoint[phase:] + endpoint[:phase], work)
    assert n % len(endpoint) == 0
    answer.update(clock=time, endpoint_block=endpoint, repetitions=n // len(endpoint),
                  observed_one_visits=visits, parity=visits % 2)
    return answer
