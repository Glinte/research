"""Decode erasure clocks and states from supplied periodic prefix contacts.

The contact history is input, not a free oracle. Realizability is checked
separately from the inexpensive clock extraction and local bit rules.
"""

from arithmetic_return_family import inverse_sweep
from contact_lattice import contact_row
from erasure_marginal_clock import natural
from snaperz import sweep


def validate_history(width, rows):
    natural(width, 'width', 1)
    rows = tuple(rows)
    if not rows or any(type(row) is not int or
                       not (1 << (width - 1)) <= row < (1 << width)
                       for row in rows):
        raise ValueError('nonempty contact rows with the full-width bit set required')
    return rows


def next_contacts(rows, cut, work):
    """Strictly positive wait to the next contact, or None if never met."""
    period = len(rows)
    if cut == 0:
        work['wait_entries'] += period
        return [1] * period
    following = None
    bit = 1 << (cut - 1)
    work['contact_bit_checks'] += period
    for phase in range(period - 1, -1, -1):
        if rows[phase] & bit:
            following = phase + period
    if following is None:
        return None
    result = [0] * period
    work['contact_bit_checks'] += period
    work['wait_entries'] += period
    for phase in range(period - 1, -1, -1):
        result[phase] = following - phase
        if rows[phase] & bit:
            following = phase
    return result


def clock_profile(width, rows):
    """All phase erasure clocks, in O(n*p) table work and O(p) scratch.

    For an actual cycle the result is exact. For arbitrary bit rows it
    is only the formal marker calculation, with no realizability claim.
    """
    rows = validate_history(width, rows)
    period = len(rows)
    work = {'input_rows': period, 'contact_bit_checks': 0, 'wait_entries': 0,
            'clock_entries': period, 'peak_scratch_entries': period}
    clocks = [1] * period
    for cut in range(1, width):
        work['peak_scratch_entries'] = max(work['peak_scratch_entries'], 2 * period)
        waits = next_contacts(rows, cut, work)
        if waits is None:
            return {'status': 'missing_contact', 'cut': cut, 'work': work}
        clocks = [delay + clocks[(t + delay) % period]
                  for t, delay in enumerate(waits)]
        work['clock_entries'] += period
        work['peak_scratch_entries'] = max(work['peak_scratch_entries'], 3 * period)
    return {'status': 'complete', 'clocks': clocks, 'work': work}


class PeriodicContactCode:
    """Paid next-contact tables followed by n queries per deletion code."""

    def __init__(self, width, rows):
        self.width = width
        self.rows = validate_history(width, rows)
        self.period = len(self.rows)
        self.work = {'input_rows': self.period, 'contact_bit_checks': 0,
                     'wait_entries': 0, 'next_contact_queries': 0,
                     'event_coordinates': 0}
        self.waits = [next_contacts(self.rows, cut, self.work)
                      for cut in range(width)]

    def code(self, phase=0):
        natural(phase, 'phase')
        phase %= self.period
        elapsed = 0
        events = []
        for cut in reversed(range(self.width)):
            self.work['next_contact_queries'] += 1
            if self.waits[cut] is None:
                return {'status': 'missing_contact', 'cut': cut,
                        'partial_events': events}
            elapsed += self.waits[cut][(phase + elapsed) % self.period]
            events.append(elapsed)
            self.work['event_coordinates'] += 1
        return {'status': 'complete', 'events': events, 'clock': elapsed}


def decode_events(events, inverse_sweep_cap=2_000_000):
    """Reverse a proposed complete deletion code, rejecting illegal S steps."""
    events = tuple(events)
    natural(inverse_sweep_cap, 'inverse_sweep_cap')
    if not events or any(type(t) is not int or t < 1 for t in events) or any(
            a >= b for a, b in zip(events, events[1:])):
        raise ValueError('a nonempty strictly increasing positive integer code required')
    deletions = set(events)
    state = ()
    work = {'inverse_sweeps': 0, 'inverse_gates': 0,
            'event_coordinates': len(events)}
    for time in range(events[-1], 0, -1):
        if work['inverse_sweeps'] == inverse_sweep_cap:
            return {'status': 'inverse_sweep_cap', 'pending_time': time,
                    'partial_state': state, 'work': work}
        if time in deletions:
            state += (1,)
        elif not state or state[-1] != 0:
            return {'status': 'invalid_code', 'invalid_time': time,
                    'partial_state': state, 'work': work}
        work['inverse_sweeps'] += 1
        work['inverse_gates'] += max(0, len(state) - 1)
        state = inverse_sweep(state)
    assert len(state) == len(events)
    return {'status': 'complete', 'state': state, 'work': work}


def primitive_period(rows, work):
    borders = [0] * len(rows)
    for i in range(1, len(rows)):
        j = borders[i - 1]
        while j:
            work['period_symbol_comparisons'] += 1
            if rows[j] == rows[i]:
                break
            j = borders[j - 1]
        work['period_symbol_comparisons'] += 1
        if rows[j] == rows[i]:
            j += 1
        borders[i] = j
    proposed = len(rows) - borders[-1]
    return proposed if len(rows) % proposed == 0 else len(rows)


def realize_erodible_history(width, rows, inverse_sweep_cap=2_000_000,
                             forward_sweep_cap=2_000_000):
    """Find the unique erodible realization, reject it, or report a cap.

    No claim about nonerodible realizations is made after missing_contact.
    A decoded candidate must still match all rows and close after one word.
    """
    natural(inverse_sweep_cap, 'inverse_sweep_cap')
    natural(forward_sweep_cap, 'forward_sweep_cap')
    table = PeriodicContactCode(width, rows)
    code = table.code()
    result = {'width': width, 'supplied_period': table.period,
              'code': code, 'table_work': dict(table.work)}
    if code['status'] != 'complete':
        return {**result, 'status': 'no_erodible_realization',
                'reason': 'missing_contact'}
    decoded = decode_events(code['events'], inverse_sweep_cap)
    result['decoding'] = decoded
    if decoded['status'] == 'inverse_sweep_cap':
        return {**result, 'status': 'inverse_sweep_cap'}
    if decoded['status'] != 'complete':
        return {**result, 'status': 'no_erodible_realization',
                'reason': 'invalid_code'}
    source = current = decoded['state']
    work = {'forward_sweeps': 0, 'forward_gates': 0,
            'contact_scan_coordinates': 0, 'period_symbol_comparisons': 0}
    result['verification_work'] = work
    for phase, expected in enumerate(table.rows):
        actual = contact_row(current)
        work['contact_scan_coordinates'] += width
        if actual != expected:
            return {**result, 'status': 'no_erodible_realization',
                    'reason': 'contact_mismatch', 'phase': phase,
                    'actual_row': actual, 'expected_row': expected}
        if work['forward_sweeps'] == forward_sweep_cap:
            return {**result, 'status': 'forward_sweep_cap', 'phase': phase}
        work['forward_sweeps'] += 1
        work['forward_gates'] += width - 1
        current = sweep(current)
    if current != source:
        return {**result, 'status': 'no_erodible_realization',
                'reason': 'nonclosing_candidate', 'endpoint': current}
    period = primitive_period(table.rows, work)
    visits = (1 if width == 1 else
              sum((row >> (width - 2)) & 1 for row in table.rows[:period]))
    return {**result, 'status': 'realized', 'state': source,
            'period': period, 'terminal_visits': visits}


def local_contact_rules(width, rows):
    """Necessary contact-bit rules, explicitly not a realizability test."""
    rows = validate_history(width, rows)
    period = len(rows)
    def bit(cut, t):
        return 1 if cut == 0 else (rows[t % period] >> (cut - 1)) & 1
    for cut in range(1, width):
        for t in range(period):
            left, current, previous = bit(cut - 1, t), bit(cut, t), bit(cut, t - 1)
            if (not left and current != previous) or (left and current and previous):
                return False
    if width >= 2:
        for t in range(period):
            if bit(width - 2, t) != (bit(width - 1, t) ^ bit(width - 1, t - 1)):
                return False
    return True


def phantom_four(repetitions):
    """Period-four local-rule witnesses of width 4+8r; no physical claim."""
    natural(repetitions, 'repetitions')
    columns = [15, 5, 3] + [14, 9, 7, 12, 11, 6, 13, 3] * repetitions + [1, 15]
    rows = tuple(sum(((mask >> t) & 1) << (k - 1)
                     for k, mask in enumerate(columns[1:], 1)) for t in range(4))
    return len(columns) - 1, rows
