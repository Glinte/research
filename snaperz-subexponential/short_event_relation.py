"""A 56-state aligned relation for first deletion at time one or two.

It guesses a clock and, for the two-step branch, an intermediate word.
The final checks make the relation unambiguous on Catalan input/output
pairs. This is a short-event control, not a long-wait solver.
"""

from collections import defaultdict
import json
from pathlib import Path

from binary_sweep_transducer import FINAL, LAG, TRANSITIONS, encode_catalan, is_dyck
from event_fiber_counting import endpoint_table


ONE_STATES = (('N', ''),)+tuple((q, bit) for q in ('T', 'S', 'R') for bit in '01')
ONE_INDEX = {state: i for i, state in enumerate(ONE_STATES)}
ONE_FINAL = {i for i, (q, pending) in enumerate(ONE_STATES) if pending == FINAL[q]}
STATE_COUNT = 7+7*7
INITIAL = (0, 7)


def one_step(state, input_bit, output_bit):
    q, pending = ONE_STATES[state]
    emitted, after = TRANSITIONS[q][input_bit]
    expected = pending+output_bit
    if not expected.startswith(emitted):
        return None
    residual = expected[len(emitted):]
    assert len(residual) == LAG[after]
    return ONE_INDEX[after, residual]


def edges(state, input_bit, output_bit, penultimate=False):
    if penultimate and output_bit != '1':
        return ()
    if state < 7:
        after = one_step(state, input_bit, output_bit)
        return () if after is None else (after,)
    first, second = divmod(state-7, 7)
    result = []
    for middle in ('0' if penultimate else '01'):
        left = one_step(first, input_bit, middle)
        right = one_step(second, middle, output_bit)
        if left is not None and right is not None:
            result.append(7+7*left+right)
    return tuple(result)


def final(state):
    if state < 7:
        return state in ONE_FINAL
    first, second = divmod(state-7, 7)
    return first in ONE_FINAL and second in ONE_FINAL


def relation_value(source, target):
    """One exactly when target is the full state at the first short event."""
    if (not source or len(source) != len(target) or set(source+target)-set('01')
            or not is_dyck(source) or not is_dyck(target)):
        raise ValueError('equal nonempty Dyck words required')
    counts = {state: 1 for state in INITIAL}
    for i, (a, b) in enumerate(zip(source, target)):
        after = defaultdict(int)
        for state, count in counts.items():
            for successor in edges(state, a, b, i == len(source)-2):
                after[successor] += count
        counts = after
    return sum(count for state, count in counts.items() if final(state))


def count_preimages(target):
    """Count valid Catalan source words without enumerating them.

    A height counter enforces the source Dyck promise. Integer path
    counts have O(n) bits; there are at most O(n*56) live counters.
    """
    if not target or set(target)-set('01') or not is_dyck(target):
        raise ValueError('nonempty Dyck target required')
    counts = {(0, state): 1 for state in INITIAL}
    work = {'layers': len(target), 'state_visits': 0, 'transition_extensions': 0,
            'peak_live_counters': 2, 'catalan_states_enumerated': 0}
    for i, output_bit in enumerate(target):
        after = defaultdict(int)
        for (height, state), count in counts.items():
            work['state_visits'] += 1
            for input_bit, delta in (('0', -1), ('1', 1)):
                next_height = height+delta
                if not 0 <= next_height <= len(target)-i-1:
                    continue
                for successor in edges(state, input_bit, output_bit, i == len(target)-2):
                    after[next_height, successor] += count
                    work['transition_extensions'] += 1
        counts = after
        work['peak_live_counters'] = max(work['peak_live_counters'], len(counts))
    return sum(count for (height, state), count in counts.items()
               if height == 0 and final(state)), work


def audit():
    from collections import Counter
    rows = []
    for n in range(1, 10):
        table, construction = endpoint_table(n)
        fibres = Counter(table.values())
        work = {'state_visits': 0, 'transition_extensions': 0, 'peak_live_counters': 0}
        for target, full_gap in fibres.items():
            counted, operations = count_preimages(encode_catalan(target))
            assert counted == min(2, full_gap)
            work['state_visits'] += operations['state_visits']
            work['transition_extensions'] += operations['transition_extensions']
            work['peak_live_counters'] = max(work['peak_live_counters'], operations['peak_live_counters'])
        rows.append({'width': n, 'section_targets_checked': len(fibres),
                     'dynamic_program_work': work,
                     'independent_full_relation_constructor_work': construction})
    return {'relation_states': STATE_COUNT, 'one_sweep_relation_states': len(ONE_STATES),
            'scope': 'exact first-event relation truncated to clocks one and two; padded terminal one retained',
            'fibre_counts': rows,
            'limitations': ['a short-event fibre count is min(2,gap), not the full clock when the gap exceeds two',
                            'the constant relation does not encode the full erodible first-event map',
                            'the first-event deterministic table lower bound does not imply a spatial linear-rank lower bound']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2)+'\n')
