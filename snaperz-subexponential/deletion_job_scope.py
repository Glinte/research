"""Verify which cycles contain the lazy counter's actual expensive jobs.

Full physical laps, erasure paths, and independent return-family laps are
explicitly charged. This is a domain diagnosis, not a counting shortcut.
"""

import hashlib
import json
from pathlib import Path

from arithmetic_return_family import CANONICAL_FAMILIES, tail_power, work_ledger
from cubic_boolean_invariants import second_color
from root_terminal_observation import primitive_word
from scalar_counter import _advance
from sixteen_section import is_catalan
from template_synthesis import prefix_color


def cycle_scope(initial, sweep_limit=2000000):
    initial = tuple(initial)
    if not is_catalan(initial) or type(sweep_limit) is not int or sweep_limit < 1:
        raise ValueError('Catalan state and positive sweep limit required')
    state, bits, width = list(initial), bytearray(), len(initial)
    root_phase = first_event = first_endpoint = first_section = None
    max_head = section_visits = 0
    for t in range(sweep_limit):
        bits.append(state[-1])
        max_head = max(max_head, state[0])
        if state[0] == width:
            root_phase = t
        if width > 16 and state[0] >= 17 and not any(state[1:17]):
            section_visits += 1
            if first_section is None:
                first_section = {'phase': t, 'state': tuple(state)}
        _advance(state)
        if state[-1] == 1 and first_event is None:
            first_event, first_endpoint = t+1, tuple(state[:-1])
        if tuple(state) == initial:
            period = t+1
            return {'status': 'complete', 'width': width, 'period': period,
                    'terminal_period': len(primitive_word(bytes(bits))),
                    'belongs_to_same_width_canonical_cycle': root_phase is not None,
                    'phase_to_root': root_phase, 'maximum_head': max_head,
                    'sixteen_zero_section_visits': section_visits,
                    'first_section': first_section, 'first_deletion_time': first_event,
                    'first_deletion_endpoint': first_endpoint,
                    'work': {'physical_sweeps': period, 'physical_gates': period*(width-1),
                             'retained_terminal_bits': period, 'period_border_entries': period}}
    return {'status': 'sweep_limit', 'work': {'physical_sweeps': sweep_limit,
            'physical_gates': sweep_limit*(width-1), 'retained_terminal_bits': len(bits)}}


def erasure_scope(initial, sweep_limit=2000000):
    state, events, gates = list(initial), [], 0
    for t in range(sweep_limit):
        if not state:
            break
        gates += len(state)-1
        _advance(state)
        if state[-1] == 1:
            state.pop()
            events.append(t+1)
    return {'status': 'empty' if not state else 'sweep_limit',
            'erasure_time': events[-1] if not state else None,
            'deletion_times': events, 'remaining_width': len(state),
            'work': {'physical_sweeps': events[-1] if not state else sweep_limit,
                     'physical_gates': gates, 'retained_event_coordinates': len(events)}}


def return_family_scope(physical_section, sweep_limit=2000000):
    physical_section = tuple(physical_section)
    if (len(physical_section) <= 16 or physical_section[0] < 17
            or any(physical_section[1:17])):
        raise ValueError('sixteen-zero physical section required')
    work = work_ledger()
    # D_16(a,z)=(a+16,0^16,A^-15 z).
    seed = tail_power((physical_section[0]-16,)+physical_section[17:], 15, work)
    state, elapsed, steps = seed, 0, 0
    while elapsed < sweep_limit:
        state, duration = CANONICAL_FAMILIES[16].step(state, work)
        elapsed += duration
        steps += 1
        if state == seed:
            return {'status': 'complete', 'normalized_section_state': seed,
                    'period': elapsed, 'return_steps': steps, 'work': work}
    return {'status': 'sweep_limit', 'work': work}


def audit(source=None):
    source = source or Path(__file__).with_name('results').joinpath('lazy-deletion-counting.json')
    payload = source.read_bytes()
    prior = json.loads(payload)
    parent = next(row for row in prior['counts'] if row['width'] == 50)
    records = []
    for saved in parent['lazy']['work']['largest_eroder_waits'][:3]:
        state = tuple(saved['state'])
        cycle = cycle_scope(state)
        erasure = erasure_scope(state)
        assert cycle['status'] == 'complete' and erasure['status'] == 'empty'
        assert cycle['first_deletion_time'] == erasure['deletion_times'][0] == saved['elapsed_prefix']
        family = return_family_scope(cycle['first_section']['state'])
        assert family['status'] == 'complete'
        assert family['period'] == cycle['period']
        assert family['return_steps'] == cycle['sixteen_zero_section_visits']
        records.append({'parent_canonical_width': 50, 'state': state,
                        'chi': prefix_color(state[:3]), 'eta': second_color(state),
                        'saved_wait': saved['elapsed_prefix'], 'cycle': cycle,
                        'erasure': erasure, 'independent_return_family': family})
    return {'source_artifact': source.name, 'source_sha256': hashlib.sha256(payload).hexdigest(),
            'jobs': records,
            'parent_lazy_literal_steps': parent['lazy']['work']['queue_work']['literal_queue_steps'],
            'noncanonical_job_wait_total': sum(r['saved_wait'] for r in records
                                              if not r['cycle']['belongs_to_same_width_canonical_cycle']),
            'limitations': ['parent canonical origin does not imply canonical membership at an auxiliary width',
                            'the three observed terminal words have full primitive state period; no failure is claimed on these words',
                            'full lap construction, terminal-word storage, erasure traces, and return verification are charged',
                            'no faster first-deletion evaluator or all-job classification follows']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
