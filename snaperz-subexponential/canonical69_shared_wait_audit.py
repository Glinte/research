"""Reconstruct the canonical entrance and verify the shared-wait block."""

import hashlib
import json
from pathlib import Path

from canonical69_shared_wait import SOURCE_42, shared_wait_block


def independent_advance(initial, duration):
    """In-place reference, independent of the tuple sweep used by construction."""
    current = list(initial)
    visits = 0
    for _ in range(duration):
        visits += current[-1]
        for i in range(len(current)-1):
            left = current[i]
            if left == 1:
                current[i] = current[i+1]+1
                current[i+1] = 0
            elif left > 1:
                current[i] -= 1
                current[i+1] += 1
    return tuple(current), visits


def audit():
    here = Path(__file__).resolve().parent
    old_path = here/'results/lazy-deletion-counting.json'
    old_bytes = old_path.read_bytes()
    old = json.loads(old_bytes)
    row = next(row for row in old['counts'] if row['width'] == 50)
    saved = next(j for j in row['lazy']['work']['largest_eroder_waits'] if len(j['state']) == 42)
    assert tuple(saved['state']) == SOURCE_42

    block = shared_wait_block()
    assert block['source_first_event'] == saved['elapsed_prefix'] == 71209
    assert block['prefix_first_event'] == 71107
    assert block['elapsed'] == 68600 and block['repetitions'] == 20
    assert block['terminal_visits'] == 64040 and block['terminal_parity'] == 0
    right = block['right_source']
    assert right['period'] == 3430 and right['terminal_visits'] == 3202
    assert [x['phase_correction'] for x in right['excursions']] == [14, 39]

    entrance_time = 366775
    entrance, _ = independent_advance((1,)*69, entrance_time)
    assert entrance == block['start']
    endpoint, visits = independent_advance(entrance, block['elapsed'])
    assert endpoint == block['endpoint'] and visits == block['terminal_visits']

    before = block['first_contact_input']
    assert sum(before[:42]) == 42
    contact, _ = independent_advance(before, 1)
    assert sum(contact[:42]) > 42
    # Starting one step before the first contact, reach the normally
    # predicted exit. It is not a canonical-tail exit in the full system.
    short_duration = block['interrupted_normal_exit']-(block['prefix_first_event']-1)
    after, _ = independent_advance(before, short_duration)
    assert short_duration == 61
    assert after[-13:] not in right['tail_phases']

    sources = ('canonical69_shared_wait.py', 'canonical69_shared_wait_audit.py',
               'test_canonical69_shared_wait.py', 'canonical69-shared-wait.md', 'snaperz.py')
    work = block['work']
    return dict(
        scope='Finite canonical block and shared smaller wait; no subexponential algorithm or all-width reduction.',
        source_artifact='results/lazy-deletion-counting.json',
        source_artifact_sha256=hashlib.sha256(old_bytes).hexdigest(),
        source_state=SOURCE_42, source_phase_shift=102,
        source_first_event=block['source_first_event'],
        shifted_first_event=block['prefix_first_event'],
        suffix=dict(initial=right['orbit'][0], period=right['period'],
                    tail_period=right['tail_period'], terminal_visits=right['terminal_visits'],
                    excursions=right['excursions']),
        canonical_block=dict(start_time=entrance_time, end_time=entrance_time+block['elapsed'],
                             start=entrance, endpoint=endpoint, elapsed=block['elapsed'],
                             repetitions=block['repetitions'], terminal_visits=visits,
                             terminal_parity=visits % 2, root_excluded_by_preserved_contact=True),
        first_interaction=dict(global_time=entrance_time+block['prefix_first_event'],
                               position_within_next_suffix_lap=2507,
                               predicted_normal_exit_after=2567,
                               prefix_mass_after_contact=sum(contact[:42]),
                               normal_exit_tail=after[-13:], normal_exit_tail_is_canonical=False),
        block_construction_work=dict(**work,
            total_sweeps=work['prefix_sweeps']+work['suffix_and_phase_sweeps'],
            total_gates=work['prefix_gates']+work['suffix_and_phase_gates']),
        canonical_entrance_construction=dict(sweeps=entrance_time, gates=68*entrance_time),
        independent_block_validation=dict(sweeps=block['elapsed'], gates=68*block['elapsed']),
        interrupted_exit_validation=dict(sweeps=short_duration+1, gates=68*(short_duration+1)),
        source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in sources},
        limitations=[
            'The 71,209-sweep smaller wait is still traversed.',
            'The source state is canonical-derived but not on the same-width canonical cycle.',
            'The 366,775-sweep canonical entrance is separately constructed, not free.',
            'The next coupled excursion is not accelerated.',
            'No general recurrence, complete new period counter, or asymptotic improvement is established.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('audit checks require assertions')
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
