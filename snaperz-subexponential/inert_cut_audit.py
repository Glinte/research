"""Charged checks of arbitrary-cut clocks and the actual width-42 cascade."""

import hashlib
import json
from pathlib import Path

from canonical69_shared_wait import SOURCE_42
from deletion_code_counter import erase_with_bit
from eroding_prefix import ErasureClassifier
from inert_cut_clocks import first_interaction
from snaperz import states, sweep


def validate_product(state, cut, certificate, capture_times=()):
    left, right, full = state[:cut], state[cut:], state
    hit = certificate['first_interaction']
    horizon = hit or 2*certificate['no_interaction_cycle_period']+len(state)+1
    first_terminal, captures = None, {}
    for time in range(1, horizon+1):
        old_head_positive = right[0] > 0
        left, right, full = sweep(left), sweep(right), sweep(full)
        assert (right[0] > 0) == old_head_positive
        assert (full == left+right) == (hit is None or time < hit)
        if first_terminal is None and full[-1] == 1:
            first_terminal = time
        if time in capture_times:
            captures[time] = full
    return dict(full_reference_sweeps=horizon,
                full_reference_gates=(len(state)-1)*horizon,
                isolated_validation_sweeps=2*horizon,
                isolated_validation_gates=(len(state)-2)*horizon,
                first_terminal_one_after_step=first_terminal,
                captures=captures)


def weak_compositions(mass, width):
    if width == 1:
        yield (mass,)
    else:
        for first in range(mass+1):
            for tail in weak_compositions(mass-first, width-1):
                yield (first,)+tail


def small_controls():
    totals = dict(states=0, cuts=0, finite_clocks=0, infinite_certificates=0,
                  prefix_source_sweeps=0, prefix_source_gates=0,
                  full_reference_sweeps=0, full_reference_gates=0,
                  isolated_validation_sweeps=0, isolated_validation_gates=0)
    classifier = ErasureClassifier()
    domain_totals = {}
    for name, domain in (
            ('catalan_widths_2_through_8', (x for n in range(2, 9) for x in states(n))),
            ('all_words_widths_2_through_5_mass_at_most_6',
             (x for n in range(2, 6) for m in range(7) for x in weak_compositions(m, n)))):
        count = 0
        for state in domain:
            totals['states'] += 1
            count += 1
            for cut in range(1, len(state)):
                cert = first_interaction(state, cut, cap=10000)
                validation = validate_product(state, cut, cert)
                totals['cuts'] += 1
                totals['prefix_source_sweeps'] += cert['source_sweeps']
                totals['prefix_source_gates'] += cert['source_gates']
                for key in ('full_reference_sweeps', 'full_reference_gates',
                            'isolated_validation_sweeps', 'isolated_validation_gates'):
                    totals[key] += validation[key]
                if cert['first_interaction'] is None:
                    totals['infinite_certificates'] += 1
                    if name.startswith('catalan'):
                        assert classifier.classify(state)[0] > 0
                else:
                    totals['finite_clocks'] += 1
        domain_totals[name] = count
    return dict(domains=domain_totals, work=totals,
                infinite_catalan_core_verification=classifier.statistics())


def cascade_entrance(horizon=260):
    blocks, previous, mass = [], 0, 0
    for end, value in enumerate(SOURCE_42, 1):
        mass += value
        if mass == end:
            blocks.append(SOURCE_42[previous:end])
            previous = end
    queues = blocks[:]
    incoming = [[] for _ in blocks]
    outgoing = [[] for _ in blocks]
    updates = nonempty_sweeps = gates = 0
    full = SOURCE_42
    for time in range(1, horizon+1):
        bit = 0
        for i, queue in enumerate(queues):
            if bit:
                incoming[i].append(time)
            before = (1,)*bit+queue
            updates += 1
            nonempty_sweeps += bool(before)
            gates += max(0, len(before)-1)
            queues[i], bit = erase_with_bit(before)
            if bit:
                outgoing[i].append(time)
        full = sweep(full)
        assert not bit and full[-1] == 0
        assert tuple(a for queue in queues for a in queue) == full
    assert all(not q for q in queues[:-1])
    assert len(queues[-1]) == 42 and len(incoming[-1]) == 40 and not outgoing[-1]
    return dict(horizon=horizon, initial_block_widths=tuple(map(len, blocks)),
                final_block_widths=tuple(map(len, queues)), final_state=queues[-1],
                final_queue_arrivals=incoming[-1], final_queue_departures=outgoing[-1],
                stage_inputs=incoming, stage_outputs=outgoing,
                work=dict(queue_updates=updates, nonempty_queue_sweeps=nonempty_sweeps,
                          queue_gates=gates, full_reference_sweeps=horizon,
                          full_reference_gates=41*horizon))


def source_controls():
    rows = []
    for cut in range(1, 42):
        cert = first_interaction(SOURCE_42, cut, cap=100000)
        assert cert['first_interaction'] is not None
        validation = validate_product(SOURCE_42, cut, cert,
                                      capture_times=(260,) if cut == 41 else ())
        rows.append(dict(certificate=cert, validation=validation))
    assert max(row['certificate']['independent_sweeps'] for row in rows[:-1]) == 244
    assert rows[-1]['certificate']['first_interaction'] == 71209
    assert rows[-1]['validation']['first_terminal_one_after_step'] == 71209
    cascade = cascade_entrance()
    assert cascade['final_state'] == rows[-1]['validation']['captures'][260]
    remaining = first_interaction(cascade['final_state'], 41, cap=100000)
    assert remaining['first_interaction'] == 70949
    return dict(source=SOURCE_42, all_cuts=rows,
                maximum_safe_length_with_at_most_40_left_cells=244,
                maximum_safe_length_with_at_most_21_left_cells=max(
                    row['certificate']['independent_sweeps'] for row in rows[:21]),
                total_cut_construction_sweeps=sum(r['certificate']['source_sweeps'] for r in rows),
                total_cut_construction_gates=sum(r['certificate']['source_gates'] for r in rows),
                cascade=cascade, remaining_wait_certificate=remaining,
                remaining_wait_is_freshly_traversed=True)


def audit():
    here = Path(__file__).resolve().parent
    sources = ('inert_cut_clocks.py', 'inert_cut_audit.py', 'test_inert_cut_clocks.py',
               'inert-cut-clocks.md', 'canonical69_shared_wait.py',
               'deletion_code_counter.py', 'eroding_prefix.py', 'snaperz.py')
    return dict(small_controls=small_controls(), source_controls=source_controls(),
                source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                               for name in sources},
                limitations=[
                    'The finite audit supports the code; the all-input result uses the local gate proof.',
                    'The cut clocks are constructed by literal prefix simulation.',
                    'The source-specific maximum concerns its entrance, not every later phase.',
                    'No product shortcut supplies a general suffix-power or terminal-parity evaluator.',
                    'No subexponential canonical counter or general counting lower bound is obtained.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
