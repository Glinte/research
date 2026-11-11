"""Charge fixed-order retiming and its complete width-42 cut optimization."""

from collections import Counter
import hashlib
from itertools import permutations
import json
from pathlib import Path
from random import Random

from arithmetic_return_family import inverse_sweep
from canonical69_shared_wait import SOURCE_42
from exploratory_leads import inverse_gate, order_conjugator
from gate_history_retiming import (optimal_inert_cut, order_heights, prefix_formula,
    prefix_reversal_order, retime, step, terminal_potential)
from scalar_counter import _advance
from snaperz import states


def literal_step(state, order):
    """Independent local rules; events indexed by the original local gate."""
    state, events = list(state), [None]*(len(state)-1)
    for i in order:
        before = state[i], state[i+1]
        if state[i] == 1:
            state[i], state[i+1] = state[i+1]+1, 0
        elif state[i] >= 2:
            state[i] -= 1
            state[i+1] += 1
        events[i] = before, (state[i], state[i+1])
    return tuple(state), events


def small_controls():
    work = Counter()
    checks = old_gates = 0
    for width in range(2, 7):
        for order in permutations(range(width-1)):
            word = order_conjugator(order)
            assert tuple(word.count(i) for i in range(width-1)) == order_heights(order)
            for initial in states(width):
                expected = initial
                for gate in reversed(word):
                    expected = inverse_gate(expected, gate)
                    old_gates += 1
                encoded = retime(initial, order, work)
                assert encoded == expected == prefix_formula(initial, order, work)
                assert retime(encoded, order, work, undo=True) == initial
                checks += 1

    rng, event_work = Random(1927), Counter()
    pairs = words = reference_gates = 0
    for width in range(2, 9):
        for _ in range(12):
            initial = tuple(rng.randrange(5) for _ in range(width))
            order = list(range(width-1))
            rng.shuffle(order)
            heights = order_heights(order)
            current, events = initial, {}
            for _ in range(heights[-1]):
                current = inverse_sweep(current)
                reference_gates += width-1
            for time in range(1-heights[-1], 11):
                current, events[time] = literal_step(current, range(width-1))
                reference_gates += width-1
            current = retime(initial, order, event_work)
            for time in range(1, 11):
                current, observed = step(current, order, event_work)
                for gate, delay in enumerate(heights):
                    assert observed[gate] == events[time-delay][gate]
                    pairs += 1
            words += 1
    return dict(complete_state_order_pairs=checks, legacy_inverse_gates=old_gates,
                coordinate_construction_and_validation_work=dict(work),
                arbitrary_nonnegative_words=words, complete_gate_pair_comparisons=pairs,
                gate_history_work=dict(event_work), independent_event_gates=reference_gates)


def optimizer_controls():
    work, validation = Counter(), Counter()
    phases = orders = comparisons = 0
    for width in range(2, 7):
        root = initial = (width,)+(0,)*(width-1)
        while True:
            result = optimal_inert_cut(initial, range(1, width), 1000)
            work.update(result['work'])
            maxima = [0]*(width-1)
            for order in permutations(range(width-1)):
                current = retime(initial, order, validation)
                pending = set(range(width-1))
                for time in range(1, 1001):
                    current, events = literal_step(current, order)
                    validation['literal_sweeps'] += 1
                    validation['literal_gates'] += width-1
                    for gate in tuple(pending):
                        if events[gate][0] != events[gate][1]:
                            maxima[gate] = max(maxima[gate], time)
                            pending.remove(gate)
                    if not pending:
                        break
                assert not pending
                orders += 1
            assert [row['best_first_contact'] for row in result['cut_records']] == maxima
            phases += 1
            comparisons += width-1
            current = list(initial)
            _advance(current)
            validation['phase_discovery_sweeps'] += 1
            validation['phase_discovery_gates'] += width-1
            initial = tuple(current)
            if initial == root:
                break
    return dict(canonical_phase_inputs=phases, independently_enumerated_orders=orders,
                exact_cut_maximum_comparisons=comparisons,
                optimizer_work=dict(work), independent_validation=dict(validation))


def canonical_controls():
    records = []
    for width in range(2, 19):
        root = (width,)+(0,)*(width-1)
        current, visits, period = list(root), 0, 0
        while True:
            visits += current[-1]
            _advance(current)
            period += 1
            if tuple(current) == root:
                break
        variants = []
        for delay in sorted({0, (width-2)//2, width-2}):
            order = prefix_reversal_order(width, delay)
            current, shifted_visits = root, 0
            for time in range(1, period+1):
                shifted_visits += current[-1]
                current, _ = literal_step(current, order)
                assert (current == root) == (time == period)
            assert shifted_visits == visits
            variants.append(dict(delay=delay, period=period, terminal_visits=shifted_visits,
                                 literal_sweeps=period, literal_gates=period*(width-1)))
        records.append(dict(width=width, ordinary_period=period, ordinary_visits=visits,
                            ordinary_sweeps=period, ordinary_gates=period*(width-1),
                            scheduled_variants=variants))
    return records


def hard_control(here):
    result = optimal_inert_cut(SOURCE_42, range(1, 41), max_forward_sweeps=300)
    assert (result['best_cut'], result['best_first_contact']) == (16, 260)
    assert result['work']['forward_sweeps'] == 245
    assert result['work']['inverse_sweeps'] == 39
    cut, order = result['best_cut'], result['attaining_order']
    current = tuple(result['encoded_input'])
    left, right = current[:cut], current[cut:]
    left_order = tuple(i for i in order if i < cut-1)
    right_order = tuple(i-cut for i in order if i >= cut)
    validation = Counter()
    scheduled_visits = 0
    for time in range(1, 301):
        before = current
        current, events = literal_step(current, order)
        left, _ = literal_step(left, left_order)
        right, _ = literal_step(right, right_order)
        validation['scheduled_full_sweeps'] += 1
        validation['scheduled_full_gates'] += len(SOURCE_42)-1
        validation['product_factor_sweeps'] += 2
        validation['product_factor_gates'] += len(SOURCE_42)-2
        if events[cut-1][0] != events[cut-1][1]:
            assert current != left+right
            assert time == result['best_first_contact']
            safe_endpoint, safe_duration = before, time-1
            break
        assert current == left+right
        scheduled_visits += before[-1]
    else:
        raise AssertionError('winning schedule did not reach a contact')

    physical, physical_visits = list(SOURCE_42), 0
    for _ in range(safe_duration):
        physical_visits += physical[-1]
        _advance(physical)
        validation['ordinary_block_sweeps'] += 1
        validation['ordinary_block_gates'] += len(SOURCE_42)-1
    decoded = retime(safe_endpoint, order, validation, undo=True)
    assert decoded == tuple(physical)
    delay = order_heights(order)[-1]
    before_q = terminal_potential(SOURCE_42, delay, validation)
    after_q = terminal_potential(decoded, delay, validation)
    assert physical_visits == scheduled_visits-before_q+after_q

    path = here/'results/inert-cut-clocks.json'
    previous = json.loads(path.read_text())
    for name, digest in previous['source_sha256'].items():
        assert hashlib.sha256((here/name).read_bytes()).hexdigest() == digest, name
    old = {r['certificate']['cut']: r for r in previous['source_controls']['all_cuts']}
    assert tuple(previous['source_controls']['source']) == SOURCE_42
    for row in result['cut_records']:
        assert row['ordinary_first_contact'] == old[row['cut']]['certificate']['first_interaction']
    comparison = old[41]['validation']['first_terminal_one_after_step']
    assert comparison == 71209

    table_digest = hashlib.sha256(json.dumps(result['cut_records'], sort_keys=True).encode()).hexdigest()
    for row in result['cut_records']:
        row.pop('first_contacts_by_delay')
    result['full_candidate_table_sha256'] = table_digest
    result['transported_block'] = dict(elapsed=safe_duration, scheduled_endpoint=safe_endpoint,
                                       physical_endpoint=decoded, scheduled_visits=scheduled_visits,
                                       initial_potential=before_q, final_potential=after_q,
                                       physical_visits=physical_visits)
    result['independent_validation'] = dict(validation)
    result['comparison'] = dict(previous_audit='results/inert-cut-clocks.json',
                               previous_audit_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                               previous_source_hashes_verified=len(previous['source_sha256']),
                               previously_verified_terminal_wait=comparison,
                               new_long_wait_replay_sweeps=0)
    return result


def audit():
    here = Path(__file__).resolve().parent
    sources = ('gate_history_retiming.py', 'gate_history_retiming_audit.py',
               'test_gate_history_retiming.py', 'gate-history-retiming.md',
               'exploratory_leads.py', 'arithmetic_return_family.py',
               'whirling_recognition.py', 'canonical69_shared_wait.py',
               'scalar_counter.py', 'snaperz.py')
    return dict(small_controls=small_controls(), optimizer_controls=optimizer_controls(),
                canonical_cycles=canonical_controls(), hard_cut_optimization=hard_control(here),
                source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                               for name in sources},
                limitations=[
                    'The order conjugacy was known; the local-history shift is the new statement.',
                    'Every compared input is transformed by its order-dependent conjugacy.',
                    'First contacts are still discovered by literal source sweeps.',
                    'Only fixed once-per-gate orders are optimized.',
                    'The hard wait is not reduced to a smaller independent computation.',
                    'No subexponential canonical counter or general time lower bound follows.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
