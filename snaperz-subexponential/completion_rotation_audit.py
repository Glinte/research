"""Audit common completion rotation, marker packing, and prime counters.

The complete-domain experiment is explicitly limited to widths 1..12.
All orbit, erasure, marker, and prime-search work is recorded. No clock
or canonical membership is inferred from an exhausted cap.
"""

from collections import Counter
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

from erasure_completion_audit import functional_cycles
from eroding_prefix import ErasureClassifier
from prime_completion_counter import count_prime_cycle, find_prime
from scalar_counter import _advance
from snaperz import states


def cuts_of(state):
    mass = 0
    cuts = []
    for index, value in enumerate(state, 1):
        mass += value
        if mass == index:
            cuts.append(index)
    return tuple(cuts)


def inspect_erodible_cycle(orbit, clocks, cuts, work):
    period, width = len(orbit), len(orbit[0])
    assert all(clock <= len(prefixes) * period
               for clock, prefixes in zip(clocks, cuts))
    lift = [i + clock for i, clock in enumerate(clocks)]
    assert all(a <= b for a, b in zip(lift, lift[1:] + [lift[0] + period]))
    successor = [time % period for time in lift]
    cycles = functional_cycles(successor)
    signatures = set()
    slots = [set() for _ in orbit]
    for cycle in cycles:
        elapsed = sum(clocks[i] for i in cycle)
        assert elapsed % period == 0
        winding = elapsed // period
        assert gcd(len(cycle), winding) == 1
        signatures.add((len(cycle), winding))
        phase, marker = cycle[0], width
        completion_phases = []
        observed = 0
        for _ in range(elapsed):
            assert marker in cuts[phase]
            # Repetition within one marker cycle, or overlap between two
            # cycles, would make this insertion fail.
            assert marker not in slots[phase]
            slots[phase].add(marker)
            phase = (phase + 1) % period
            observed += orbit[phase][-1]
            marker -= int(orbit[phase][marker - 1] > 0)
            work['cyclic_marker_updates'] += 1
            if not marker:
                completion_phases.append(phase)
                marker = width
        assert (phase, marker) == (cycle[0], width)
        assert completion_phases == cycle[1:] + cycle[:1]
        assert observed == winding * sum(state[-1] for state in orbit)
    assert len(signatures) == 1
    steps, winding = signatures.pop()
    count = len(cycles)
    minimum = min(map(len, cuts))
    assert count * winding <= minimum
    assert all(len(slot) == count * winding for slot in slots)
    if minimum == 1:
        assert count == winding == 1
        for i, prefixes in enumerate(cuts):
            if len(prefixes) == 1:
                assert clocks[i] <= period and successor[i] in cycles[0]
    return {'period': period, 'completion_steps': steps, 'winding': winding,
            'completion_cycle_count': count, 'minimum_balanced_prefixes': minimum,
            'completion_cycle_phases': cycles}


def scalar_cycle(source, cap):
    state = list(source)
    visits = 0
    for elapsed in range(1, cap + 1):
        _advance(state)
        visits += state[-1]
        if tuple(state) == tuple(source):
            return {'period': elapsed, 'terminal_visits': visits,
                    'work': {'sweeps': elapsed, 'gates': elapsed * (len(source) - 1)}}
    raise AssertionError('independent reference cap exhausted')


def audit(max_width=12):
    if type(max_width) is not int or not 1 <= max_width <= 12:
        raise ValueError('the complete-domain audit supports widths 1..12')
    classifier = ErasureClassifier()
    work = {'ordinary_sweeps': 0, 'ordinary_gates': 0,
            'balanced_prefix_coordinate_checks': 0,
            'completion_successor_arithmetic_queries': 0,
            'cyclic_marker_updates': 0}
    rows, witnesses = [], {}
    for width in range(1, max_width + 1):
        domain = list(states(width))
        remaining = set(domain)
        total = erodible = erodible_states = prime_erodible = silent_prime = 0
        winding_counts, cycle_counts = Counter(), Counter()
        max_steps = 0
        for initial in domain:
            if initial not in remaining:
                continue
            state = initial
            orbit = []
            while True:
                remaining.remove(state)
                orbit.append(state)
                after = list(state)
                _advance(after)
                state = tuple(after)
                work['ordinary_sweeps'] += 1
                work['ordinary_gates'] += width - 1
                if state == initial:
                    break
            total += 1
            cuts = [cuts_of(state) for state in orbit]
            work['balanced_prefix_coordinate_checks'] += width * len(orbit)
            labels = [classifier.classify(state) for state in orbit]
            cores = {label[0] for label in labels}
            assert len(cores) == 1
            core = cores.pop()
            minimum = min(map(len, cuts))
            if core:
                if minimum == 1:
                    assert core == width and not any(state[-1] for state in orbit)
                    silent_prime += 1
                continue
            erodible += 1
            erodible_states += len(orbit)
            prime_erodible += minimum == 1
            clocks = [label[1] for label in labels]
            work['completion_successor_arithmetic_queries'] += len(orbit)
            record = inspect_erodible_cycle(orbit, clocks, cuts, work)
            q, w, r = (record[key] for key in
                       ('completion_steps', 'winding', 'completion_cycle_count'))
            winding_counts[w] += 1
            cycle_counts[r] += 1
            max_steps = max(max_steps, q)
            canonical = (width,) + (0,) * (width - 1) in orbit
            candidates = {'winding_two': w == 2,
                          'higher_winding': w >= 3,
                          'multiple_cycles': r > 1,
                          'noncanonical_prime': minimum == 1 and not canonical}
            for name, accepted in candidates.items():
                if accepted and name not in witnesses:
                    witnesses[name] = dict(record, orbit=orbit, erasure_clocks=clocks,
                                           balanced_prefixes=cuts, canonical=canonical)
        assert not remaining
        rows.append({'width': width, 'catalan_states': len(domain),
                     'ordinary_cycles': total, 'erodible_cycles': erodible,
                     'erodible_states': erodible_states,
                     'erodible_cycles_containing_a_prime': prime_erodible,
                     'silent_cycles_containing_a_prime': silent_prime,
                     'winding_histogram': dict(sorted(winding_counts.items())),
                     'completion_cycle_count_histogram': dict(sorted(cycle_counts.items())),
                     'maximum_completion_cycle_steps': max_steps})

    here = Path(__file__).resolve().parent
    fixture = here / 'results/deletion-job-scope.json'
    jobs = json.loads(fixture.read_text())['jobs']
    controls = []
    for job in jobs:
        source = tuple(job['state'])
        search = find_prime(source, 100_000)
        assert search['status'] == 'prime'
        counted = count_prime_cycle(search['state'], 2_000_000, retain_jumps=True)
        assert counted['status'] == 'complete'
        reference = scalar_cycle(source, 1_000_000)
        assert counted['period'] == reference['period'] == job['cycle']['period']
        assert counted['terminal_visits'] == reference['terminal_visits']
        controls.append({'source': source, 'width': len(source),
                         'canonical_at_own_width': job['cycle']['belongs_to_same_width_canonical_cycle'],
                         'prime_search': search, 'counter': counted, 'scalar_reference': reference})

    files = ['completion_rotation_audit.py', 'prime_completion_counter.py',
             'test_prime_completion_counter.py', 'erasure_completion_counter.py',
             'erasure_completion_audit.py', 'eroding_prefix.py',
             'erasure_marginal_clock.py', 'snaperz.py', 'scalar_counter.py',
             'sixteen_section.py']
    return {
        'result': 'Common reduced completion rotation and r*w <= minimum balanced-prefix count',
        'complete_domain': rows, 'work': dict(work, erasure_classifier=classifier.statistics()),
        'witnesses': witnesses, 'hard_job_controls': controls,
        'hard_job_work': {
            'prime_search_sweeps': sum(row['prime_search']['work']['sweeps'] for row in controls),
            'prime_search_gates': sum(row['prime_search']['work']['gates'] for row in controls),
            'prime_search_scan_coordinates': sum(row['prime_search']['work']['prefix_scan_coordinates'] for row in controls),
            'prime_search_validation_coordinates': sum(row['prime_search']['work']['catalan_validation_coordinates'] for row in controls),
            'counter_sweeps': sum(row['counter']['work']['sweeps'] for row in controls),
            'counter_gates': sum(row['counter']['work']['gates'] for row in controls),
            'scalar_reference_sweeps': sum(row['scalar_reference']['work']['sweeps'] for row in controls),
            'scalar_reference_gates': sum(row['scalar_reference']['work']['gates'] for row in controls)},
        'fixture': str(fixture.relative_to(here)),
        'fixture_sha256': sha256(fixture.read_bytes()).hexdigest(),
        'source_sha256': {name: sha256((here / name).read_bytes()).hexdigest() for name in files},
        'limitations': [
            'the complete-domain experiment stops at width twelve; the general claims use the proof',
            'a prime state may lie on a silent nonerodible orbit',
            'finding a prime and evaluating completion clocks remain literal paid work',
            'foreign orbit periods are not canonical pulse counts',
            'no subexponential counter or general complexity lower bound is established']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
