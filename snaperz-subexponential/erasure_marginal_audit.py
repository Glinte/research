"""Charge the marginal-clock discovery and check it with a scalar replay."""

from hashlib import sha256
import json
from pathlib import Path

from erasure_marginal_clock import (
    clock, discover_canonical, residual, universal_eroder,
)
from eroding_prefix import ErasureClassifier
from scalar_counter import _advance
from snaperz import states, sweep


def scalar_cycle(width, cap):
    """Independent in-place kernel; midpoint parity and a fixed sweep budget."""
    root = [width] + [0] * (width - 1)
    state = root.copy()
    visits = 0
    for period in range(1, cap + 1):
        visits += state[-1]
        _advance(state)
        if state == root:
            break
    else:
        raise RuntimeError('reference cycle exceeded its sweep cap')
    replay = period // 2 if period % 2 == 0 else 0
    if period + replay > cap:
        raise RuntimeError('reference midpoint exceeded its sweep cap')
    state = root.copy()
    for _ in range(replay):
        _advance(state)
    epsilon = int(bool(replay) and state[-1] == 1)
    assert epsilon == (visits % 2 if width >= 2 else 0)
    return {'period': period, 'terminal_visits': visits, 'epsilon': epsilon,
            'pulses': (1 + epsilon) * period - width + 1,
            'work': {'sweeps': period + replay,
                     'gates': (period + replay) * (width - 1)}}


def scalar_erasure(initial, cap):
    state = list(initial)
    elapsed = gates = 0
    while state and elapsed < cap:
        gates += len(state) - 1
        _advance(state)
        if state[-1] == 1:
            state.pop()
        elapsed += 1
    return {'status': 'empty' if not state else 'sweep_cap',
            'elapsed_sweeps': elapsed, 'gate_evaluations': gates,
            'state': state}


def small_domain(max_width):
    classifier = ErasureClassifier()
    rows = []
    ordinary_sweeps = ordinary_gates = constructor_gates = 0
    residual_sweeps = residual_gates = 0
    for width in range(1, max_width + 1):
        times = {}
        total = 0
        for state in states(width):
            total += 1
            core, time = classifier.classify(state)
            if not core:
                times[state] = time
        edges = {state: sweep(state) for state in times}
        ordinary_sweeps += len(edges)
        ordinary_gates += len(edges) * (width - 1)
        weights = {state: time - clock(classifier, state[:-1])
                   if state[-1] == 1 else 0
                   for state, time in times.items()}
        for state, following in edges.items():
            assert times[state] >= width
            assert weights[state] >= 0
            assert 1 == times[state] - times[following] + weights[following]
            if width >= 2 and state[-1] == following[-1] == 1:
                assert weights[state] == 0
            if weights[state]:
                endpoint = residual(classifier, state, 100_000)
                residual_sweeps += endpoint['elapsed_sweeps']
                residual_gates += endpoint['gate_evaluations']
                assert clock(classifier, endpoint['state']) == weights[state]
                if width >= 3:
                    assert endpoint['state'][0] >= 3
                    assert endpoint['state'][1:3] == (0, 0)
                    assert weights[state] >= 5
        minima = [state for state, time in times.items() if time == width]
        assert minima == [universal_eroder(width)]
        constructor_gates += width * (width - 1) // 2

        unseen = set(times)
        cycles = []
        while unseen:
            start = state = min(unseen)
            length = weight_sum = support = 0
            while True:
                unseen.remove(state)
                length += 1
                weight_sum += weights[state]
                support += weights[state] > 0
                state = edges[state]
                if state == start:
                    break
            assert weight_sum == length and support > 0
            if width >= 3:
                assert 5 * support <= length
            cycles.append({'period': length, 'positive_count': support})
        assert sum(weights.values()) == len(times)
        rows.append({'width': width, 'catalan_states': total,
                     'erodible_states': len(times), 'cycles': cycles,
                     'positive_states': sum(w > 0 for w in weights.values()),
                     'minimum_positive_weight': min(w for w in weights.values() if w)})
    return {'widths': rows, 'work': {
        'erasure': classifier.statistics(),
        'ordinary_sweeps': ordinary_sweeps, 'ordinary_gates': ordinary_gates,
        'positive_residual_sweeps': residual_sweeps,
        'positive_residual_gates': residual_gates,
        'minimum_constructor_gates': constructor_gates}}


def audit():
    here = Path(__file__).resolve().parent
    small = small_domain(10)
    cases = []
    detailed = {3, 16, 18, 35, 50}
    fifty = None
    for width in [*range(1, 41), 50]:
        result = discover_canonical(width, sweep_cap=2_000_000, state_cap=800_000)
        assert result['status'] == 'complete'
        reference = scalar_cycle(width, 2_000_000)
        for key in ('period', 'terminal_visits', 'epsilon', 'pulses'):
            assert result[key] == reference[key]
        assert sum(r['physical_sweeps_to_next_positive']
                   for r in result['positive_events']) == result['period']
        assert (result['period_excess'] == 0) == (result['positive_count'] == 1)
        result['reference_work'] = reference['work']
        if width == 50:
            fifty = result
        if width not in detailed:
            del result['positive_events']
        cases.append(result)

    # Verify the endpoints, not just an agreement of clocks with old jobs.
    fixture = here / 'results/deletion-job-scope.json'
    old_jobs = json.loads(fixture.read_text())['jobs']
    residuals = []
    for index, event in enumerate(fifty['positive_events']):
        classifier = ErasureClassifier(100_000)
        endpoint = residual(classifier, event['state'], sweep_cap=100_000)
        replay = scalar_erasure(endpoint['state'], cap=500_000)
        assert replay['status'] == 'empty'
        assert replay['elapsed_sweeps'] == event['weight']
        assert endpoint['elapsed_sweeps'] == event['prefix_erasure_time']
        matches = [i for i, job in enumerate(old_jobs)
                   if tuple(job['state']) == endpoint['state']]
        residuals.append({'event_index': index, 'residual_width': len(endpoint['state']),
                          'residual': endpoint, 'independent_erasure': replay,
                          'prefix_clock_work': classifier.statistics(),
                          'matching_saved_job_indices': matches})
    assert [row['residual_width'] for row in residuals] == [48, 50, 50]
    assert [row['matching_saved_job_indices'] for row in residuals] == [[2], [0], []]
    assert residuals[-1]['residual']['state'] == (50,) + (0,) * 49
    assert sum(row['independent_erasure']['elapsed_sweeps']
               for row in residuals) == fifty['period']

    totals = {
        'canonical_discovery_sweeps': sum(r['work']['ordinary_sweeps'] for r in cases),
        'canonical_discovery_gates': sum(r['work']['ordinary_gates'] for r in cases),
        'canonical_prefix_erasure_sweeps': sum(r['work']['erasure']['literal_sweeps'] for r in cases),
        'canonical_prefix_erasure_gates': sum(r['work']['erasure']['literal_gate_evaluations'] for r in cases),
        'canonical_distinguished_constructor_gates': sum(r['work']['distinguished_constructor_gates'] for r in cases),
        'scalar_reference_sweeps': sum(r['reference_work']['sweeps'] for r in cases),
        'scalar_reference_gates': sum(r['reference_work']['gates'] for r in cases),
        'residual_constructor_sweeps': sum(r['residual']['elapsed_sweeps'] for r in residuals),
        'residual_constructor_gates': sum(r['residual']['gate_evaluations'] for r in residuals),
        'residual_prefix_clock_sweeps': sum(r['prefix_clock_work']['literal_sweeps'] for r in residuals),
        'residual_prefix_clock_gates': sum(r['prefix_clock_work']['literal_gate_evaluations'] for r in residuals),
        'residual_independent_erasure_sweeps': sum(r['independent_erasure']['elapsed_sweeps'] for r in residuals),
        'residual_independent_erasure_gates': sum(r['independent_erasure']['gate_evaluations'] for r in residuals),
    }
    files = ['erasure_marginal_clock.py', 'erasure_marginal_audit.py',
             'test_erasure_marginal_clock.py', 'eroding_prefix.py', 'snaperz.py',
             'scalar_counter.py', 'arithmetic_return_family.py', 'sixteen_section.py']
    return {
        'result': 'Nonnegative erasure marginals sum to each erodible cycle length',
        'small_complete_domain': small, 'canonical_controls': cases,
        'width_50_residuals': residuals, 'work_totals': totals,
        'saved_job_fixture': str(fixture.relative_to(here)),
        'saved_job_fixture_sha256': sha256(fixture.read_bytes()).hexdigest(),
        'source_sha256': {name: sha256((here / name).read_bytes()).hexdigest() for name in files},
        'limitations': [
            'discovery traverses the entire canonical cycle and pays for every prefix erasure',
            'the scalar reference shares the gate rule but uses its independent in-place implementation',
            'sparse support is observed, not bounded uniformly in width',
            'a positive weight is not the physical return duration to the next positive event',
            'positive-event count parity does not replace terminal-visit parity',
            'the width-50 residual includes the original same-width hard erasure job',
            'no fast successor constructor or subexponential counter has been established']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
