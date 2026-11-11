"""Verify completion-cycle synchronization and charge the complete counter."""

from hashlib import sha256
import json
from pathlib import Path

from erasure_completion_counter import completion, count_completions
from erasure_marginal_audit import scalar_cycle, scalar_erasure
from eroding_prefix import ErasureClassifier
from snaperz import states, sweep


def functional_cycles(successor):
    visited = set()
    cycles = []
    for start in range(len(successor)):
        if start in visited:
            continue
        path = []
        local = {}
        current = start
        while current not in visited and current not in local:
            local[current] = len(path)
            path.append(current)
            current = successor[current]
        if current in local:
            cycles.append(path[local[current]:])
        visited.update(path)
    return cycles


def small_domain(max_width):
    classifier = ErasureClassifier()
    rows = []
    sweeps = gates = queries = 0
    for width in range(1, max_width + 1):
        total = 0
        erodible = set()
        for state in states(width):
            total += 1
            if classifier.classify(state)[0] == 0:
                erodible.add(state)
        remaining = set(erodible)
        ordinary_cycles = []
        while remaining:
            state = start = min(remaining)
            orbit = []
            while True:
                remaining.remove(state)
                orbit.append(state)
                state = sweep(state)
                sweeps += 1
                gates += width - 1
                if state == start:
                    break
            period = len(orbit)
            clocks = [classifier.classify(state)[1] for state in orbit]
            weights = [1 + clocks[i] - clocks[i - 1] for i in range(period)]
            assert min(weights) >= 0 and sum(weights) == period
            successor = [(i + clock) % period for i, clock in enumerate(clocks)]
            queries += period
            support = sum(weight > 0 for weight in weights)
            assert len(set(successor)) == support
            cycles = functional_cycles(successor)
            records = []
            for cycle in cycles:
                elapsed = sum(clocks[i] for i in cycle)
                assert elapsed % period == 0
                records.append({'completion_steps': len(cycle),
                                'ordinary_laps': elapsed // period})
            root = (width,) + (0,) * (width - 1)
            canonical = root in orbit
            if canonical:
                assert len(cycles) == 1
                assert records[0]['ordinary_laps'] == 1
                assert successor[orbit.index(root)] in cycles[0]
                assert len(cycles[0]) <= support
                assert len(cycles[0]) * width <= period
            ordinary_cycles.append({'period': period, 'canonical': canonical,
                                    'positive_marginals': support,
                                    'completion_cycles': records})
        assert sum(row['canonical'] for row in ordinary_cycles) == 1
        rows.append({'width': width, 'catalan_states': total,
                     'erodible_states': len(erodible), 'cycles': ordinary_cycles})
    return {'widths': rows, 'work': {
        'erasure': classifier.statistics(), 'ordinary_sweeps': sweeps,
        'ordinary_gates': gates, 'completion_successor_arithmetic_queries': queries}}


def audit():
    here = Path(__file__).resolve().parent
    small = small_domain(10)
    fixture = here / 'results/erasure-marginal-clock.json'
    old = json.loads(fixture.read_text())
    old_counts = {r['width']: r for r in old['canonical_controls']}
    controls = []
    for width in [*range(1, 41), 50, 69]:
        result = count_completions(width, 2_000_000, retain_jumps=True)
        assert result['status'] == 'complete'
        reference = scalar_cycle(width, 2_000_000)
        for key in ('period', 'terminal_visits', 'epsilon', 'pulses'):
            assert result[key] == reference[key]
        assert result['work']['sweeps'] == result['period'] + result['seed']['clock']
        assert result['completed_cycle_jumps'] * width <= result['period']
        # Direct erasure of the seed input checks the initial clock separately.
        seed_check = scalar_erasure(result['seed']['source'], 500_000)
        assert seed_check['status'] == 'empty'
        assert seed_check['elapsed_sweeps'] == result['seed']['clock']
        result['seed_erasure_reference'] = seed_check
        result['reference_work'] = reference['work']
        result['largest_completion_clock'] = max(row['clock'] for row in result['jumps'])
        result['root_observed_on_completion_cycle'] = any(
            row['source'] == result['seed']['source'] for row in result['jumps'])
        if width in old_counts:
            previous = old_counts[width]
            assert result['period'] == previous['period']
            result['positive_marginal_count'] = previous['positive_count']
            assert result['completed_cycle_jumps'] <= previous['positive_count']
        if width not in (3, 16, 25, 35, 50, 69):
            del result['jumps']
        controls.append(result)

    foreign = completion((3, 0, 0, 2, 0), 10)
    assert foreign['clock'] == 10 and foreign['source'] == foreign['state']
    current = sweep(foreign['source'])
    foreign_period = 1
    while current != foreign['source']:
        current = sweep(current)
        foreign_period += 1
    assert foreign_period == 5

    totals = {
        'completion_counter_sweeps': sum(r['work']['sweeps'] for r in controls),
        'completion_counter_gates': sum(r['work']['gates'] for r in controls),
        'completion_counter_marker_updates': sum(r['work']['marker_updates'] for r in controls),
        'completion_queries': sum(r['work']['completion_calls'] for r in controls),
        'seed_construction_sweeps': sum(r['work']['seed_sweeps'] for r in controls),
        'cycle_sweeps': sum(r['work']['cycle_sweeps'] for r in controls),
        'scalar_reference_sweeps': sum(r['reference_work']['sweeps'] for r in controls),
        'scalar_reference_gates': sum(r['reference_work']['gates'] for r in controls),
        'seed_erasure_reference_sweeps': sum(r['seed_erasure_reference']['elapsed_sweeps'] for r in controls),
        'seed_erasure_reference_gates': sum(r['seed_erasure_reference']['gate_evaluations'] for r in controls),
        'foreign_completion_sweeps': foreign['work']['sweeps'],
        'foreign_completion_gates': foreign['work']['gates'],
        'foreign_ordinary_sweeps': foreign_period,
        'foreign_ordinary_gates': foreign_period * 4,
    }
    files = ['erasure_completion_counter.py', 'erasure_completion_audit.py',
             'test_erasure_completion_counter.py', 'erasure_marginal_clock.py',
             'erasure_marginal_audit.py', 'eroding_prefix.py',
             'snaperz.py', 'scalar_counter.py', 'sixteen_section.py']
    return {
        'result': 'The canonical completion cycle has exactly one ordinary lap',
        'small_complete_domain': small, 'canonical_controls': controls,
        'foreign_winding_two_witness': {'completion': foreign,
                                       'ordinary_period': foreign_period},
        'work_totals': totals,
        'marginal_fixture': str(fixture.relative_to(here)),
        'marginal_fixture_sha256': sha256(fixture.read_bytes()).hexdigest(),
        'source_sha256': {name: sha256((here / name).read_bytes()).hexdigest() for name in files},
        'limitations': [
            'the literal counter uses p_n+H(R_n) full ordinary sweeps',
            'small completion-query count does not bound query construction cost',
            'the root is observed on the completion cycle but that stronger fact is not used or proved',
            'the one-lap theorem is canonical; general erodible cycles can wind more than once',
            'the independently implemented scalar reference uses the same mathematical gate rule',
            'retaining jump charts is optional and costs additional state storage',
            'no fast completion evaluator or subexponential counting bound is established']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
