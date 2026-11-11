"""Cold interacting powers, complete small domains, and paid kernel bounds."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from periodic_prefix_profiles import PeriodicPrefixEngine
from reset_coupling import ResetCoupledPowers, deficit_factors
from scalar_counter import _advance
from snaperz import states


CAPS = dict(sweep_cap=2_000_000, operation_cap=300_000_000, record_cap=200_000)


def scalar(source, steps, work):
    state, visits = list(source), 0
    for _ in range(steps):
        _advance(state)
        visits += state[-1] if state else 0
        work['sweeps'] += 1
        work['gates'] += max(0, len(state) - 1)
    return tuple(state), visits


def check_kernel_tables(engine):
    assert engine.active == 0
    assert engine.work['kernel_sweeps'] == len(engine.kernels)
    traces = {}
    for source, (trace, index) in engine.kernels.items():
        assert trace.states[index] == source
        assert sum(t <= index for t in trace.emissions) <= sum(source) - len(source)
        if trace.pending is None:
            assert all(value == 0 for value in trace.outputs)
        traces[id(trace)] = trace
    assert sum(len(trace.states) for trace in traces.values()) == len(engine.kernels)
    return dict(entries=len(engine.kernels), stored_traces=len(traces),
                stored_trace_states=sum(len(trace.states) for trace in traces.values()),
                maximum_trace_states=max((len(trace.states) for trace in traces.values()), default=0),
                every_suffix_obeys_surplus_bound=True)


def audit():
    here = Path(__file__).resolve().parent
    fixture = json.loads((here / 'results/autonomous-cut-obstruction.json').read_text())
    reference_work = Counter()
    hard, small, forests = [], [], Counter()
    for job in fixture['residual_jobs']:
        for index, row in enumerate(job['diagnostics']):
            source = tuple(row['query']['source'])
            horizon = row['query']['horizon']
            expected = scalar(source, horizon, reference_work)
            baseline = PeriodicPrefixEngine(**CAPS)
            old = baseline.power(source, horizon)
            assert (old.state, old.visits) == expected
            cut = len(source) // 2
            engine = ResetCoupledPowers(prefix_width=cut, **CAPS)
            result = engine.power(source, horizon)
            assert (result['state'], result['visits']) == expected
            assert result['clock'] == horizon
            assert engine.work['quiet_clock'] + engine.work['pulls'] == horizon
            assert engine.work['maximum_tail_query_width'] <= len(source) - cut
            if not engine.work['quiet_cycle_answers']:
                assert horizon <= len(engine.kernels) * engine.work['coupled_blocks']
            hard.append(dict(job_width=job['width'], query_index=index,
                             source=source, horizon=horizon, prefix_width=cut,
                             endpoint=result['state'], post_sweep_terminal_visits=result['visits'],
                             baseline_work=dict(baseline.work), coupled_work=engine.statistics(),
                             kernel_table=check_kernel_tables(engine)))
    for n in range(1, 9):
        cut = max(1, n // 2)
        engine = ResetCoupledPowers(prefix_width=cut, **CAPS)
        checked = 0
        for source in states(n):
            for horizon in (0, 1, 7, 31):
                result = engine.power(source, horizon)
                assert (result['state'], result['visits']) == scalar(source, horizon, reference_work)
                checked += 1
        small.append(dict(width=n, prefix_width=cut, queries=checked,
                          work=engine.statistics(), kernel_table=check_kernel_tables(engine)))
    for width in range(8):
        for full in states(width + 1):
            source = full[1:]
            parts = deficit_factors(source)
            assert len(parts) == width - sum(source) + 1
            assert sum(map(len, parts)) == sum(source)
            for horizon in (1, 7):
                expected = scalar(source, horizon, reference_work)
                after, visits = [], 0
                for i, part in enumerate(parts):
                    endpoint, count = scalar(part, horizon, reference_work)
                    if i:
                        after.append(0)
                    after.extend(endpoint)
                    visits = count
                assert (tuple(after), visits) == expected
                forests['factorizations_checked'] += 1
            forests['deficient_words'] += 1

    scaling = []
    for chosen in hard[:3][1:3]:
        source = tuple(chosen['source'])
        for horizon in (870, 1740):
            engine = ResetCoupledPowers(prefix_width=len(source) // 2, **CAPS)
            result = engine.power(source, horizon)
            assert (result['state'], result['visits']) == scalar(source, horizon, reference_work)
            assert not engine.work['quiet_cycle_answers']
            assert horizon <= len(engine.kernels) * engine.work['coupled_blocks']
            scaling.append(dict(source=source, horizon=horizon, endpoint=result['state'],
                                visits=result['visits'], work=engine.statistics(),
                                kernel_table=check_kernel_tables(engine)))

    names = set(fixture['source_sha256'])
    names.update(('reset_coupling.py', 'test_reset_coupling.py', 'reset_coupling_audit.py',
                  'arithmetic_return_family.py'))
    return dict(result='Constructed coupled reset returns through a Catalan forest; iteration remains uncompressed',
                caps_per_constructor_or_tail=CAPS, split_policy='floor(source width / 2)',
                cold_residual_powers=hard, complete_small_powers=small,
                forest_checks=dict(forests), longer_cold_powers=scaling,
                independent_reference_work=dict(reference_work),
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in sorted(names)},
                fixture_sha256={'results/autonomous-cut-obstruction.json':
                                sha256((here / 'results/autonomous-cut-obstruction.json').read_bytes()).hexdigest()},
                limitations=[
                    'This is a power transformation, not an integrated complete canonical counter.',
                    'The constructor and tail engine have separate caps; their costs are added.',
                    'Selected-operation ledgers are not full bit-work or resident-memory measurements.',
                    'The number of coupled returns is not bounded subexponentially.',
                    'Without a quiet-cycle shortcut, H <= K R for K compiled prefix states and R explicit return blocks.',
                    'The H-dependent bound is not an exponential lower bound in the extender width.',
                    'Earlier exploratory cut comparisons and the flat suffix prototype are outside these fresh audit totals.'])


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/reset-coupling.json').write_text(
        json.dumps(result, indent=2) + '\n')
    hard = result['cold_residual_powers']
    print('Cold residual powers:', len(hard))
    print('Selected work:', sum(x['baseline_work']['selected_operations'] for x in hard),
          '->', sum(x['coupled_work']['total_selected_operations'] for x in hard))
    print('Gates:', sum(x['baseline_work']['literal_gates'] for x in hard),
          '->', sum(x['coupled_work']['total_gates'] for x in hard))
    print('Reference work:', result['independent_reference_work'])
