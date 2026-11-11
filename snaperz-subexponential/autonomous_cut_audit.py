"""Paid residual-query diagnostic and independent native-family checks."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from autonomous_cut_obstruction import (component_widths, expansion_state,
                                        flux_sweep, interval_certificate,
                                        low_source, seed)
from color_floor_profiles import floor_plan
from erasure_profile_audit import CAPS
from erasure_profiles import Code
from local_score_obstruction import sector
from periodic_prefix_profiles import PeriodicPrefixEngine
from query_costs import QueryCostEngine
from scalar_counter import _advance


class ObservedPrefixEngine(QueryCostEngine, PeriodicPrefixEngine):
    pass


def advance_reference(state, work):
    _advance(state)
    work['sweeps'] += 1
    work['gates'] += max(0, len(state) - 1)


def prefix_probe(source, cap, work, reference_work):
    current, reference = source, list(source)
    status = 'cap'
    for time in range(1, cap + 1):
        current, _ = flux_sweep(current)
        work['sweeps'] += 1
        work['gates'] += len(source) - 1
        advance_reference(reference, reference_work)
        assert current == tuple(reference)
        if current[-1]:
            status = 'leak'
            break
        if current == source:
            status = 'closed'
            break
    return dict(width=len(source), mass=sum(source), status=status,
                sweeps=time, endpoint=current)


def audit():
    here = Path(__file__).resolve().parent
    fixtures = json.loads((here / 'results/deletion-job-scope.json').read_text())
    previous = json.loads((here / 'results/periodic-prefix-profiles.json').read_text())
    jobs = []
    interval_work, prefix_work = Counter(), Counter()
    interval_reference, prefix_reference = Counter(), Counter()
    assert len(fixtures['jobs']) == len(previous['hard_code_controls'])
    for job, old in zip(fixtures['jobs'], previous['hard_code_controls']):
        engine = ObservedPrefixEngine(**CAPS)
        code = engine.code(tuple(job['state']))
        assert isinstance(code, Code)
        assert list(code.events[len(job['state'])]) == job['erasure']['deletion_times']
        assert dict(engine.work) == old['work']
        report = engine.report(top=8)
        diagnostics = []
        for query in report['top_queries']:
            if query['kind'] != 'power' or query['horizon'] < 100:
                continue
            source, horizon = query['source'], query['horizon']
            certificate = interval_certificate(source, horizon)
            interval_work.update(certificate['work'])
            assert certificate['endpoint'] == query['endpoint']
            current = list(source)
            witnessed, visits = {}, 0
            for time in range(horizon):
                before = tuple(current)
                visits += current[-1]
                advance_reference(current, interval_reference)
                # Independent mass-balance reconstruction of every cut flux.
                delta = 0
                for cut in range(1, len(source)):
                    delta += before[cut - 1] - current[cut - 1]
                    if delta and cut not in witnessed:
                        witnessed[cut] = (time, delta)
            assert tuple(current) == certificate['endpoint']
            assert visits == query['visits']
            assert witnessed == {w['cut']: (w['time'], w['flux'])
                                 for w in certificate['first_active_witnesses']}
            probes = []
            for k in range(4, len(source)):
                if source[k - 1] == 0:
                    probes.append(prefix_probe(source[:k], 4096, prefix_work,
                                               prefix_reference))
            diagnostics.append(dict(query=query, interval=certificate,
                                    zero_terminal_prefix_probes=probes))
        jobs.append(dict(width=len(job['state']), source=job['state'],
                         engine_work=dict(engine.work), observer=report['observer'],
                         groups=report['groups'], query_count=report['query_count'],
                         diagnostics=diagnostics))

    expansion_work, family_cycle_work = Counter(), Counter()
    expansion_controls, cycle_controls = [], []
    for n in range(6, 130, 2):
        current = list(seed(n))
        for time in range(n - 2):
            assert tuple(current) == expansion_state(n, time)
            assert sector(tuple(current)) in (0, 1)
            if time < n - 3:
                advance_reference(current, expansion_work)
        source = low_source(n)
        assert source == expansion_state(n, n - 4) and max(source) == 3
        for word in (seed(n), source):
            plan = floor_plan(word)
            assert (plan.kappa, plan.cuts) == (2, (n - 1, n))
        actual = list(source)
        advance_reference(actual, expansion_work)
        prefix_delta = 0
        flux = []
        for i in range(n - 1):
            prefix_delta += source[i] - actual[i]
            flux.append(prefix_delta)
        assert flux == [1] * (n - 3) + [0, 0]
        expansion_controls.append(dict(width=n, expansion_sweeps=n - 3,
                                       source=source, finest_component_widths=(n - 2, 1, 1)))
        if n > 24:
            continue
        current, root = list(seed(n)), seed(n)
        active, maximum, peaks = set(), 0, 0
        for time in range(10000):
            before = tuple(current)
            maximum = max(maximum, max(current))
            assert current[-2:] == [0, 0]
            if current[0] == n - 2:
                assert before == root
                peaks += 1
            advance_reference(current, family_cycle_work)
            delta = 0
            for cut in range(1, n):
                delta += before[cut - 1] - current[cut - 1]
                if delta:
                    active.add(cut)
            if tuple(current) == root:
                break
        else:
            raise AssertionError('family scalar cycle cap reached')
        assert (maximum, peaks) == (n - 2, 1)
        assert component_widths(n, active) == (n - 2, 1, 1)
        cycle_controls.append(dict(width=n, period=time + 1, maximum=maximum,
                                   unique_head_peak=peaks, active_cuts=sorted(active)))

    names = set(previous['source_sha256'])
    names.update(('query_costs.py', 'autonomous_cut_obstruction.py',
                  'test_autonomous_cut_obstruction.py', 'autonomous_cut_audit.py'))
    fixture_names = ('results/deletion-job-scope.json', 'results/periodic-prefix-profiles.json')
    return dict(result='Independent fixed cuts leave linear native cores; interacting returns remain open',
                selection=dict(top_queries_per_job=8, minimum_power_horizon=100,
                               prefix_sweep_cap=4096, family_cycle_sweep_cap=10000),
                caps_per_engine=CAPS, residual_jobs=jobs,
                diagnostic_work=dict(interval=dict(interval_work), prefixes=dict(prefix_work)),
                independent_reference_work=dict(interval=dict(interval_reference),
                                                prefixes=dict(prefix_reference),
                                                family_expansion=dict(expansion_work),
                                                family_cycles=dict(family_cycle_work)),
                family_expansion_controls=expansion_controls,
                family_complete_cycle_controls=cycle_controls,
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest()
                               for name in sorted(names)},
                fixture_sha256={name: sha256((here / name).read_bytes()).hexdigest()
                                for name in fixture_names},
                limitations=[
                    'This diagnostic replays intervals and supplies no free boundary oracle.',
                    'The finest interval partition is only a lower bound on full-cycle component sizes.',
                    'A period-capped prefix probe is inconclusive about eventual silence or leakage.',
                    'The native family is noncanonical; no canonical coverage theorem is claimed.',
                    'No exponential lower bound on this family period or on general counting is proved.',
                    'Independent fixed partitions exclude neither interacting summaries nor return-map reductions.',
                    'Earlier exploratory probes, including the broader capped family scan, are outside these fresh audit totals.'])


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/autonomous-cut-obstruction.json').write_text(
        json.dumps(result, indent=2) + '\n')
    rows = [row for job in result['residual_jobs'] for row in job['diagnostics']]
    print('Verified residual powers:', len(rows), flush=True)
    print('Diagnostics:', result['diagnostic_work'], flush=True)
    print('Independent references:', result['independent_reference_work'], flush=True)
