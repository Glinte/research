"""Matched complete-cost controls for coupled reach observers and guards."""

from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from coupled_profile_audit import check_accounting
from coupled_profile_counter import CoupledProfileEngine
from coupled_reach_profiles import (CoupledReachEngine, GuardedCoupledReachEngine,
                                    count_with_coupled_reaches)
from erasure_profile_audit import CAPS
from erasure_profiles import Code, ProfileLimit, Shield
from reach_guard_audit import ReachReference
from snaperz import states
from test_reset_coupling import HARD_SOURCES


def clean(engine):
    result = check_accounting(engine)
    if isinstance(engine, GuardedCoupledReachEngine):
        assert engine.guard_depth == engine.native_guard_remainder == 0
    return result


def audit():
    here = Path(__file__).resolve().parent
    fixture_names = ('results/coupled-profile-counter.json', 'results/reach-guard-profiles.json',
                     'results/periodic-prefix-profiles.json')
    coupled, previous_reach, periodic = [json.loads((here / name).read_text()) for name in fixture_names]
    for fixture in (coupled, previous_reach):
        for name, digest in fixture['source_sha256'].items():
            assert sha256((here / name).read_bytes()).hexdigest() == digest, name
    scalar = ReachReference()
    small, direct, powers, canonical, codes, stopping, large = [], [], [], [], [], [], []

    for rule in ('largest', 'balanced'):
        engine = GuardedCoupledReachEngine(cut_rule=rule, coupled_minimum_width=6,
            coupled_minimum_horizon=1, prefix_period=0, guard_minimum_width=4,
            guard_minimum_horizon=2, nested_guards=True, **CAPS)
        queries = erodible = shields = 0
        for width in range(1, 9):
            for source in states(width):
                code = engine.code(source)
                events, residual = scalar.code(source)
                if isinstance(code, Code):
                    assert not residual and code.events[width] == events
                    for k, times in code.events.items():
                        assert times == scalar.code(source[:k])[0]
                    erodible += 1
                else:
                    assert isinstance(code, Shield) and residual
                    emitted, survivor = scalar.code(source[:code.width])
                    assert not emitted and len(survivor) == code.width
                    shields += 1
                for horizon in (0, 1, 7, 31):
                    part = engine.power(source, horizon)
                    assert (part.state, part.visits, part.events) == scalar.profile(source, horizon)
                    assert part.reaches == scalar.reaches(source, horizon)
                    queries += 1
        assert engine.work['coupled_profile_answers'] and engine.work['coupled_guard_answers']
        small.append(dict(cut_rule=rule, queries=queries, erodible_codes=erodible,
                          shield_certificates=shields, accounting=clean(engine)))
    print('Small complete codes, profiles and reach envelopes verified', flush=True)

    engine = CoupledReachEngine(**CAPS)
    for width in range(2, 9):
        queries = 0
        for source in states(width):
            for cut in sorted({1, width // 2, width - 1}):
                engine.reset.prefix_width = cut
                for horizon in (1, 7, 31):
                    part = engine.reset.power(source, horizon)
                    assert (part['state'], part['visits']) == scalar.profile(source, horizon)[:2]
                    assert tuple(part['reach'].first(k) for k in range(width + 1)) == scalar.reaches(source, horizon)
                    engine.release_kernels()
                    queries += 1
        direct.append(dict(width=width, queries=queries))
    direct_work = clean(engine)
    print('Direct kernel/forest observations verified', flush=True)

    for old in coupled['cold_power_controls']:
        source, horizon = tuple(old['source']), old['horizon']
        baseline = CoupledProfileEngine(**CAPS)
        before = baseline.power(source, horizon)
        base_work = clean(baseline)
        assert (before.state, before.visits, before.events) == scalar.profile(source, horizon)
        reach = scalar.reaches(source, horizon)
        row = dict(source=source, horizon=horizon, job_width=old['job_width'], query_index=old['query_index'],
                   state=before.state, visits=before.visits, events=before.events,
                   reaches=reach, coupled_baseline=base_work)
        for label, constructor in (('observer', CoupledReachEngine), ('guarded', GuardedCoupledReachEngine)):
            engine = constructor(**CAPS)
            part = engine.power(source, horizon)
            assert (part.state, part.visits, part.events) == (before.state, before.visits, before.events)
            assert part.reaches == reach
            row[label] = clean(engine)
            if label == 'observer':
                for key in ('total_gates', 'total_sweeps'):
                    assert row[label][key] == base_work[key]
                for key in ('coupled_blocks', 'pulls', 'unit_arrivals', 'deferred_power_queries'):
                    assert engine.reset.work[key] == baseline.reset.work[key]
        powers.append(row)
    print('Nineteen cold three-way full-profile comparisons verified', flush=True)

    # Full-power stopping is exact but may construct unnecessary later work.
    for index, source in enumerate(HARD_SOURCES):
        current = list(source)
        entrance = 53 if index == 0 else 0
        for _ in range(entrance):
            scalar.advance(current)
        completion = tuple(current[:19]) + (0,) * 3
        expected = scalar.reaches(completion, 435)[19]
        row = dict(source=tuple(current), entrance=entrance, completion=completion, cut=19,
                   horizon=435, first_contact=expected)
        for policy in ('macro', 'whole_power'):
            engine = CoupledReachEngine(**CAPS)
            if policy == 'macro':
                part, contact = engine.before_contact(completion, 19, 435)
            else:
                part = engine.power(completion, 435)
                contact = part.reach.first(19)
                if contact is not None:
                    part = engine.power(completion, contact - 1)
            assert contact == expected and part.clock == contact - 1
            assert (part.state, part.visits, part.events) == scalar.profile(completion, part.clock)
            assert part.reaches == scalar.reaches(completion, part.clock)
            row[policy] = clean(engine)
        stopping.append(row)

    known = {row['width']: row.get('fixture_reference', row) for row in periodic['canonical_controls']}
    for old in coupled['canonical_controls']:
        width, rule = old['width'], old['cut_rule']
        for guards in (False, True):
            start = perf_counter()
            result = count_with_coupled_reaches(width, guards=guards, cut_rule=rule, **CAPS)
            result.update(guards=guards, cut_rule=rule, diagnostic_seconds=perf_counter() - start,
                coupled_baseline={key: old[key] for key in ('status', 'work', 'total_gates', 'total_sweeps')})
            if result['status'] == 'complete':
                for key in ('period', 'terminal_visits', 'epsilon', 'pulses'):
                    assert result[key] == known[width][key]
                assert (result['period'], result['terminal_visits']) == scalar.cycle((width,) + (0,) * (width - 1))
                if not guards:
                    assert result['total_gates'] == old['total_gates']
                    assert result['total_sweeps'] == old['total_sweeps']
            else:
                assert 'period' not in result and 'pulses' not in result
                current = [width] + [0] * (width - 1)
                for _ in range(result['completed_elapsed']):
                    scalar.advance(current)
                assert tuple(current) == result['last_completed_state']
            assert result['caps_shared'] and result['total_sweeps'] <= CAPS['sweep_cap']
            assert result['work'].get('peak_record_references', 0) <= CAPS['record_cap']
            canonical.append(result)
            if width in (25, 30, 35, 50, 69):
                print('Canonical', width, rule, guards, result['status'], result.get('completed_elapsed'),
                      result['work']['selected_operations'], result['total_gates'], flush=True)

    for old in coupled['hard_code_controls']:
        source = tuple(old['source'])
        for label, constructor in (('observer', CoupledReachEngine), ('guarded', GuardedCoupledReachEngine)):
            engine = constructor(**CAPS)
            start = perf_counter()
            try:
                code = engine.code(source)
            except ProfileLimit as error:
                row = dict(status=str(error))
            else:
                assert isinstance(code, Code) and code.clock == old['clock']
                assert code.events[len(source)] == tuple(old['deletion_times'])
                for k, times in code.events.items():
                    assert times == scalar.code(source[:k])[0]
                row = dict(status='complete', clock=code.clock, deletion_times=code.events[len(source)])
            row.update(source=source, width=len(source), variant=label,
                       diagnostic_seconds=perf_counter() - start, accounting=clean(engine),
                       coupled_baseline={key: old[key] for key in ('status', 'work', 'total_gates', 'total_sweeps')})
            if label == 'observer' and row['status'] == 'complete':
                assert row['accounting']['total_gates'] == old['total_gates']
                assert row['accounting']['total_sweeps'] == old['total_sweeps']
            codes.append(row)
            print('Hard code', len(source), label, row['status'],
                  engine.work['selected_operations'], row['accounting']['total_gates'], flush=True)

    for nested in (False, True):
        engine = GuardedCoupledReachEngine(coupled_minimum_width=6, coupled_minimum_horizon=1,
            prefix_period=0, guard_minimum_width=4, guard_minimum_horizon=2,
            nested_guards=nested, coupled_block_horizon=32, **CAPS)
        source, horizon = (1, 3, 0, 2, 0, 0), 10**50 + 13
        part = engine.power(source, horizon)
        assert (part.state, part.visits, part.events) == scalar.profile(source, horizon)
        assert part.reaches == scalar.reaches(source, horizon)
        assert engine.work['coupled_guard_answers'] and engine.work['coupled_endpoint_loop_clock'] > 10**49
        large.append(dict(source=source, horizon=horizon, nested_guards=nested,
                          state=part.state, visits=part.visits, events=part.events,
                          reaches=part.reaches, accounting=clean(engine)))

    names = set(previous_reach['source_sha256'])
    names.update(('coupled_reach_profiles.py', 'test_coupled_reach_profiles.py', 'coupled_reach_audit.py'))
    return dict(result='First-reaching observations and finite guards integrated with the coupled profile engine',
                shared_caps=CAPS, policy=dict(coupled_minimum_width=12, coupled_minimum_horizon=128,
                    coupled_block_horizon=1024, kernel_cache='query', guard_minimum_width=12,
                    guard_minimum_horizon=128, guard_horizon=435, guard_cut_rule='right',
                    nested_guards=False, native_guard_policy='one guard per power, then ordinary coupled remainder'),
                forced_small_profiles=small, direct_reset_controls=direct, direct_reset_accounting=direct_work,
                cold_power_controls=powers, stopping_controls=stopping, canonical_controls=canonical,
                hard_code_controls=codes, huge_power_controls=large,
                independent_reference_work=dict(scalar.work),
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in sorted(names)},
                fixture_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in fixture_names},
                limitations=[
                    'No subexponential bound on controller returns, stopping macros or recursive profile construction.',
                    'The observer alone preserves the construction schedule before any cap, but adds paid metadata and memory.',
                    'Native coupled powers try at most one finite guard before the unguarded coupled remainder.',
                    'Whole-power stopping is a charged diagnostic, not the default stopping policy.',
                    'All canonical and code baselines are source-hash-verified historical results; paired powers are freshly rerun.',
                    'Selected operations and defined record references are not full bit complexity or resident-memory measurements.',
                    'Exploratory runs and tests outside this audit are not included in its work totals.'])


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/coupled-reach-profiles.json').write_text(json.dumps(result, indent=2) + '\n')
    print('Independent reference:', result['independent_reference_work'], flush=True)
