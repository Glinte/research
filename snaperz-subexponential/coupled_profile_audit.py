"""End-to-end cold counters and full marker checks with shared reset costs."""

from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from coupled_profile_counter import CoupledProfileEngine, count_with_coupled_profiles
from erasure_profile_audit import CAPS, Reference
from erasure_profiles import Code, ProfileLimit, Shield
from periodic_prefix_profiles import PeriodicPrefixEngine
from snaperz import states


def check_accounting(engine):
    result = engine.accounting()
    work, reset = engine.work, engine.reset.work
    assert sum(value for key, value in work.items() if key.startswith('reset_')) == reset['selected_operations']
    assert result['total_sweeps'] <= engine.sweep_cap
    assert result['retained_records'] <= engine.record_cap
    assert work['peak_record_references'] <= engine.record_cap
    if engine.kernel_cache == 'query':
        assert not engine.reset.kernels and engine.reset.records == 0
    return result


def audit():
    here = Path(__file__).resolve().parent
    baseline_path = 'results/periodic-prefix-profiles.json'
    power_path = 'results/deferred-reset-coupling.json'
    previous = json.loads((here / baseline_path).read_text())
    for name, digest in previous['source_sha256'].items():
        assert sha256((here / name).read_bytes()).hexdigest() == digest, name
    power_fixture = json.loads((here / power_path).read_text())
    reference = Reference()
    small, powers, canonical, codes, large = [], [], [], [], []

    for rule in ('largest', 'balanced'):
        engine = CoupledProfileEngine(cut_rule=rule, coupled_minimum_width=6,
                                      coupled_minimum_horizon=1, prefix_period=0, **CAPS)
        queries = erodible = shields = 0
        for width in range(1, 9):
            for source in states(width):
                code = engine.code(source)
                events, residual = reference.code(source)
                if isinstance(code, Code):
                    assert not residual and code.events[width] == events
                    for k, times in code.events.items():
                        assert times == reference.code(source[:k])[0]
                    erodible += 1
                else:
                    assert isinstance(code, Shield) and residual
                    emitted, survivor = reference.code(source[:code.width])
                    assert not emitted and len(survivor) == code.width
                    shields += 1
                for horizon in (0, 1, 7, 31):
                    result = engine.power(source, horizon)
                    assert (result.state, result.visits, result.events) == reference.profile(source, horizon)
                    queries += 1
        assert engine.work['coupled_profile_answers'] > 0
        small.append(dict(cut_rule=rule, queries=queries, erodible_codes=erodible,
                          shield_certificates=shields, accounting=check_accounting(engine)))
    print('Small full profiles verified', flush=True)

    for old in power_fixture['cold_residual_powers']:
        source, horizon = tuple(old['source']), old['horizon']
        baseline = PeriodicPrefixEngine(**CAPS)
        before = baseline.power(source, horizon)
        engine = CoupledProfileEngine(**CAPS)
        result = engine.power(source, horizon)
        assert result == before
        assert (result.state, result.visits, result.events) == reference.profile(source, horizon)
        powers.append(dict(source=source, horizon=horizon, job_width=old['job_width'],
                           query_index=old['query_index'], state=result.state,
                           visits=result.visits, events=result.events,
                           baseline_work=dict(baseline.work), **check_accounting(engine)))
    print('Nineteen isolated full profiles verified', flush=True)

    old_controls = previous['canonical_controls'] + previous['alternative_cut_controls']
    for old in old_controls:
        width, rule = old['width'], old['cut_rule']
        start = perf_counter()
        result = count_with_coupled_profiles(width, cut_rule=rule, **CAPS)
        result.update(cut_rule=rule, diagnostic_seconds=perf_counter() - start,
                      baseline={key: old[key] for key in ('status', 'work', 'diagnostic_seconds')})
        if result['status'] == 'complete':
            expected = old.get('fixture_reference', old)
            for key in ('period', 'terminal_visits', 'epsilon', 'pulses'):
                assert result[key] == expected[key]
            assert (result['period'], result['terminal_visits']) == reference.cycle(
                (width,) + (0,) * (width - 1))
        else:
            assert 'period' not in result and 'pulses' not in result
            # Independently verify the completed outer prefix of a capped run.
            current = [width] + [0] * (width - 1)
            for _ in range(result['completed_elapsed']):
                reference.advance(current)
            assert tuple(current) == result['last_completed_state']
        assert result['caps_shared'] and result['total_sweeps'] <= CAPS['sweep_cap']
        assert result['work'].get('peak_record_references', 0) <= CAPS['record_cap']
        canonical.append(result)
        if width in (25, 30, 35, 50, 69):
            print('Canonical', width, rule, result['status'], result.get('completed_elapsed'),
                  result['work']['selected_operations'], result['total_gates'], flush=True)

    for old in previous['hard_code_controls']:
        source = tuple(old['source'])
        engine = CoupledProfileEngine(**CAPS)
        start = perf_counter()
        try:
            result = engine.code(source)
        except ProfileLimit as error:
            row = dict(status=str(error))
        else:
            assert isinstance(result, Code)
            assert result.clock == old['clock']
            assert result.events[len(source)] == tuple(old['deletion_times'])
            for k, times in result.events.items():
                assert times == reference.code(source[:k])[0]
            row = dict(status='complete', clock=result.clock, deletion_times=result.events[len(source)])
        row.update(source=source, width=len(source), diagnostic_seconds=perf_counter() - start,
                   baseline={key: old[key] for key in ('status', 'work', 'diagnostic_seconds')},
                   **check_accounting(engine))
        codes.append(row)
        print('Hard code', len(source), row['status'], row['work']['selected_operations'],
              row['total_gates'], flush=True)

    for source, options in (
            ((1,3,1,1,0,0), dict(coupled_minimum_width=6, prefix_period=0, coupled_block_horizon=32)),
            ((1,1,3,5)+(0,4,5,5,5,5)+(0,0,1,1)+(0,)*22, dict(prefix_period=0))):
        engine = CoupledProfileEngine(**options, **CAPS)
        horizon = 10**50 + 13
        result = engine.power(source, horizon)
        assert (result.state, result.visits, result.events) == reference.profile(source, horizon)
        assert engine.work['coupled_endpoint_loop_clock'] > 10**49
        large.append(dict(source=source, horizon=horizon, options=options,
                          state=result.state, visits=result.visits, events=result.events,
                          **check_accounting(engine)))

    # Retaining the prefix compiler globally is a separate, charged control.
    persistent = count_with_coupled_profiles(50, kernel_cache='persistent', **CAPS)
    assert persistent['status'] != 'complete' and 'period' not in persistent
    print('Persistent kernel control', persistent['status'], persistent['completed_elapsed'], flush=True)

    names = set(previous['source_sha256'])
    names.update(('coupled_profile_counter.py', 'test_coupled_profile_counter.py',
                  'coupled_profile_audit.py', 'deferred_reset_coupling.py', 'reset_coupling.py'))
    return dict(result='Deferred reset powers integrated into exact full profiles and canonical counting with shared caps',
                shared_caps=CAPS, policy=dict(minimum_width=12, minimum_horizon=128,
                                             block_horizon=1024, kernel_cache='query',
                                             prefix_split='floor(width/2)'),
                forced_small_domain=small, cold_power_controls=powers,
                canonical_controls=canonical, hard_code_controls=codes,
                large_power_controls=large, persistent_kernel_control=persistent,
                independent_reference_work=dict(reference.work),
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in sorted(names)},
                fixture_sha256={name: sha256((here / name).read_bytes()).hexdigest()
                               for name in (baseline_path, power_path)},
                limitations=[
                    'No subexponential bound on the number of controller returns or recursive queries.',
                    'Whole endpoint loop detection certifies returns, not primitive periods of auxiliary powers.',
                    'Only native positive-color whole shields use the coupled endpoint substitution.',
                    'All budgets and caches are shared; mandatory kernel cleanup is charged even after a cap.',
                    'Query-local kernel tables can reconstruct states seen in earlier queries.',
                    'Small-domain controls force coupling at width six and horizon one; main controls use the stated default policy.',
                    'Selected operations and record references are not full bit complexity or resident-memory measurements.',
                    'The baseline is source-hash-verified historical evidence; isolated paired powers are freshly rerun.',
                    'Earlier exploratory counter runs are outside these fresh audit totals.'])


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/coupled-profile-counter.json').write_text(
        json.dumps(result, indent=2) + '\n')
    print('Reference:', result['independent_reference_work'], flush=True)
