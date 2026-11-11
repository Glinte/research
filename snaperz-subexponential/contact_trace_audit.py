"""Charged correctness and cold construction controls for contact traces."""

from collections import Counter
import gc
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from contact_trace import TraceLimit
from contact_trace_counter import ContactTraceEngine, TraceCode, count_with_contact_traces
from erasure_profile_audit import CAPS as PROFILE_CAPS, Reference, aggregate
from erasure_profiles import ProfileLimit, Shield
from snaperz import states


CAPS = dict(PROFILE_CAPS, node_cap=500_000)


class ContactReference(Reference):
    def row(self, current):
        # Independent coordinate-prefix implementation, not the trace builder.
        self.work['contact_coordinates'] += len(current)
        mass = mask = 0
        for k, value in enumerate(current, 1):
            mass += value
            if mass == k:
                mask |= 1 << (k - 1)
        return mask

    def rows(self, source, clock, erasing=False):
        current, rows = list(source), []
        for _ in range(clock):
            self.advance(current)
            if erasing and current and current[-1] == 1:
                current.pop()
            rows.append(self.row(current))
        return rows


def trace_rows(factory, trace):
    return [factory.range_or(trace, t, t + 1) for t in range(trace.length)]


def small_domain(scalar):
    results = []
    for rule in ('largest', 'balanced'):
        engine = ContactTraceEngine(**CAPS, cut_rule=rule)
        rows = []
        for width in range(1, 9):
            count = erodible = shields = profiles = 0
            for state in states(width):
                code = engine.code(state)
                events, residual = scalar.code(state)
                if isinstance(code, TraceCode):
                    assert not residual and code.events == events
                    erodible += 1
                    assert trace_rows(engine.traces, code.trace) == scalar.rows(
                        state, code.clock, erasing=True)
                    for k in engine.labels(state):
                        assert engine.traces.events(code.trace, k) == scalar.code(state[:k])[0]
                else:
                    assert isinstance(code, Shield) and residual
                    witness_events, witness_residual = scalar.code(state[:code.width])
                    assert not witness_events and len(witness_residual) == code.width
                    shields += 1
                for horizon in (0, 1, 7, 31):
                    profile = engine.power(state, horizon)
                    end, visits, events = scalar.profile(state, horizon)
                    assert (profile.state, profile.visits) == (end, visits)
                    for k, times in events.items():
                        assert engine.traces.events(profile.trace, k) == times
                    assert trace_rows(engine.traces, profile.trace) == scalar.rows(state, horizon)
                    profiles += 1
                count += 1
            rows.append({'width': width, 'states': count, 'erodible': erodible,
                         'shield_certificates': shields, 'power_profiles': profiles})
        assert engine.active_records == engine.depth == 0
        results.append({'cut_rule': rule, 'rows': rows,
                        'construction_and_validation_work': dict(engine.work)})
    return results


def hard_code(job, scalar):
    source = tuple(job['state'])
    engine = ContactTraceEngine(**CAPS)
    start = perf_counter()
    try:
        code = engine.code(source)
    except (ProfileLimit, TraceLimit) as error:
        result = {'status': str(error)}
    else:
        assert isinstance(code, TraceCode)
        assert list(code.events) == job['erasure']['deletion_times']
        result = {'status': 'complete', 'clock': code.clock, 'deletion_times': code.events}
    result['diagnostic_construction_seconds'] = perf_counter() - start
    result['work'] = dict(engine.work)
    if result['status'] == 'complete':
        before = dict(scalar.work)
        events, residual = scalar.code(source)
        assert not residual and code.events == events
        # Independently replay G once more, checking contact rows near every
        # deletion and at twenty evenly spaced times. Charge this separately.
        checks = {1, code.clock}
        for t in code.events:
            checks.update((max(1, t - 1), t, min(code.clock, t + 1)))
        checks.update(max(1, code.clock * j // 20) for j in range(1, 21))
        current = list(source)
        query_before = dict(engine.work)
        for t in range(1, code.clock + 1):
            scalar.advance(current)
            if current and current[-1] == 1:
                current.pop()
            if t in checks:
                assert engine.traces.range_or(code.trace, t - 1, t) == scalar.row(current)
        result['contact_samples'] = len(checks)
        result['validation_query_work'] = {
            k: engine.work[k] - query_before.get(k, 0) for k in engine.work
            if engine.work[k] != query_before.get(k, 0)}
        result['fresh_reference_work'] = {
            k: scalar.work[k] - before.get(k, 0) for k in scalar.work}
    assert engine.active_records == engine.depth == 0
    result.update(source=source, width=len(source))
    return result


def audit():
    here = Path(__file__).resolve().parent
    scalar = ContactReference()
    small = small_domain(scalar)
    print('Small-domain contacts, codes, powers and shields verified', flush=True)
    fixture_paths = ['results/prefix-completion-jumps.json',
                     'results/deletion-job-scope.json', 'results/erasure-profiles.json']
    fixtures = [json.loads((here / name).read_text()) for name in fixture_paths]
    expected = {r['width']: r for r in fixtures[0]['canonical_controls']}
    old_controls = {(r['width'], r['cut_rule']): r for r in
                    fixtures[2]['canonical_controls'] + fixtures[2]['alternative_cut_controls']}
    controls = []
    for width, rule in [(n, 'largest') for n in [*range(1, 31), 35, 50, 69]] + [
            (50, 'balanced'), (69, 'balanced')]:
        gc.collect()
        start = perf_counter()
        result = count_with_contact_traces(width, **CAPS, cut_rule=rule)
        result['diagnostic_seconds'] = perf_counter() - start
        result['cut_rule'] = rule
        baseline = old_controls[width, rule]
        result['previous_profile_engine'] = {
            key: baseline[key] for key in ('status', 'work', 'diagnostic_seconds')}
        result['fixture_reference'] = {k: expected[width][k] for k in
                                       ('period', 'terminal_visits', 'epsilon', 'pulses')}
        if result['status'] == 'complete':
            for key, value in result['fixture_reference'].items():
                assert result[key] == value
            before = dict(scalar.work)
            start = perf_counter()
            period, visits = scalar.cycle((width,) + (0,) * (width - 1))
            assert (result['period'], result['terminal_visits']) == (period, visits)
            result['fresh_scalar_reference'] = {
                'work': {k: scalar.work[k] - before.get(k, 0) for k in scalar.work},
                'diagnostic_seconds': perf_counter() - start}
        else:
            assert 'period' not in result
        controls.append(result)
        if width in (25, 30, 35, 50, 69):
            print('Canonical', width, rule, result['status'],
                  round(result['diagnostic_seconds'], 3), flush=True)

    hard = []
    for job, baseline in zip(fixtures[1]['jobs'], fixtures[2]['hard_code_controls']):
        gc.collect()
        result = hard_code(job, scalar)
        assert result['source'] == tuple(baseline['source'])
        result['previous_profile_engine'] = {
            key: baseline[key] for key in ('status', 'work', 'diagnostic_seconds')}
        hard.append(result)
        print('Hard code', result['width'], result['status'],
              round(result['diagnostic_construction_seconds'], 3), flush=True)

    large = []
    for source in ((2, 0, 1), (3, 0, 0, 2, 0), (2, 2, 0, 0, 1)):
        engine = ContactTraceEngine(**CAPS)
        horizon = 10**50 + 13
        result = engine.power(source, horizon)
        construction = dict(engine.work)
        end, visits, events = scalar.profile(source, horizon)
        assert (result.state, result.visits) == (end, visits)
        for k, times in events.items():
            assert engine.traces.events(result.trace, k) == times
        large.append({'source': source, 'clock': horizon, 'state': result.state,
                      'terminal_visits': result.visits, 'events': events,
                      'work': construction,
                      'validation_query_work': {k: engine.work[k] - construction.get(k, 0)
                          for k in engine.work if engine.work[k] != construction.get(k, 0)}})
    files = ['contact_trace.py', 'test_contact_trace.py', 'contact_trace_counter.py',
             'test_contact_trace_counter.py', 'contact_trace_audit.py', 'contact_lattice.py',
             'erasure_profiles.py', 'erasure_profile_audit.py', 'completion_from_code.py',
             'erasure_marginal_clock.py', 'snaperz.py', 'scalar_counter.py']
    return {'result': 'Exact recursive contact traces construct codes and powers, with charged costs',
            'caps_per_engine': CAPS, 'small_complete_domain': small,
            'canonical_controls': controls, 'hard_code_controls': hard,
            'large_power_controls': large,
            'counter_work': aggregate([r['work'] for r in controls]),
            'code_control_work': aggregate([r['work'] for r in hard]),
            'all_independent_reference_work': dict(scalar.work),
            'fixture_sha256': {name: sha256((here / name).read_bytes()).hexdigest()
                               for name in fixture_paths},
            'source_sha256': {name: sha256((here / name).read_bytes()).hexdigest() for name in files},
            'limitations': [
                'No bound on total distinct recursive queries or contact-trace construction is proved.',
                'Node and record caps count objects/references, not resident bytes.',
                'Selected operations are not complete bit operations; integer bit sizes are reported.',
                'An exhausted run supplies no period or completed code.',
                'Small-domain work includes validation queries and shares caches within each cut rule.',
                'Cold canonical and hard-code construction work excludes separately charged validation.',
                'Previous profile-engine timings came from a different run; hard-code times also include validation.',
                'Single-run timings are diagnostics, not stable benchmarks.',
                'No subexponential counter or general impossibility theorem is established.']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
