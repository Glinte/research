"""Independent checks and complete-cost controls for recursive profiles."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from erasure_profiles import Code, ProfileEngine, ProfileLimit, Shield, count_with_profiles
from scalar_counter import _advance
from snaperz import states


class Reference:
    def __init__(self):
        self.work = Counter()

    def advance(self, current):
        self.work['sweeps'] += 1
        self.work['gates'] += max(0, len(current) - 1)
        _advance(current)

    def code(self, source, horizon=None):
        current, events, seen = list(source), [], set()
        elapsed = 0
        while current and (horizon is None or elapsed < horizon):
            key = tuple(current)
            if key in seen:
                break
            seen.add(key)
            self.advance(current)
            elapsed += 1
            if current[-1] == 1:
                current.pop()
                events.append(elapsed)
        return tuple(events), tuple(current)

    def profile(self, source, horizon):
        current, elapsed, visits = list(source), 0, 0
        while elapsed < horizon:
            self.advance(current)
            elapsed += 1
            visits += current[-1] if current else 0
            if tuple(current) == source:
                copies = (horizon - elapsed) // elapsed
                visits *= copies + 1
                elapsed *= copies + 1
                break
        while elapsed < horizon:
            self.advance(current)
            elapsed += 1
            visits += current[-1] if current else 0
        events, mass = {0: ()}, 0
        for k, value in enumerate(source, 1):
            mass += value
            if mass == k:
                events[k] = self.code(source[:k], horizon)[0]
        return tuple(current), visits, events

    def cycle(self, source):
        current = list(source)
        clock = visits = 0
        while True:
            self.advance(current)
            clock += 1
            visits += current[-1]
            if tuple(current) == source:
                return clock, visits


CAPS = {'sweep_cap': 2_000_000, 'operation_cap': 300_000_000, 'record_cap': 200_000}


def aggregate(rows):
    keys = set().union(*rows)
    return {key: (max if key.startswith(('peak_', 'maximum_')) else sum)(
        row.get(key, 0) for row in rows) for key in sorted(keys)}


def audit():
    here = Path(__file__).resolve().parent
    scalar = Reference()
    small, small_work = [], []
    for rule in ('largest', 'balanced'):
        engine = ProfileEngine(**CAPS, cut_rule=rule)
        rows = []
        for width in range(1, 9):
            count = erodible = shields = profiles = 0
            for state in states(width):
                code = engine.code(state)
                events, residual = scalar.code(state)
                if isinstance(code, Code):
                    assert not residual and code.events[width] == events
                    erodible += 1
                    for k, times in code.events.items():
                        assert times == scalar.code(state[:k])[0]
                else:
                    assert isinstance(code, Shield) and residual
                    witness_events, witness_residual = scalar.code(state[:code.width])
                    assert not witness_events and len(witness_residual) == code.width
                    shields += 1
                for horizon in (0, 1, 7, 31):
                    profile = engine.power(state, horizon)
                    assert (profile.state, profile.visits, profile.events) == scalar.profile(state, horizon)
                    profiles += 1
                count += 1
            rows.append({'width': width, 'states': count, 'erodible': erodible,
                         'shield_certificates': shields, 'power_profiles': profiles})
        assert engine.active_records == engine.depth == 0
        small.append({'cut_rule': rule, 'rows': rows, 'shared_cache_work': dict(engine.work)})
        small_work.append(dict(engine.work))
    print('Small-domain profiles and shield witnesses verified', flush=True)

    fixture_paths = ['results/prefix-completion-jumps.json', 'results/deletion-job-scope.json']
    fixtures = [json.loads((here / name).read_text()) for name in fixture_paths]
    old = {row['width']: row for row in fixtures[0]['canonical_controls']}
    controls = []
    for width in [*range(1, 31), 35, 50, 69]:
        start = perf_counter()
        result = count_with_profiles(width, **CAPS)
        result['diagnostic_seconds'] = perf_counter() - start
        result['cut_rule'] = 'largest'
        result['fixture_reference'] = {k: old[width][k] for k in
                                       ('period', 'terminal_visits', 'epsilon', 'pulses')}
        if result['status'] == 'complete':
            for key, value in result['fixture_reference'].items():
                assert result[key] == value
            before = dict(scalar.work)
            start = perf_counter()
            period, visits = scalar.cycle((width,) + (0,) * (width - 1))
            reference_seconds = perf_counter() - start
            assert (result['period'], result['terminal_visits']) == (period, visits)
            result['fresh_scalar_reference'] = {
                'work': {k: scalar.work[k] - before.get(k, 0) for k in scalar.work},
                'diagnostic_seconds': reference_seconds}
        else:
            assert 'period' not in result
        controls.append(result)
        if width in (25, 30, 35, 50, 69):
            print('Canonical control', width, result['status'], flush=True)

    alternative_cuts = []
    for width in (50, 69):
        start = perf_counter()
        result = count_with_profiles(width, cut_rule='balanced', **CAPS)
        result['diagnostic_seconds'] = perf_counter() - start
        result['cut_rule'] = 'balanced'
        if result['status'] == 'complete':
            for key in ('period', 'terminal_visits', 'epsilon', 'pulses'):
                assert result[key] == old[width][key]
        else:
            assert 'period' not in result
        alternative_cuts.append(result)
        print('Near-half control', width, result['status'], flush=True)

    hard = []
    for job in fixtures[1]['jobs']:
        state = tuple(job['state'])
        engine = ProfileEngine(**CAPS)
        start = perf_counter()
        try:
            code = engine.code(state)
        except ProfileLimit as error:
            result = {'status': str(error)}
        else:
            assert isinstance(code, Code)
            assert list(code.events[len(state)]) == job['erasure']['deletion_times']
            before = dict(scalar.work)
            events, residual = scalar.code(state)
            assert not residual and code.events[len(state)] == events
            result = {'status': 'complete', 'clock': code.clock,
                      'deletion_times': events,
                      'fresh_reference_work': {
                          k: scalar.work[k] - before.get(k, 0) for k in scalar.work}}
        assert engine.active_records == engine.depth == 0
        result.update(source=state, width=len(state), work=dict(engine.work),
                      diagnostic_seconds=perf_counter() - start)
        hard.append(result)
        print('Foreign-code control', len(state), result['status'], flush=True)

    large = []
    for source in ((2, 0, 1), (3, 0, 0, 2, 0), (2, 2, 0, 0, 1)):
        engine = ProfileEngine(**CAPS)
        horizon = 10**50 + 13
        result = engine.power(source, horizon)
        assert (result.state, result.visits, result.events) == scalar.profile(source, horizon)
        large.append({'source': source, 'clock': horizon, 'state': result.state,
                      'terminal_visits': result.visits, 'events': result.events,
                      'work': dict(engine.work)})

    files = ['erasure_profiles.py', 'test_erasure_profiles.py', 'erasure_profile_audit.py',
             'completion_from_code.py', 'erasure_marginal_clock.py',
             'sixteen_section.py', 'snaperz.py', 'scalar_counter.py']
    return {'result': 'Proper-prefix completion jumps close on exact erasure profiles',
            'caps_per_engine': CAPS, 'small_complete_domain': small,
            'canonical_controls': controls, 'alternative_cut_controls': alternative_cuts,
            'hard_code_controls': hard, 'large_power_controls': large,
            'counter_work': aggregate([r['work'] for r in controls + alternative_cuts]),
            'code_control_work': aggregate([r['work'] for r in hard]),
            'all_algorithm_work': aggregate(small_work + [r['work'] for r in
                 controls + alternative_cuts + hard + large]),
            'all_independent_reference_work': dict(scalar.work),
            'fixture_sha256': {name: sha256((here / name).read_bytes()).hexdigest()
                               for name in fixture_paths},
            'source_sha256': {name: sha256((here / name).read_bytes()).hexdigest() for name in files},
            'limitations': [
                'All recursive queries have smaller width, but their number has no subexponential bound.',
                'Caps are charged guard limits; an exhausted run reports no completed period or code.',
                'Selected operations and record references are not complete bit-work or resident-memory bounds.',
                'Small-domain checks share caches within each cut rule; larger controls start cold.',
                'Single-run wall times are diagnostics, not stable benchmarks.',
                'Hard-code diagnostic times include their scalar reference when completed.',
                'No subexponential counter or general impossibility theorem is established.']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
