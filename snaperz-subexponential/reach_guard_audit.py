"""Cold complete-cost audit for constructed support-reaching guards."""

from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from coupled_profile_counter import CoupledProfileEngine
from erasure_profile_audit import CAPS, Reference
from erasure_profiles import Code, ProfileLimit, Shield
from reach_guard_profiles import ReachProfileEngine, VacuumGuardEngine, count_with_reach_guards
from snaperz import states
from test_reset_coupling import HARD_SOURCES


class ReachReference(Reference):
    def reaches(self, source, horizon):
        current, result = list(source), [None] * (len(source) + 1)
        time = 0
        while True:
            last = max((i for i, value in enumerate(current, 1) if value), default=0)
            self.work['support_coordinates'] += len(source)
            for cut in range(last + 1):
                if result[cut] is None:
                    result[cut] = time
            if time == horizon:
                break
            self.advance(current)
            time += 1
            if tuple(current) == source:
                # No position can first appear on a later identical lap.
                break
        return tuple(result)


def clean(engine):
    assert engine.active_records == engine.depth == 0
    if isinstance(engine, VacuumGuardEngine):
        assert engine.guard_depth == 0
    assert engine.work['literal_sweeps'] <= engine.sweep_cap
    assert engine.work['peak_record_references'] <= engine.record_cap


def audit():
    here = Path(__file__).resolve().parent
    fixture_names = ('results/coupled-profile-counter.json', 'results/deferred-reset-coupling.json',
                     'results/periodic-prefix-profiles.json')
    coupled, residuals, periodic = [json.loads((here / name).read_text()) for name in fixture_names]
    for name, digest in coupled['source_sha256'].items():
        assert sha256((here / name).read_bytes()).hexdigest() == digest, name
    scalar = ReachReference()
    small, stops, guarded, powers, canonical, codes = [], [], [], [], [], []

    for rule in ('largest', 'balanced'):
        engine = VacuumGuardEngine(cut_rule=rule, guard_minimum_width=4,
                                   guard_minimum_horizon=2, nested_guards=True, **CAPS)
        queries = erodible = shields = 0
        for width in range(1, 9):
            for source in states(width):
                code = engine.code(source)
                events, residual = scalar.code(source)
                if isinstance(code, Code):
                    assert not residual and code.events[width] == events
                    for cut, times in code.events.items():
                        assert times == scalar.code(source[:cut])[0]
                    erodible += 1
                else:
                    assert isinstance(code, Shield) and residual
                    emitted, remainder = scalar.code(source[:code.width])
                    assert not emitted and len(remainder) == code.width
                    shields += 1
                for horizon in (0, 1, 7, 31):
                    part = engine.power(source, horizon)
                    assert (part.state, part.visits, part.events) == scalar.profile(source, horizon)
                    assert part.reaches == scalar.reaches(source, horizon)
                    queries += 1
        clean(engine)
        small.append(dict(cut_rule=rule, queries=queries, erodible_codes=erodible,
                          shield_certificates=shields, work=dict(engine.work)))
    print('Small complete profiles and reach envelopes verified', flush=True)

    stop_engine = ReachProfileEngine(**CAPS)
    guard_engine = VacuumGuardEngine(guard_minimum_width=1000, **CAPS)
    for width in range(1, 9):
        stop_checks = contacts = guard_checks = accepted = 0
        for source in states(width):
            initial, expected = scalar.reaches(source, 0), scalar.reaches(source, 31)
            mass = 0
            for cut, value in enumerate(source, 1):
                mass += value
                if initial[cut] is None:
                    part, contact = stop_engine.before_contact(source, cut, 31)
                    assert contact == expected[cut]
                    duration = 31 if contact is None else contact - 1
                    assert part.clock == duration
                    assert (part.state, part.visits, part.events) == scalar.profile(source, duration)
                    assert part.reaches == scalar.reaches(source, duration)
                    stop_checks += 1
                    contacts += int(contact is not None)
                if value == 0 and cut < mass < width:
                    completion = source[:cut] + (0,) * (mass - cut)
                    contact = scalar.reaches(completion, 31)[cut]
                    duration = 31 if contact is None else contact - 1
                    part = guard_engine.guarded(source, mass, cut, 31)
                    assert (part is None) == (duration < 2)
                    if part is not None:
                        assert part.clock == duration
                        assert (part.state, part.visits, part.events) == scalar.profile(source, duration)
                        assert part.reaches == scalar.reaches(source, duration)
                        accepted += 1
                    guard_checks += 1
        stops.append(dict(width=width, queries=stop_checks, first_contacts=contacts))
        guarded.append(dict(width=width, queries=guard_checks, accepted=accepted))
    clean(stop_engine)
    clean(guard_engine)
    print('Every small stopping cut and surplus-zero guard verified', flush=True)

    for old in residuals['cold_residual_powers']:
        source, horizon = tuple(old['source']), old['horizon']
        base, engine, strongest = ReachProfileEngine(**CAPS), VacuumGuardEngine(**CAPS), CoupledProfileEngine(**CAPS)
        baseline = base.power(source, horizon)
        part = engine.power(source, horizon)
        previous = strongest.power(source, horizon)
        assert part == baseline
        assert (part.state, part.visits, part.events) == (previous.state, previous.visits, previous.events)
        assert (part.state, part.visits, part.events) == scalar.profile(source, horizon)
        assert part.reaches == scalar.reaches(source, horizon)
        clean(base)
        clean(engine)
        powers.append(dict(source=source, horizon=horizon, job_width=old['job_width'],
                           query_index=old['query_index'], state=part.state, visits=part.visits,
                           events=part.events, reaches=part.reaches, work=dict(engine.work),
                           reach_baseline_work=dict(base.work), coupled_baseline=strongest.accounting()))
    print('Nineteen cold paired powers verified', flush=True)

    # Construct the long block from a paid scalar entrance, not a supplied clock.
    current = list(HARD_SOURCES[0])
    for _ in range(53):
        scalar.advance(current)
    source = tuple(current)
    engine = VacuumGuardEngine(**CAPS)
    part = engine.guarded(source, 22, 19, 435)
    completion = source[:19] + (0,) * 3
    first_contact = scalar.reaches(completion, 435)[19]
    assert first_contact == 174 and part.clock == 173
    assert (part.state, part.visits, part.events) == scalar.profile(source, 173)
    assert part.reaches == scalar.reaches(source, 173)
    clean(engine)
    flux = dict(sweeps=0, gates=0, unit_emissions=0, pulls=0, positive_pulls=0, total_payload=0)
    current = list(source)
    for _ in range(part.clock):
        for i in range(len(current) - 1):
            a, b = current[i], current[i + 1]
            if i == 16:
                if a == 1:
                    flux['pulls'] += 1
                    flux['positive_pulls'] += int(b > 0)
                    flux['total_payload'] += b
                elif a >= 2:
                    flux['unit_emissions'] += 1
            if a == 1:
                current[i], current[i + 1] = b + 1, 0
            elif a >= 2:
                current[i] -= 1
                current[i + 1] += 1
            flux['gates'] += 1
        flux['sweeps'] += 1
    assert tuple(current) == part.state
    assert engine.work['literal_gates'] < flux['gates']
    long_guard = dict(source=source, source_entrance_clock=53, cut=19, completed_width=22,
                      completion=completion, first_contact=first_contact, safe_clock=part.clock,
                      endpoint=part.state, reaches=part.reaches, events=part.events,
                      constructor_work=dict(engine.work), independent_flux=flux)

    known = {row['width']: row.get('fixture_reference', row) for row in periodic['canonical_controls']}
    for old in coupled['canonical_controls']:
        width, rule = old['width'], old['cut_rule']
        start = perf_counter()
        result = count_with_reach_guards(width, cut_rule=rule, **CAPS)
        result.update(cut_rule=rule, diagnostic_seconds=perf_counter() - start,
                      coupled_baseline={key: old[key] for key in ('status', 'work', 'total_gates', 'total_sweeps')})
        if result['status'] == 'complete':
            for key in ('period', 'terminal_visits', 'epsilon', 'pulses'):
                assert result[key] == known[width][key]
            assert (result['period'], result['terminal_visits']) == scalar.cycle((width,) + (0,) * (width - 1))
        else:
            assert 'period' not in result
            current = [width] + [0] * (width - 1)
            for _ in range(result['completed_elapsed']):
                scalar.advance(current)
            assert tuple(current) == result['last_completed_state']
        canonical.append(result)
        if width in (25, 30, 35, 50, 69):
            print('Canonical', width, rule, result['status'], result.get('completed_elapsed'),
                  result['work']['selected_operations'], result['work']['literal_gates'], flush=True)

    for old in coupled['hard_code_controls']:
        source = tuple(old['source'])
        engine = VacuumGuardEngine(**CAPS)
        try:
            code = engine.code(source)
        except ProfileLimit as error:
            row = dict(status=str(error))
        else:
            assert isinstance(code, Code) and code.clock == old['clock']
            assert code.events[len(source)] == tuple(old['deletion_times'])
            for cut, times in code.events.items():
                assert times == scalar.code(source[:cut])[0]
            row = dict(status='complete', clock=code.clock, deletion_times=code.events[len(source)])
        clean(engine)
        row.update(source=source, width=len(source), work=dict(engine.work),
                   coupled_baseline={key: old[key] for key in ('status', 'work', 'total_gates', 'total_sweeps')})
        codes.append(row)
        print('Hard code', len(source), row['status'], engine.work['selected_operations'], engine.work['literal_gates'], flush=True)

    nested = []
    for source in HARD_SOURCES:
        engine = VacuumGuardEngine(nested_guards=True, **CAPS)
        part = engine.power(source, 435)
        assert (part.state, part.visits, part.events) == scalar.profile(source, 435)
        assert part.reaches == scalar.reaches(source, 435)
        clean(engine)
        nested.append(dict(source=source, work=dict(engine.work)))
    large = []
    for source, cut in (((1, 3, 1, 1, 0, 0), 5), ((8,) + (0,) * 7, 8)):
        engine = ReachProfileEngine(**CAPS)
        horizon = 10**50 + 13
        part, contact = engine.before_contact(source, cut, horizon)
        assert contact == scalar.reaches(source, horizon)[cut]
        assert (part.state, part.visits, part.events) == scalar.profile(source, part.clock)
        assert part.reaches == scalar.reaches(source, part.clock)
        clean(engine)
        large.append(dict(source=source, cut=cut, horizon=horizon, safe_clock=part.clock,
                          first_contact=contact, state=part.state, reaches=part.reaches,
                          work=dict(engine.work)))

    names = set(coupled['source_sha256'])
    names.update(('reach_guard_profiles.py', 'test_reach_guard_profiles.py', 'reach_guard_audit.py'))
    return dict(result='Exact first-contact guards close on smaller support-reaching profiles',
                caps=CAPS, policy=dict(minimum_width=12, minimum_horizon=128, maximum_horizon=435,
                                      cut_rule='right', nested_guards=False),
                small_profiles=small, small_stopping_queries=stops, small_guard_queries=guarded,
                small_stopping_work=dict(stop_engine.work), small_guard_work=dict(guard_engine.work),
                cold_power_controls=powers, long_guard=long_guard,
                canonical_controls=canonical, hard_code_controls=codes,
                nested_guard_controls=nested, huge_stopping_controls=large,
                independent_reference_work=dict(scalar.work),
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in sorted(names)},
                fixture_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in fixture_names},
                limitations=[
                    'No subexponential bound on the number or construction cost of the mutually recursive queries.',
                    'A contacting macro can extend past its first contact; its construction and any truncation query are paid.',
                    'The default disables nested guard attempts during a guard construction; the recursive rule itself is exact with nesting.',
                    'This variant is compared with the stronger coupled counter; observer closure alone is not evidence of a speedup.',
                    'Selected operations and defined record references are not complete bit complexity or resident bytes.',
                    'Small-domain controls force guards below the default thresholds.',
                    'Exploratory policy and representation trials are outside these cold audit totals.'])


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/reach-guard-profiles.json').write_text(
        json.dumps(result, indent=2) + '\n')
    print('Independent reference:', result['independent_reference_work'], flush=True)
