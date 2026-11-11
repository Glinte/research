"""Use the existing matched profile audit with the analytic-prefix engine."""

from collections import Counter
from hashlib import sha256
import json
from math import lcm
from pathlib import Path

import erasure_profile_audit as harness
from analytic_profiles import AnalyticProfileEngine, count_with_analytic_profiles
from bounded_four_wave import wave_period, wave_state
from silent_prefix_kernels import known_silent_power, silent_prefix, wave_phase
from scalar_counter import _advance
from snaperz import states


def audit():
    here = Path(__file__).resolve().parent
    # Reuse exactly the baseline domain, cold jobs, caps, and independent
    # reference routines. Restore the module's bindings after this one run.
    old_engine, old_counter = harness.ProfileEngine, harness.count_with_profiles
    try:
        harness.ProfileEngine = AnalyticProfileEngine
        harness.count_with_profiles = count_with_analytic_profiles
        result = harness.audit()
    finally:
        harness.ProfileEngine, harness.count_with_profiles = old_engine, old_counter
    result['result'] = 'Recognized silent prefixes and finite tails replace recursive power construction exactly'
    baseline_path = 'results/erasure-profiles.json'
    baseline = json.loads((here / baseline_path).read_text())
    old = {(r['width'], r['cut_rule']): r for r in
           baseline['canonical_controls'] + baseline['alternative_cut_controls']}
    for row in result['canonical_controls'] + result['alternative_cut_controls']:
        reference = old[row['width'], row['cut_rule']]
        row['previous_profile_engine'] = {k: reference[k] for k in ('status', 'work', 'diagnostic_seconds')}
    for row, reference in zip(result['hard_code_controls'], baseline['hard_code_controls']):
        assert row['source'] == tuple(reference['source'])
        row['previous_profile_engine'] = {k: reference[k] for k in ('status', 'work', 'diagnostic_seconds')}

    work, known, wave_controls = Counter(), {}, []

    def charge(key, amount=1):
        work[key] += amount

    for width in range(5, 101):
        state = list(wave_state(width))
        period = wave_period(width)
        for phase in range(period):
            source = tuple(state)
            assert wave_phase(source, charge) == phase
            assert silent_prefix(source, charge) == ((('wave', width, phase),), width)
            work['recognition_reference_sweeps'] += 1
            work['recognition_reference_gates'] += width - 1
            _advance(state)
            if width <= 9:
                known[source] = phase
        assert tuple(state) == wave_state(width)
        wave_controls.append({'width': width, 'phases': period})
    rejection_rows = []
    for width in range(1, 10):
        count = 0
        for source in states(width):
            assert wave_phase(source, charge) == known.get(source)
            count += 1
        rejection_rows.append({'width': width, 'all_catalan_states_checked': count})

    large = []
    for blocks, clock in [(((336, 5), (337, 10)), 10**50 + 13),
                           (((2500, 731), (3500, 901), (4000, 313)), 10**100 + 17)]:
        source = sum((wave_state(width, phase) for width, phase in blocks), ())
        answer = known_silent_power(source, clock)
        assert answer is not None
        assert answer['blocks'] == tuple(('wave', width, phase) for width, phase in blocks)
        assert answer['primitive_period'] == lcm(*(wave_period(width) for width, _ in blocks))
        expected = []
        if len(source) < 1000:
            # Independent literal remainders on the factors, not a product lap.
            for width, phase in blocks:
                current = list(wave_state(width, phase))
                for _ in range(clock % wave_period(width)):
                    _advance(current)
                    work['long_reference_sweeps'] += 1
                    work['long_reference_gates'] += width - 1
                expected.extend(current)
            assert answer['endpoint'] == tuple(expected)
            verification = 'independent literal factor remainders'
        else:
            expected = sum((wave_state(width, phase + clock) for width, phase in blocks), ())
            assert answer['endpoint'] == expected
            verification = 'known closed endpoint formulas; no literal long trajectory'
        large.append({'width': len(source), 'clock': clock,
                      'primitive_period': answer['primitive_period'], 'blocks': blocks,
                      'marker_events': answer['events'], 'literal_sweeps': answer['literal_sweeps'],
                      'work': answer['work'], 'input_construction_coordinates': len(source),
                      'endpoint_sha256': sha256(bytes(answer['endpoint'])).hexdigest(),
                      'verification': verification})
    result['wave_recognition'] = {'complete_phase_controls': wave_controls,
                                  'complete_rejection_domain': rejection_rows,
                                  'known_silent_long_powers': large,
                                  'construction_and_reference_work': dict(work)}
    files = ['analytic_profiles.py', 'silent_prefix_kernels.py', 'test_analytic_profiles.py',
             'analytic_profile_audit.py', 'bounded_three.py', 'bounded_four_wave.py']
    result['source_sha256'].update({name: sha256((here / name).read_bytes()).hexdigest() for name in files})
    result['fixture_sha256'][baseline_path] = sha256((here / baseline_path).read_bytes()).hexdigest()
    result['limitations'] += [
        'The original profile audit is reused with explicit engine/counter substitution; all other cases and caps are unchanged.',
        'The recognizer finds only the stated silent block families, not every silent prefix or erasure core.',
        'All recognition probes, including failed probes, are charged in selected-operation ledgers.',
        'A known silent product is nonerodible; the canonical orbit itself cannot have such a nonempty prefix.',
        'The width-10000 endpoint uses established closed formulas, not an independent literal long-time replay.',
        'Previous timings are diagnostics from a separate run, not a controlled benchmark.']
    return result


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
