"""Audit weighted code assembly, including the cost of generating every code."""

from hashlib import sha256
import json
from pathlib import Path

from completion_from_code import assemble_code, completion_from_code, count_from_codes
from erasure_marginal_audit import scalar_cycle
from eroding_prefix import ErasureClassifier
from scalar_counter import _advance
from snaperz import catalan_number, states


def scalar_completion(source, cap):
    ordinary = list(source)
    eroding = list(source)
    elapsed = visits = erasure_gates = 0
    events = []
    while eroding and elapsed < cap:
        _advance(ordinary)
        erasure_gates += len(eroding) - 1
        _advance(eroding)
        elapsed += 1
        visits += ordinary[-1]
        if eroding[-1] == 1:
            eroding.pop()
            events.append(elapsed)
    return {'status': 'complete' if not eroding else 'sweep_cap',
            'clock': elapsed, 'state': tuple(ordinary), 'events': tuple(events),
            'terminal_visits': visits,
            'work': {'ordinary_sweeps': elapsed,
                     'ordinary_gates': elapsed * (len(source) - 1),
                     'erasure_sweeps': elapsed, 'erasure_gates': erasure_gates}}


def small_domain(max_width):
    classifier = ErasureClassifier()
    rows = []
    work = {'code_sweeps': 0, 'code_gates': 0, 'assembly_sweeps': 0,
            'assembly_gates': 0, 'scalar_ordinary_sweeps': 0,
            'scalar_ordinary_gates': 0, 'scalar_erasure_sweeps': 0,
            'scalar_erasure_gates': 0}
    for width in range(1, max_width + 1):
        total = erodible = 0
        for state in states(width):
            total += 1
            if classifier.classify(state)[0]:
                continue
            erodible += 1
            result = completion_from_code(state, 10000, 10000, retain_powers=True)
            reference = scalar_completion(state, 10000)
            assert result['status'] == reference['status'] == 'complete'
            for key in ('clock', 'state', 'terminal_visits'):
                assert result[key] == reference[key]
            assert result['code_construction']['events'] == reference['events']
            for row in result['assembly']['powers']:
                power = row['power']
                k = row['suffix_width']
                assert k < width
                assert power['requested_steps'] < catalan_number(width - k)
                assert power['work']['sweeps'] <= min(
                    power['requested_steps'], 2 * catalan_number(k) - 1)
            for target, source in (('code', result['code_construction']['work']),
                                   ('assembly', result['assembly']['work'])):
                for key in ('sweeps', 'gates'):
                    work[f'{target}_{key}'] += source[key]
            for key, value in reference['work'].items():
                work[f'scalar_{key}'] += value
        rows.append({'width': width, 'catalan_states': total,
                     'verified_erodible_completions': erodible})
    work['classifier'] = classifier.statistics()
    return {'widths': rows, 'work': work}


def audit():
    here = Path(__file__).resolve().parent
    small = small_domain(9)
    fixture = here / 'results/erasure-completion-counter.json'
    old = {row['width']: row for row in json.loads(fixture.read_text())['canonical_controls']}
    controls = []
    hard = []
    for width in [*range(1, 41), 50, 69]:
        result = count_from_codes(width, retain_jumps=True)
        assert result['status'] == 'complete'
        reference = scalar_cycle(width, 2_000_000)
        for key in ('period', 'terminal_visits', 'epsilon', 'pulses'):
            assert result[key] == reference[key] == old[width][key]
        assert result['completed_cycle_jumps'] == old[width]['completed_cycle_jumps']
        assert result['work']['erasure_sweeps'] == result['period'] + result['seed']['clock']
        for key in ('clock', 'terminal_visits'):
            assert result['seed'][key] == old[width]['seed'][key]
        assert list(result['seed']['state']) == old[width]['seed']['state']
        result['reference_work'] = reference['work']
        result['literal_full_width_baseline_work'] = old[width]['work']
        if 'jumps' in old[width]:
            for current, previous in zip(result['jumps'], old[width]['jumps'], strict=True):
                for key in ('source', 'state'):
                    assert list(current[key]) == previous[key]
                for key in ('clock', 'terminal_visits'):
                    assert current[key] == previous[key]

        if width in (50, 69):
            for index, jump in enumerate(result['jumps']):
                # The code was constructed above and paid for. Replaying its
                # assembler to retain a detailed power chart is additional work.
                code = jump['code_construction']['events']
                chart = assemble_code(code, 1_000_000, retain_powers=True)
                assert chart['status'] == 'complete'
                assert chart['state'] == jump['state']
                assert chart['terminal_visits'] == jump['terminal_visits']
                powers = []
                for row in chart['powers']:
                    power = row['power']
                    powers.append({'width': row['suffix_width'],
                                   'gap': power['requested_steps'],
                                   'observed_period': power['observed_period'],
                                   'terminal_visits': power['terminal_visits'],
                                   'work': power['work']})
                hard.append({'width': width, 'completion_index': index,
                             'source': jump['source'], 'state': jump['state'],
                             'clock': jump['clock'], 'terminal_visits': jump['terminal_visits'],
                             'deletion_times': code,
                             'code_construction_work': jump['code_construction']['work'],
                             'assembly_work': jump['assembly']['work'],
                             'extra_chart_replay_work': chart['work'],
                             'power_queries': powers})

        # Save complete event traces only for the six focused completions above.
        del result['jumps']
        result['seed'] = {'clock': result['seed']['clock'],
                          'terminal_visits': result['seed']['terminal_visits'],
                          'code_construction_work': result['seed']['code_construction']['work'],
                          'assembly_work': result['seed']['assembly']['work']}
        controls.append(result)

    totals = {key: sum(row['work'][key] for row in controls)
              for key in controls[0]['work']}
    totals.update(
        scalar_reference_sweeps=sum(r['reference_work']['sweeps'] for r in controls),
        scalar_reference_gates=sum(r['reference_work']['gates'] for r in controls),
        extra_chart_replay_sweeps=sum(r['extra_chart_replay_work']['sweeps'] for r in hard),
        extra_chart_replay_gates=sum(r['extra_chart_replay_work']['gates'] for r in hard))
    files = ['completion_from_code.py', 'completion_from_code_audit.py',
             'test_completion_from_code.py', 'erasure_marginal_clock.py',
             'erasure_marginal_audit.py', 'eroding_prefix.py', 'snaperz.py',
             'scalar_counter.py', 'sixteen_section.py']
    return {
        'result': 'Deletion times assemble weighted completions through smaller suffix powers',
        'small_complete_domain': small, 'canonical_controls': controls,
        'hard_completion_charts': hard, 'work_totals': totals,
        'completion_fixture': str(fixture.relative_to(here)),
        'completion_fixture_sha256': sha256(fixture.read_bytes()).hexdigest(),
        'source_sha256': {name: sha256((here / name).read_bytes()).hexdigest() for name in files},
        'limitations': [
            'every code is constructed by literal erasure and its cost is included',
            'the erasure sweep total remains p_n+H(R_n); assembly is additional work',
            'all reused suffix periods are discovered by paid literal sweeps',
            'the 2^n poly(n) assembly bound assumes a supplied valid erasure code',
            'conditional reconstruction savings are not a subexponential complete counter',
            'no runtime claim is inferred from gate counts alone']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
