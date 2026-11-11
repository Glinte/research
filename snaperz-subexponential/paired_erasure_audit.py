"""Check paired erasure, exact residues, and the weighted paired assembler."""

from hashlib import sha256
import json
from math import comb
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from completion_from_code_audit import scalar_completion
from eroding_prefix import ErasureClassifier
from local_score_obstruction import sector
from paired_erasure_clocks import (
    assemble_pairs, decode_pairs, encode_pairs, erasure_parity, paired_code,
    paired_step,
)
from scalar_counter import _advance
from snaperz import states


def scalar_double_erasure(state):
    state = list(state)
    gates = 0
    for _ in range(2):
        gates += len(state) - 1
        _advance(state)
        if state[-1] == 1:
            state.pop()
    return tuple(state), gates


def audit():
    here = Path(__file__).resolve().parent
    classifier = ErasureClassifier()
    work = {'paired_transition_sweeps': 0, 'paired_transition_gates': 0,
            'reference_transition_sweeps': 0, 'reference_transition_gates': 0,
            'paired_code_sweeps': 0, 'paired_code_gates': 0,
            'paired_assembly_sweeps': 0, 'paired_assembly_gates': 0,
            'scalar_ordinary_sweeps': 0, 'scalar_ordinary_gates': 0,
            'scalar_erasure_sweeps': 0, 'scalar_erasure_gates': 0}
    rows = []
    for width in range(2, 13, 2):
        sectors = [0, 0]
        erodible = enumerated = 0
        for state in states(width):
            enumerated += 1
            phase = sector(state)
            if phase is None:
                continue
            sectors[phase] += 1
            if phase == 1:
                after, deleted = paired_step(state)
                reference, gates = scalar_double_erasure(state)
                assert after == reference
                assert len(state) - len(after) == 2 * deleted
                assert not after or sector(after) == 1
                work['paired_transition_sweeps'] += 2
                work['paired_transition_gates'] += 2 * (width - 1)
                work['reference_transition_sweeps'] += 2
                work['reference_transition_gates'] += gates
            core, time = classifier.classify(state)
            assert core % 2 == 0
            if core:
                continue
            erodible += 1
            result = paired_code(state, 10000)
            expected = scalar_completion(state, 20000)
            assert result['status'] == expected['status'] == 'complete'
            assert result['clock'] == time == expected['clock']
            assert result['code'] == expected['events']
            sigma = erasure_parity(state)
            assert sigma == time % 2
            assert result['pair_times'] == encode_pairs(expected['events'], sigma)
            assert decode_pairs(result['pair_times'], sigma) == expected['events']
            for j, event in enumerate(expected['events'], 1):
                assert event % 2 == (j + sigma) % 2
            assembled = assemble_pairs(result['pair_times'], sigma)
            assert assembled['status'] == 'complete'
            for key in ('state', 'clock', 'terminal_visits'):
                assert assembled[key] == expected[key]
            assert sector(assembled['state']) == 1
            for prefix, ledger in (('paired_code', result['work']),
                                    ('paired_assembly', assembled['work'])):
                work[f'{prefix}_sweeps'] += ledger['ordinary_sweeps']
                work[f'{prefix}_gates'] += ledger['gates']
            for key, value in expected['work'].items():
                work[f'scalar_{key}'] += value
        m = width // 2
        fuss = comb(3 * m, m) // (2 * m + 1)
        assert sectors == [fuss, fuss]
        rows.append({'width': width, 'enumerated_catalan_states': enumerated,
                     'sector_sizes': sectors,
                     'verified_finite_codes_and_completions': erodible})

    fixture = here / 'results/completion-from-deletion-code.json'
    saved = json.loads(fixture.read_text())
    focused = []
    for job in saved['hard_completion_charts']:
        if job['width'] != 50:
            continue
        source = tuple(job['source'])
        for sigma, state in ((0, source), (1, inverse_sweep(source))):
            result = paired_code(state, 500_000)
            assert result['status'] == 'complete'
            assert result['sigma'] == sigma
            assert result['clock'] == job['clock'] + sigma
            expected_code = tuple(t + sigma for t in job['deletion_times'])
            assert result['code'] == expected_code
            assembled = assemble_pairs(result['pair_times'], sigma)
            assert assembled['status'] == 'complete'
            assert list(assembled['state']) == job['state']
            assert assembled['terminal_visits'] == job['terminal_visits']
            focused.append({'source_job_index': job['completion_index'],
                            'sigma': sigma, 'source': state, 'paired_code': result,
                            'paired_assembly': assembled,
                            'phase_constructor_inverse_gates': sigma * 49})

    focus_work = {
        'paired_code_sweeps': sum(row['paired_code']['work']['ordinary_sweeps'] for row in focused),
        'paired_code_gates': sum(row['paired_code']['work']['gates'] for row in focused),
        'paired_assembly_sweeps': sum(row['paired_assembly']['work']['ordinary_sweeps'] for row in focused),
        'paired_assembly_gates': sum(row['paired_assembly']['work']['gates'] for row in focused),
        'phase_constructor_inverse_gates': sum(row['phase_constructor_inverse_gates'] for row in focused)}
    # Classify the scope witnesses before taking the classifier work snapshot.
    scope = {
        'odd_canonical': {'state': [2, 0, 1], 'erasure_time': classifier.classify((2, 0, 1))[1]},
        'same_head_different_mod_four': [
            {'state': list(s), 'erasure_time': classifier.classify(s)[1]}
            for s in ((2, 1, 1, 1, 1, 0), (2, 0, 2, 0, 2, 0))]}
    assert scope['odd_canonical']['erasure_time'] == 7
    assert [row['erasure_time'] for row in scope['same_head_different_mod_four']] == [10, 8]
    root_classifier = ErasureClassifier()
    root_controls = []
    for width in range(1, 41):
        root_time = root_classifier.classify((width,) + (0,) * (width - 1))[1]
        ones_time = root_classifier.classify((1,) * width)[1]
        assert root_time % 2 == width % 2 and ones_time % 2 == 1
        if width >= 3 and width % 2:
            assert ones_time == root_controls[-1]['all_one_erasure_time']
        root_controls.append({'width': width, 'root_erasure_time': root_time,
                              'all_one_erasure_time': ones_time})
    files = ['paired_erasure_clocks.py', 'paired_erasure_audit.py',
             'test_paired_erasure_clocks.py', 'completion_from_code.py',
             'completion_from_code_audit.py', 'eroding_prefix.py',
             'erasure_marginal_clock.py', 'local_score_obstruction.py',
             'arithmetic_return_family.py', 'snaperz.py', 'scalar_counter.py',
             'sixteen_section.py']
    return {
        'result': 'Even-sector deletion times occur in phase-determined adjacent pairs',
        'complete_sector_domains': rows,
        'small_domain_work': work, 'classifier_work': classifier.statistics(),
        'focused_completions': focused, 'focused_work': focus_work,
        'scope_counterexamples': scope,
        'root_and_all_one_controls': root_controls,
        'root_control_classifier_work': root_classifier.statistics(),
        'code_fixture': str(fixture.relative_to(here)),
        'code_fixture_sha256': sha256(fixture.read_bytes()).hexdigest(),
        'source_sha256': {name: sha256((here / name).read_bytes()).hexdigest() for name in files},
        'limitations': [
            'the cheap parity rule requires an erodible even-sector input',
            'paired-code extraction still replays the physical erasure time',
            'the Fuss-Catalan subsystem was already known; this is its erasure closure',
            'K=A^2 is not the ordinary Snaperz sweep at half the width',
            'the paired times and higher adaptive residues remain unresolved',
            'no subexponential counter or general complexity lower bound is established']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
