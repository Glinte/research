"""Finite invariant certificate, exact factors, and matched counter costs."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import erasure_profile_audit as harness
from color_floor_profiles import ColorFloorEngine, factor_words, join_words
from color_one_barrier import color_one
from cubic_boolean_invariants import second_color
from local_score_obstruction import sector
from six_cell_certificate import construct
from six_cell_floor import SixCellFloorEngine, count_with_six_cell_floor, six_cell_color
from snaperz import states


def audit():
    here = Path(__file__).resolve().parent
    certificate = construct()
    scalar = harness.Reference()
    counts, by_width, examples = Counter(), [], {}
    engine = SixCellFloorEngine(**harness.CAPS)
    for n in range(2, 13, 2):
        row = Counter(width=n)
        for source in states(n):
            counts['catalan_inputs'] += 1
            if sector(source) is None:
                continue
            row['native_inputs'] += 1
            after = list(source)
            scalar.advance(after)
            assert six_cell_color(source) == six_cell_color(tuple(after))
            if not six_cell_color(source):
                continue
            row['positive_inputs'] += 1
            assert color_one(source) and second_color(source) == 1
            plan = engine._plan(source)
            assert plan.kappa == 5
            assert engine._plan(tuple(after)) == plan
            words = factor_words(source, plan)
            assert join_words(words, plan) == source
            outputs = []
            for word in words:
                current = list(word)
                if word:
                    assert sector(word) in (0, 1)
                    scalar.advance(current)
                outputs.append(tuple(current))
            assert join_words(tuple(outputs), plan) == tuple(after)
            if len(words[0]) < n:
                row['nontrivial_splits'] += 1
            examples.setdefault(n, dict(source=source, cuts=plan.cuts, factors=words))
        by_width.append(dict(row))
    print('Six-cell graph and complete native domains verified', flush=True)

    source = (3,3,3,1,0,2,0,4,5,1,1,1,0,0,0,0,0,0,0,0,0,2,0,0,0,0)
    controls = []
    for cls in (ColorFloorEngine, SixCellFloorEngine):
        trial = cls(**harness.CAPS)
        plan = trial._plan(source)
        result = trial.power(source, 435)
        assert (result.state, result.visits, result.events) == scalar.profile(source, 435)
        controls.append(dict(engine=cls.__name__, source=source, clock=435,
                             cuts=plan.cuts, factor_widths=plan.widths(len(source)),
                             endpoint=result.state, visits=result.visits, events=result.events,
                             work=dict(trial.work)))
    old_engine, old_counter = harness.ProfileEngine, harness.count_with_profiles
    try:
        harness.ProfileEngine = SixCellFloorEngine
        harness.count_with_profiles = count_with_six_cell_floor
        result = harness.audit()
    finally:
        harness.ProfileEngine, harness.count_with_profiles = old_engine, old_counter
    for label, path in (('baseline', 'results/erasure-profiles.json'),
                        ('previous_joint_floor', 'results/color-floor-profiles.json')):
        previous = json.loads((here / path).read_text())
        table = {(row['width'], row['cut_rule']): row for row in
                 previous['canonical_controls'] + previous['alternative_cut_controls']}
        for row in result['canonical_controls'] + result['alternative_cut_controls']:
            old = table[row['width'], row['cut_rule']]
            row[label] = {k: old[k] for k in ('status', 'work', 'diagnostic_seconds')}
        for row, old in zip(result['hard_code_controls'], previous['hard_code_controls']):
            assert row['source'] == tuple(old['source'])
            row[label] = {k: old[k] for k in ('status', 'work', 'diagnostic_seconds')}
        result['fixture_sha256'][path] = sha256((here / path).read_bytes()).hexdigest()
    result['result'] = 'A native six-cell conserved bit supplies an exact level-five power factorization'
    result['finite_certificate'] = certificate
    result['native_transition_domain'] = dict(counts=counts, by_width=by_width, examples=examples,
                                               recognition_work=dict(engine.work))
    result['representative_power_controls'] = controls
    result['additional_reference_work'] = dict(scalar.work)
    for name in ('color_floor_profiles.py', 'test_color_floor_profiles.py', 'color_one_barrier.py',
                 'cubic_boolean_invariants.py', 'local_score_obstruction.py',
                 'six_cell_floor.py', 'six_cell_certificate.py', 'six_cell_audit.py',
                 'test_six_cell_floor.py'):
        result['source_sha256'][name] = sha256((here / name).read_bytes()).hexdigest()
    result['limitations'] += [
        'The conserved-bit and height-floor theorems require the native even-sector promise.',
        'All pattern hits have both earlier colors one; the bit refines that fiber only.',
        'The fixed 114-entry table is charged once per relevant engine; its storage is constant.',
        'The finite certificate constructs the invariant, not a period or endpoint table.',
        'The leading power factor can still have full width; no recurrence bound follows.']
    return result


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/six-cell-floor.json').write_text(
        json.dumps(result, indent=2) + '\n')
