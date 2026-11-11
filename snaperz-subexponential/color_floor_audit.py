"""Finite floor certificate, complete small domains, and matched counters."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import erasure_profile_audit as harness
from color_floor_profiles import (ColorFloorEngine, count_with_color_floors,
                                 factor_words, floor_plan, join_words)
from color_one_barrier import color_one
from cubic_boolean_invariants import prefix_admissible, second_color
from local_score_obstruction import good_pair, sector
from snaperz import states


def floor_certificate():
    """Categories 0,1,2,3,positive-even>=4,odd>=5 suffice for the bound."""
    rows = []
    for x in product(range(6), repeat=4):
        if not prefix_admissible(x):
            continue
        a, b, c, d = x
        allowed = (good_pair(a, b) and good_pair(c, d),
                   a > 0 and a % 2 == 0 and good_pair(b, c) and (d == 0 or d % 2 == 1))
        for phase, valid in enumerate(allowed):
            if not valid:
                continue
            chi, eta = int(color_one(x)), second_color(x)
            kappa, height = 2 * chi + eta, sum(x[:3]) - 3
            assert height >= kappa
            rows.append(dict(prefix=x, sector=phase, chi=chi, eta=eta,
                             kappa=kappa, third_height=height))
    return rows


def audit():
    here = Path(__file__).resolve().parent
    certificate = floor_certificate()
    scalar = harness.Reference()
    counts, examples = Counter(), {}
    for n in range(1, 11):
        for source in states(n):
            counts['inputs'] += 1
            plan = floor_plan(source)
            if plan is None:
                continue
            counts['level_' + str(plan.kappa)] += 1
            words = factor_words(source, plan)
            assert join_words(words, plan) == source
            assert sum(map(len, words)) == n
            full = list(source)
            scalar.advance(full)
            endpoints = []
            for word in words:
                current = list(word)
                if word:
                    assert sector(word) in (0, 1)
                    scalar.advance(current)
                endpoints.append(tuple(current))
            assert join_words(tuple(endpoints), plan) == tuple(full)
            assert floor_plan(tuple(full)) == plan
            if len(words[0]) < n:
                counts['split_level_' + str(plan.kappa)] += 1
                examples.setdefault(plan.kappa, dict(source=source, cuts=plan.cuts,
                                                      factors=words, endpoint=full))
    old_engine, old_counter = harness.ProfileEngine, harness.count_with_profiles
    try:
        harness.ProfileEngine = ColorFloorEngine
        harness.count_with_profiles = count_with_color_floors
        result = harness.audit()
    finally:
        harness.ProfileEngine, harness.count_with_profiles = old_engine, old_counter
    for label, path in (('baseline', 'results/erasure-profiles.json'),
                        ('previous_surplus', 'results/surplus-profiles.json')):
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
    result['result'] = 'Joint native color floors certify silent prefixes and exact ordinary power factors'
    result['floor_category_certificate'] = certificate
    result['factor_transition_domain'] = dict(counts)
    result['factor_examples'] = examples
    result['factor_reference_work'] = dict(scalar.work)
    for name in ('color_floor_profiles.py', 'test_color_floor_profiles.py', 'color_floor_audit.py',
                 'color_one_barrier.py', 'cubic_boolean_invariants.py', 'local_score_obstruction.py'):
        result['source_sha256'][name] = sha256((here / name).read_bytes()).hexdigest()
    result['limitations'] += [
        'The height floor depends on the even-sector promise; outside it eta=1 can be erodible.',
        'The leading factor can have the full source width, giving no smaller endpoint query.',
        'Nonzero colors certify a shield; zero colors do not certify erodibility or membership.',
        'Selected work reductions are finite controls, not a subexponential recurrence.']
    return result


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/color-floor-profiles.json').write_text(
        json.dumps(result, indent=2) + '\n')
