"""Reproducible joint-promise survivor counts with explicit simulation costs."""

from collections import Counter
from itertools import permutations, product
import json
from pathlib import Path

from balanced_block_filter_audit import deterministic_sector_model
from balanced_block_filters import DeterministicAutomaton, is_root_composition
from eroding_prefix import ErasureClassifier
from joint_sector_filters import (
    construct_survivor, joint_certificate, sector_root_states, survivor_count,
    universal_joint_bound, verify_joint_certificate,
)
from local_score_obstruction import sector
from pair_marginal_obstruction import canonical_cycle
from snaperz import states, sweep


def language_controls():
    erasure = ErasureClassifier(max_states=200000)
    rows = []
    for n in range(2, 13, 2):
        family = set(sector_root_states(n))
        expected = {x for x in states(n) if sector(x) == 0 and is_root_composition(x)}
        assert family == expected and len(family) == 1 << (n//2-1)
        for x in family:
            assert erasure.classify(x)[0] == 0
            y = sweep(x)
            assert sector(y) == 1 and is_root_composition(y) and all(v % 2 == 0 for v in y)
        rows.append({'width': n, 'aligned_root_compositions': len(family)})
    return {'rows': rows, 'paid_erasure_work': erasure.statistics(),
            'canonical_orbit_sweeps': 0}


def small_models():
    rows = []
    for size in range(1, 4):
        maps = list(product(range(size), repeat=size))
        counts, missing, max_fixed, max_transient = Counter(), [], 0, 0
        for zero in maps:
            for one in maps:
                automaton = DeterministicAutomaton(zero, one)
                certificate = joint_certificate(automaton, 8)
                kind = 'reversible' if automaton.reversible else 'singular'
                counts[kind+'_'+certificate['status']] += 1
                if certificate['status'] == 'certified':
                    checked = verify_joint_certificate(certificate)
                    max_fixed = max(max_fixed, checked['fixed_blocks'])
                    max_transient = max(max_transient, certificate['all_one_transient'])
                    assert checked['fixed_blocks'] <= size**2-1
                else:
                    assert not automaton.reversible
                    missing.append({'zero': zero, 'one': one})
        rows.append({'states': size, 'transition_pairs': len(maps)**2,
                     'counts': dict(counts), 'maximum_fixed_blocks': max_fixed,
                     'maximum_all_one_transient': max_transient,
                     'inconclusive_models': missing})
    checked, maximum = 0, 0
    for zero in permutations(range(4)):
        for one in permutations(range(4)):
            proof = verify_joint_certificate(joint_certificate(DeterministicAutomaton(zero, one), 8))
            checked += 1
            maximum = max(maximum, proof['fixed_blocks'])
    return {'through_three_states': rows,
            'four_state_permutations': {'pairs_checked': checked, 'maximum_fixed_blocks': maximum}}


def literal_repairs():
    sector_model, _ = deterministic_sector_model()
    models = [
        ('constant', DeterministicAutomaton((0,), (0,))),
        ('singular_merging', DeterministicAutomaton((0, 0, 1), (2, 0, 0))),
        ('singular_transient', DeterministicAutomaton(tuple(range(16)), tuple(range(1, 16))+(15,))),
        ('reversible_phase_five', DeterministicAutomaton((1, 2, 0, 3, 4), (1, 2, 3, 4, 0))),
        ('known_sector_filter', sector_model),
    ]
    rows = []
    for name, automaton in models:
        certificate = joint_certificate(automaton, 8)
        verification = verify_joint_certificate(certificate)
        widths, paddings, example, total = [], Counter(), None, 0
        whole = max(certificate['minimum_whole_blocks'], certificate['fixed_blocks']+3)
        free = whole-certificate['fixed_blocks']
        assert free == 3
        for remainder in (0, 2, 4, 6):
            width = 4+8*whole+remainder
            family = set()
            for middle in product(range(8), repeat=free):
                witness = construct_survivor(certificate, width, middle)
                x = witness['source']
                assert x not in family
                family.add(x)
                assert is_root_composition(x) and sector(x) == 0 and x[:4] == (1,)*4
                assert automaton.read(x) == automaton.read((1,)*width)
                paddings[witness['all_one_padding_blocks']] += 1
                if example is None:
                    example = witness
            assert len(family) == survivor_count(certificate, width)['survivor_lower_bound'] == 512
            widths.append(width)
            total += len(family)
        rows.append({'name': name, 'certificate': certificate, 'verification': verification,
                     'widths': widths, 'literal_survivors_checked': total,
                     'padding_histogram': dict(sorted(paddings.items())), 'example': example,
                     'canonical_membership': 'not_determined',
                     'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0})
    return rows


def finite_membership_controls():
    rows, paid = [], 0
    for n in range(6, 17, 2):
        canonical = set(canonical_cycle(n))
        paid += len(canonical)
        family = {(1,)*4+x for x in sector_root_states(n-4)}
        rows.append({'width': n, 'family_size': len(family), 'canonical_period': len(canonical),
                     'canonical_in_family': len(family & canonical),
                     'foreign_in_family': len(family-canonical)})
    return {'rows': rows, 'paid_canonical_sweeps': paid,
            'scope': 'finite controls only; no all-width foreign-state bound inferred'}


def main():
    result = {'claim': 'survivor enumeration inside the joint promise is exponential',
              'language_controls': language_controls(), 'small_models': small_models(),
              'literal_repairs': literal_repairs(),
              'finite_membership_controls': finite_membership_controls(),
              'large_symbolic_bound': universal_joint_bound(7, 1000000, 204, materialize_count=False)}
    target = Path(__file__).with_name('results')/'joint-sector-filter-obstruction.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'saved': str(target),
                      'small_model_counts': [r['counts'] for r in result['small_models']['through_three_states']],
                      'four_state_permutations': result['small_models']['four_state_permutations'],
                      'literal_survivors_checked': sum(r['literal_survivors_checked'] for r in result['literal_repairs']),
                      'finite_membership_controls': result['finite_membership_controls'],
                      'large_symbolic_bound': result['large_symbolic_bound']}, indent=2))


if __name__ == '__main__':
    main()
