"""Promised-domain audits for root-composition filter collisions."""

from collections import Counter
from itertools import permutations, product
import json
from math import isqrt
from pathlib import Path

from balanced_block_filter_audit import deterministic_sector_model
from balanced_block_filters import (
    DeterministicAutomaton, ERODIBLE_GUARD, certified_count, construct_false_positive,
    is_root_composition, root_composition_states, verify_block_certificate,
)
from cubic_boolean_invariants import second_color
from erodible_block_filters import (
    erodible_certificate, root_factors, universal_erodible_bound, verify_erodible_witness,
)
from eroding_prefix import ErasureClassifier
from local_score_obstruction import sector
from pair_marginal_obstruction import canonical_cycle
from snaperz import catalan_number, states
from template_synthesis import prefix_color


def root_language_controls():
    classifier = ErasureClassifier(max_states=200000)
    rows, guarded = [], []
    for width in range(11):
        family = set(root_composition_states(width))
        assert len(family) == (1 if width == 0 else 1 << (width-1))
        for x in family:
            parts = root_factors(x)
            rebuilt = tuple(a for part in parts for a in (part,)+(0,)*(part-1))
            assert rebuilt == x and classifier.classify(x)[0] == 0
        rows.append({'width': width, 'root_compositions_checked': len(family)})
    for width in range(6, 13, 2):
        family = {ERODIBLE_GUARD+tail for tail in root_composition_states(width-6)}
        for x in family:
            assert classifier.classify(x)[0] == 0 and sector(x) is None
            assert prefix_color(x[:3]) == second_color(x) == 0
        guarded.append({'width': width, 'erodible_noncanonical_states_checked': len(family)})
    return {'root_language_rows': rows, 'guard_rows': guarded,
            'paid_erasure_work': classifier.statistics(), 'canonical_orbit_sweeps': 0}


def small_model_controls():
    rows = []
    for size in range(1, 4):
        maps = list(product(range(size), repeat=size))
        counts, models, missing = Counter(), [], []
        for zero_index, zero in enumerate(maps):
            for one_index, one in enumerate(maps):
                automaton = DeterministicAutomaton(zero, one)
                certificate = erodible_certificate(automaton)
                kind = 'reversible' if automaton.reversible else 'singular'
                counts[kind+'_'+certificate['status']] += 1
                fixed = None
                if certificate['status'] == 'certified':
                    fixed = verify_block_certificate(certificate)['fixed_blocks']
                    assert fixed <= size**2
                else:
                    assert not automaton.reversible
                    missing.append({'zero': zero, 'one': one})
                models.append([zero_index, one_index, certificate['status'], fixed])
        rows.append({'states': size, 'initial_state': 0, 'transition_pairs': len(maps)**2,
                     'counts': dict(sorted(counts.items())),
                     'model_row_fields': ['zero_table_index', 'one_table_index', 'status', 'fixed_blocks'],
                     'table_order': 'lexicographic product(range(states), repeat=states)',
                     'models': models, 'inconclusive_models': missing})
    checked = maximum = 0
    for zero in permutations(range(4)):
        for one in permutations(range(4)):
            certificate = erodible_certificate(DeterministicAutomaton(zero, one))
            verification = verify_block_certificate(certificate)
            maximum = max(maximum, verification['fixed_blocks'])
            checked += 1
    return {'through_three_states': rows,
            'four_state_permutations': {'pairs_checked': checked, 'maximum_fixed_blocks': maximum},
            'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0}


def literal_repairs():
    specs = [
        ('singular_merging', (0, 0, 1), (2, 0, 0)),
        ('singular_transient', (0, 1, 1, 3), (3, 1, 0, 2)),
        ('reversible_period_five', (1, 2, 0, 3, 4), (1, 2, 3, 4, 0)),
    ]
    rows = []
    for name, zero, one in specs:
        automaton = DeterministicAutomaton(zero, one)
        certificate = erodible_certificate(automaton)
        verification = verify_block_certificate(certificate)
        assert len(certificate['blocks']) == 32
        total, widths, samples, padding_counts = 0, [], [], Counter()
        for remainder in (0, 2, 4):
            width = 6*(certificate['fixed_blocks']+2)+remainder
            assert certified_count(certificate, width)['free_blocks'] == 2
            family = set()
            for middle in product(range(32), repeat=2):
                witness = construct_false_positive(certificate, width, middle)
                source = witness['source']
                assert source not in family
                family.add(source)
                proof = verify_erodible_witness(certificate, source)
                assert proof['erasure_core'] == proof['chi'] == proof['eta'] == 0
                assert proof['sector'] is None and not proof['canonical']
                padding_counts[witness['all_one_padding_blocks']] += 1
                if not samples:
                    samples.append({'witness': witness, 'promise_certificate': proof})
            assert len(family) == 1024
            total += len(family)
            widths.append(width)
        rows.append({'name': name, 'certificate': certificate, 'verification': verification,
                     'widths': widths, 'literal_promised_false_positives': total,
                     'all_one_padding_blocks': dict(sorted(padding_counts.items())),
                     'samples': samples, 'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0})
    return rows


def stronger_promise_controls():
    """Keep the unproved erodible-sector extension separate from the theorem."""
    automaton, accepted = deterministic_sector_model()
    certificate = erodible_certificate(automaton)
    assert certificate['status'] == 'inconclusive'
    for n in range(6, 31, 2):
        witness = ERODIBLE_GUARD+(1,)*(n-6)
        assert automaton.read((1,)*n) in accepted and automaton.read(witness) not in accepted

    classifier = ErasureClassifier(max_states=200000)
    rows, total_domain, paid_canonical = [], 0, 0
    for n in range(2, 13, 2):
        canonical = set(canonical_cycle(n))
        paid_canonical += len(canonical)
        retained = []
        for x in states(n):
            total_domain += 1
            if sector(x) is not None and classifier.classify(x)[0] == 0:
                retained.append(x)
        foreign = [x for x in retained if x not in canonical]
        joint = [x for x in retained if n < 4 or prefix_color(x[:3]) == second_color(x) == 0]
        sample = foreign[0] if foreign else None
        if sample is not None:
            assert is_root_composition(sample) and prefix_color(sample[:3]) == second_color(sample) == 0
        rows.append({'width': n, 'erodible_sector_states': len(retained),
                     'known_colors_applied': n >= 4, 'erodible_sector_joint_color_states': len(joint),
                     'joint_color_foreign_states': len([x for x in joint if x not in canonical]),
                     'canonical_period': len(canonical), 'foreign_states': len(foreign),
                     'one_foreign_state': sample})
    return {'sector_automaton_states': automaton.size, 'root_block_graph_status': certificate['status'],
            'sector_rejects_the_new_guard_at_even_widths': list(range(6, 31, 2)),
            'finite_erodible_sector_rows': rows, 'full_catalan_states_inspected': total_domain,
            'paid_canonical_sweeps': paid_canonical, 'paid_erasure_work': classifier.statistics(),
            'scope': 'no all-width extension of these finite erodible-sector counts is claimed'}


def symbolic_controls():
    rows = []
    for n, size in ((1000, 3), (10000, 5), (1000000, 7)):
        width = max(6, isqrt(n//(size*size)))
        width -= width % 2
        rows.append(universal_erodible_bound(size, n, width, materialize_count=False))
    small = universal_erodible_bound(3, 100, 6)
    assert small['false_positive_lower_bound'] == 1 << 35
    return {'large_symbolic_cases': rows, 'materialized_control': small}


def audit():
    literal = literal_repairs()
    return {'theorem': 'q=o(sqrt(n)) reversible filters retain 2^(n-o(n)) false positives inside c=chi=eta=0 at even widths',
            'root_language_controls': root_language_controls(), 'finite_model_controls': small_model_controls(),
            'literal_families': literal,
            'total_literal_promised_false_positives': sum(x['literal_promised_false_positives'] for x in literal),
            'stronger_promise_controls': stronger_promise_controls(), 'symbolic_bounds': symbolic_controls(),
            'limitations': ['the bad-sector witnesses do not pass the sector filter',
                            'odd widths and the sixteen-zero suspension are not covered',
                            'the full erodible-sector promised-domain obstruction remains open',
                            'no general counting lower bound or assumed canonical-period growth']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2)+'\n')
