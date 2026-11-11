"""Finite and literal controls for the balanced-block filter obstruction."""

from collections import Counter, deque
from itertools import permutations, product
import json
from math import isqrt
from pathlib import Path

from balanced_block_filters import (
    DeterministicAutomaton, block_certificate, certified_count,
    construct_false_positive, universal_reversible_bound, verify_block_certificate,
)
from local_score_obstruction import sector, sector_score_model
from snaperz import catalan_number, states, sweep


def exhaustive_small_automata():
    rows = []
    for size in range(1, 4):
        maps = list(product(range(size), repeat=size))
        counts, table, missing = Counter(), [], []
        largest_fixed = 0
        for zero_index, zero in enumerate(maps):
            for one_index, one in enumerate(maps):
                automaton = DeterministicAutomaton(zero, one)
                certificate = block_certificate(automaton)
                counts[('reversible' if automaton.reversible else 'singular', certificate['status'])] += 1
                fixed = None
                if certificate['status'] == 'certified':
                    verification = verify_block_certificate(certificate)
                    fixed = verification['fixed_blocks']
                    largest_fixed = max(largest_fixed, fixed)
                    assert fixed <= size**2
                else:
                    assert not automaton.reversible
                    missing.append({'zero': zero, 'one': one, 'closed_component': certificate['closed_component'],
                                    'guard_reaches_component': certificate['entry_path'] is not None})
                table.append([zero_index, one_index, certificate['status'], certificate['all_one_transient'],
                              certificate['phase_period'], fixed])
        rows.append({'states': size, 'initial_state': 0, 'transition_pairs': len(maps)**2,
                     'coverage_of_other_initial_states': 'renaming the chosen initial state to zero permutes the exhausted tables',
                     'counts': {kind+'_'+status: value for (kind, status), value in sorted(counts.items())},
                     'maximum_fixed_blocks': largest_fixed,
                     'model_row_fields': ['zero_table_index', 'one_table_index', 'status', 'transient', 'period', 'fixed_blocks'],
                     'table_order': 'lexicographic product(range(states), repeat=states)',
                     'models': table, 'inconclusive_models': missing})
    return rows


def reversible_four_state_control():
    checked = maximum = 0
    periods = Counter()
    for zero in permutations(range(4)):
        for one in permutations(range(4)):
            certificate = block_certificate(DeterministicAutomaton(zero, one))
            result = verify_block_certificate(certificate)
            assert certificate['all_one_transient'] == 0 and len(certificate['prefix_blocks']) == 1
            maximum = max(maximum, result['fixed_blocks'])
            periods[result['phase_period']] += 1
            checked += 1
    return {'states': 4, 'permutation_pairs_verified': checked, 'maximum_fixed_blocks': maximum,
            'period_distribution': dict(sorted(periods.items())), 'canonical_orbit_sweeps': 0}


def literal_controls():
    specs = [
        ('singular_merging_component', (0, 0, 1), (2, 0, 0)),
        ('reversible_period_three', (0, 1, 2), (1, 2, 0)),
        ('singular_period_three', (0, 0, 1, 2), (2, 3, 0, 0)),
        ('singular_nonempty_entry', (0, 1, 1, 3), (3, 1, 0, 2)),
        ('noncommuting_reversible', (1, 0, 2, 3), (1, 2, 3, 0)),
    ]
    rows = []
    for name, zero, one in specs:
        automaton = DeterministicAutomaton(zero, one)
        certificate = block_certificate(automaton)
        verification = verify_block_certificate(certificate)
        samples, lengths, repair_lengths, padding_lengths = [], [], Counter(), Counter()
        total = 0
        for remainder in range(4):
            width = 4*(certificate['fixed_blocks']+2)+remainder
            bound = certified_count(certificate, width)
            assert bound['free_blocks'] == 2
            family = set()
            for middle in product(range(len(certificate['blocks'])), repeat=2):
                witness = construct_false_positive(certificate, width, middle)
                source = witness['source']
                assert source not in family
                family.add(source)
                assert sweep(source)[:4] == (3, 0, 1, 0)
                assert automaton.read(source) == automaton.read((1,)*width)
                repair_lengths[len(witness['repair'])] += 1
                padding_lengths[witness['all_one_padding_blocks']] += 1
                if not samples and remainder == 0:
                    samples.append(witness)
            assert len(family) == bound['false_positive_lower_bound'] == 196
            total += len(family)
            lengths.append(width)
        rows.append({'name': name, 'certificate': certificate, 'verification': verification,
                     'widths': lengths, 'distinct_states_checked': total,
                     'repair_lengths': dict(sorted(repair_lengths.items())),
                     'all_one_padding_lengths': dict(sorted(padding_lengths.items())), 'samples': samples})
    return rows


def deterministic_sector_model():
    """Determinize the two partial deterministic components of the sector WFA."""
    model = sector_score_model()
    start = frozenset(model.alpha)
    index, queue = {start: 0}, deque([start])
    rows = [[], []]
    while queue:
        subset = queue.popleft()
        for bit in range(2):
            after = frozenset(j for i in subset for j in model.matrices[bit][i])
            if after not in index:
                index[after] = len(index)
                queue.append(after)
            rows[bit].append(index[after])
    accepted = {label for subset, label in index.items() if subset.intersection(model.beta)}
    return DeterministicAutomaton(tuple(rows[0]), tuple(rows[1])), accepted


def sector_control():
    automaton, accepted = deterministic_sector_model()
    failed = block_certificate(automaton)
    assert failed['status'] == 'inconclusive'
    # A different shielded prefix and a restricted balanced alphabet stay
    # inside the aligned sector. No canonical labels are consulted.
    alphabet = [x for x in states(6) if sector(x) == 0]
    certificate = block_certificate(automaton, width=6, blocks=alphabet, guard=(1, 3, 0, 2, 0, 0))
    verification = verify_block_certificate(certificate)
    assert len(alphabet) == 12 and verification['fixed_blocks'] == 1
    checked = 0
    for remainder in (0, 2, 4):
        width = 18+remainder
        family = set()
        for middle in product(range(12), repeat=2):
            source = construct_false_positive(certificate, width, middle)['source']
            assert source not in family and sector(source) == 0
            assert automaton.read(source) in accepted
            assert sweep(source)[:6] == (4, 0, 0, 1, 1, 0)
            family.add(source)
        checked += len(family)
    return {'deterministic_states': automaton.size, 'accepting_states': sorted(accepted),
            'full_four_cell_alphabet_status': failed['status'],
            'restricted_six_cell_certificate': certificate, 'verification': verification,
            'literal_false_positives_checked': checked,
            'all_even_width_bound': '12^(floor(n/6)-1) for every even n>=6',
            'canonical_orbit_sweeps': 0}


def symbolic_bounds():
    rows = []
    for width, size in ((1000, 3), (10000, 5), (1000000, 7)):
        block_width = max(4, isqrt(width//(size*size)))
        free = width//block_width-size*size
        base = catalan_number(block_width)
        assert free >= 0
        rows.append({'width': width, 'automaton_states': size, 'block_width': block_width,
                     'exact_lower_bound_as_power': {'base': base, 'exponent': free},
                     'log2_false_positive_lower_bound': free*(base.bit_length()-1),
                     'full_power_materialized': False, 'blocks_enumerated': 0,
                     'canonical_orbit_sweeps': 0})
    small = universal_reversible_bound(3, 100, 4)
    assert small['false_positive_lower_bound'] == 14**16
    return {'symbolic_large_cases': rows, 'materialized_control': small}


def audit():
    small = exhaustive_small_automata()
    literal = literal_controls()
    sector_result = sector_control()
    return {'theorem': 'q=o(sqrt(n)) reversible deterministic filters accepting O_n retain 4^(n-o(n)) false positives',
            'singular_extension': 'verified closed-component and guard-entry graph condition',
            'exhaustive_small_automata': small,
            'four_state_reversible_control': reversible_four_state_control(),
            'literal_families': literal, 'sector_control': sector_result,
            'total_literal_states_checked': sum(r['distinct_states_checked'] for r in literal)+
                                            sector_result['literal_false_positives_checked'],
            'symbolic_count_bounds': symbolic_bounds(),
            'limitations': ['does not exclude symbolic counting and correction of large survivor sets',
                            'singular models failing the graph condition remain unresolved',
                            'position-dependent transitions and larger models remain outside',
                            'no canonical-period growth assumption or general counting lower bound']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2)+'\n')
