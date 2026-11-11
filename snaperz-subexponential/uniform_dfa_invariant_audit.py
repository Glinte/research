"""All-width grammar certificates, finite cutoffs, and score-family controls."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from balanced_block_filter_audit import deterministic_sector_model
from balanced_block_filters import DeterministicAutomaton
from binary_sweep_transducer import decode_composition, is_dyck
from invariant_score_counter import solve_invariant_family
from potential_counter import unary_occupancy_family
from root_family_transfer import two_anchor_only_filter
from snaperz import states, sweep
from uniform_dfa_invariants import (
    compile_uniform_invariants, expand_summary_witness, invariant_score_family,
    minimum_filter_growth, readout_certificate, verify_uniform_certificate,
)


def single_exception(width):
    word = '1'*width+'0'*width
    dead = len(word)+1
    tables = [[i+1 if i < len(word) and word[i] == bit else dead
               for i in range(dead+1)] for bit in '01']
    model = DeterministicAutomaton(tuple(tables[0]), tuple(tables[1]))
    return model, set(range(model.size))-{len(word)}


def exhaustive_small_architectures():
    literal = {n: [(x, sweep(x)) for x in states(n)] for n in range(1, 7)}
    rows, growth_histogram, cutoff_histogram = [], Counter(), Counter()
    digest = sha256()
    certificates = readouts = domain_checks = witness_sweeps = root_controls = 0
    maximum_summaries = maximum_productions = 0
    for size in range(1, 4):
        maps = list(product(range(size), repeat=size))
        for zi, zero in enumerate(maps):
            for oi, one in enumerate(maps):
                model = DeterministicAutomaton(zero, one)
                for modulus, residues in ((1, [0]), (2, [0])):
                    record = compile_uniform_invariants(model, modulus, residues)
                    verification = verify_uniform_certificate(record)
                    certificates += 1
                    maximum_summaries = max(maximum_summaries, verification['summaries'])
                    maximum_productions = max(maximum_productions, verification['productive_productions'])
                    digest.update(json.dumps(record, sort_keys=True, separators=(',', ':')).encode())
                    digest.update(b'\n')
                    for mask in range(1 << size):
                        accepted = {s for s in range(size) if mask >> s & 1}
                        report = readout_certificate(record, accepted)
                        for name in ('all_width', 'eventual'):
                            partition = record[name]
                            union = all(not accepted.intersection(c) or set(c) <= accepted for c in partition['components'])
                            normalized = set(partition['root_outputs']) <= accepted
                            prefix = 'all_width' if name == 'all_width' else 'eventually'
                            assert report[prefix+'_invariant'] == union
                            assert report[prefix+'_root_normalized'] == normalized
                        readouts += 1
                    assert set(record['eventual']['minimum_accepting']) <= set(record['all_width']['minimum_accepting'])
                    edges = {tuple(e['states']): e for e in record['sweep_edges']}
                    for n, samples in literal.items():
                        if n % modulus not in residues:
                            continue
                        for x, y in samples:
                            pair = model.read(x), model.read(y)
                            assert pair in edges
                            bound = edges[pair]['maximum_width']
                            assert bound is None or n <= bound
                            for name in ('all_width', 'eventual'):
                                partition = record[name]
                                if n >= partition['readout']['soundness_cutoff']:
                                    accepted = partition['minimum_accepting']
                                    assert (pair[0] in accepted) == (pair[1] in accepted)
                            domain_checks += 1
                    for edge in record['sweep_edges']:
                        witness = expand_summary_witness(record, edge['witness'], maximum=edge['maximum_width'] is not None)
                        assert witness['status'] == 'complete' and is_dyck(witness['word'])
                        x = decode_composition(witness['word'])[:-1]
                        assert [model.read(x), model.read(sweep(x))] == edge['states']
                        if edge['maximum_width'] is not None:
                            assert len(x) == edge['maximum_width']
                        witness_sweeps += 1
                    # For <=3 states, f^(k+6)=f^k for k>=2. Verify the
                    # function identity at k=2; composition propagates it.
                    for mapping in (zero, one):
                        for s in range(size):
                            a = b = s
                            for _ in range(2): a = mapping[a]
                            for _ in range(8): b = mapping[b]
                            assert a == b
                    roots = [(n, model.read((n,)+(0,)*(n-1))) for n in range(1, 8)
                             if n % modulus in residues]
                    infinite = {t for n, t in roots if n >= 2}
                    expected = {t: (None if t in infinite else max(n for n, state in roots if state == t))
                                for _, t in roots}
                    assert {r['state']: r['maximum_width'] for r in record['root_outputs']} == expected
                    root_controls += 1
                    growth = minimum_filter_growth(record)
                    classification = growth['growth']['classification']
                    growth_histogram[classification] += 1
                    cutoff = record['eventual']['readout']['soundness_cutoff']
                    cutoff_histogram[cutoff] += 1
                    rows.append([size, zi, oi, modulus, verification['combined_states'], verification['summaries'],
                                 verification['productive_productions'], len(record['all_width']['components']),
                                 len(record['eventual']['components']), cutoff,
                                 record['eventual']['family_soundness_cutoff'], classification,
                                 record['all_width']['minimum_accepting'], record['eventual']['minimum_accepting']])
    assert certificates == 1492 and readouts == 11796
    return {'architectures': 746, 'grammar_certificates': certificates, 'decoder_checks': readouts,
            'domain_model_checks': domain_checks, 'independent_root_range_controls': root_controls,
            'literal_cached_sweeps': sum(len(v) for v in literal.values()),
            'literal_witness_sweeps': witness_sweeps,
            'eventual_minimum_growth': dict(growth_histogram),
            'eventual_minimum_cutoffs': dict(sorted(cutoff_histogram.items())),
            'maximum_summaries': maximum_summaries, 'maximum_productions': maximum_productions,
            'certificate_stream_sha256': digest.hexdigest(),
            'row_fields': ['states', 'zero_index', 'one_index', 'width_modulus', 'combined_states', 'summaries',
                           'productions', 'all_width_components', 'eventual_components', 'minimum_cutoff',
                           'whole_score_family_cutoff', 'minimum_growth', 'all_width_minimum', 'eventual_minimum'],
            'table_order': 'lexicographic product(range(states), repeat=states); initial state zero',
            'allowed_residues': [0], 'rows': rows, 'canonical_orbit_sweeps': 0}


def selected_controls():
    sector, accepted = deterministic_sector_model()
    sparse, sparse_accepted = two_anchor_only_filter()
    root_detector = DeterministicAutomaton((1, 1, 2), (0, 2, 2))
    specs = [('sector_even', sector, accepted, 2, [0]),
             ('sparse_anchors', sparse, sparse_accepted, 1, [0]),
             ('root_detector', root_detector, {0, 1}, 1, [0])]
    rows = []
    for name, model, accepted, modulus, residues in specs:
        record = compile_uniform_invariants(model, modulus, residues)
        verify_uniform_certificate(record)
        original = readout_certificate(record, accepted)
        growth = minimum_filter_growth(record)
        if name == 'sector_even':
            assert original['all_width_invariant'] and original['all_width_root_normalized']
        else:
            assert not original['eventually_invariant']
        if name == 'root_detector':
            assert original['all_width_root_normalized']
        rows.append({'name': name, 'certificate': record, 'original_readout': original, 'minimum_growth': growth})
    for width in (2, 4, 8, 20):
        model, accepted = single_exception(width)
        record = compile_uniform_invariants(model)
        verify_uniform_certificate(record)
        original = readout_certificate(record, accepted)
        assert original['soundness_cutoff'] == width+1
        assert record['eventual']['readout']['soundness_cutoff'] == width+1
        rows.append({'name': 'single_root_exception', 'exception_width': width,
                     'certificate': record, 'original_readout': original})
    return rows


def score_solver_control():
    model, _ = deterministic_sector_model()
    record = compile_uniform_invariants(model, 2, [0])
    score, metadata = invariant_score_family(record)
    rows = []
    for width in (4, 6):
        result = solve_invariant_family(width, score, unary_occupancy_family(width))
        if width == 4:
            assert result['status'] == 'certified' and result['minimum_clock_residual'] == Fraction(10, 17)
            assert result['canonical_counts']['period'] == 6 and result['canonical_counts']['pulses'] == 9
        else:
            assert result['status'] == 'infeasible_in_family' and result['minimum_clock_residual'] > 1
        rows.append({'width': width, 'status': result['status'],
                     'minimum_clock_residual': str(result['minimum_clock_residual']),
                     'canonical_counts': result['canonical_counts'], 'compiler_work': result['compiler_work'],
                     'solver_work': result['solver_work']})
    return {'family_metadata': metadata, 'rows': rows, 'canonical_orbit_sweeps': 0,
            'scope': 'width-four integration control; no general feasible family established'}


def main():
    result = {'small_architectures': exhaustive_small_architectures(), 'selected_controls': selected_controls(),
              'score_solver_control': score_solver_control()}
    directory = Path(__file__).parent
    names = ['uniform_dfa_invariants.py', 'uniform_dfa_invariant_audit.py', 'binary_sweep_transducer.py',
             'root_family_transfer.py', 'balanced_block_filters.py', 'invariant_score_counter.py']
    result['source_sha256'] = {name: sha256((directory/name).read_bytes()).hexdigest() for name in names}
    target = directory/'results'/'uniform-dfa-invariants.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    small = result['small_architectures']
    print(json.dumps({'saved': str(target), 'certificates': small['grammar_certificates'],
                      'decoder_checks': small['decoder_checks'], 'domain_model_checks': small['domain_model_checks'],
                      'minimum_growth': small['eventual_minimum_growth'],
                      'minimum_cutoffs': small['eventual_minimum_cutoffs'],
                      'maximum_summaries': small['maximum_summaries'],
                      'score_solver_control': result['score_solver_control']}, indent=2))


if __name__ == '__main__':
    main()
