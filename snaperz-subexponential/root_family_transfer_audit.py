"""Independent counts and growth certificates for unary root-family transfers."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from balanced_block_filter_audit import deterministic_sector_model
from balanced_block_filters import DeterministicAutomaton, is_root_composition
from canonical_anchor_filters import BlockProfile, anchor_outputs
from local_score_obstruction import sector
from root_family_transfer import (
    analyze_growth, build_transfer, construct_growth_survivor, count_sequence,
    powered_count, two_anchor_only_filter, verify_growth,
)
from snaperz import states


def exhaustive_small_models():
    rows, histogram, degrees = [], Counter(), Counter()
    digest = sha256()
    total = count_controls = witnesses = max_vertices = max_edges = 0
    code = {'zero': 'Z', 'finite_support': 'F', 'polynomial': 'P', 'exponential': 'E'}
    for size in range(1, 4):
        maps = list(product(range(size), repeat=size))
        for zi, zero in enumerate(maps):
            for oi, one in enumerate(maps):
                model = DeterministicAutomaton(zero, one)
                profile = BlockProfile(model, 24)
                start = model.read((1,)*4)
                statuses, degree_row = '', []
                for mask in range(1 << size):
                    accepted = {s for s in range(size) if mask >> s & 1}
                    transfer = build_transfer(model, accepted)
                    report = analyze_growth(transfer)
                    verify_growth(transfer, report)
                    max_vertices = max(max_vertices, transfer['work']['states_constructed'])
                    max_edges = max(max_edges, transfer['work']['edges_constructed'])
                    sequence = count_sequence(transfer, 12)
                    assert sequence['status'] == 'complete'
                    for m in range(13):
                        expected = sum(profile.counts[m][start][t] for t in accepted)
                        last = (expected if not m else sum(
                            profile.counts[m-1][start][s] for s in range(size)
                            if model.read((1, 1), s) in accepted))
                        assert sequence['counts'][m] == expected
                        assert sequence['terminal_one_counts'][m] == last
                        count_controls += 1
                    classification = report['classification']
                    histogram[classification] += 1
                    statuses += code[classification]
                    degree_row.append(report.get('polynomial_degree'))
                    if classification == 'polynomial':
                        degrees[report['polynomial_degree']] += 1
                    if classification == 'exponential':
                        x = construct_growth_survivor(transfer, report, [0, 1])['source']
                        assert is_root_composition(x) and sector(x) == 0 and x[:4] == (1,)*4
                        assert model.read(x) in accepted
                        witnesses += 1
                    digest.update(json.dumps([size, zi, oi, mask, report], sort_keys=True, separators=(',', ':')).encode())
                    digest.update(b'\n')
                    total += 1
                rows.append([size, zi, oi, statuses, degree_row])
    assert total == 5898 and count_controls == 5898*13
    return {'transition_pairs': 746, 'models_with_accepting_sets': total,
            'growth_histogram': dict(histogram), 'polynomial_degree_histogram': dict(sorted(degrees.items())),
            'independent_width_count_controls': count_controls,
            'literal_exponential_witnesses': witnesses,
            'maximum_transfer_vertices': max_vertices, 'maximum_transfer_edges': max_edges,
            'growth_certificate_stream_sha256': digest.hexdigest(),
            'row_fields': ['states', 'zero_table_index', 'one_table_index', 'growth_codes_by_acceptance_mask',
                           'polynomial_degrees_by_acceptance_mask'],
            'growth_codes': code, 'table_order': 'lexicographic product(range(states), repeat=states)',
            'rows': rows, 'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0}


def literal_family_controls():
    sector_model, sector_accepting = deterministic_sector_model()
    models = [('constant', DeterministicAutomaton((0,), (0,)), {0}),
              ('sector', sector_model, sector_accepting),
              ('three_state_singular', DeterministicAutomaton((0, 1, 1), (2, 0, 2)), {1})]
    rows = []
    for name, model, accepted in models:
        transfer = build_transfer(model, accepted)
        report = analyze_growth(transfer)
        verify_growth(transfer, report)
        family = set()
        for choices in product((0, 1), repeat=8):
            x = construct_growth_survivor(transfer, report, choices)['source']
            assert x not in family and is_root_composition(x) and sector(x) == 0
            assert model.read(x) in accepted
            family.add(x)
        assert len(family) == 256 and len({len(x) for x in family}) == 1
        rows.append({'name': name, 'transfer': transfer, 'growth': report,
                     'distinct_literal_states': len(family), 'literal_width': len(next(iter(family))),
                     'canonical_membership': 'not_determined'})
    return rows


def sparse_anchor_control():
    model, accepted = two_anchor_only_filter()
    transfer = build_transfer(model, accepted)
    growth = analyze_growth(transfer)
    verify_growth(transfer, growth)
    literal = []
    for n in range(3, 10):
        kept = {x for x in states(n) if model.read(x) in accepted}
        assert kept == {(1,)*n, (1, n-1)+(0,)*(n-2)}
        literal.append({'width': n, 'accepted_Catalan_states': len(kept)})
    for n in (20, 100, 1000000, 2000004):
        assert set(anchor_outputs(model, n).values()) <= accepted
        assert model.read((n,)+(0,)*(n-1)) not in accepted
    result = powered_count(transfer, 1000000)
    assert result['count'] == result['terminal_one_count'] == 1
    return {'transfer': transfer, 'growth': growth, 'literal_Catalan_controls': literal,
            'large_halfwidth': 1000000, 'large_exact_count': result,
            'sound_canonical_filter': False, 'reason': 'rejects R_n for n>=2'}


def large_and_polynomial_counts():
    all_states = build_transfer(DeterministicAutomaton((0,), (0,)), {0})
    m = 100000
    result = powered_count(all_states, m)
    assert result['count'] == 1 << (m-1) and result['terminal_one_count'] == 1 << (m-2)
    model = DeterministicAutomaton((0, 0, 2, 2, 2, 5), (1, 4, 3, 5, 4, 5))
    polynomial = build_transfer(model, set(range(5)))
    report = analyze_growth(polynomial)
    verify_growth(polynomial, report)
    small = count_sequence(polynomial, 100)
    assert small['counts'] == [1+j*(j-1)//2 for j in range(101)]
    large = powered_count(polynomial, 1000000)
    assert large['count'] == 1+1000000*999999//2
    return {'exponential_count': {'halfwidth': m, 'physical_width': 4+2*m,
                                 'count_bit_length': result['count'].bit_length(),
                                 'count_mod_1000000007': result['count'] % 1000000007,
                                 'count_sha256': sha256(result['count'].to_bytes((m+7)//8, 'big')).hexdigest(),
                                 'integer_products': result['integer_products']},
            'polynomial_count': {'transfer': polynomial, 'growth': report,
                                 'exact_formula': '1+binomial(m,2)', 'large_halfwidth': 1000000,
                                 'large_exact_count': large}}


def main():
    result = {'small_models': exhaustive_small_models(),
              'literal_families': literal_family_controls(),
              'two_anchor_counterexample': sparse_anchor_control(),
              'exact_counts': large_and_polynomial_counts()}
    directory = Path(__file__).parent
    names = ['root_family_transfer.py', 'root_family_transfer_audit.py', 'canonical_anchor_filters.py',
             'balanced_block_filters.py', 'joint_sector_filters.py', 'local_score_obstruction.py']
    result['source_sha256'] = {name: sha256((directory/name).read_bytes()).hexdigest() for name in names}
    target = directory/'results'/'root-family-transfer.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'saved': str(target),
                      'growth_histogram': result['small_models']['growth_histogram'],
                      'polynomial_degrees': result['small_models']['polynomial_degree_histogram'],
                      'independent_count_controls': result['small_models']['independent_width_count_controls'],
                      'large_exponential_count': result['exact_counts']['exponential_count'],
                      'large_polynomial_count': result['exact_counts']['polynomial_count']['large_exact_count'],
                      'two_anchor_counterexample': result['two_anchor_counterexample']['large_exact_count']}, indent=2))


if __name__ == '__main__':
    main()
