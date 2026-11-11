"""Paid finite controls for weighted return score certificates.

The physical excursions, root labels, return tables, and unary moment
matrices are explicitly constructed and charged here. None is a free
input to an asserted Snaperz counting algorithm.
"""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from algebraic_membership_audit import record
from arithmetic_return_family import decode_canonical, work_ledger
from canonical_membership import canonical_membership
from joint_counter_collisions import construct_member
from return_cubic_invariants import return_table
from scalar_counter import streaming_count
from snaperz import sweep
from weighted_return_scores import ReturnTable, solve_linear, verify


def section_table(m):
    if type(m) is not int or not 1 <= m <= 6:
        raise ValueError('complete excursion audit capped at residual widths one through six')
    inputs, image, table_work = return_table(m)
    decoding = work_ledger()
    physical = [decode_canonical(x, 16, decoding) for x in inputs]
    durations, observable, digest = [], [], sha256()
    for i, start in enumerate(physical):
        x, duration, visits = start, inputs[i][0]+466, 0
        for phase in range(duration):
            assert (x[0] >= 17 and not any(x[1:17])) == (phase == 0)
            visits += x[-1]
            digest.update(bytes(x))
            x = sweep(x)
        assert x == physical[image[i]]
        durations.append(duration)
        observable.append(visits)
    root = inputs.index((m,)+(0,)*(m-1))
    table = ReturnTable(image, durations, observable, root)
    return inputs, table, {'return_table': table_work, 'decode': decoding,
                          'literal_excursion_sweeps': sum(durations),
                          'literal_excursion_gates': (m+15)*sum(durations),
                          'physical_state_stream_sha256': digest.hexdigest()}


def paid_score_clock(table):
    """Construct exact labels and clock by following the root return cycle."""
    cycle, current = [table.root], table.image[table.root]
    while current != table.root:
        cycle.append(current)
        current = table.image[current]
    scores, clocks = [0]*table.size, [0]*table.size
    remaining = 0
    for i in cycle:
        scores[i] = 1
    for i in reversed(cycle[1:]):
        remaining += table.durations[i]
        clocks[i] = -remaining
    return scores, clocks, {'root_return_edges_followed': len(cycle),
                           'root_elapsed': sum(table.durations[i] for i in cycle),
                           'root_observable': sum(table.observable[i] for i in cycle)}


def audit_width(m):
    inputs, table, construction = section_table(m)
    score, clock, label_work = paid_score_clock(table)
    paid_exact = verify(table, score, clock)
    expected = {'elapsed': label_work['root_elapsed'], 'observable': label_work['root_observable']}
    assert paid_exact['exact']['counts'] == expected
    # Deliberately retain small false-positive and noninvariance errors.
    delta = Fraction(1, 10000*sum(table.durations))
    perturbed = [s+(1 if i % 2 else -1)*delta for i, s in enumerate(score)]
    paid_robust = verify(table, perturbed, clock, 'dyadic')
    assert paid_robust['robust']['counts'] == expected
    reference = streaming_count(m+16)
    assert reference['status'] == 'verified'
    assert reference['period'] == expected['elapsed']
    assert reference['epsilon'] == expected['observable'] % 2
    features = [[1]+[int(x[i] == a) for i in range(m) for a in range(m)] for x in inputs]
    fitted = solve_linear(table, features, features, max_parameters=100)
    if fitted['status'] == 'certified':
        assert fitted['verification']['exact']['counts'] == expected
    return {'residual_width': m, 'physical_width': m+16, 'section_states': len(inputs),
            'complete_construction_work': construction,
            'paid_score_and_clock_construction': label_work,
            'paid_exact_control': paid_exact, 'paid_perturbed_robust_control': paid_robust,
            'independent_physical_counter': reference,
            'coordinate_feature_family': {
                'definition': 'constant and [x_i=a], all i, 0<=a<m; separate score/clock coefficients',
                'feature_evaluations': len(inputs)*(1+m*m),
                'features_per_family': 1+m*m, 'synthesis': fitted}}


def surviving_block_cycles():
    rows = []
    for n, bits, expected in ((32, (0, 1), ('canonical', 6, None)),
                              (48, (0, 0, 1), ('noncanonical', 1850, 869024)),
                              (48, (0, 1, 0), ('noncanonical', 963, 452502)),
                              (48, (0, 1, 1), ('noncanonical', 493, 231724))):
        member = construct_member(n, bits)
        result = canonical_membership(member['physical'], removed=16, max_return_steps=2000)
        assert result['normalization']['status'] == 'in_suspension'
        assert result['status'] == expected[0] and result['return_steps'] == expected[1]
        assert result.get('query_cycle_period') == expected[2]
        rows.append({'width': n, 'word': ''.join(map(str, bits)),
                     'member_construction': member, 'membership': result})
    canonical = streaming_count(48)
    assert canonical['period'] == 115198
    assert all(row['membership']['query_cycle_period'] > canonical['period'] for row in rows[1:])
    return {'queries': rows, 'independent_width_48_counter': canonical,
            'scope': 'Foreign periods use the proved first-return conjugacy; no full foreign physical lap was run.'}


def normalization_control():
    table = ReturnTable((1, 0, 2), (467, 467, 467), (1, 2, 1))
    rows = {mode: verify(table, (1, 1, 0), (0, -167, 0), mode)
            for mode in ('exact', 'dyadic', 'unit')}
    assert rows['exact']['robust']['canonical_certified']
    assert not rows['dyadic']['robust']['canonical_certified']
    assert not rows['unit']['robust']['canonical_certified']
    # Dyadic loss needs a margin: with a smaller endpoint error it passes too.
    margin = verify(table, (1, 1, 0), (0, -267, 0), 'dyadic')
    assert margin['robust']['canonical_certified']
    return {'endpoint_error_300': rows, 'dyadic_endpoint_error_200': margin}


def main():
    directory = Path(__file__).resolve().parent
    result = {'statement': 'Weighted return losses exactly contract physical clock losses.',
              'normalization_control': normalization_control(),
              'Snaperz_sections': [audit_width(m) for m in range(1, 7)],
              'surviving_block_cycles': surviving_block_cycles(),
              'limits': ['All section tables and moment matrices are explicitly enumerated.',
                         'Paid positive controls construct root labels by return-cycle traversal.',
                         'The coordinate-family exclusions are finite and certificate-specific.',
                         'No subexponential constructor or canonical period bound follows.']}
    sources = ('weighted_return_scores.py', 'weighted_return_score_audit.py',
               'test_weighted_return_scores.py', 'invariant_score_counter.py',
               'robust_root_isolation.py', 'algebraic_membership.py',
               'approximate_potential.py', 'return_cubic_invariants.py', 'return_program_search.py',
               'arithmetic_return_family.py', 'canonical_membership.py', 'joint_counter_collisions.py',
               'scalar_counter.py', 'snaperz.py')
    result['source_sha256'] = {name: sha256((directory/name).read_bytes()).hexdigest() for name in sources}
    target = directory/'results/weighted-return-scores.json'
    target.write_text(json.dumps(record(result), indent=2)+'\n')
    print(json.dumps({'output': str(target),
                      'section_states': sum(row['section_states'] for row in result['Snaperz_sections']),
                      'physical_excursions': sum(row['complete_construction_work']['literal_excursion_sweeps']
                                                 for row in result['Snaperz_sections']),
                      'coordinate_family_certified_widths': [row['physical_width']
                          for row in result['Snaperz_sections']
                          if row['coordinate_feature_family']['synthesis']['status'] == 'certified']}, indent=2))


if __name__ == '__main__':
    main()
