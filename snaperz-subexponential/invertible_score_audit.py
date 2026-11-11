"""Proof controls for the uniform invertible-score obstruction."""

from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

from algebraic_membership import evaluate_word
from algebraic_membership_audit import record
from binary_sweep_transducer import encode_catalan
from invertible_score_obstruction import (
    _Partition, amplify_sweep_edge, finite_group_partition_audit, indexed_state, is_ballot,
    positive_height_context, reversible_padding, verify_partition_record,
)
from local_score_obstruction import sector_score_model
from matrix_spectral_controls import block_diagonal, characteristic, identity, multiply, rational_rank
from snaperz import catalan_number, states, sweep
from uniform_spectral_obstruction import BinaryGeneralLinear


def inverse(matrix):
    n = len(matrix)
    rows = [[Fraction(value) for value in left+right] for left, right in zip(matrix, identity(n))]
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        if pivot is None:
            raise ValueError('invertible matrix required')
        rows[i], rows[pivot] = rows[pivot], rows[i]
        scale = rows[i][i]
        rows[i] = [value/scale for value in rows[i]]
        for j in range(n):
            if j != i:
                scale = rows[j][i]
                rows[j] = [a-scale*b for a, b in zip(rows[j], rows[i])]
    return tuple(tuple(row[n:]) for row in rows)


@lru_cache(maxsize=512)
def power(matrix, exponent):
    if exponent < 0:
        return power(inverse(matrix), -exponent)
    result = identity(len(matrix))
    while exponent:
        if exponent & 1:
            result = multiply(result, matrix)
        matrix = multiply(matrix, matrix)
        exponent //= 2
    return result


def tensor(left, right):
    return tuple(tuple(a*b for a in row_left for b in row_right)
                 for row_left in left for row_right in right)


def word(u, v, state):
    result = identity(len(u))
    for value in state:
        result = multiply(multiply(result, power(u, value)), v)
    return result


def context_controls():
    contexts = [()]+[x for n in range(1, 4) for x in states(n)]
    cases = gates = 0
    representatives = []
    for height in range(5):
        for left, right in product(contexts, repeat=2):
            for m, n, length in ((2, 2, 3), (3, 4, 5), (5, 3, 4)):
                result = positive_height_context(left, right, height, m, n, length)
                cases += 1
                gates += result['work']['forward_gates']+result['work']['inverse_gates']
                if left == (2, 0) and right == (1, 1) and m == 3:
                    representatives.append(result)
    return {'cases': cases, 'literal_gate_evaluations': gates, 'representatives': representatives}


def recurrence_control():
    u, v = ((1, 1), (0, 1)), ((2, 0), (1, 1))
    context = positive_height_context((2, 0), (1, 1), 2, 3, 4, 5)
    pu, py, pv, pz = [word(u, v, context[key]) for key in
                       ('prefix_predecessor', 'prefix_image', 'suffix_predecessor', 'suffix_image')]
    tail = power(v, context['height'])
    readout = lambda a: a[0][1]+a[0][0]*a[1][0]
    base = tensor(u, v)
    coefficients = characteristic(block_diagonal((base, tensor(base, base))))
    degree = len(coefficients)-1
    commutator = multiply(multiply(multiply(inverse(u), v), u), inverse(v))

    def difference(t):
        x = multiply(power(u, t), power(v, t))
        y = multiply(multiply(power(u, t), commutator), power(v, t))
        left = multiply(multiply(multiply(pu, x), pv), tail)
        right = multiply(multiply(multiply(py, y), pz), tail)
        return readout(left)-readout(right)

    values = {t: difference(t) for t in range(-6, degree+5)}
    for t in range(-6, 5):
        assert sum(c*values[t+degree-j] for j, c in enumerate(coefficients)) == 0
    assert coefficients[-1] != 0
    example = multiply(u, v)
    conjugate = multiply(multiply(u, example), inverse(u))
    assert readout(example) != readout(conjugate)
    assert word(u, v, context['prefix_image']) == multiply(
        multiply(power(u, context['height']), word(u, v, context['left'])),
        multiply(power(u, context['left_padding']), power(v, context['left_padding'])))
    return {'matrix_u': u, 'matrix_v': v, 'readout': 'M01 + M00*M10',
            'recurrence_degree': degree, 'recurrence_coefficients': coefficients,
            'checked_start_indices': list(range(-6, 5)), 'difference_at_zero': values[0],
            'conjugate_readout_values': [readout(example), readout(conjugate)],
            'scope': 'Checks the invertible recurrence and context formula; this readout is not claimed invariant'}


def verify_group_certificate(result):
    if result['status'] != 'complete':
        raise ValueError('incomplete finite-group audit cannot certify all ordered pairs')
    group = BinaryGeneralLinear(3)
    lookup = {matrix: i for i, matrix in enumerate(group.matrices)}
    covered, edges = set(), 0
    for item in result['classes']:
        u, v = lookup[tuple(item['u'])], lookup[tuple(item['v'])]
        orbit = {(group.conjugate(h, u), group.conjugate(h, v)) for h in range(len(group.matrices))}
        assert len(orbit) == item['simultaneous_conjugacy_class_size']
        assert covered.isdisjoint(orbit)
        covered.update(orbit)
        edges += verify_partition_record(group, item)['verified_forest_edges']
    assert len(covered) == len(group.matrices)**2 == result['complete_ordered_pairs']
    return {'ordered_pairs_verified': len(covered), 'literal_forest_edges_replayed': edges,
            'full_catalan_domains_enumerated_by_verifier': 0}


def finite_validation_counterexample(group_result, nonconstant=False):
    group = BinaryGeneralLinear(3)
    lookup = {matrix: i for i, matrix in enumerate(group.matrices)}
    if nonconstant:
        item = next(x for x in group_result['classes']
                    if tuple(x['u']) == (5, 2, 1) and tuple(x['v']) == (3, 4, 1))
        cutoff = 7
    else:
        item = max(group_result['classes'], key=lambda x: x['completion_width'])
        cutoff = item['completion_width']-1
    offset = sum(catalan_number(n) for n in range(1, cutoff+1))
    u, v = lookup[tuple(item['u'])], lookup[tuple(item['v'])]
    partition = _Partition(len(group.matrices))
    for index in item['spanning_sweep_edge_indices']:
        if index >= offset:
            break
        x = indexed_state(index, cutoff)
        partition.join(group.word(u, v, x), group.word(u, v, sweep(x)))
    future = [index for index in item['spanning_sweep_edge_indices'] if index >= offset]
    first = indexed_state(future[0], item['completion_width'])
    representative = group.word(u, v, (4, 0, 0, 0) if nonconstant else first)
    accepted = {a for a in range(len(group.matrices)) if partition.find(a) == partition.find(representative)}
    witness = next(x for index in future for x in [indexed_state(index, item['completion_width'])]
                   if (group.word(u, v, x) in accepted) != (group.word(u, v, sweep(x)) in accepted))
    truth = [0]*512
    for a in accepted:
        packed = sum(row << (3*i) for i, row in enumerate(group.matrices[a]))
        truth[packed] = 1
    coefficients = truth[:]
    for i in range(9):
        for mask in range(512):
            if mask >> i & 1:
                coefficients[mask] ^= coefficients[mask ^ (1 << i)]
    monomials = [mask for mask, coefficient in enumerate(coefficients) if coefficient]
    for packed in range(512):
        assert sum(packed & mask == mask for mask in monomials) % 2 == truth[packed]
    checked, populations = 0, []
    for n in range(1, cutoff+1):
        positive = 0
        for x in states(n):
            assert (group.word(u, v, x) in accepted) == (group.word(u, v, sweep(x)) in accepted)
            checked += 1
            positive += group.word(u, v, x) in accepted
        populations.append({'width': n, 'states': catalan_number(n), 'positive_readouts': positive})
    if nonconstant:
        assert any(0 < row['positive_readouts'] < row['states'] for row in populations)
    nonclass = next((a, h, group.conjugate(h, a)) for a in range(168) for h in range(168)
                    if (a in accepted) != (group.conjugate(h, a) in accepted))
    return {'u': group.matrices[u], 'v': group.matrices[v],
            'polynomial_field': 'F2', 'matrix_entry_order': 'row-major, bit 3*i+j',
            'readout_monomial_masks': monomials,
            'readout_degree': max(mask.bit_count() for mask in monomials),
            'accepted_group_indices': sorted(accepted),
            'invariance_verified_through_width': cutoff, 'literal_states_checked': checked,
            'validated_readout_populations': populations,
            'failure_width': len(witness), 'failure_state': witness, 'failure_image': sweep(witness),
            'before_readout': int(group.word(u, v, witness) in accepted),
            'after_readout': int(group.word(u, v, sweep(witness)) in accepted),
            'scope': 'A finite invariance check only; no canonical-classification or clock certificate is claimed',
            'nonclass_witness_group_indices': nonclass}


def singular_control():
    model = sector_score_model()
    matrices = [tuple(tuple(row.get(j, 0) for j in range(model.dimension)) for row in matrix)
                for matrix in model.matrices]
    ranks = [rational_rank(matrix) for matrix in matrices]
    rows = []
    for n in (4, 6, 8):
        values = []
        for x in states(n):
            before = evaluate_word(model, encode_catalan(x))
            assert evaluate_word(model, encode_catalan(sweep(x))) == before
            values.append(before)
        rows.append({'width': n, 'states': len(values), 'accepted': sum(values), 'distinct_readouts': sorted(set(values))})
    assert all(rank < model.dimension for rank in ranks)
    return {'dimension': model.dimension, 'zero_and_one_matrix_ranks': ranks, 'rows': rows}


def decode_positive_word(matrix):
    """Small audit decoder; no claim of polynomial cost in integer bit length."""
    rows = [list(row) for row in matrix]
    reverse = []
    while tuple(map(tuple, rows)) != identity(2):
        if len(reverse) >= 1000:
            raise ValueError('literal decoding cap; no readout conclusion')
        if all(row[1] >= row[0] for row in rows):
            for row in rows:
                row[1] -= row[0]
            reverse.append('1')
        elif all(row[0] >= row[1] for row in rows):
            for row in rows:
                row[0] -= row[1]
            reverse.append('0')
        else:
            raise ValueError('matrix outside the tested positive monoid')
    return ''.join(reversed(reverse))


def nonlinear_readout_control():
    u, v = ((1, 1), (0, 1)), ((1, 0), (1, 1))
    seen = {}
    for length in range(10):
        for letters in product('01', repeat=length):
            matrix = identity(2)
            for letter in letters:
                matrix = multiply(matrix, u if letter == '1' else v)
            text = ''.join(letters)
            assert matrix not in seen and decode_positive_word(matrix) == text
            seen[matrix] = text
    return {'u': u, 'v': v, 'distinct_words_verified': len(seen), 'maximum_word_length': 9,
            'scope': 'An arbitrary readout can decode and simulate; no efficient or polynomial readout is supplied'}


def recurrence_weight_controls():
    u, v = ((1, 1), (0, 1)), ((1, 0), (1, 1))
    examples = [('polynomial_n', ((1, 1), (0, 1)), (1, 0), (0, 1)),
                ('periodic_even', ((0, 1), (1, 0)), (1, 0), (1, 0)),
                ('exponential_2n', ((2,),), (1,), (1,))]
    rows = []
    alpha, beta = (1, 1), (0, 1)
    def evaluate(a, matrix, b):
        return sum(x*value*y for x, row in zip(a, matrix) for value, y in zip(row, b))
    for name, transition, left, right in examples:
        combined_u, combined_v = tensor(u, identity(len(transition))), tensor(v, transition)
        combined_alpha = tuple(a*b for a in alpha for b in left)
        combined_beta = tuple(a*b for a in beta for b in right)
        checked = 0
        inverse(combined_u)
        inverse(combined_v)
        for n in range(1, 6):
            coefficient = evaluate(left, power(transition, n), right)
            for x in states(n):
                assert evaluate(combined_alpha, word(combined_u, combined_v, x), combined_beta) == (
                    coefficient*evaluate(alpha, word(u, v, x), beta))
                checked += 1
        rows.append({'coefficient': name, 'lifted_dimension': len(combined_u),
                     'literal_word_comparisons': checked, 'both_lifted_transitions_invertible': True})
    return rows


def padding_controls(group_result):
    group = BinaryGeneralLinear(3)
    lookup = {matrix: i for i, matrix in enumerate(group.matrices)}
    rows = []
    for item in group_result['classes']:
        u, v = lookup[tuple(item['u'])], lookup[tuple(item['v'])]
        padding = reversible_padding(group, u, v)
        rows.append({'u': item['u'], 'v': item['v'],
                     'ordered_pairs_represented': item['simultaneous_conjugacy_class_size'],
                     **{key: value for key, value in padding.items() if key not in ('blocks', 'images')}})
    return {'pair_classes_checked': len(rows),
            'ordered_pairs_covered': sum(row['ordered_pairs_represented'] for row in rows),
            'maximum_padding_width': max(row['padding_width'] for row in rows), 'rows': rows}


def amplification_control(group_result):
    group = BinaryGeneralLinear(3)
    lookup = {matrix: i for i, matrix in enumerate(group.matrices)}
    counter = finite_validation_counterexample(group_result, nonconstant=True)
    u, v = lookup[tuple(counter['u'])], lookup[tuple(counter['v'])]
    state = tuple(counter['failure_state'])
    accepted = set(counter['accepted_group_indices'])
    padding = reversible_padding(group, u, v)
    scale = Fraction(1, 1000)
    literal = []
    for t in range(6):
        seen, loss = set(), Fraction(0)
        for bits in product((0, 1), repeat=t):
            example = amplify_sweep_edge(group, u, v, state, bits, padding)
            assert example['source'] not in seen
            seen.add(example['source'])
            before = scale*int(example['before_group_value'] in accepted)
            after = scale*int(example['after_group_value'] in accepted)
            loss += (after-before)**2
        assert loss == (1 << t)*scale*scale
        literal.append({'padding_blocks': t, 'width': len(state)+t*padding['padding_width'],
                        'distinct_literal_states': len(seen), 'squared_loss_on_family': loss})
    t = 0
    while (1 << t)*scale*scale < Fraction(1, 2):
        t += 1
    symbolic = [{'padding_blocks': count, 'width': len(state)+count*padding['padding_width'],
                 'proved_distinct_states': 1 << count, 'total_invariance_loss_lower_bound': (1 << count)*scale*scale,
                 'literal_family_states_enumerated': 0} for count in (t, 1000)]
    assert symbolic[0]['total_invariance_loss_lower_bound'] >= Fraction(1, 2)
    return {'base_state': state, 'readout_scale': scale,
            'root_width': padding['root_width'], 'commutator_order': padding['commutator_order'],
            'roots_per_padding_block': padding['roots_per_block'], 'padding_width': padding['padding_width'],
            'literal_family_controls': literal, 'symbolic_family_bounds': symbolic,
            'scope': 'Copies an invariance defect; no canonical score or fast canonical counter is claimed'}


def audit(group_result=None):
    group_result = finite_group_partition_audit() if group_result is None else group_result
    return {'theorem': 'Eventual all-width invariance of uniform invertible matrix products with arbitrary polynomial readout forces width-only scores',
            'positive_height_contexts': context_controls(), 'nonclass_recurrence_control': recurrence_control(),
            'finite_group_readout_partition': group_result,
            'finite_group_certificate_verification': verify_group_certificate(group_result),
            'finite_width_validation_counterexample': finite_validation_counterexample(group_result),
            'nonconstant_finite_width_control': finite_validation_counterexample(group_result, nonconstant=True),
            'width_coefficient_lifts': recurrence_weight_controls(),
            'finite_group_padding_controls': padding_controls(group_result),
            'exponential_error_amplification': amplification_control(group_result),
            'singular_transition_escape': singular_control(), 'nonpolynomial_readout_escape': nonlinear_readout_control(),
            'limitations': ['No claim for arbitrary width-dependent or position-dependent parameters',
                           'No claim for singular letter matrices or nonpolynomial readouts over infinite groups',
                           'Canonical-only or other promised-domain invariance does not meet the all-input hypothesis',
                           'No canonical-period growth assumption or general counting lower bound']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--group-certificate', type=Path,
                        help='reuse a saved finite-group audit after independently verifying every certificate')
    args = parser.parse_args()
    group_result = json.loads(args.group_certificate.read_text()) if args.group_certificate else None
    result = audit(group_result)
    args.output.write_text(json.dumps(record(result), indent=2)+'\n')
    print('Saved invertible-score audit:', args.output)
