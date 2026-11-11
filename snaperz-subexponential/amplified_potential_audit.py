"""Audit symmetric moments, certified amplification, and paid controls."""

from fractions import Fraction
import hashlib
import json
from pathlib import Path
from random import Random

from algebraic_membership import (
    Automaton, Work, evaluate_word, moment, root_only_model, sum_model, weighted_trie,
)
from algebraic_membership_audit import record
from amplified_potential import count_from_potential, sharpening_plan
from binary_sweep_transducer import encode_catalan
from pair_marginal_obstruction import canonical_cycle
from potential_counter import constant_model
from snaperz import catalan_number, states
from symmetric_moments import polynomial_sums


def evaluate_polynomial(coefficients, value):
    result = 0
    for coefficient in reversed(coefficients):
        result = result*value+coefficient
    return result


def literal_sums(width, model, coefficients):
    total = terminal = 0
    count = 0
    for state in states(width):
        value = evaluate_word(model, encode_catalan(state))
        output = evaluate_polynomial(coefficients, value)
        total += output
        terminal += state[-1]*output
        count += 1
    return total, terminal, count


def moment_controls():
    rng = Random(20261108)
    rows = []
    for dimension in (1, 2, 3):
        def weight():
            return Fraction(rng.randrange(-2, 3), 2)
        model = Automaton(tuple([{j: weight() for j in range(dimension)}
                                 for _ in range(dimension)] for _ in range(2)),
                          {j: weight() for j in range(dimension)},
                          {j: weight() for j in range(dimension)})
        for width in (1, 2, 4):
            for degree in range(5):
                coefficients = [0]*degree+[1]
                result = polynomial_sums(width, model, coefficients)
                literal, terminal, count = literal_sums(width, model, coefficients)
                ordered_work = Work(2000000)
                ordered = moment(width, model, degree, ordered_work)
                ordered_terminal = moment(width, model, degree, ordered_work, terminal=True)
                assert result['sum'] == literal == ordered
                assert result['terminal_sum'] == terminal == ordered_terminal
                rows.append({'width': width, 'dimension': dimension, 'degree': degree,
                             'sum': literal, 'terminal_sum': terminal,
                             'symmetric_work': result['work'], 'ordered_work': ordered_work.record(),
                             'enumerated_comparison_states': count})
    return rows


def paid_quadratic_potential(width, delta=Fraction(1, 4)):
    orbit = canonical_cycle(width, cap=10000)
    p = len(orbit)
    if p < 2:
        raise ValueError('nontrivial canonical cycle required for this paid control')
    values, prefix = {encode_catalan(orbit[0]): 0}, Fraction(0)
    for t in range(1, p):
        j = t-1
        prefix += 1+Fraction(6*j*(p-j), p*(p*p-1))*delta
        values[encode_catalan(orbit[t])] = prefix-p-delta
    return weighted_trie(values), orbit


def paid_amplification_control(width):
    model, orbit = paid_quadratic_potential(width)
    result = count_from_potential(width, model, max_updates=2000000, max_multisets=250000)
    assert result['status'] == 'certified_amplified'
    assert not result['raw_rounding_certificate']['all_certified']
    p, v = len(orbit), sum(x[-1] for x in orbit)
    assert result['canonical_counts'] == {'period': p, 'terminal_one_visits': v,
                                          'epsilon': v % 2, 'pulses': (1+v % 2)*p-width+1}
    assert abs(result['aggregation']['sum']-p) < Fraction(1, 2)
    assert abs(result['aggregation']['terminal_sum']-v) < Fraction(1, 2)
    return {**result, 'constructor_work': {'orbit_sweeps': p, 'orbit_gates': p*(width-1),
                                          'encoded_bits': 2*width*p},
            'fast_constructor': False}


def large_moment_control(width=30, degree=101):
    # On balanced words this signed two-state model is 2^n-3^n.
    model = Automaton(([{0: 2}, {1: 1}], [{0: 1}, {1: 3}]),
                      {0: 1, 1: 1}, {0: 1, 1: -1})
    result = polynomial_sums(width, model, [0]*degree+[1], max_updates=2000000)
    expected = catalan_number(width)*(2**width-3**width)**degree
    terminal_expected = catalan_number(width-1)*(2**width-3**width)**degree
    assert result['sum'] == expected and result['terminal_sum'] == terminal_expected
    return {'width': width, 'degree': degree, 'dimension': 2,
            'sum_magnitude_bits': abs(expected).bit_length(),
            'sum_sha256': hashlib.sha256(str(expected).encode()).hexdigest(),
            'work': result['work'], 'enumerated_states': 0}


def separated_language_control(width=20):
    # Known language: the single root word, not the canonical orbit.
    radius = Fraction(1, 8)
    root = root_only_model()
    signal = Automaton(root.matrices, root.alpha,
                       {i: (1-2*radius)*value for i, value in root.beta.items()})
    score = sum_model(constant_model(radius), signal)
    plan = sharpening_plan(catalan_number(width), radius)
    result = polynomial_sums(width, score, plan['coefficients'], max_updates=5000000)
    assert abs(result['sum']-1) < Fraction(1, 2)
    assert abs(result['terminal_sum']) < Fraction(1, 2)
    raw_sum = radius*catalan_number(width)+1-2*radius
    assert raw_sum > 1000000
    return {'width': width, 'dimension': score.dimension,
            'target': 'the single root state, not canonical membership',
            'true_cardinality': 1, 'true_terminal_count': 0,
            'raw_sum': raw_sum, 'amplifier': plan, 'aggregation': result,
            'enumerated_states': 0, 'constructor_orbit_sweeps': 0}


def constant_controls():
    rows = []
    width, radius = 50, Fraction(1, 16)
    plan = sharpening_plan(catalan_number(width), radius)
    for value, target in ((-radius, 0), (radius, 0), (1-radius, 1), (1+radius, 1)):
        result = polynomial_sums(width, constant_model(value), plan['coefficients'], max_updates=2000000)
        p, v = target*catalan_number(width), target*catalan_number(width-1)
        assert abs(result['sum']-p) < Fraction(1, 2)
        assert abs(result['terminal_sum']-v) < Fraction(1, 2)
        rows.append({'width': width, 'score': value, 'target': target,
                     'amplifier_degree': plan['degree'],
                     'aggregate_error_squared': plan['aggregate_error_squared'],
                     'work': result['work'], 'enumerated_states': 0})
    return rows


def audit():
    return record({
        'theorem': 'A supplied o(n)-state potential with fixed-gap loss E<=c/C_n, c<1, admits subexponential exact counting by polynomial amplification and symmetric moments',
        'moment_controls': moment_controls(),
        'large_moment_control': large_moment_control(),
        'separated_language_control': separated_language_control(),
        'constant_interval_controls': constant_controls(),
        'paid_canonical_controls': [paid_amplification_control(n) for n in (4, 8)],
        'limits': 'No uniform canonical model constructor and no general nonlinear real-feasibility implementation. Successful canonical controls pay for their full source orbits. Degree, multiset, and operation caps are inconclusive.'})


if __name__ == '__main__':
    import sys
    destination = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('results/amplified-potential-counting.json')
    result = audit()
    destination.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'saved': str(destination), 'moment_controls': len(result['moment_controls']),
                      'canonical_controls': len(result['paid_canonical_controls']),
                      'large_moment_multisets': result['large_moment_control']['work']['constructed_multisets']},
                     sort_keys=True))
