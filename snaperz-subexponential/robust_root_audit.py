"""Independent robust-certificate checks and conditional synthesis controls."""

from fractions import Fraction
import json
from math import isqrt
from pathlib import Path
from random import Random

from algebraic_membership import (
    Automaton, Poly, color_family, evaluate_word, generic_pair, root_only_model,
    sum_model, trie_model, weighted_trie,
)
from algebraic_membership_audit import polynomial_summary, record
from approximate_potential import nearest_integer
from binary_sweep_transducer import encode_catalan
from pair_charge_clock import phase_trade
from pair_marginal_obstruction import canonical_cycle
from potential_counter import affine_span, compile_potential, constant_model, substitute_model, unary_occupancy_family
from robust_root_isolation import compile_robust_certificate, loss_certificate, solve_clock_family
from robust_root_synthesis import compile_reduced_problem, instantiate_reduced_problem
from snaperz import catalan_number, states, sweep


CHECK_KEYS = ('booleanity', 'invariance', 'root_value', 'clock_residual', 'combined_loss',
              'cubic_cardinality', 'cubic_terminal_count', 'optimal_root_flux')


def direct_statistics(image, scores, potentials, observable, root=0):
    b = sum(s*s*(s-1)**2 for s in scores)
    i = sum((scores[image[x]]-scores[x])**2 for x in range(len(scores)))
    j = sum((potentials[image[x]]-potentials[x]-scores[x])**2
            for x in range(len(scores)) if x != root)
    cubic = [3*s*s-2*s*s*s for s in scores]
    return {'booleanity': b, 'invariance': i, 'root_value': scores[root],
            'clock_residual': j, 'combined_loss': b+i+j+(scores[root]-1)**2,
            'cubic_cardinality': sum(cubic),
            'cubic_terminal_count': sum(x*y for x, y in zip(observable, cubic)),
            'optimal_root_flux': scores[root]+potentials[root]-potentials[image[root]]}


def direct_certificate(width, score, potential):
    if not 1 <= width <= 6:
        raise ValueError('literal comparison capped at width six')
    domain = list(states(width))
    indices = {x: i for i, x in enumerate(domain)}
    scores = [evaluate_word(score, encode_catalan(x)) for x in domain]
    potentials = [evaluate_word(potential, encode_catalan(x)) for x in domain]
    image = [indices[sweep(x)] for x in domain]
    return direct_statistics(image, scores, potentials, [x[-1] for x in domain],
                             indices[(width,)+(0,)*(width-1)])


def compare(width, score, potential, symbolic=False):
    compiled = compile_robust_certificate(width, score, potential)
    direct = direct_certificate(width, score, potential)
    for key in CHECK_KEYS:
        assert compiled[key] == direct[key], (width, key)
    return {'width': width, 'score_dimension': score.dimension, 'potential_dimension': potential.dimension,
            'values': {key: polynomial_summary(compiled[key]) if symbolic else compiled[key] for key in CHECK_KEYS},
            'compiler_work': compiled['work'], 'enumerated_comparison_states': catalan_number(width)}


def abstract_cycle_checks(samples=200):
    rng = Random(20261108)
    passed = foreign_fixed_cases = checked_states = 0
    for trial in range(samples):
        size = rng.randrange(2, 41)
        lengths, remaining = [], size
        while remaining:
            length = rng.randrange(1, remaining+1)
            lengths.append(length)
            remaining -= length
        p = lengths[0]
        image, offset = [], 0
        for length in lengths:
            image.extend(offset+(j+1) % length for j in range(length))
            offset += length
        foreign_fixed_cases += 1 in lengths[1:]
        observable = [rng.randrange(2) for _ in range(size)]
        if trial % 2 == 0:
            epsilon = Fraction(1, 16*(isqrt(size)+1))
            scores = [int(i < p)+epsilon for i in range(size)]
            potentials = [0]+[i-p for i in range(1, p)]+[0]*(size-p)
            potentials[0] += Fraction(1, 8)
        else:
            scores = [Fraction(rng.randrange(-2, 7), 4) for _ in range(size)]
            potentials = [Fraction(rng.randrange(-10, 11), 3) for _ in range(size)]
        row = direct_statistics(image, scores, potentials, observable)
        certificate = loss_certificate(*(row[key] for key in ('booleanity', 'invariance', 'root_value', 'clock_residual')))
        if certificate['canonical_certified']:
            assert all((s > Fraction(1, 2)) == (i < p) for i, s in enumerate(scores))
            assert nearest_integer(row['cubic_cardinality']) == p
            assert nearest_integer(row['cubic_terminal_count']) == sum(observable[:p])
            assert abs(row['cubic_cardinality']-p) <= certificate['count_error_bound']
            assert abs(row['cubic_terminal_count']-sum(observable[:p])) <= certificate['count_error_bound']
            passed += 1
        checked_states += size
    return {'cases': samples, 'certified_cases': passed, 'foreign_fixed_point_cases': foreign_fixed_cases,
            'literal_states': checked_states, 'seed': 20261108,
            'minimum_foreign_cycle_length_used': 1}


def paid_models(width):
    orbit = canonical_cycle(width, cap=10000)
    p = len(orbit)
    words = [encode_catalan(x) for x in orbit]
    score = trie_model(words)
    potential = weighted_trie({word: 0 if i == 0 else i-p for i, word in enumerate(words)})
    return score, potential, orbit


def scaled(model, factor):
    return Automaton(model.matrices, model.alpha, {i: factor*v for i, v in model.beta.items()})


def perturbed_control(width):
    score, potential, orbit = paid_models(width)
    size = catalan_number(width)
    ceiling_root = isqrt(size)
    ceiling_root += ceiling_root*ceiling_root < size
    epsilon = Fraction(1, 16*ceiling_root)
    score = sum_model(score, constant_model(epsilon))
    potential = sum_model(potential, scaled(root_only_model(), Fraction(1, 8)))
    result = compile_robust_certificate(width, score, potential)
    old = compile_potential(width, potential)
    assert result['canonical_certified'] and result['certificate']['combined_budget_certified']
    p, v = len(orbit), sum(x[-1] for x in orbit)
    assert result['canonical_counts']['period'] == p
    assert result['canonical_counts']['terminal_one_visits'] == v
    assert old['loss'] == Fraction(1, 32)
    if width >= 5:
        assert size*old['loss'] >= 1
    if width == 12:
        assert nearest_integer(result['raw_cardinality']) != p
    return {'width': width, 'epsilon': epsilon, 'result': result,
            'old_potential_loss': old['loss'], 'old_membership_energy_test': size*old['loss'] < 1,
            'old_compiler_work': old['work'],
            'constructor_work': {'orbit_sweeps': p, 'orbit_gates': p*(width-1), 'encoded_bits': 2*width*p},
            'fast_constructor': False}


def unary_clock_control(width):
    score, _, orbit = paid_models(width)
    result = solve_clock_family(width, score, unary_occupancy_family(width))
    if result['canonical_counts'] is not None:
        assert result['canonical_counts']['period'] == len(orbit)
        assert result['canonical_counts']['terminal_one_visits'] == sum(x[-1] for x in orbit)
    return {**result, 'score_constructor_orbit_sweeps': len(orbit),
            'clock_family_constructor_orbit_sweeps': 0, 'fast_score_constructor': False}


def countercontrols():
    score, potential, orbit = paid_models(4)
    wrong_background = sum_model(scaled(score, Fraction(4, 5)), constant_model(Fraction(1, 5)))
    cases = [('root_only', root_only_model(), constant_model(0), 'invariance'),
             ('whole_domain', constant_model(1), constant_model(0), 'clock_isolation'),
             ('empty', constant_model(0), constant_model(0), 'root_acceptance'),
             ('large_boolean_error', wrong_background, potential, 'booleanity')]
    rows = []
    for name, s, h, failed in cases:
        result = compile_robust_certificate(4, s, h)
        assert not result['canonical_certified'] and result['canonical_counts'] is None
        assert not result['certificate']['checks'][failed]
        if name == 'large_boolean_error':
            assert all(result['certificate']['checks'][key]
                       for key in ('invariance', 'root_acceptance', 'clock_isolation'))
            assert nearest_integer(result['cubic_cardinality']) == 7 != len(orbit)
        rows.append({'name': name, 'failed_check': failed, 'result': result})
    return rows


def reduced_controls():
    canonical, _, orbit = paid_models(4)
    clock = unary_occupancy_family(4)
    rows = []
    for features, values in (([canonical], [[0], [Fraction(19, 20)], [1], [Fraction(21, 20)]]),
                             ([canonical, constant_model()], [[1, 0], [1, Fraction(1, 100)], [0, 1], [Fraction(1, 2), 0]])):
        family = affine_span(features)
        problem = compile_reduced_problem(4, family, clock)
        checks = []
        for point in values:
            instantiated = instantiate_reduced_problem(problem, family, clock, point)
            numeric = solve_clock_family(4, substitute_model(family, point), clock)
            assert instantiated['result']['clock_residual'] == numeric['minimum_clock_loss']
            assert instantiated['clock_parameters'] == numeric['parameters']
            checks.append({'score_parameters': point,
                           'minimum_clock_loss': numeric['minimum_clock_loss'],
                           'canonical_counts': numeric['canonical_counts']})
        rows.append({'problem': problem, 'independent_instantiations': checks,
                     'score_constructor_orbit_sweeps': len(orbit), 'clock_constructor_orbit_sweeps': 0})
    color = compile_reduced_problem(4, color_family(Poly.variable(1, 0)), clock)
    assert color['unconstrained_clock_lower_bound']['minimum'] == Fraction(95, 17)
    assert color['unconstrained_clock_lower_bound']['excludes_entire_certificate_family']
    return {'paid_canonical_families': rows,
            'uniform_color_family': {'problem': color, 'constructor_orbit_sweeps': 0}}


def audit():
    rng = Random(20261108)
    numeric = []
    for score_dimension, clock_dimension in ((1, 2), (2, 1), (2, 3)):
        for sample in range(3):
            def model(d):
                def weight():
                    return Fraction(rng.randrange(-2, 3), 2)
                return Automaton(tuple([{j: weight() for j in range(d)} for _ in range(d)] for _ in range(2)),
                                 {j: weight() for j in range(d)}, {j: weight() for j in range(d)})
            score, potential = model(score_dimension), model(clock_dimension)
            numeric.extend(compare(n, score, potential) for n in range(1, 6))
    symbolic = [compare(n, *generic_pair(d, e), symbolic=True) for n, d, e in ((3, 1, 1), (2, 1, 2), (2, 2, 1))]
    trade = phase_trade()
    tails = [sum(d for t, d in trade if t > s) for s in range(max(t for t, _ in trade))]
    assert sum(tails) == 4 and sum(c*c for c in tails) == 22404
    return record({
        'theorem': 'Fixed global score and clock errors certify canonical counts by a cubic readout; linear clock parameters can be eliminated before nonlinear score search',
        'signed_rational_controls': numeric, 'symbolic_controls': symbolic,
        'abstract_cycle_checks': abstract_cycle_checks(),
        'paid_perturbed_controls': [perturbed_control(n) for n in (2, 4, 5, 8, 12)],
        'conditional_unary_clock_synthesis': [unary_clock_control(n) for n in range(1, 6)],
        'reduced_parameter_controls': reduced_controls(), 'countercontrols': countercontrols(),
        'pair_clock_floor': {'time_moment': 4, 'tail_squared_norm': 22404, 'exact_score_clock_loss_floor': Fraction(4, 5601),
                             'excludes_new_budget': False},
        'limits': 'No uniform score-feature constructor and no general multivariate real-feasibility solver. Canonical controls pay for source orbits. The uniform color family is excluded without orbit labels.'})


if __name__ == '__main__':
    import sys
    destination = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('results/robust-root-isolation.json')
    result = audit()
    destination.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'saved': str(destination), 'numeric_controls': len(result['signed_rational_controls']),
                      'symbolic_controls': len(result['symbolic_controls']),
                      'cycle_checks': result['abstract_cycle_checks']}, sort_keys=True))
