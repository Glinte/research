"""Literal and symbolic checks for quadratic invariant-score counting."""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path
from random import Random

from algebraic_membership import Automaton, evaluate_word, generic_pair, root_only_model, sum_model
from algebraic_membership_audit import polynomial_summary, record
from binary_sweep_transducer import encode_catalan
from invariant_score_counter import compile_invariant_score, solve_invariant_family
from local_score_obstruction import normalized_clock_obstruction, sector_score_model
from potential_counter import affine_span, constant_model, substitute_model, unary_occupancy_family
from robust_root_audit import paid_models, scaled
from robust_root_isolation import compile_robust_certificate
from snaperz import states, sweep


CHECK_KEYS = ('invariance', 'root_value', 'clock_residual', 'squared_cardinality', 'squared_terminal_count')


def direct_statistics(width, score, clock):
    domain = list(states(width))
    ss = {x: evaluate_word(score, encode_catalan(x)) for x in domain}
    hh = {x: evaluate_word(clock, encode_catalan(x)) for x in domain}
    root = (width,)+(0,)*(width-1)
    return {'invariance': sum((ss[sweep(x)]-ss[x])**2 for x in domain),
            'root_value': ss[root],
            'clock_residual': sum((hh[sweep(x)]-hh[x]-ss[x])**2 for x in domain if x != root),
            'squared_cardinality': sum(value*value for value in ss.values()),
            'squared_terminal_count': sum(x[-1]*ss[x]**2 for x in domain)}


def compare(width, score, clock, symbolic=False):
    result = compile_invariant_score(width, score, clock)
    literal = direct_statistics(width, score, clock)
    for key in CHECK_KEYS:
        assert result[key] == literal[key], (width, key)
    return {'width': width, 'score_dimension': score.dimension, 'clock_dimension': clock.dimension,
            'statistics': {key: polynomial_summary(result[key]) if symbolic else result[key] for key in CHECK_KEYS},
            'compiler_work': result['work'], 'literal_states': len(list(states(width)))}


def uniform_synthesis(width, offset=0):
    score = affine_span([sector_score_model(), root_only_model()], offset=constant_model(offset))
    clock = unary_occupancy_family(width)
    result = solve_invariant_family(width, score, clock)
    result['feature_constructor_orbit_sweeps'] = 0
    if result['canonical_counts'] is not None:
        s = substitute_model(score, result['score_parameters'])
        h = substitute_model(clock, result['clock_parameters'])
        old = compile_robust_certificate(width, s, h)
        result['fully_approximate_control'] = {
            'booleanity': old['booleanity'], 'canonical_certified': old['canonical_certified'],
            'cubic_cardinality': old['cubic_cardinality'], 'raw_cardinality': old['raw_cardinality']}
    return result


def paid_foreign_score_control():
    indicator, clock, orbit = paid_models(4)
    score = sum_model(scaled(indicator, Fraction(2, 3)), constant_model(Fraction(1, 3)))
    result = compile_invariant_score(4, score, clock)
    assert result['clock_residual'] == Fraction(8, 9)
    assert result['squared_cardinality'] == Fraction(62, 9)
    assert result['canonical_counts']['period'] == 6
    return {'result': result, 'constructor_orbit_sweeps': len(orbit),
            'purpose': 'Nearest-integer rounding gives seven; the certified floor gives six',
            'uniform_constructor': False}


def abstract_cycle_controls(samples=200):
    rng = Random(20261109)
    positive = comparisons = fixed_foreign = 0
    for trial in range(samples):
        lengths = [rng.randrange(1, 9) for _ in range(rng.randrange(2, 7))]
        fixed_foreign += int(1 in lengths[1:])
        image, scores, clocks, observable = [], [], [], []
        start = 0
        for index, length in enumerate(lengths):
            value = Fraction(1) if index == 0 else Fraction(rng.randrange(-2, 3), 16 if trial % 2 else 3)
            for t in range(length):
                image.append(start+(t+1) % length)
                scores.append(value)
                clock = Fraction(0 if t == 0 else t-length) if index == 0 else Fraction(0)
                clocks.append(clock+Fraction(rng.randrange(-1, 2), 64 if trial % 2 else 3))
                observable.append(rng.randrange(2))
            start += length
        residual = sum((clocks[image[x]]-clocks[x]-scores[x])**2 for x in range(1, start))
        readout = sum(value*value for value in scores)
        terminal = sum(value*value*w for value, w in zip(scores, observable))
        p, v = lengths[0], sum(observable[:lengths[0]])
        assert 0 <= readout-p <= residual
        assert 0 <= terminal-v <= residual
        if residual < 1:
            assert readout//1 == p and terminal//1 == v
            positive += 1
        comparisons += start
    return {'cases': samples, 'literal_states': comparisons,
            'certified_cases': positive, 'cases_with_foreign_fixed_points': fixed_foreign}


def normalized_projection_controls(max_dimension=8):
    # At value one at zero, the optimum is the normalized degree truncation.
    from local_score_obstruction import projected_cube_score
    rows = []
    for r in range(1, max_dimension+1):
        for k in range(r+1):
            origin = projected_cube_score((0,)*r, k)
            error = sum((projected_cube_score(bits, k)/origin)**2
                        for bits in product((0, 1), repeat=r) if any(bits))
            bound = normalized_clock_obstruction(2*r+4, k)
            assert error == bound['clock_residual_floor']
            rows.append({**bound, 'restricted_normalized_error': error})
    return rows


def audit():
    rng = Random(913)
    def random_model(dimension):
        matrices = tuple([{j: Fraction(rng.randrange(-2, 3), 3) for j in range(dimension)}
                          for _ in range(dimension)] for _ in range(2))
        return Automaton(matrices, {0: 1}, {i: 1 for i in range(dimension)})
    numeric = [compare(n, random_model(d), random_model(e))
               for d, e in ((1, 2), (2, 1), (2, 2)) for n in range(1, 6)]
    symbolic = [compare(n, *generic_pair(d, e), symbolic=True)
                for n, d, e in ((2, 1, 1), (2, 1, 2), (3, 1, 1))]
    return {'theorem': 'Invariant normalized scores and clock residual below one give exact squared-moment floors',
            'rational_compiler_controls': numeric, 'symbolic_compiler_controls': symbolic,
            'uniform_joint_synthesis': [uniform_synthesis(n, offset) for n, offset in
                                        ((2, 0), (4, 0), (4, Fraction(1, 5)), (6, 0))],
            'paid_floor_vs_rounding_control': paid_foreign_score_control(),
            'abstract_cycle_controls': abstract_cycle_controls(),
            'normalized_cube_controls': normalized_projection_controls(),
            'large_width_local_clock_bounds': [normalized_clock_obstruction(n, k)
                                               for n, k in ((100, 2), (1000, 10), (10000, 20))],
            'limitations': ['Uniform feasible features for every width remain unknown',
                           'Exact invariance is required; this does not replace the fully approximate certificate',
                           'Local-score bounds do not apply to arbitrary global features or automata']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    result = audit()
    args.output.write_text(json.dumps(record(result), indent=2)+'\n')
    print('Saved invariant-score audit:', args.output)
