"""Fixed-budget score/clock certificates and exact conditional synthesis.

All losses are unnormalized global sums. A failed sufficient certificate
does not prove that the threshold score is noncanonical.
"""

from fractions import Fraction

from algebraic_membership import Poly, Work, correlation, evaluate_word, moment
from approximate_potential import nearest_integer
from potential_counter import _counts, _quadratic_minimum, power_correlation, substitute_model


BOOLEAN_BUDGET = Fraction(9, 256)
INVARIANCE_BUDGET = Fraction(1, 2)
SCORE_RADIUS = Fraction(1, 4)


def _score_statistics(width, score, work):
    moments = {k: moment(width, score, k, work) for k in range(1, 5)}
    terminals = {k: moment(width, score, k, work, terminal=True) for k in range(1, 4)}
    cross = correlation(width, score, work)
    at_root = evaluate_word(score, '1'*width+'0'*width, work)
    return {'booleanity': moments[4]-2*moments[3]+moments[2],
            'invariance': 2*(moments[2]-cross), 'root_value': at_root,
            'moments': moments, 'terminal_moments': terminals,
            'cubic_cardinality': 3*moments[2]-2*moments[3],
            'cubic_terminal_count': 3*terminals[2]-2*terminals[3],
            'raw_cardinality': moments[1], 'raw_terminal_count': terminals[1]}


def _clock_statistics(width, score, potential, score_statistics, work):
    h2 = moment(width, potential, 2, work)
    hh = correlation(width, potential, work)
    sh = power_correlation(width, score, potential, 0, work)
    sh_prime = correlation(width, score, work, output_model=potential)
    root = '1'*width+'0'*width
    image = root if width == 1 else '1'*(width-1)+'01'+'0'*(width-1)
    before = evaluate_word(potential, root, work)
    after = evaluate_word(potential, image, work)
    boundary = after-before-score_statistics['root_value']
    loss = 2*(h2-hh)+score_statistics['moments'][2]-2*sh_prime+2*sh-boundary*boundary
    return {'clock_residual': loss, 'optimal_root_flux': -boundary,
            'potential_second_moment': h2, 'potential_correlation': hh,
            'score_potential_moment': sh, 'score_potential_correlation': sh_prime}


def loss_certificate(booleanity, invariance, root_value, clock_residual,
                     minimum_foreign_cycle_length=1):
    """Apply the general finite-permutation theorem to verified scalar losses.

The Snaperz wrapper supplies minimum_foreign_cycle_length=2. Abstract
permutations with foreign fixed points must use the default one.
"""
    if type(minimum_foreign_cycle_length) is not int or minimum_foreign_cycle_length < 1:
        raise ValueError('positive certified foreign-cycle lower bound required')
    values = (booleanity, invariance, root_value, clock_residual)
    if any(type(value) not in (int, Fraction) for value in values):
        raise ValueError('verified exact rational losses required')
    booleanity, invariance, root_value, clock_residual = map(Fraction, values)
    if min(booleanity, invariance, clock_residual) < 0:
        raise ValueError('squared-error sums cannot be negative')
    clock_budget = Fraction(9, 16)*minimum_foreign_cycle_length
    flags = {'booleanity': booleanity <= BOOLEAN_BUDGET,
             'invariance': invariance < INVARIANCE_BUDGET,
             'root_acceptance': root_value > Fraction(1, 2),
             'clock_isolation': clock_residual < clock_budget}
    combined = booleanity+invariance+clock_residual+(root_value-1)**2
    threshold_error = Fraction(56, 9)*booleanity if flags['booleanity'] else None
    return {'checks': flags, 'canonical_certified': all(flags.values()),
            'combined_loss': combined, 'combined_budget_certified': combined <= BOOLEAN_BUDGET,
            'threshold_count_error_bound': threshold_error,
            'count_error_bound': threshold_error if all(flags.values()) else None,
            'minimum_foreign_cycle_length': minimum_foreign_cycle_length,
            'clock_budget': clock_budget,
            'accepted_foreign_mass_bound': Fraction(16, 9)*clock_residual
                if all(flags[key] for key in ('booleanity', 'invariance', 'root_acceptance')) else None}


def _finish(width, score_statistics, clock_statistics):
    b, i, r = (score_statistics[key] for key in ('booleanity', 'invariance', 'root_value'))
    j = clock_statistics['clock_residual']
    combined = b+i+j+(r-1)**2
    result = {**score_statistics, **clock_statistics, 'combined_loss': combined,
              'canonical_certified': None, 'certificate': None, 'canonical_counts': None}
    if any(isinstance(value, Poly) for value in (b, i, r, j)):
        return result
    certificate = loss_certificate(b, i, r, j, minimum_foreign_cycle_length=2)
    result['certificate'] = certificate
    result['canonical_certified'] = certificate['canonical_certified']
    if result['canonical_certified']:
        result['canonical_counts'] = _counts(
            width, nearest_integer(score_statistics['cubic_cardinality']),
            nearest_integer(score_statistics['cubic_terminal_count']))
    return result


def compile_robust_certificate(width, score, potential, max_updates=2000000):
    if type(width) is not int or width < 1 or type(max_updates) is not int or max_updates < 1:
        raise ValueError('positive integer width and update cap required')
    work = Work(max_updates)
    score_statistics = _score_statistics(width, score, work)
    clock_statistics = _clock_statistics(width, score, potential, score_statistics, work)
    return {'width': width, 'score_dimension': score.dimension,
            'potential_dimension': potential.dimension,
            **_finish(width, score_statistics, clock_statistics), 'work': work.record()}


def solve_clock_family(width, score, family, max_updates=2000000):
    """Globally minimize the off-root clock error in a supplied linear span."""
    if type(width) is not int or width < 1 or type(max_updates) is not int or max_updates < 1:
        raise ValueError('positive integer width and update cap required')
    score_work = Work(max_updates)
    score_statistics = _score_statistics(width, score, score_work)
    if any(isinstance(value, Poly) for value in score_statistics['moments'].values()):
        raise ValueError('a fixed rational score is required for conditional synthesis')
    clock_work = Work(max_updates)
    symbolic_clock = _clock_statistics(width, score, family, score_statistics, clock_work)
    loss = symbolic_clock['clock_residual']
    if isinstance(loss, Poly):
        parameters, minimum, solver_work = _quadratic_minimum(loss)
        concrete = substitute_model(family, parameters)
    else:
        parameters, minimum, solver_work, concrete = [], Fraction(loss), {}, family
    verification_work = Work(max_updates)
    concrete_clock = _clock_statistics(width, score, concrete, score_statistics, verification_work)
    assert concrete_clock['clock_residual'] == minimum
    certificate = _finish(width, score_statistics, concrete_clock)
    return {'width': width, 'score_dimension': score.dimension,
            'potential_dimension': family.dimension,
            'status': 'certified' if certificate['canonical_certified'] else 'inconclusive',
            'family_clock_status': 'meets_clock_budget' if minimum < Fraction(9, 8)
                                   else 'infeasible_for_clock_budget',
            'parameters': parameters, 'minimum_clock_loss': minimum,
            'result': certificate, 'canonical_counts': certificate['canonical_counts'],
            'score_compiler_work': score_work.record(), 'clock_compiler_work': clock_work.record(),
            'solver_work': solver_work, 'rational_verification_work': verification_work.record()}
