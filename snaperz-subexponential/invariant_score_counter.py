"""Exact invariant scores, approximate clocks, and quadratic joint synthesis.

Only second moments are compiled. A failed family certificate concerns
this interface, not general canonical membership or counting.
"""

from fractions import Fraction

from algebraic_membership import Poly, SynthesisLimit, Work, correlation, evaluate_word, moment
from potential_counter import _counts, substitute_model
from robust_root_isolation import _clock_statistics
from robust_root_synthesis import embed_parameters, parameter_count


def compile_invariant_score(width, score, clock, max_updates=2000000):
    if (type(width) is not int or width < 1 or
            type(max_updates) is not int or max_updates < 1):
        raise ValueError('positive integer width and update limit required')
    work = Work(max_updates)
    second = moment(width, score, 2, work)
    terminal = moment(width, score, 2, work, terminal=True)
    cross = correlation(width, score, work)
    root = evaluate_word(score, '1'*width+'0'*width, work)
    invariance = 2*(second-cross)
    clock_statistics = _clock_statistics(width, score, clock,
                                         {'moments': {2: second}, 'root_value': root}, work)
    loss = clock_statistics['clock_residual']
    result = {'width': width, 'score_dimension': score.dimension, 'clock_dimension': clock.dimension,
              'invariance': invariance, 'root_value': root,
              'feasibility_loss': invariance+(root-1)**2, 'clock_residual': loss,
              'squared_cardinality': second, 'squared_terminal_count': terminal,
              'optimal_root_flux': clock_statistics['optimal_root_flux'],
              'canonical_certified': None, 'canonical_counts': None, 'work': work.record()}
    if any(isinstance(value, Poly) for value in (invariance, root, loss)):
        return result
    if invariance < 0 or loss < 0:
        raise ValueError('squared-error sums cannot be negative')
    flags = {'invariance': invariance == 0, 'root_normalization': root == 1, 'clock_budget': loss < 1}
    result['checks'] = flags
    result['canonical_certified'] = all(flags.values())
    result['squared_readout_excess_bound'] = loss if invariance == 0 and root == 1 else None
    if result['canonical_certified']:
        result['canonical_counts'] = _counts(width, int(second//1), int(terminal//1))
    return result


class _EliminationWork:
    def __init__(self, limit):
        if type(limit) is not int or limit < 1:
            raise ValueError('positive elimination cap required')
        self.limit, self.updates = limit, 0

    def charge(self, amount):
        self.updates += amount
        if self.updates > self.limit:
            raise SynthesisLimit('quadratic synthesis elimination cap; no family conclusion')

    def record(self):
        return {'elimination_entry_updates': self.updates, 'elimination_update_cap': self.limit}


def _quadratic_space(loss, work):
    """Full minimizer space of a compiled sum-of-squares quadratic.

Positive semidefiniteness is supplied by the compiler; this is not an
optimizer for arbitrary user-supplied quadratic polynomials.
"""
    q = loss.variables
    matrix = [[Fraction(0) for _ in range(q)] for _ in range(q)]
    b = [Fraction(0)]*q
    for powers, coefficient in loss.terms.items():
        slots = [i for i, exponent in enumerate(powers) for _ in range(exponent)]
        if len(slots) > 2:
            raise ValueError('a quadratic compiled family is required')
        if len(slots) == 1:
            b[slots[0]] += coefficient/2
        elif len(slots) == 2:
            i, j = slots
            if i == j:
                matrix[i][i] += coefficient
            else:
                matrix[i][j] += coefficient/2
                matrix[j][i] += coefficient/2
    augmented = [row+[-value] for row, value in zip(matrix, b)]
    pivots = []
    for column in range(q):
        rank = len(pivots)
        pivot = next((i for i in range(rank, q) if augmented[i][column]), None)
        if pivot is None:
            continue
        augmented[rank], augmented[pivot] = augmented[pivot], augmented[rank]
        scale = augmented[rank][column]
        augmented[rank] = [value/scale for value in augmented[rank]]
        work.charge(q+1)
        for i in range(q):
            if i == rank or not augmented[i][column]:
                continue
            scale = augmented[i][column]
            augmented[i] = [a-scale*b for a, b in zip(augmented[i], augmented[rank])]
            work.charge(q+1)
        pivots.append(column)
    if any(not any(row[:-1]) and row[-1] for row in augmented):
        raise ValueError('compiled normal equations are inconsistent')
    origin = [Fraction(0)]*q
    for i, column in enumerate(pivots):
        origin[column] = augmented[i][-1]
    directions = []
    for column in range(q):
        if column in pivots:
            continue
        direction = [Fraction(0)]*q
        direction[column] = 1
        for i, pivot in enumerate(pivots):
            direction[pivot] = -augmented[i][column]
        directions.append(direction)
    minimum = loss.evaluate(origin)
    if minimum < 0:
        raise ValueError('compiled sum-of-squares minimum cannot be negative')
    return {'origin': origin, 'directions': directions, 'minimum': minimum, 'rank': len(pivots)}


def _affine_restriction(polynomial, origin, directions):
    if not directions:
        return polynomial.evaluate(origin)
    free = len(directions)
    variables = [Poly.variable(free, j) for j in range(free)]
    substitutions = [origin[i]+sum(direction[i]*variable for direction, variable in zip(directions, variables))
                     for i in range(len(origin))]
    result = Poly(free, {})
    for powers, coefficient in polynomial.terms.items():
        term = coefficient
        for value, exponent in zip(substitutions, powers):
            if exponent:
                term *= value**exponent
        result += term
    return result


def solve_invariant_family(width, score_family, clock_family, max_updates=2000000,
                           max_elimination_updates=2000000):
    score_count, clock_count = parameter_count(score_family), parameter_count(clock_family)
    total = score_count+clock_count
    work = _EliminationWork(max_elimination_updates)
    if total:
        score = embed_parameters(score_family, total)
        clock = embed_parameters(clock_family, total, score_count)
    else:
        score, clock = score_family, clock_family
    compiled = compile_invariant_score(width, score, clock, max_updates)
    report = {'width': width, 'score_parameters_count': score_count, 'clock_parameters_count': clock_count,
              'compiler_work': compiled['work'], 'canonical_counts': None,
              'status': 'infeasible_in_family', 'reason': None}
    if not total:
        report.update({'status': 'certified' if compiled['canonical_certified'] else 'infeasible_in_family',
                       'reason': None if compiled['canonical_certified'] else 'fixed_pair_fails_certificate',
                       'score_parameters': [], 'clock_parameters': [], 'result': compiled,
                       'canonical_counts': compiled['canonical_counts'], 'solver_work': work.record()})
        return report

    def polynomial(value):
        return value if isinstance(value, Poly) else Poly(total, {(0,)*total: value})

    feasibility = polynomial(compiled['feasibility_loss'])
    residual = polynomial(compiled['clock_residual'])
    if any(sum(powers) > 2 for item in (feasibility, residual) for powers in item.terms):
        raise ValueError('the supplied family must have quadratic feasibility and clock losses')
    space = _quadratic_space(feasibility, work)
    report.update({'minimum_feasibility_loss': space['minimum'],
                   'feasible_affine_dimension': len(space['directions']) if space['minimum'] == 0 else None})
    if space['minimum'] != 0:
        report.update({'reason': 'no_exact_invariant_normalized_score', 'solver_work': work.record()})
        return report
    reduced = _affine_restriction(residual, space['origin'], space['directions'])
    if isinstance(reduced, Poly):
        optimum = _quadratic_space(reduced, work)
        free_values, minimum = optimum['origin'], optimum['minimum']
    else:
        free_values, minimum = [], reduced
    values = [value+sum(direction[i]*free for direction, free in zip(space['directions'], free_values))
              for i, value in enumerate(space['origin'])]
    concrete_score = substitute_model(score_family, values[:score_count])
    concrete_clock = substitute_model(clock_family, values[score_count:])
    verified = compile_invariant_score(width, concrete_score, concrete_clock, max_updates)
    assert verified['invariance'] == 0 and verified['root_value'] == 1
    assert verified['clock_residual'] == minimum
    report.update({'status': 'certified' if verified['canonical_certified'] else 'infeasible_in_family',
                   'reason': None if verified['canonical_certified'] else 'minimum_clock_residual_at_least_one',
                   'minimum_clock_residual': minimum, 'score_parameters': values[:score_count],
                   'clock_parameters': values[score_count:], 'result': verified,
                   'canonical_counts': verified['canonical_counts'], 'solver_work': work.record()})
    return report
