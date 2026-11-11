"""Eliminate a linear clock family before nonlinear score synthesis.

This emits an exact polynomial feasibility problem in score parameters
only. It does not implement a multivariate real-feasibility solver.
"""

from fractions import Fraction

from algebraic_membership import Automaton, Poly, SynthesisLimit
from potential_counter import _quadratic_minimum, substitute_model
from robust_root_isolation import compile_robust_certificate


def parameter_count(model):
    rings = {value.variables for row in list(model.matrices[0])+list(model.matrices[1])
             +[model.alpha, model.beta] for value in row.values() if isinstance(value, Poly)}
    if len(rings) > 1:
        raise ValueError('one consistent parameter ring per model required')
    return next(iter(rings)) if rings else 0


def embed_parameters(model, variables, offset=0):
    count = parameter_count(model)
    if type(variables) is not int or variables < 1 or type(offset) is not int or not 0 <= offset <= variables-count:
        raise ValueError('invalid parameter-ring embedding')

    def embed(value):
        if not isinstance(value, Poly):
            return value
        return Poly(variables, {(0,)*offset+powers+(0,)*(variables-offset-count): coefficient
                                for powers, coefficient in value.terms.items()})

    def row(values):
        return {i: embed(value) for i, value in values.items()}

    return Automaton(tuple([row(values) for values in matrix] for matrix in model.matrices),
                     row(model.alpha), row(model.beta))


def _score_polynomial(value, score_variables, total_variables):
    if not isinstance(value, Poly):
        return Poly(score_variables, {(0,)*score_variables: value})
    if value.variables != total_variables:
        raise ValueError('unexpected parameter ring')
    terms = {}
    for powers, coefficient in value.terms.items():
        if any(powers[score_variables:]):
            raise ValueError('a score-only statistic depends on clock parameters')
        terms[powers[:score_variables]] = coefficient
    return Poly(score_variables, terms)


def _minimize_clock_block(loss, score_variables, max_elimination_updates=2000000):
    """Minimize a compiled SOS quadratic in the trailing clock parameters."""
    if not isinstance(loss, Poly) or not 1 <= score_variables <= loss.variables:
        raise ValueError('polynomial and positive score-variable block required')
    if type(max_elimination_updates) is not int or max_elimination_updates < 1:
        raise ValueError('positive elimination cap required')
    clocks = loss.variables-score_variables
    zero = lambda: Poly(score_variables, {})
    matrix = [[Fraction(0) for _ in range(clocks)] for _ in range(clocks)]
    linear, constant = [zero() for _ in range(clocks)], zero()
    for powers, value in loss.terms.items():
        score_powers, clock_powers = powers[:score_variables], powers[score_variables:]
        degree = sum(clock_powers)
        if degree > 2:
            raise ValueError('clock loss is not quadratic in the clock parameters')
        if degree == 0:
            constant += Poly(score_variables, {score_powers: value})
        elif degree == 1:
            index = next(i for i, exponent in enumerate(clock_powers) if exponent)
            linear[index] += Poly(score_variables, {score_powers: value/2})
        else:
            if any(score_powers):
                raise ValueError('clock Gram matrix depends on score parameters')
            slots = [i for i, exponent in enumerate(clock_powers) for _ in range(exponent)]
            i, j = slots
            if i == j:
                matrix[i][i] += value
            else:
                matrix[i][j] += value/2
                matrix[j][i] += value/2
    reduced, rhs = [row[:] for row in matrix], [-value for value in linear]
    pivots, updates = [], 0
    for column in range(clocks):
        rank = len(pivots)
        pivot = next((i for i in range(rank, clocks) if reduced[i][column]), None)
        if pivot is None:
            continue
        reduced[rank], reduced[pivot] = reduced[pivot], reduced[rank]
        rhs[rank], rhs[pivot] = rhs[pivot], rhs[rank]
        scale = reduced[rank][column]
        reduced[rank] = [value/scale for value in reduced[rank]]
        rhs[rank] *= 1/scale
        updates += clocks+1
        if updates > max_elimination_updates:
            raise SynthesisLimit('clock elimination cap; no reduced feasibility claim')
        for i in range(clocks):
            if i == rank or not reduced[i][column]:
                continue
            scale = reduced[i][column]
            reduced[i] = [a-scale*b for a, b in zip(reduced[i], reduced[rank])]
            rhs[i] -= scale*rhs[rank]
            updates += clocks+1
            if updates > max_elimination_updates:
                raise SynthesisLimit('clock elimination cap; no reduced feasibility claim')
        pivots.append(column)
    if any(not any(row) and value for row, value in zip(reduced, rhs)):
        raise ValueError('clock normal equations are not identically consistent')
    solutions = [zero() for _ in range(clocks)]
    for i, column in enumerate(pivots):
        solutions[column] = rhs[i]
    for row, value in zip(matrix, linear):
        assert sum(a*b for a, b in zip(row, solutions))+value == 0
    minimum = constant+sum(a*b for a, b in zip(linear, solutions))
    return {'minimum': minimum, 'clock_coefficients': solutions,
            'work': {'normal_equation_rank': len(pivots), 'free_clock_parameters': clocks-len(pivots),
                     'elimination_entry_updates': updates, 'elimination_update_cap': max_elimination_updates}}


def compile_reduced_problem(width, score_family, clock_family, max_updates=2000000,
                            max_elimination_updates=2000000, require_linear_score=True):
    score_variables, clock_variables = parameter_count(score_family), parameter_count(clock_family)
    if score_variables < 1:
        raise ValueError('a parameterized score family is required')
    total = score_variables+clock_variables
    score = embed_parameters(score_family, total)
    clock = embed_parameters(clock_family, total, score_variables)
    compiled = compile_robust_certificate(width, score, clock, max_updates)
    loss = compiled['clock_residual']
    if not isinstance(loss, Poly):
        loss = Poly(total, {(0,)*total: loss})
    elimination = _minimize_clock_block(loss, score_variables, max_elimination_updates)
    keys = ('booleanity', 'invariance', 'root_value', 'cubic_cardinality', 'cubic_terminal_count')
    polynomials = {key: _score_polynomial(compiled[key], score_variables, total) for key in keys}
    polynomials['minimum_clock_loss'] = elimination['minimum']
    polynomials['minimum_combined_loss'] = (polynomials['booleanity']+polynomials['invariance']
                                           +elimination['minimum']+(polynomials['root_value']-1)**2)
    limits = {'booleanity': 4, 'invariance': 2, 'root_value': 1,
              'cubic_cardinality': 3, 'cubic_terminal_count': 3,
              'minimum_clock_loss': 2, 'minimum_combined_loss': 4}
    degrees = {key: max((sum(powers) for powers in value.terms), default=0)
               for key, value in polynomials.items()}
    if require_linear_score and any(degrees[key] > limit for key, limit in limits.items()):
        raise ValueError('score family exceeds the linear-score degree bounds')
    clock_lower_bound = None
    if degrees['minimum_clock_loss'] <= 2:
        parameters, minimum, work = _quadratic_minimum(polynomials['minimum_clock_loss'])
        clock_lower_bound = {'score_parameters': parameters, 'minimum': minimum,
                             'excludes_entire_certificate_family': minimum >= Fraction(9, 8),
                             'solver_work': work}
    return {'width': width, 'score_variables': score_variables, 'eliminated_clock_variables': clock_variables,
            'score_dimension': score_family.dimension, 'clock_dimension': clock_family.dimension,
            'polynomials': polynomials, 'degrees': degrees,
            'clock_coefficients': elimination['clock_coefficients'],
            'compiler_work': compiled['work'], 'elimination_work': elimination['work'],
            'unconstrained_clock_lower_bound': clock_lower_bound,
            'nonlinear_feasibility_solved': False}


def instantiate_reduced_problem(problem, score_family, clock_family, values, max_updates=2000000):
    """Evaluate the symbolic clock minimizer and independently verify both models."""
    if len(values) != problem['score_variables'] or any(type(value) not in (int, Fraction) for value in values):
        raise ValueError('one exact rational value per score parameter required')
    clocks = [coefficient.evaluate(values) for coefficient in problem['clock_coefficients']]
    score = substitute_model(score_family, values)
    clock = substitute_model(clock_family, clocks)
    result = compile_robust_certificate(problem['width'], score, clock, max_updates)
    for key, polynomial in problem['polynomials'].items():
        target = {'minimum_clock_loss': 'clock_residual', 'minimum_combined_loss': 'combined_loss'}.get(key, key)
        assert result[target] == polynomial.evaluate(values)
    return {'score_parameters': list(values), 'clock_parameters': clocks, 'result': result}
