"""Potential-only counting certificates and exact linear-family synthesis.

Only constant powers zero, one, and two are compiled. General nonlinear
real feasibility is not implemented. A positive exact quadratic minimum
excludes the supplied family, not all possible counting methods.
"""

from fractions import Fraction
from itertools import product

from algebraic_membership import (
    Automaton, Poly, Work, _advance, _allowed_bits, evaluate_word, moment,
    sum_model,
)
from arithmetic_return_family import inverse_sweep
from binary_sweep_transducer import cascade_feed, cascade_final, encode_catalan
from snaperz import sweep


def constant_model(value=1):
    return Automaton(([{0: 1}], [{0: 1}]), {0: 1}, {0: value})


def power_correlation(width, left, right, steps, work, terminal=False):
    """Sum left(x)*right(A^steps x), optionally with input x_last=1."""
    if type(steps) is not int or not 0 <= steps <= 2:
        raise ValueError('only the fixed powers zero, one, and two are supported')
    controls = tuple(product('NTSR', repeat=steps))
    transitions = {(control, bit): cascade_feed(control, str(bit))
                   for control in controls for bit in (0, 1)}
    finals = {control: cascade_final(control) for control in controls}
    words = set(finals.values()) | {word for _, word in transitions.values()}
    assert all(len(word) <= steps+1 for word in words)
    output_rows = {}
    for word in sorted(words):
        rows = []
        for start in range(right.dimension):
            row = {start: 1}
            for bit in word:
                row = _advance(row, right.matrices[int(bit)], work)
            rows.append(row)
        output_rows[word] = rows
    current = {(0, ('N',)*steps, i, j): a*b for i, a in left.alpha.items()
               for j, b in right.alpha.items() if a and b}
    for position in range(2*width):
        work.layer(current)
        following = {}
        for (height, control, i, j), weight in current.items():
            for bit, after in _allowed_bits(position, height, 2*width, terminal):
                next_control, emitted = transitions[control, bit]
                for ni, a in left.matrices[bit][i].items():
                    for nj, b in output_rows[emitted][j].items():
                        work.charge()
                        key = (after, next_control, ni, nj)
                        value = weight*a*b
                        if value:
                            following[key] = following.get(key, 0)+value
        current = {key: value for key, value in following.items() if value}
    answer = 0
    for (height, control, i, j), weight in current.items():
        assert height == 0
        finish = sum(value*right.beta.get(target, 0)
                     for target, value in output_rows[finals[control]][j].items())
        answer += weight*left.beta.get(i, 0)*finish
    return answer


def _counts(width, period, visits):
    period, visits = Fraction(period), Fraction(visits)
    assert period.denominator == visits.denominator == 1
    period, visits = int(period), int(visits)
    assert period >= 1 and 0 <= visits <= period
    epsilon = visits % 2 if width >= 2 else 0
    return {'period': period, 'terminal_one_visits': visits, 'epsilon': epsilon,
            'pulses': (1+epsilon)*period-width+1}


def compile_potential(width, model, max_updates=2000000):
    if type(width) is not int or width < 1 or type(max_updates) is not int or max_updates < 1:
        raise ValueError('positive integer width and update limit required')
    work = Work(max_updates)
    root = (width,)+(0,)*(width-1)
    following = sweep(root)
    neighbors = (inverse_sweep(root), root, following, sweep(following))
    before, at, after, after_two = [evaluate_word(model, encode_catalan(state), work)
                                    for state in neighbors]
    period = 1+at-after
    boundary = before-3*at+3*after-after_two
    h2 = moment(width, model, 2, work)
    c1 = power_correlation(width, model, model, 1, work)
    c2 = power_correlation(width, model, model, 2, work)
    loss = 6*h2-8*c1+2*c2+2*period*boundary
    if width >= 2:
        loss += 2*period*period
    terminal_before = moment(width, model, 1, work, terminal=True)
    terminal_after = power_correlation(width, constant_model(), model, 1, work, terminal=True)
    visits = terminal_after-terminal_before+(period if width == 1 else 0)
    symbolic = any(isinstance(value, Poly) for value in (loss, period, visits))
    result = {'width': width, 'dimension': model.dimension, 'loss': loss,
              'period_readout': period, 'terminal_readout': visits,
              'second_moment': h2, 'first_correlation': c1, 'second_correlation': c2,
              'boundary_difference': boundary,
              'canonical_certified': None if symbolic else loss == 0,
              'work': {**work.record(), 'root_neighbor_gate_evaluations': 3*(width-1)}}
    if result['canonical_certified']:
        result['canonical_counts'] = _counts(width, period, visits)
    return result


def substitute_model(model, values):
    def substitute(value):
        return value.evaluate(values) if isinstance(value, Poly) else value
    def row(item):
        return {i: substitute(value) for i, value in item.items()}
    return Automaton(tuple([row(item) for item in matrix] for matrix in model.matrices),
                     row(model.alpha), row(model.beta))


def _quadratic_minimum(loss):
    """Called only for a compiled sum of real squares; Q is known PSD."""
    q = loss.variables
    matrix = [[Fraction(0) for _ in range(q)] for _ in range(q)]
    b = [Fraction(0)]*q
    constant = Fraction(0)
    for powers, value in loss.terms.items():
        degree = sum(powers)
        if degree > 2:
            raise ValueError('the supplied family has nonquadratic loss; general feasibility is not implemented')
        slots = [i for i, exponent in enumerate(powers) for _ in range(exponent)]
        if not slots:
            constant += value
        elif len(slots) == 1:
            b[slots[0]] += value/2
        elif slots[0] == slots[1]:
            matrix[slots[0]][slots[0]] += value
        else:
            i, j = slots
            matrix[i][j] += value/2
            matrix[j][i] += value/2
    augmented = [row+[-value] for row, value in zip(matrix, b)]
    pivots, updates = [], 0
    for column in range(q):
        rank = len(pivots)
        pivot = next((i for i in range(rank, q) if augmented[i][column]), None)
        if pivot is None:
            continue
        augmented[rank], augmented[pivot] = augmented[pivot], augmented[rank]
        scale = augmented[rank][column]
        augmented[rank] = [value/scale for value in augmented[rank]]
        for i in range(q):
            if i == rank or not augmented[i][column]:
                continue
            scale = augmented[i][column]
            augmented[i] = [a-scale*b for a, b in zip(augmented[i], augmented[rank])]
            updates += q+1
        pivots.append(column)
    assert all(any(row[:-1]) or not row[-1] for row in augmented)
    parameters = [Fraction(0)]*q
    for i, column in enumerate(pivots):
        parameters[column] = augmented[i][-1]
    minimum = loss.evaluate(parameters)
    assert minimum == constant+sum(a*b for a, b in zip(b, parameters))
    assert minimum >= 0
    return parameters, minimum, {'normal_equation_rank': len(pivots),
                                  'free_parameters': q-len(pivots),
                                  'elimination_entry_updates': updates,
                                  'maximum_solution_coefficient_bits': max(
                                      max(abs(value.numerator).bit_length(), value.denominator.bit_length())
                                      for value in parameters)}


def solve_linear_family(width, model, max_updates=2000000):
    compiled = compile_potential(width, model, max_updates)
    loss = compiled['loss']
    if isinstance(loss, Poly):
        parameters, minimum, solver_work = _quadratic_minimum(loss)
        concrete = substitute_model(model, parameters)
    else:
        parameters, minimum, solver_work, concrete = [], Fraction(loss), {}, model
    verified = compile_potential(width, concrete, max_updates)
    assert verified['loss'] == minimum
    return {'status': 'certified' if minimum == 0 else 'infeasible_in_family',
            'width': width, 'dimension': model.dimension,
            'parameters': parameters, 'minimum_loss': minimum,
            'readout_at_minimum': verified['period_readout'],
            'terminal_readout_at_minimum': verified['terminal_readout'],
            'canonical_counts': verified.get('canonical_counts'),
            'compiler_work': compiled['work'], 'solver_work': solver_work,
            'rational_verification_work': verified['work']}


def affine_span(features, offset=None):
    features = tuple(features)
    if not features:
        return constant_model(0) if offset is None else offset
    q = len(features)
    combined = offset
    for i, model in enumerate(features):
        weights = list(model.alpha.values())+list(model.beta.values())
        weights += [value for matrix in model.matrices for row in matrix for value in row.values()]
        if any(isinstance(value, Poly) for value in weights):
            raise ValueError('fixed rational feature automata required')
        parameter = Poly.variable(q, i)
        scaled = Automaton(model.matrices, model.alpha,
                           {state: value*parameter for state, value in model.beta.items()})
        combined = scaled if combined is None else sum_model(combined, scaled)
    return combined


def unary_occupancy_family(width):
    """All additive occupancy-value potentials; coefficients are unknown.

The weighted automaton branches once on a cell separator, emits that
cell's parameter, and copies the remaining input in an accepting sink.
"""
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    labels = [(i, value) for i in range(width) for value in range(width-i+1)]
    indices = {item: i for i, item in enumerate(labels)}
    q = len(labels)
    matrices = ([], [])
    for index, (i, value) in enumerate(labels):
        zero = {q: Poly.variable(q, index)}
        if i+1 < width:
            zero[indices[i+1, 0]] = 1
        matrices[0].append(zero)
        matrices[1].append({indices[i, value+1]: 1} if value < width-i else {})
    matrices[0].append({q: 1})
    matrices[1].append({q: 1})
    return Automaton(matrices, {indices[0, 0]: 1}, {q: 1})


def pair_occupancy_family(width):
    """All sums of pair-value tables, using two marks along the input word.

At width >=2 this also spans unary functions and constants. The known
all-width pair obstruction still applies; this is a synthesis control.
"""
    if type(width) is not int or width < 2:
        raise ValueError('integer width at least two required')
    unmarked = [(i, value) for i in range(width) for value in range(width-i+1)]
    marked = [(i, a, j, b) for i in range(width) for a in range(width-i+1)
              for j in range(i+1, width) for b in range(width-j+1)]
    first = {label: index for index, label in enumerate(unmarked)}
    second = {label: len(unmarked)+index for index, label in enumerate(marked)}
    q, sink = len(marked), len(unmarked)+len(marked)
    matrices = ([], [])
    for i, a in unmarked:
        zero = {}
        if i+1 < width:
            zero[first[i+1, 0]] = 1
            zero[second[i, a, i+1, 0]] = 1
        matrices[0].append(zero)
        matrices[1].append({first[i, a+1]: 1} if a < width-i else {})
    for index, (i, a, j, b) in enumerate(marked):
        zero = {sink: Poly.variable(q, index)}
        if j+1 < width:
            zero[second[i, a, j+1, 0]] = 1
        matrices[0].append(zero)
        matrices[1].append({second[i, a, j, b+1]: 1} if b < width-j else {})
    matrices[0].append({sink: 1})
    matrices[1].append({sink: 1})
    return Automaton(matrices, {first[0, 0]: 1}, {sink: 1})
