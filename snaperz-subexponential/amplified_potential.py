"""Count a certified, separated potential score by polynomial sharpening."""

from fractions import Fraction
from math import comb

from algebraic_membership import (
    Automaton, SynthesisLimit, Work, _advance, root_only_model, sum_model,
)
from approximate_potential import nearest_integer, snaperz_rounding_certificate
from binary_sweep_transducer import FINAL, TRANSITIONS
from potential_counter import _counts, compile_potential
from snaperz import catalan_number
from symmetric_moments import polynomial_sums


def majority_coefficients(degree):
    if type(degree) is not int or degree < 1 or degree % 2 == 0:
        raise ValueError('positive odd degree required')
    m = degree//2
    return [0 if t <= m else (-1)**(t-m-1)*comb(degree, t)*comb(t-1, m)
            for t in range(degree+1)]


def _affine_polynomial(coefficients, shift, denominator):
    result = [coefficients[-1]]
    for coefficient in reversed(coefficients[:-1]):
        following = [0]*(len(result)+1)
        for j, value in enumerate(result):
            following[j] += value*shift/denominator
            following[j+1] += value/denominator
        following[0] += coefficient
        result = following
    return result


def sharpening_plan(state_count, radius=Fraction(1, 8), max_degree=512):
    if type(state_count) is not int or state_count < 1:
        raise ValueError('positive state count required')
    if type(radius) not in (int, Fraction) or not 0 <= radius < Fraction(1, 2):
        raise ValueError('exact rational radius in [0,1/2) required')
    if type(max_degree) is not int or max_degree < 1:
        raise ValueError('positive degree cap required')
    radius = Fraction(radius)
    a = 2*radius/(1+2*radius)
    decay = 4*a*(1-a)
    candidates = []
    bound = state_count*state_count*decay
    for degree in range(1, max_degree+1, 2):
        if bound < Fraction(1, 4):
            coefficients = _affine_polynomial(majority_coefficients(degree), radius, 1+2*radius)
            candidates.append({'method': 'affine_binomial', 'degree': degree,
                               'coefficients': coefficients, 'aggregate_error_squared': bound,
                               'decay': decay})
            break
        bound *= decay*decay
    direct_decay = 4*radius*(1+radius)
    if direct_decay < 1:
        error = 2*state_count*radius
        for degree in range(1, max_degree+1, 2):
            if error*error < Fraction(1, 4):
                candidates.append({'method': 'direct_binomial', 'degree': degree,
                                   'coefficients': majority_coefficients(degree),
                                   'aggregate_error_squared': error*error,
                                   'decay': direct_decay})
                break
            error *= direct_decay
    if not candidates:
        raise SynthesisLimit('amplifier degree cap; no count certificate produced')
    selected = min(candidates, key=lambda row: (row['degree'], row['aggregate_error_squared']))
    return {'state_count': state_count, 'radius': radius, **selected}


def sweep_composition(model, max_updates=2000000):
    """Represent h(Ax), including the subsequential terminal emissions."""
    work = Work(max_updates)
    controls = tuple(TRANSITIONS)
    indices = {control: i for i, control in enumerate(controls)}
    words = set(FINAL.values()) | {word for row in TRANSITIONS.values() for word, _ in row.values()}
    output_rows = {}
    for word in sorted(words):
        rows = []
        for i in range(model.dimension):
            current = {i: 1}
            for bit in word:
                current = _advance(current, model.matrices[int(bit)], work)
            rows.append(current)
        output_rows[word] = rows
    matrices = ([], [])
    beta = {}
    for control in controls:
        for i in range(model.dimension):
            for bit in (0, 1):
                word, after_control = TRANSITIONS[control][str(bit)]
                matrices[bit].append({indices[after_control]*model.dimension+j: value
                                      for j, value in output_rows[word][i].items()})
            value = sum(weight*model.beta.get(j, 0)
                        for j, weight in output_rows[FINAL[control]][i].items())
            if value:
                beta[indices[control]*model.dimension+i] = value
    alpha = {indices['N']*model.dimension+i: value for i, value in model.alpha.items()}
    return Automaton(matrices, alpha, beta), work.record()


def normalized_score(model, period_readout, max_updates=2000000):
    composed, work = sweep_composition(model, max_updates)
    negative = Automaton(model.matrices, model.alpha, {i: -v for i, v in model.beta.items()})
    root = root_only_model()
    root = Automaton(root.matrices, root.alpha, {i: period_readout*v for i, v in root.beta.items()})
    return sum_model(sum_model(composed, negative), root), work


def count_from_potential(width, model, radius=Fraction(1, 8), max_updates=2000000,
                         max_multisets=50000, max_degree=512, use_direct=True):
    """Certify raw rounding first, then use a proved score gap if needed.

The supplied model's construction is not hidden in this verifier. Resource
caps raise SynthesisLimit; insufficient gap returns no canonical counts.
"""
    if type(radius) not in (int, Fraction) or not 0 <= radius < Fraction(1, 2):
        raise ValueError('exact rational radius in [0,1/2) required')
    compiled = compile_potential(width, model, max_updates)
    raw = snaperz_rounding_certificate(width, compiled['loss'],
                                       compiled['period_readout'], compiled['terminal_readout'])
    result = {'width': width, 'potential_dimension': model.dimension,
              'loss': compiled['loss'], 'loss_compiler_work': compiled['work'],
              'raw_rounding_certificate': raw, 'canonical_counts': None}
    if use_direct and raw['all_certified']:
        return {**result, 'status': 'certified_direct', 'canonical_counts': raw['canonical_counts']}
    size = catalan_number(width)
    gap_bound = Fraction(size, 4)*compiled['loss']
    if gap_bound > radius*radius:
        return {**result, 'status': 'insufficient_margin', 'membership_error_squared': gap_bound}
    plan = sharpening_plan(size, radius, max_degree)
    score, composition_work = normalized_score(model, compiled['period_readout'], max_updates)
    aggregation = polynomial_sums(width, score, plan['coefficients'], max_updates,
                                  max_multisets, max_degree)
    counts = _counts(width, nearest_integer(aggregation['sum']), nearest_integer(aggregation['terminal_sum']))
    return {**result, 'status': 'certified_amplified', 'canonical_counts': counts,
            'score_dimension': score.dimension, 'composition_work': composition_work,
            'membership_error_squared': gap_bound, 'amplifier': plan,
            'aggregation': aggregation}
