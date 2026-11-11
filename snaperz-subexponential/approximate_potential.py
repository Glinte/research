"""Exact rounding certificates for approximate static clock potentials.

The wrappers compute the loss and both readouts from a supplied automaton.
The scalar helper assumes those quantities have already been verified.
A failed rounding test is inconclusive, not an incorrect-count verdict.
"""

from fractions import Fraction

from pair_charge_clock import family_parameters, phase_trade
from potential_counter import _counts, compile_potential, solve_linear_family
from snaperz import catalan_number


def _rational(value):
    if type(value) not in (int, Fraction):
        raise ValueError('exact rational value required')
    return Fraction(value)


def cycle_constant(size):
    if type(size) is not int or size < 1:
        raise ValueError('positive integer state count required')
    return Fraction(size*(size*size-1), 12)


def nearest_integer(value):
    """Nearest integer with ties toward positive infinity."""
    shifted = _rational(value)+Fraction(1, 2)
    return shifted.numerator//shifted.denominator


def rounding_certificate(state_count, loss, readouts):
    """Use a verified loss and readouts for bounded [0,1] observables.

The caller must establish the potential normalization and aggregation
identities. For Snaperz models use compile_rounded_potential instead.
The true observable sums must be integers for rounding to apply.
"""
    constant = cycle_constant(state_count)
    loss = _rational(loss)
    if loss < 0 or not readouts:
        raise ValueError('nonnegative loss and nonempty readouts required')
    bound = constant*loss
    rows = {}
    for name, value in readouts.items():
        value = _rational(value)
        candidate = nearest_integer(value)
        distance = 1-abs(value-candidate)
        rows[name] = {'readout': value, 'candidate': candidate,
                      'distance_to_other_integer': distance,
                      'certified': bound < distance*distance}
    return {'state_count': state_count, 'loss': loss,
            'cycle_constant': constant, 'squared_error_bound': bound,
            'membership_squared_error_bound': state_count*loss/4,
            'membership_certified': state_count*loss < 1,
            'uniform_half_unit_bound': bound < Fraction(1, 4),
            'readouts': rows,
            'all_certified': all(row['certified'] for row in rows.values())}


def snaperz_rounding_certificate(width, loss, period, visits):
    """Scalar interface for quantities from the exact potential compiler."""
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    result = rounding_certificate(catalan_number(width), loss,
                                  {'period': period, 'terminal_one_visits': visits})
    result['width'] = width
    result['canonical_counts'] = None
    if result['all_certified']:
        result['canonical_counts'] = _counts(
            width, result['readouts']['period']['candidate'],
            result['readouts']['terminal_one_visits']['candidate'])
    return result


def compile_rounded_potential(width, model, max_updates=2000000):
    compiled = compile_potential(width, model, max_updates)
    certificate = snaperz_rounding_certificate(
        width, compiled['loss'], compiled['period_readout'], compiled['terminal_readout'])
    return {'potential': compiled, 'rounding_certificate': certificate,
            'counts_certified': certificate['all_certified'],
            'canonical_counts': certificate['canonical_counts']}


def solve_rounded_family(width, model, max_updates=2000000):
    """Minimize the exact quadratic, then attempt certified rounding.

A failed readout-dependent test does not exclude all other points in
the family. The uniform half-unit target is decided by the minimum.
"""
    solved = solve_linear_family(width, model, max_updates)
    certificate = snaperz_rounding_certificate(
        width, solved['minimum_loss'], solved['readout_at_minimum'],
        solved['terminal_readout_at_minimum'])
    if not certificate['all_certified']:
        status = 'inconclusive'
    else:
        status = 'certified_exact' if solved['minimum_loss'] == 0 else 'certified_by_rounding'
    return {'status': status, 'exact_synthesis': solved,
            'rounding_certificate': certificate,
            'counts_certified': certificate['all_certified'],
            'canonical_counts': certificate['canonical_counts']}


def pair_loss_floor(width):
    """All-width necessary loss bound for augmented-pair potentials.

This uses the proved, finite fourteen-state trade and its uniform lift.
It neither enumerates a width-dependent orbit nor constructs a model.
"""
    family_parameters(width)
    trade = phase_trade()
    horizon = max(t for t, _ in trade)
    tails = [sum(d for t, d in trade if t > s) for s in range(horizon)]
    second_tails = [sum(tails[j+1:]) for j in range(horizon)]
    moment = sum(tails)
    tail_norm = sum(value*value for value in second_tails)
    assert sum(d for _, d in trade) == 0
    assert moment == 4 and tail_norm == 37900734
    denominator = (width-1)*moment*moment+tail_norm
    floor = Fraction(moment*moment, denominator)
    count = catalan_number(width)
    budget_floor = cycle_constant(count)*floor
    return {'width': width, 'state_count': count, 'trade_entries': len(trade),
            'time_moment': moment, 'tail_length': horizon,
            'second_tail_squared_norm': tail_norm,
            'initial_residual_coefficient': moment,
            'initial_residual_count': width-1,
            'loss_lower_bound': floor,
            'squared_error_budget_lower_bound': budget_floor,
            'excludes_membership_certificate': count*floor >= 1,
            'excludes_rounding_certificate': budget_floor >= 1,
            'constructor_orbit_sweeps': 0}
