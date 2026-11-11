"""Exact diagnostics for monotone rounded clocks, with supplied periods.

The bounds are conditional on linear evolution; no routine discovers a
Snaperz period or certifies that an arbitrary observed trace is linear.
"""

from fractions import Fraction
from math import exp, log

from approximate_linear_counting import root_error_bound


def _exact(value):
    if type(value) not in (int, Fraction):
        raise ValueError('integer or Fraction required')
    return Fraction(value)


def _integer(value, name, minimum=1):
    if type(value) is not int or value < minimum:
        raise ValueError(f'{name} must be an integer at least {minimum}')


def _error(value):
    value = _exact(value)
    if not 0 <= value < Fraction(1, 2):
        raise ValueError('error must be in [0, 1/2)')
    return value


def _ceil(value):
    return -(-value.numerator // value.denominator)


def variation_bound(period, epsilon, negative_variation=0, *, initial_zero=False):
    """Necessary feature count from the stated uniform-error promises."""
    _integer(period, 'period')
    epsilon = _error(epsilon)
    negative_variation = _exact(negative_variation)
    if negative_variation < 0:
        raise ValueError('negative variation must be nonnegative')
    amplitude = 1-2*epsilon
    net_upper = 1+epsilon if initial_zero else 1+2*epsilon
    variation_upper = net_upper+2*negative_variation
    full_rank = variation_upper < 2*amplitude
    return dict(period=period, epsilon=epsilon,
                minimum_root_increment=amplitude,
                net_change_upper=net_upper,
                total_variation_upper=variation_upper,
                strict_full_rank=full_rank,
                dimension_lower_bound=(period if full_rank else
                                       _ceil(period*amplitude/variation_upper)))


def required_negative_variation(period, dimension, epsilon, *, initial_zero=False):
    _integer(period, 'period')
    _integer(dimension, 'dimension')
    epsilon = _error(epsilon)
    net_upper = 1+epsilon if initial_zero else 1+2*epsilon
    return max(Fraction(0), (Fraction(period, dimension)*(1-2*epsilon)-net_upper)/2)


def cumulative_profile(values):
    """Exact profile on times 0,...,2p-1, compared to floor(t/p)."""
    values = tuple(_exact(value) for value in values)
    if not values or len(values) % 2:
        raise ValueError('a nonempty even number of samples is required')
    period = len(values)//2
    differences = tuple(b-a for a, b in zip(values, values[1:]))
    epsilon = max(abs(value-t//period) for t, value in enumerate(values))
    negative = sum(max(Fraction(0), -value) for value in differences)
    total = sum(map(abs, differences))
    result = dict(period=period, uniform_absolute_error=epsilon,
                  negative_variation=negative, total_variation=total,
                  net_change=values[-1]-values[0],
                  monotone=negative == 0,
                  root_increment=differences[period-1],
                  increment_rank_bound=root_error_bound(differences))
    assert total == result['net_change']+2*negative
    if epsilon < Fraction(1, 2):
        result['uniform_error_dimension_bound'] = variation_bound(
            period, epsilon, negative, initial_zero=values[0] == 0)
    return result


def absorption_distribution(matrix, initial, horizon, *, max_steps=10000):
    """Exact finite Markov absorption probabilities. Nontermination allowed.

    Each row's missing mass exits. Missing initial probability contributes
    no later absorption. The routine never asserts eventual termination.
    """
    _integer(horizon, 'horizon', 0)
    _integer(max_steps, 'max_steps', 0)
    if horizon > max_steps:
        raise TimeoutError('exact absorption horizon exceeds explicit cap')
    matrix = tuple(tuple(_exact(value) for value in row) for row in matrix)
    size = len(matrix)
    if not size or any(len(row) != size for row in matrix):
        raise ValueError('a nonempty square matrix is required')
    if any(value < 0 for row in matrix for value in row) or any(sum(row) > 1 for row in matrix):
        raise ValueError('matrix must be substochastic')
    state = tuple(_exact(value) for value in initial)
    if len(state) != size or any(value < 0 for value in state) or sum(state) > 1:
        raise ValueError('initial subdistribution required')
    initial_mass = sum(state)
    exits = tuple(1-sum(row) for row in matrix)
    probabilities = []
    for _ in range(horizon):
        probabilities.append(sum(value*exit_probability
                                 for value, exit_probability in zip(state, exits)))
        state = tuple(sum(state[i]*matrix[i][j] for i in range(size)) for j in range(size))
    assert sum(probabilities)+sum(state) == initial_mass
    return dict(probabilities=tuple(probabilities), surviving_state=state,
                dimension=size, horizon=horizon,
                exact_scalar_products=horizon*(size*size+size))


def deterministic_delay(period):
    """The sharp d=p positive control: a path followed by absorption."""
    _integer(period, 'period')
    matrix = tuple(tuple(int(j == i+1) for j in range(period)) for i in range(period))
    return matrix, (1,)+(0,)*(period-1)


def geometric_rounding_control(period, *, max_power_bits=1000000):
    """Propose a dyadic q, then certify its rounding cutoff by integer powers.

    The parameter p is supplied. Floating point only proposes q; failure
    to certify raises an error. This is an explicitly paid finite control.
    """
    _integer(period, 'period')
    _integer(max_power_bits, 'max_power_bits')
    bits = 2*period.bit_length()+8
    if period*(bits+1) > max_power_bits:
        raise TimeoutError('integer-power verification exceeds explicit bit cap')
    if period > 2**40:
        raise ValueError('floating-point proposal period exceeds 2^40')
    denominator = 1 << bits
    numerator = int(denominator*exp(-log(2)/(period-Fraction(1, 2))))
    q = Fraction(numerator, denominator)
    if not 0 < q < 1:
        raise ArithmeticError('invalid proposed geometric parameter')
    before = q**(period-1)
    after = before*q
    if not before > Fraction(1, 2) > after:
        raise ArithmeticError('proposed geometric clock failed exact cutoff check')
    epsilon = max(1-before, after)
    margin = 1-2*epsilon
    assert 0 < margin <= Fraction(1, period)
    return dict(period_supplied=period, q=q, uniform_error=epsilon,
                rounding_margin=Fraction(1, 2)-epsilon,
                increment_dimension=1, cumulative_dimension=2,
                exact_before_above_half=True, exact_after_below_half=True,
                verification_numerator_bits=max(before.numerator.bit_length(), after.numerator.bit_length()),
                verification_denominator_bits=max(before.denominator.bit_length(), after.denominator.bit_length()))
