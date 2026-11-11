"""Necessary dimensions and exact controls for monomial recurrence models.

Periods are supplied, not discovered here. The theorem allows arbitrary
nonzero real coordinates; the executable controls use exact rationals.
"""

from fractions import Fraction
from math import prod

from linear_orbit_obstruction import multiplicative_order_certificate
from rational_readout_bounds import certificate as positive_certificate, cyclotomic_step


def certificate(period, max_period=10**9):
    """Bounds for an exact recurring rational root-marker readout.

    Positive coordinates inherit the rational-linear Galois bounds.
    With signs, each odd prime q instead forces d >= ord_q(2).
    Neither bound is a sufficient condition for a representation.
    """
    positive = positive_certificate(period, max_period)
    odd = [multiplicative_order_certificate(2, q)
           for q in positive['factorization'] if q != 2]
    return dict(period=period, factorization=positive['factorization'],
                positive_dimension_floor=positive['rational_linear_dimension_floor'],
                signed_dimension_floor=max([int(period > 1)] + [x['order'] for x in odd]),
                odd_prime_order_certificates=odd,
                scope='necessary dimensions for a recurring marker, not a constructor; no bound on decoder degree')


def monomial_step(state, matrix, constants=None):
    """One literal exact rational update, including negative integer powers.

    This is a control simulator, with no bit-complexity acceleration.
    """
    state = tuple(Fraction(x) for x in state)
    d = len(state)
    constants = (Fraction(1),) * d if constants is None else tuple(Fraction(c) for c in constants)
    if (not d or len(matrix) != d or len(constants) != d
            or any(len(row) != d for row in matrix)
            or any(type(b) is not int for row in matrix for b in row)
            or not all(state) or not all(constants)):
        raise ValueError('nonzero rational state/constants and a square integer exponent matrix required')
    return tuple(c * prod(z ** b for z, b in zip(state, row))
                 for c, row in zip(constants, matrix))


def positive_marker(state):
    """Quadratic rational marker for the positive cyclotomic control."""
    state = tuple(Fraction(z) for z in state)
    if len(state) < 2:
        raise ValueError('at least two coordinates required')
    denominator = sum((z - 1) ** 2 for z in state)
    if not denominator:
        raise ZeroDivisionError('the all-one state is outside this control orbit')
    return (state[0] - 1) * (state[0] - state[1]) / denominator


def positive_prime_control(prime, laps=2):
    """Sharp d=q-1 control whose positive latent trajectory never repeats.

    Hard caps bound literal rational arithmetic: already q=7 and two
    laps produce a coordinate with 16385 numerator bits. The exponent
    vector is an independent check, not a replacement for that work.
    """
    if type(prime) is not int or prime not in (3, 5, 7):
        raise ValueError('the literal control supports primes 3, 5, and 7')
    if type(laps) is not int or not 1 <= laps <= 2:
        raise ValueError('one or two literal laps required')
    d = prime - 1
    # Columns are 2*C*e_j, where C is multiplication by X modulo Phi_q.
    columns = [cyclotomic_step(tuple(int(i == j) for i in range(d)), 2)
               for j in range(d)]
    matrix = tuple(tuple(columns[j][i] for j in range(d)) for i in range(d))
    exponents = (1,) + (0,) * (d - 1)
    state = tuple(Fraction(2) ** v for v in exponents)
    initial = state
    maximum_bits = 2
    for t in range(laps * prime):
        assert positive_marker(state) == int(t % prime == 0)
        state = monomial_step(state, matrix)
        exponents = cyclotomic_step(exponents, 2)
        assert state == tuple(Fraction(2) ** v for v in exponents)
        maximum_bits = max(maximum_bits, *(max(z.numerator.bit_length(), z.denominator.bit_length())
                                           for z in state))
        if (t + 1) % prime == 0:
            assert state != initial and exponents[0] == 1 << (t + 1)
    return dict(prime=prime, dimension=d, literal_steps=laps * prime,
                nonzero_integer_power_evaluations=sum(bool(b) for row in matrix for b in row) * laps * prime,
                largest_coordinate_numerator_or_denominator_bits=maximum_bits,
                decoder_numerator_degree=2, decoder_denominator_degree=2,
                latent_orbit='infinite by the symbolic formula; literal finite prefixes checked')


def sign_marker(state, initial):
    """Indicator of a supplied initial vector on the sign cube."""
    if len(state) != len(initial) or not state or any(z not in (-1, 1) for z in (*state, *initial)):
        raise ValueError('two nonempty sign vectors of equal dimension required')
    return prod(Fraction(1 + a * z, 2) for a, z in zip(initial, state))


def signed_controls():
    """A seven-cycle in dimension three and an affine four-cycle in two."""
    cases = (
        dict(period=7, matrix=((0, 0, 1), (1, 0, 1), (0, 1, 0)),
             constants=(1, 1, 1), initial=(-1, 1, 1)),
        dict(period=4, matrix=((1, 1), (0, 1)),
             constants=(1, -1), initial=(1, 1)),
    )
    rows = []
    for case in cases:
        state = initial = tuple(Fraction(z) for z in case['initial'])
        period = case['period']
        for t in range(3 * period):
            assert sign_marker(state, initial) == int(t % period == 0)
            state = monomial_step(state, case['matrix'], case['constants'])
        assert state == initial
        rows.append(dict(**case, dimension=len(initial), literal_steps=3 * period,
                         decoder_polynomial_degree=len(initial)))
    return rows
