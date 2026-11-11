"""Necessary dimension bounds for rational readouts of rational linear dynamics.

The period is supplied. These routines certify arithmetic consequences of
the proof; they neither discover a Snaperz period nor construct its model.
"""

from fractions import Fraction
from math import lcm, prod

from linear_orbit_obstruction import factor_integer


class AuditLimit(Exception):
    pass


def carmichael(period):
    """Exponent of the finite group (Z/period Z)^*."""
    result = 1
    for prime, exponent in factor_integer(period).items():
        component = (2 ** (exponent - 2) if prime == 2 and exponent >= 3
                     else (prime - 1) * prime ** (exponent - 1))
        result = lcm(result, component)
    return result


def permutation_order_degree(order):
    """Minimum number of letters for a permutation of order divisible by order."""
    return sum(prime ** exponent for prime, exponent in factor_integer(order).items())


def certificate(period, max_period=10**9):
    if type(period) is not int or period < 1:
        raise ValueError("positive integer period required")
    if type(max_period) is not int or max_period < 1:
        raise ValueError("positive integer factoring cap required")
    if period > max_period:
        raise AuditLimit("supplied period exceeds the deterministic trial-division audit cap")
    factors = factor_integer(period)
    exponent = carmichael(period)
    prime_floor = max((prime - 1 for prime in factors), default=0)
    galois_floor = permutation_order_degree(exponent)
    return dict(period=period, factorization=factors, carmichael_exponent=exponent,
                carmichael_factorization=factor_integer(exponent),
                prime_dimension_floor=prime_floor, galois_dimension_floor=galois_floor,
                rational_linear_dimension_floor=max(prime_floor, galois_floor),
                scope="necessary dimension for an exact recurring rational root/count readout; not a model constructor")


def period_envelope(dimension, max_dimension=10000):
    """Every admitted period divides 2*lcm(1..D)*primorial(D+1)."""
    if type(dimension) is not int or dimension < 1:
        raise ValueError("positive integer effective rational dimension required")
    if dimension > max_dimension:
        raise AuditLimit("explicit period envelope exceeds its dimension cap")
    primes = [q for q in range(2, dimension + 2) if factor_integer(q) == {q: 1}]
    multiple = lcm(*range(1, dimension + 1))
    return 2 * multiple * prod(primes)


def cyclotomic_step(vector, scale=1):
    """Multiply by scale*X modulo 1+X+...+X^d, with no period oracle."""
    if not vector:
        raise ValueError("nonempty vector required")
    last = vector[-1]
    return tuple(scale * ((vector[i - 1] if i else 0) - last)
                 for i in range(len(vector)))


def projective_marker(vector):
    """Quadratic rational root marker on the scaled prime cyclotomic orbit.

    For d=q-1>=2, it is one on nonzero multiples of e_0 and zero on
    multiples of e_1,...,e_(d-1),(-1,...,-1). The denominator is positive
    on all nonzero real inputs. Validity on this orbit is proved in the note.
    """
    d = len(vector)
    if d < 2:
        raise ValueError("the projective control requires dimension at least two")
    denominator = (d + 1) * sum(v * v for v in vector) - sum(vector) ** 2
    if not denominator:
        raise ZeroDivisionError("zero vector has no projective marker")
    return Fraction(d * (vector[0] ** 2 - vector[0] * vector[1]), denominator)


def scaled_prime_control(prime, laps=3):
    """A sharp supplied prime-period control with an infinite latent orbit."""
    if type(prime) is not int or prime < 3 or prime > 101 or factor_integer(prime) != {prime: 1}:
        raise ValueError("an odd prime at most 101 is required for this explicit control")
    if type(laps) is not int or laps < 1:
        raise ValueError("positive integer lap count required")
    d = prime - 1
    initial = vector = (1,) + (0,) * (d - 1)
    maximum_bits = 1
    for t in range(laps * prime):
        assert projective_marker(vector) == int(t % prime == 0)
        vector = cyclotomic_step(vector, scale=2)
        maximum_bits = max(maximum_bits, max(abs(v).bit_length() for v in vector))
        if (t + 1) % prime == 0:
            assert vector == tuple((1 << (t + 1)) * v for v in initial)
            assert vector != initial
    return dict(prime=prime, rational_dimension=d, decoder_numerator_degree=2,
                decoder_denominator_degree=2, literal_steps=laps * prime,
                matrix_coordinate_updates=d * laps * prime,
                maximum_integer_bits=maximum_bits, latent_orbit="infinite",
                marker_period="supplied prime; exact symbolic control, not a Snaperz construction")
