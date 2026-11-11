"""Finite polynomial-group bounds and a compact infinite-order escape.

The shared-model bound uses Abboud's odd-prime theorem and the proved
full/tail sweep group. The explicit lift gives one-step simulation only.
"""

from fractions import Fraction
from math import factorial

from sweep_tail_group import prime_support_certificate


def factorial_v3(value):
    if type(value) is not int or value < 0:
        raise ValueError('a nonnegative integer is required')
    total = 0
    while value:
        value //= 3
        total += value
    return total


def minkowski_three(dimension):
    """Odd-prime Minkowski exponent M_Q(d,3), including dimension zero."""
    if type(dimension) is not int or dimension < 0:
        raise ValueError('a nonnegative integer dimension is required')
    half = dimension // 2
    return half + factorial_v3(half)


def alternating_dimension_bound(degree):
    """Least D allowed by 3**v3(degree!) dividing a finite polynomial group.

    No factorial or permutation group is materialized. This is a necessary
    bound for a finite group surjecting onto a group containing Alt(degree).
    """
    if type(degree) is not int or degree < 5:
        raise ValueError('a permutation degree of at least five is required')
    required = factorial_v3(degree)
    low, high = 0, 2 * required
    while low < high:
        middle = (low + high) // 2
        if minkowski_three(middle) >= required:
            high = middle
        else:
            low = middle + 1
    assert minkowski_three(low) >= required > minkowski_three(low - 1)
    return dict(permutation_degree=degree, required_three_valuation=required,
                rational_dimension_at_least=low,
                capacity_at_bound=minkowski_three(low),
                capacity_below_bound=minkowski_three(low - 1))


def shared_polynomial_bound(width, field_degree=1):
    if type(field_degree) is not int or field_degree < 1:
        raise ValueError('a positive integer number-field degree is required')
    group = prime_support_certificate(width)
    certified = group['alternating_containment_certified']
    bound = alternating_dimension_bound(group['catalan_states']) if certified else None
    dimension = (bound['rational_dimension_at_least'] + field_degree - 1) // field_degree if bound else None
    return dict(width=width, catalan_states=group['catalan_states'],
                alternating_containment_certified=certified,
                status='certified' if certified else 'sufficient_group_test_inconclusive',
                field_degree=field_degree, coordinates_at_least=dimension,
                bound=bound, canonical_sweeps=0,
                scope='Nonconstant shared full-domain A/P encoding by polynomial automorphisms generating a finite group.')


def _delta_zero(value, bound):
    product = Fraction(1)
    for j in range(1, bound + 1):
        product *= j - value
    return product / factorial(bound)


def _delta_one(value, bound):
    product = Fraction(1)
    for j in range(2, bound + 1):
        product *= j - value
    return value * product / factorial(bound - 1)


def _gate(left, right, bound, inverse):
    """A polynomial extension; the branch flag is a circuit parameter."""
    zero_left = _delta_zero(left, bound)
    if inverse:
        new_left = left + (1 - zero_left) * (1 - left * _delta_zero(right, bound))
    else:
        new_left = left - 1 + zero_left + (right + 1) * _delta_one(left, bound)
    return new_left, left + right - new_left


def _sweep(vector, bound, inverse=False, tail=False):
    result = list(vector)
    indices = range(int(tail), len(result) - 1)
    if inverse:
        indices = reversed(indices)
    for i in indices:
        result[i], result[i + 1] = _gate(result[i], result[i + 1], bound, inverse)
    return tuple(result)


def _rational_vector(vector):
    vector = tuple(vector)
    if not vector or any(type(x) is not int and not isinstance(x, Fraction) for x in vector):
        raise ValueError('a nonempty integer/rational vector is required')
    return tuple(Fraction(x) for x in vector)


def polynomial_sweep(vector, inverse=False, tail=False):
    """Polynomial circuit agreeing with the sweep on the Catalan domain.

    It is NOT asserted to be a polynomial automorphism off that domain.
    The paired-register construction below is an actual automorphism.
    """
    vector = _rational_vector(vector)
    return _sweep(vector, len(vector), inverse, tail)


def _lift(data, scratch, inverse=False, tail=False):
    """Three polynomial shears/swap, valid also over a dual-number ring."""
    bound = len(data)
    if not inverse:
        forwarded = _sweep(data, bound, tail=tail)
        second = tuple(a + b for a, b in zip(scratch, forwarded))
        recovered = _sweep(second, bound, inverse=True, tail=tail)
        first = tuple(a - b for a, b in zip(data, recovered))
        return second, first
    first, second = scratch, data
    recovered = _sweep(second, bound, inverse=True, tail=tail)
    first = tuple(a + b for a, b in zip(first, recovered))
    forwarded = _sweep(first, bound, tail=tail)
    second = tuple(a - b for a, b in zip(second, forwarded))
    return first, second


def polynomial_lift(data, scratch, inverse=False, tail=False):
    """Invertible polynomial update on 2n rational coordinates.

    With scratch zero and Catalan data it performs exactly one A or P
    sweep and restores scratch to zero. Arbitrary rational points are
    permitted; the explicit inverse works there too.
    """
    data, scratch = _rational_vector(data), _rational_vector(scratch)
    if len(data) != len(scratch):
        raise ValueError('data and scratch must have equal dimension')
    return _lift(data, scratch, inverse, tail)


def active_jacobian_block(width):
    """One diagonal 2x2 block of the lifted derivative at the fixed origin.

    Its real eigenvalues have product -1 and nonzero sum, proving infinite
    order for every width >=2. No numerical eigenvalue computation is used.
    """
    if type(width) is not int or width < 2:
        raise ValueError('width at least two is required')
    harmonic = sum((Fraction(1, j) for j in range(1, width + 1)), Fraction(0))
    c, d = width + 1 - harmonic, 1 + harmonic
    block = ((c, Fraction(1)), (1 - d * c, -d))
    return dict(width=width, harmonic=harmonic, block=block,
                trace=c - d, determinant=Fraction(-1))
