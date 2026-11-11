"""Exact controls for delayed permanent rational observations.

The source clock is supplied. These diagnostics construct no Snaperz
clock and make no claim that literal matrix or rational arithmetic is free.
"""

from fractions import Fraction

from monomial_readout_bounds import monomial_step


def _matrix(matrix):
    matrix = tuple(tuple(row) for row in matrix)
    d = len(matrix)
    if (not 1 <= d <= 32 or any(len(row) != d for row in matrix)
            or any(type(x) is not int for row in matrix for x in row)):
        raise ValueError('a square integer matrix of dimension 1..32 is required')
    return matrix


def _rank(matrix, binary=False):
    if binary:
        basis = {}
        for row in matrix:
            word = sum((x % 2) << j for j, x in enumerate(row))
            while word:
                pivot = word.bit_length() - 1
                if pivot not in basis:
                    basis[pivot] = word
                    break
                word ^= basis[pivot]
        return len(basis)
    rows = [list(map(Fraction, row)) for row in matrix]
    rank = 0
    for j in range(len(rows)):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        divisor = rows[rank][j]
        rows[rank] = [x / divisor for x in rows[rank]]
        for i in range(rank + 1, len(rows)):
            factor = rows[i][j]
            if factor:
                rows[i] = [a - factor * b for a, b in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def nilpotent_index(matrix, binary=False):
    """First k with rank(B^k)=rank(B^(k+1)), over Q or F_2.

    Uses literal exact matrix products and ranks; dimension is capped.
    Zero eigenvalues have disappeared from affine exponent recurrences
    at this index. The binary index instead bounds affine sign transients.
    """
    matrix = _matrix(matrix)
    d = len(matrix)
    power = tuple(tuple(int(i == j) for j in range(d)) for i in range(d))
    ranks = [d]
    for k in range(d + 1):
        power = tuple(tuple(sum(power[i][h] * matrix[h][j] for h in range(d))
                            for j in range(d)) for i in range(d))
        if binary:
            power = tuple(tuple(x % 2 for x in row) for row in power)
        ranks.append(_rank(power, binary))
        if ranks[-1] == ranks[-2]:
            return dict(index=k, ranks=ranks, matrix_products=k + 1,
                        field='F_2' if binary else 'Q')
    raise AssertionError('rank stabilization must occur by the dimension')


def settling_bounds(matrix):
    matrix = _matrix(matrix)
    rational = nilpotent_index(matrix)
    binary = nilpotent_index(matrix, binary=True)
    return dict(dimension=len(matrix), rational_rank_certificate=rational,
                binary_rank_certificate=binary,
                positive_delay_limit=rational['index'],
                signed_delay_limit=max(rational['index'], binary['index']))


def shift_matrix(dimension, signed=False):
    if type(dimension) is not int or not 1 <= dimension <= 32:
        raise ValueError('integer control dimension 1..32 required')
    return tuple(tuple(int(j == i + 1) if i < dimension - 1
                       else (2 * int(j == 0) if signed else 0)
                       for j in range(dimension)) for i in range(dimension))


def sharp_timer(dimension, signed=False):
    """A permanent step at t=d in d monomial coordinates.

    Positive: shift (2,...,2) toward a constant 1.
    Signed: shift (-1,...,-1) toward the square of the first coordinate;
    B is nonsingular over Q, but its binary nilpotent index is d.
    """
    matrix = shift_matrix(dimension, signed)
    state = (Fraction(-1 if signed else 2),) * dimension
    checks = 2 * dimension + 3
    for t in range(checks):
        value = (1 - state[0]) / 2 if signed else state[0] - 1
        assert value == int(t < dimension)
        state = monomial_step(state, matrix)
    assert state == (1,) * dimension
    return dict(dimension=dimension, signed=signed, first_permanent_zero=dimension,
                literal_monomial_steps=checks, bounds=settling_bounds(matrix))


def _newton_coefficients(values):
    differences = list(map(Fraction, values))
    coefficients = []
    while differences:
        coefficients.append(differences[0])
        differences = [b - a for a, b in zip(differences, differences[1:])]
    return tuple(coefficients)


def _newton_value(coefficients, offset):
    value, choose = Fraction(0), Fraction(1)
    for k, coefficient in enumerate(coefficients):
        value += coefficient * choose
        choose = choose * (offset - k) / (k + 1)
    return value


def finite_horizon_control(delay, horizon):
    """Polynomial interpolation under z->z+1 fits only the supplied horizon."""
    if (type(delay) is not int or type(horizon) is not int
            or not 1 <= delay <= horizon <= 32):
        raise ValueError('integer controls 1 <= delay <= horizon <= 32 required')
    coefficients = _newton_coefficients(int(t < delay) for t in range(horizon + 1))
    for t in range(horizon + 1):
        assert _newton_value(coefficients, t) == int(t < delay)
    after = _newton_value(coefficients, horizon + 1)
    assert after != 0 and after.denominator == 1
    return dict(delay=delay, horizon=horizon, latent_dimension=1,
                polynomial_degree=horizon, supplied_values=horizon + 1,
                value_at_horizon_plus_one=after.numerator,
                scope='one finite horizon only; the supplied delay is not discovered')


def noninvertible_control(delay):
    """Fixed quadratic map (x,y)->(x+1,x*y) permits an arbitrary supplied timer.

    From (1-delay,1), y first vanishes at delay. A polynomial of degree
    delay-1 interpolates its reciprocal on the earlier points; multiplying
    by y gives the exact bit at every time. The interpolation costs grow
    with the supplied delay and are not a clock algorithm.
    """
    if type(delay) is not int or not 1 <= delay <= 32:
        raise ValueError('integer supplied delay 1..32 required')
    origin = 1 - delay
    y, reciprocals = Fraction(1), []
    for t in range(delay):
        reciprocals.append(1 / y)
        y *= origin + t
    assert y == 0
    coefficients = _newton_coefficients(reciprocals)
    x, y = origin, Fraction(1)
    checks = 2 * delay + 3
    for t in range(checks):
        assert y * _newton_value(coefficients, x - origin) == int(t < delay)
        x, y = x + 1, x * y
    return dict(supplied_delay=delay, latent_dimension=2, update_degree=2,
                decoder_total_degree=delay, interpolation_values=delay,
                literal_quadratic_steps=checks,
                scope='irreversible polynomial escape with the clock preencoded; not a Snaperz constructor')
