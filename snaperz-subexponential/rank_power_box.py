"""Integer points in a box with a short list of linear equalities.

The running time is exponential in the square of the number of variables,
polynomial in the bit lengths of the coefficients and box bounds.
"""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt


def _dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def _add(x, c, y):
    return tuple(a + c * b for a, b in zip(x, y, strict=True))


def _gcd(a, b):
    x, y = 1, 0
    while b:
        q, r = divmod(a, b)
        a, b = b, r
        x, y = y, x - q * y
    return abs(a), x if a > 0 else -x


def _cut(origin, basis, row, rhs):
    """Parametrize the integer solutions of one additional equation."""
    rhs -= _dot(row, origin)
    pivot, rest = None, []
    for v in basis:
        b = _dot(row, v)
        if not b:
            rest.append(v)
        elif pivot is None:
            pivot, a = v, b
        else:
            g, x = _gcd(a, b)
            y = (g - a * x) // b
            rest.append(_add(tuple((a // g) * t for t in v), -b // g, pivot))
            pivot = _add(tuple(x * t for t in pivot), y, v)
            a = g
    if pivot is None:
        return None if rhs else (origin, rest)
    if rhs % a:
        return None
    return _add(origin, rhs // a, pivot), rest


def _inverse(rows):
    n = len(rows)
    matrix = [[*map(Fraction, row), *(Fraction(i == j) for j in range(n))]
              for i, row in enumerate(rows)]
    for j in range(n):
        k = next((i for i in range(j, n) if matrix[i][j]), None)
        if k is None:
            return None
        matrix[k], matrix[j] = matrix[j], matrix[k]
        row = matrix[j]
        matrix[j] = [x / row[j] for x in row]
        for i in range(n):
            if i != j and matrix[i][j]:
                matrix[i] = _add(matrix[i], -matrix[i][j], matrix[j])
    return [row[n:] for row in matrix]


def _vertices(bounds, origin, basis):
    """Vertices of the real box slice in ambient coordinates."""
    rows = list(zip(*basis, strict=True))
    for fixed in combinations(range(len(bounds)), len(basis)):
        inverse = _inverse([rows[i] for i in fixed])
        if inverse is None:
            continue
        limits = [(-origin[i], bounds[i] - origin[i]) for i in fixed]
        for rhs in product(*limits):
            z = tuple(_dot(row, rhs) for row in inverse)
            x = tuple(u + _dot(row, z) for u, row in zip(origin, rows, strict=True))
            if all(0 <= v <= b for v, b in zip(x, bounds, strict=True)):
                yield x


def _reduced(basis, inner):
    """Exact LLL reduction in the diagonal metric of this slice."""
    basis = basis.copy()
    stars, norms = [], []
    while len(stars) < len(basis):
        k = len(stars)
        v = basis[k]
        for j in reversed(range(k)):
            q = round(inner(v, stars[j]) / norms[j])
            if q:
                v = _add(v, -q, basis[j])
        basis[k] = v
        star = v
        for u, norm in zip(stars, norms, strict=True):
            mu = inner(v, u) / norm
            if mu:
                star = _add(star, -mu, u)
        length = inner(star, star)
        if k and 4 * (length + mu * mu * norms[-1]) < 3 * norms[-1]:
            basis[k], basis[k - 1] = basis[k - 1], basis[k]
            stars.pop()
            norms.pop()
        else:
            stars.append(star)
            norms.append(length)
    return basis, stars, norms


def _search(bounds, origin, basis):
    if all(0 <= v <= b for v, b in zip(origin, bounds, strict=True)):
        return origin
    if not basis:
        return None
    d = len(bounds)
    low, high = [None] * d, [None] * d
    for point in _vertices(bounds, origin, basis):
        for i in range(d):
            if low[i] is None or point[i] < low[i][i]:
                low[i] = point
            if high[i] is None or point[i] > high[i][i]:
                high[i] = point
    if low[0] is None:
        return None
    widths = [high[i][i] - low[i][i] for i in range(d)]
    for i, width in enumerate(widths):
        if not width and any(v[i] for v in basis):
            value = low[i][i]
            if value.denominator != 1:
                return None
            row = tuple(int(j == i) for j in range(d))
            result = _cut(origin, basis, row, int(value))
            return None if result is None else _search(bounds, *result)
    center = tuple(sum(p[i] for p in low + high) / (2 * d) for i in range(d))
    weights = [1 / (width * width) if width else Fraction(0) for width in widths]

    def inner(x, y):
        return sum(a * b * w for a, b, w in zip(x, y, weights, strict=True))

    basis, stars, norms = _reduced(basis, inner)
    guess = origin
    last = inner(_add(center, -1, origin), stars[-1]) / norms[-1]
    for j in reversed(range(len(basis))):
        q = round(inner(_add(center, -1, guess), stars[j]) / norms[j])
        guess = _add(guess, q, basis[j])
    if all(0 <= v <= b for v, b in zip(guess, bounds, strict=True)):
        return guess
    # Every feasible point projects within this distance of the center.
    radius = isqrt(d // norms[-1]) + 1
    mid = round(last)
    for t in range(mid - radius, mid + radius + 1):
        if (t - last)**2 * norms[-1] <= d:
            answer = _search(bounds, _add(origin, t, basis[-1]), basis[:-1])
            if answer is not None:
                return answer
    return None


def box_point(bounds, equations):
    """Return one integer x with 0 <= x <= bounds and row.x = rhs, or None."""
    d = len(bounds)
    if any(b < 0 for b in bounds):
        return None
    origin = (0,) * d
    basis = [tuple(int(i == j) for j in range(d)) for i in range(d)]
    for row, rhs in equations:
        result = _cut(origin, basis, row, rhs)
        if result is None:
            return None
        origin, basis = result
    return _search(bounds, origin, basis)
