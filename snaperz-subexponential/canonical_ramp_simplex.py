"""Construct exponentially many lattice points in a canonical ramp hull.

Only a linear number of literal inverse sweeps builds the vertices. The
triangular rounding certificate is polynomial work per point, never a
canonical orbit membership test. See canonical-ramp-simplex.md.
"""

from fractions import Fraction

from arithmetic_return_family import inverse_sweep


def _width(width):
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    return width


def _ceil(value):
    return -(-value.numerator // value.denominator)


class RampSimplex:
    def __init__(self, width, *, native=False):
        self.width = n = _width(width)
        if type(native) is not bool or (native and n % 2):
            raise ValueError('native mode requires an even width and a boolean flag')
        self.native = native
        self.dimension = d = 2 * (n // 10) if native else n // 3
        vertices = [(n,) + (0,) * (n - 1)]
        for _ in range(d):
            vertices.append(inverse_sweep(vertices[-1]))
        self.vertices = tuple(vertices)
        self.constructor_work = dict(inverse_sweeps=d, inverse_gates=d * (n - 1),
                                     stored_coordinates=(d + 1) * n)

    @property
    def count(self):
        return 1 << self.dimension

    def point(self, bits):
        """Return a lattice point and its exact nonnegative barycentric weights.

        O(d^2) rational operations; denominators divide the product of n-i
        for 1<=i<=d. The certificate asserts hull membership, not canonicity.
        """
        bits = tuple(bits)
        n, d = self.width, self.dimension
        if (len(bits) != d
                or any(type(b) is not int or b not in (0, 1) for b in bits)):
            raise ValueError('one integer bit per simplex dimension required')
        weights, state = [Fraction(0)] * (d + 1), [0] * n
        for i in range(d, 0, -1):
            z = sum((weights[j] * self.vertices[j][i] for j in range(i + 1, d + 1)), Fraction(0))
            base = 1 + 2 * _ceil((z - 1) / 2) if self.native else _ceil(z)
            state[i] = base + (2 if self.native else 1) * bits[i - 1]
            weights[i] = (state[i] - z) / (n - i)
        weights[0] = 1 - sum(weights[1:])
        state[0] = n - sum(state[1:])
        assert weights[0] > 0 and min(weights) >= 0
        return dict(state=tuple(state), weights=tuple(weights))

    def affine_weights(self, state):
        """Unique affine coordinates; negative weights are allowed outside hull."""
        x, n, d = tuple(state), self.width, self.dimension
        if (len(x) != n or any(type(a) is not int or a < 0 for a in x)
                or sum(x) != n or any(x[d + 1:])):
            raise ValueError('nonnegative mass-n state supported in [0,d] required')
        weights = [Fraction(0)] * (d + 1)
        for i in range(d, 0, -1):
            z = sum((weights[j] * self.vertices[j][i] for j in range(i + 1, d + 1)), Fraction(0))
            weights[i] = (x[i] - z) / (n - i)
        weights[0] = 1 - sum(weights[1:])
        return tuple(weights)

    def decode(self, state):
        """Recover rounding bits, rejecting hull points outside this family."""
        x = tuple(state)
        weights = self.affine_weights(x)
        if min(weights) < 0:
            raise ValueError('point outside the simplex')
        bits, step = [], 2 if self.native else 1
        for i in range(1, self.dimension + 1):
            z = sum((weights[j] * self.vertices[j][i]
                     for j in range(i + 1, self.dimension + 1)), Fraction(0))
            base = 1 + 2 * _ceil((z - 1) / 2) if self.native else _ceil(z)
            delta = x[i] - base
            if delta not in (0, step):
                raise ValueError('point outside the rounding family')
            bits.append(delta // step)
        return tuple(bits)


def foreign_chord_state(width):
    """Noncanonical convex combination of R and I R at every width >= 4."""
    n = _width(width)
    if n < 4:
        raise ValueError('width at least four required')
    return dict(state=(n - 2, 2) + (0,) * (n - 2),
                weights=(1 - Fraction(2, n - 1), Fraction(2, n - 1)))
