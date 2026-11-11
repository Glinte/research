"""Bounded-precision arithmetic for a proved isolated signed-cycle identity.

The readout needs an exact determinant oracle and a proved rational
identity. It does not certify an arbitrary oracle from sampled outputs.
The supplied matrix oracle explicitly pays for its full finite matrix.
"""

from dataclasses import dataclass
from random import Random


class ReadoutLimit(RuntimeError):
    pass


class LocalRing:
    """(Z/5^precision Z)[u]/(u^degree-2), degree a power of two."""

    def __init__(self, degree, precision):
        if (type(degree) is not int or degree < 1 or degree & (degree-1) or
                type(precision) is not int or precision < 1):
            raise ValueError('power-of-two degree and positive precision required')
        self.degree, self.precision = degree, precision
        self.modulus = 5**precision
        self.zero = (0,)*degree
        self.one = (1,)+(0,)*(degree-1)
        self.products = self.coefficient_products = self.inversions = 0

    def constant(self, value):
        return (value % self.modulus,)+(0,)*(self.degree-1)

    def add(self, a, b):
        return tuple((x+y) % self.modulus for x, y in zip(a, b))

    def neg(self, a):
        return tuple(-x % self.modulus for x in a)

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def mul(self, a, b):
        self.products += 1
        out = [0]*self.degree
        for i, x in enumerate(a):
            if not x:
                continue
            for j, y in enumerate(b):
                if y:
                    self.coefficient_products += 1
                    k = i+j
                    out[k % self.degree] += x*y*(2 if k >= self.degree else 1)
        return tuple(x % self.modulus for x in out)

    def power(self, a, exponent):
        if type(exponent) is not int or exponent < 0:
            raise ValueError('nonnegative integer exponent required')
        out = self.one
        while exponent:
            if exponent & 1:
                out = self.mul(out, a)
            exponent >>= 1
            if exponent:
                a = self.mul(a, a)
        return out

    def unit(self, a):
        return any(x % 5 for x in a)

    def inverse(self, a):
        if not self.unit(a):
            raise ZeroDivisionError('nonunit in the five-adic extension ring')
        self.inversions += 1
        field = LocalRing(self.degree, 1)
        b = field.power(tuple(x % 5 for x in a), 5**self.degree-2)
        self.products += field.products
        self.coefficient_products += field.coefficient_products
        precision = 1
        while precision < self.precision:
            b = self.mul(b, self.sub(self.constant(2), self.mul(a, b)))
            precision *= 2
        assert self.mul(a, b) == self.one
        return b

    def work(self):
        return {'ring_products': self.products, 'coefficient_products': self.coefficient_products,
                'ring_inversions': self.inversions, 'extension_degree': self.degree,
                'five_adic_precision': self.precision,
                'element_bits_bound': self.degree*self.modulus.bit_length()}


@dataclass(frozen=True)
class Jet:
    ring: LocalRing
    value: tuple
    derivative: tuple

    @classmethod
    def constant(cls, ring, value):
        return cls(ring, ring.constant(value), ring.zero)

    def coerce(self, other):
        if type(other) is int:
            return Jet.constant(self.ring, other)
        if not isinstance(other, Jet) or other.ring is not self.ring:
            raise ValueError('dual numbers must use the same ring')
        return other

    def __add__(self, other):
        other = self.coerce(other)
        return Jet(self.ring, self.ring.add(self.value, other.value),
                   self.ring.add(self.derivative, other.derivative))

    __radd__ = __add__

    def __neg__(self):
        return Jet(self.ring, self.ring.neg(self.value), self.ring.neg(self.derivative))

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        r = self.ring
        return Jet(r, r.mul(self.value, other.value),
                   r.add(r.mul(self.derivative, other.value), r.mul(self.value, other.derivative)))

    __rmul__ = __mul__

    def inverse(self):
        r = self.ring
        inv = r.inverse(self.value)
        return Jet(r, inv, r.neg(r.mul(self.derivative, r.mul(inv, inv))))

    def __truediv__(self, other):
        return self*self.coerce(other).inverse()

    def __pow__(self, exponent):
        if type(exponent) is not int or exponent < 0:
            raise ValueError('nonnegative integer exponent required')
        out, base = Jet.constant(self.ring, 1), self
        while exponent:
            if exponent & 1:
                out = out*base
            exponent >>= 1
            if exponent:
                base = base*base
        return out


def ring_for_bound(bound, max_degree=512):
    if type(bound) is not int or bound < 1:
        raise ValueError('positive integer matrix/degree bound required')
    if type(max_degree) is not int or max_degree < 1:
        raise ValueError('positive extension-degree cap required')
    precision, modulus = 1, 5
    while modulus <= bound:
        precision += 1
        modulus *= 5
    degree = 1
    while 5**degree <= 8*bound+4:
        degree *= 2
        if degree > max_degree:
            raise ReadoutLimit('extension-degree cap; no count extracted')
    return LocalRing(degree, precision)


def extract(oracle, bound, *, seed=821, max_attempts=32, max_degree=512):
    """Extract ell and sigma, CONDITIONAL on the proved determinant identity.

oracle(z+e) returns the exact pair (f(z)+e*f'(z), g(z)+e*g'(z)),
or None if it has established that a determinant is a nonunit.
It must not use None for an unproved resource or computation failure.
"""
    if type(max_attempts) is not int or max_attempts < 1:
        raise ValueError('positive attempt cap required')
    ring, rng, calls = ring_for_bound(bound, max_degree), Random(seed), 0
    for attempt in range(1, max_attempts+1):
        point = tuple(rng.randrange(5) for _ in range(ring.degree))
        if not ring.unit(point):
            continue
        calls += 1
        result = oracle(Jet(ring, point, ring.one))
        if result is None:
            continue
        f, g = result
        if not ring.unit(f.value) or not ring.unit(g.value):
            continue
        ratio = f/g
        denominator = ring.sub(ring.one, ring.mul(ratio.value, ratio.value))
        if not ring.unit(denominator):
            raise ValueError('oracle output violates the supplied isolated-cycle identity')
        length = ring.mul(ring.constant(-2), ring.mul(point,
                     ring.mul(ratio.derivative, ring.inverse(denominator))))
        ell = length[0]
        if any(length[1:]) or not 1 <= ell <= bound or ell % 2 != 1:
            raise ValueError('readout violates the proved odd-length bound')
        sign = ring.mul(ring.sub(ring.one, ratio.value),
               ring.mul(ring.inverse(ring.add(ring.one, ratio.value)),
                        ring.inverse(ring.power(point, ell))))
        if sign not in (ring.one, ring.constant(-1)):
            raise ValueError('readout does not give a binary cycle sign')
        return {'status': 'extracted_under_identity', 'odd_cycle_length': ell,
                'cycle_sign': 1 if sign == ring.one else -1,
                'attempts': attempt, 'determinant_pairs_requested': calls,
                'bound': bound, 'point': point, 'work': ring.work()}
    return {'status': 'evaluation_point_budget', 'attempts': max_attempts,
            'determinant_pairs_requested': calls, 'bound': bound, 'work': ring.work()}


def validate_permutation(image, signs, root=0):
    image, signs = tuple(image), tuple(signs)
    size = len(image)
    if (not size or any(type(j) is not int for j in image) or
            set(image) != set(range(size)) or type(root) is not int or not 0 <= root < size or
            len(signs) != size or any(type(s) is not int or s not in (-1, 1) for s in signs)):
        raise ValueError('nonempty signed permutation and valid root required')
    return image, signs


def double_and_contract(image, signs, root=0):
    image, signs = validate_permutation(image, signs, root)
    labels = [(x, phase) for x in range(len(image)) for phase in (0, 1) if (x, phase) != (root, 0)]
    indices = {x: i for i, x in enumerate(labels)}
    output, weights = [], []
    for x, phase in labels:
        target = (x, 1) if phase == 0 else (image[x], 0)
        sign = 1 if phase == 0 else signs[x]
        if target == (root, 0):
            target = (root, 1)
        output.append(indices[target])
        weights.append(sign)
    return tuple(output), tuple(weights), labels


def determinant(matrix, work):
    """Gaussian elimination over dual numbers, or None for a nonunit determinant."""
    a = [list(row) for row in matrix]
    size, ring = len(a), a[0][0].ring
    result = Jet.constant(ring, 1)
    for i in range(size):
        pivot = next((j for j in range(i, size) if ring.unit(a[j][i].value)), None)
        if pivot is None:
            return None
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            result = -result
        result = result*a[i][i]
        inverse = a[i][i].inverse()
        for j in range(i+1, size):
            if a[j][i].value == ring.zero and a[j][i].derivative == ring.zero:
                continue
            factor = a[j][i]*inverse
            for k in range(i+1, size):
                a[j][k] = a[j][k]-factor*a[i][k]
                work['dual_entry_updates'] += 1
            a[j][i] = Jet.constant(ring, 0)
    return result


def matrix_oracle(image, signs, *, max_states=128):
    """Explicit charged baseline; never an implicit Snaperz determinant solver."""
    image, signs = validate_permutation(image, signs)
    if type(max_states) is not int or max_states < 1:
        raise ValueError('positive explicit-matrix cap required')
    size = len(image)
    if size > max_states:
        raise ReadoutLimit('explicit matrix-state cap; no determinant constructed')
    work = {'input_permutation_states': size, 'matrices_constructed': 0,
            'matrix_entries_constructed': 0, 'dual_entry_updates': 0}

    def evaluate(z):
        results = []
        for factor in (-1, 1):
            a = [[Jet.constant(z.ring, int(i == j)) for j in range(size)] for i in range(size)]
            work['matrices_constructed'] += 1
            work['matrix_entries_constructed'] += size*size
            for j, i in enumerate(image):
                a[i][j] = a[i][j]+factor*signs[j]*z
            result = determinant(a, work)
            if result is None:
                return None
            results.append(result)
        return tuple(results)

    return evaluate, work
