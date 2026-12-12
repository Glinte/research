"""Count primitive erodible period-26 cycles by width and erasure time."""

from collections import Counter
from math import isqrt

from period26_inventory import Inventory

# x marks width, y marks the deficit 4*width - maximum along each cycle.
# The numerator is shifted by 11 to ensure nonnegative exponents.
DEN = {(0, 0): 1, (24, 19): -1, (24, 6): -1, (46, 18): -1,
       (47, 22): -1, (47, 21): -1, (48, 25): 1, (52, 0): -1}


def build_numerator(inv):
    """The adjugate bounds the x-degree by the number of vertices."""
    n = len(inv.rows)
    result = Counter()
    for i, row in enumerate(inv.maximum_counts(n), 1):
        for m, k in row.items():
            for (dx, dy), v in DEN.items():
                if i+dx <= n:
                    result[i+dx, 4*i+11-m+dy] += k*v
    return {k: v for k, v in result.items() if v}


def _width(poly):
    values = [0]*(1+max(i for i, _ in poly))
    for (i, _), v in poly.items():
        values[i] += v
    return values


def _half(a, b, odd, modulus):
    # Extract the selected parity in a(x)*b(-x).
    result = [0]*((len(a)+len(b)-odd)//2)
    for i, v in enumerate(a):
        if v:
            for j in range((i+odd) % 2, len(b), 2):
                result[(i+j)//2] += (-v if j % 2 else v)*b[j]
    return result if modulus is None else [x % modulus for x in result]


def _multiply(poly, factor, prime, residue=None):
    """Multiply modulo prime and optionally extract one exponent residue."""
    out = Counter()
    for (i, j), a in poly.items():
        for (u, v), b in factor.items():
            x, y = i+u, j+v
            if residue is None:
                out[x, y] += a*b
            elif x % prime == residue[0] and y % prime == residue[1]:
                out[x//prime, y//prime] += a*b
    return {k: v % prime for k, v in out.items() if v % prime}


class Series:
    """Supply the validated period-26 graph from particle_arch.graphs."""

    def __init__(self, graph):
        self.numerator = build_numerator(Inventory.build(graph))
        self._factors = {}

    def cycles(self, n, modulus=None):
        """Total at width n, exactly or reduced modulo any positive integer."""
        if n < 0 or (modulus is not None and modulus < 1):
            raise ValueError("invalid width or modulus")
        a, b = _width(self.numerator), _width(DEN)
        while n:
            a = _half(a, b, n % 2, modulus)
            b = _half(b, b, 0, modulus)
            n //= 2
        return a[0]

    def _factor(self, p):
        if p not in self._factors:
            if p < 2 or any(p % j == 0 for j in range(2, isqrt(p)+1)):
                raise ValueError("expected prime modulus")
            factor = {(0, 0): 1}
            for _ in range(p-1):
                factor = _multiply(factor, DEN, p)
            self._factors[p] = factor
        return self._factors[p]

    def at(self, n, duration, prime, *, maximum=False):
        """Cycles with this duration (or exactly this maximum), modulo prime."""
        factor = self._factor(prime)
        deficit = 4*n+11-duration
        if n < 1 or duration < 1 or deficit < 0:
            return 0
        a = self.numerator
        if not maximum:
            a = _multiply(a, {(0, j): 1 for j in range(26)}, prime)
        while a and (n or deficit):
            a = _multiply(a, factor, prime, (n % prime, deficit % prime))
            n //= prime
            deficit //= prime
        return a.get((0, 0), 0) % prime


if __name__ == "__main__":
    import sys

    from particle_arch import graphs

    g, = graphs(sys.argv[1], (26,))
    series = Series(g)
    width = int(sys.argv[2])
    if len(sys.argv) > 4:
        print(series.at(width, int(sys.argv[3]), int(sys.argv[4])))
    else:
        print(series.cycles(width, int(sys.argv[3]) if len(sys.argv) > 3 else None))
