"""Orders at z=0 and z=1 of determinants of monomial matrices in GF(2)[z].

An entry is an exponent, or None for zero. Polynomials are sets of exponents.
No operation allocates a dense array indexed by an exponent.
"""

from collections import Counter
from math import inf


ONE = frozenset({0})
ZERO = frozenset()


def product(f, g):
    if len(g) < len(f):
        f, g = g, f
    out = set()
    for a in f:
        out.symmetric_difference_update(a + b for b in g)
    return frozenset(out)


def exact_division(f, g):
    if not g:
        raise ZeroDivisionError
    if not f or g == ONE:
        return f
    remainder = set(f)
    lead = max(g)
    q = set()
    while remainder:
        shift = max(remainder) - lead
        if shift < 0:
            raise ValueError("inexact polynomial division")
        q.add(shift)
        remainder.symmetric_difference_update(a + shift for a in g)
    return frozenset(q)


def order_one(f):
    """Multiplicity at 1 in GF(2), by splitting on the highest exponent bit."""
    if not f:
        return inf
    order = 0
    while len(f) > 1:
        top = 1 << (max(f).bit_length() - 1)
        low = {a for a in f if a < top}
        high = {a - top for a in f if a >= top}
        if low == high:
            order += top
            f = high
        else:
            f = low ^ high
    return order


def determinant(matrix, work=None):
    """Sparse fraction-free elimination. All stored entries are minors."""
    a = [[ZERO if x is None else frozenset({x}) for x in row] for row in matrix]
    n = len(a)
    if n == 0:
        return ONE
    denominator = ONE
    for i in range(n - 1):
        p = next((k for k in range(i, n) if a[k][i]), None)
        if p is None:
            return ZERO
        a[i], a[p] = a[p], a[i]
        pivot = a[i][i]
        for j in range(i + 1, n):
            left = a[j][i]
            for k in range(i + 1, n):
                f = product(pivot, a[j][k]) ^ product(left, a[i][k])
                a[j][k] = exact_division(f, denominator)
                if work is not None:
                    work["largest_minor"] = max(work["largest_minor"], len(a[j][k]))
        denominator = pivot
    return a[-1][-1]


def blocks(matrix):
    """Split over connected components of the row-column incidence graph.

    A rectangular component gives a zero determinant. Represent it by None.
    """
    n = len(matrix)
    near = [[] for _ in range(2 * n)]
    for i, row in enumerate(matrix):
        for j, x in enumerate(row):
            if x is not None:
                near[i].append(n + j)
                near[n + j].append(i)
    seen = set()
    for v in range(2 * n):
        if v in seen:
            continue
        seen.add(v)
        todo = [v]
        rows, cols = [], []
        while todo:
            u = todo.pop()
            if u < n:
                rows.append(u)
            else:
                cols.append(u - n)
            for w in near[u]:
                if w not in seen:
                    seen.add(w)
                    todo.append(w)
        if len(rows) != len(cols):
            yield None
            return
        cols.sort()
        yield tuple(tuple(matrix[i][j] for j in cols) for i in sorted(rows))


class Minors:
    """Monomial determinant valuation oracle with a deterministic sparse backend."""

    def __init__(self):
        self.work = Counter()
        self.cache = {(): (0, 0)}

    def orders(self, matrix):
        """Return the two multiplicities, or (inf, inf) for a zero determinant."""
        self.work["calls"] += 1
        found = self.cache.get(matrix)
        if found is not None:
            return found
        n = len(matrix)
        self.work["matrices"] += 1
        self.work["dimension"] = max(self.work["dimension"], n)
        if n == 1:
            a = matrix[0][0]
            result = (inf, inf) if a is None else (a, 0)
        elif n == 2:
            (a, b), (c, d) = matrix
            f = {a + d} if a is not None and d is not None else set()
            if b is not None and c is not None:
                f ^= {b + c}
            result = min(f, default=inf), order_one(f)
        else:
            first = second = 0
            for part in blocks(matrix):
                if part is None:
                    first = second = inf
                    break
                if len(part) == n:
                    self.work["eliminations"] += 1
                    f = determinant(part, self.work)
                    first, second = min(f, default=inf), order_one(f)
                    break
                a, b = self.orders(part)
                first += a
                second += b
            result = first, second
        self.cache[matrix] = result
        return result

    def order(self, matrix, at_one=False):
        """Single-place interface for backends that can certify one order cheaply."""
        return self.orders(matrix)[at_one]

    def residual(self, row, matrix, column, entry=None, at_one=False):
        """Order of entry + row inv(matrix) column, for an invertible matrix."""
        if not matrix or not any(x is not None for x in row) or not any(
                y is not None for y in column):
            return inf if entry is None else (0 if at_one else entry)
        denominator = self.order(matrix, at_one)
        if denominator == inf:
            raise ValueError("singular pivot matrix")
        bordered = tuple(r + (y,) for r, y in zip(matrix, column))
        return self.order(bordered + (row + (entry,),), at_one) - denominator
