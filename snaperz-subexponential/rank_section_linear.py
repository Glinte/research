"""Verify binary endpoint sections from a compressed list of gap counts."""

from itertools import combinations_with_replacement
from operator import mul

MOD = 257


def _dot(row, column):
    return sum(map(mul, row, column)) % MOD


def apply(matrix, column):
    """Apply a homogeneous map to a column (q[0], ..., q[s-1], 1)."""
    return tuple(_dot(row, column) for row in matrix)


def compose(after, before):
    """Map for traversing before and then after, over the field mod 257."""
    result = []
    for row in after:
        values = [0] * len(row)
        for coefficient, source in zip(row, before, strict=True):
            if coefficient:
                for i, x in enumerate(source):
                    values[i] += coefficient * x
        result.append(tuple(x % MOD for x in values))
    return tuple(result)


def _check_parameters(h, jump, s):
    if (
        not all(isinstance(x, int) for x in (h, jump, s))
        or h not in (3, 4)
        or jump not in (1, 2)
        or s < 2
    ):
        raise ValueError("need h=3,4, jump=1,2 and delay at least two")


def _first_row(h, jump, s, m):
    if not isinstance(m, int) or m <= 0:
        raise ValueError("expected a positive integral gap count")
    longs, remainder = divmod(438 - h * m, jump)
    if remainder or not 0 <= longs <= m:
        raise ValueError("infeasible gap count")
    # Multiplicity of the unknown first long bit among offsets 0,...,m-1.
    inverse = pow((m + s - 1) // s, -1, MOD)
    weights = [0, *(-len(range(i, m, s)) for i in range(1, s)), longs]
    return tuple(x * inverse % MOD for x in weights)


def section_matrix(h, jump, s, m):
    """Formal queue map for one section. Validity is tested separately."""
    _check_parameters(h, jump, s)
    first = _first_row(h, jump, s, m)
    basis = [tuple(int(i == j) for j in range(s + 1)) for i in range(s + 1)]
    period = [first, *basis[1:s]]
    # Remove m entries from the old queue followed by Y, whose last bit is one.
    future = basis[:s] + [period[i % s] for i in range(m - 1)] + [basis[s]]
    return (*future[m:], basis[s])


def _representatives(columns):
    """Keep actual inputs whose homogeneous quadratic lifts form a basis."""
    basis = {}
    for column in columns:
        row = [x * y % MOD for x, y in combinations_with_replacement(column, 2)]
        for i, coefficient in enumerate(row):
            if coefficient == 0:
                continue
            if i not in basis:
                inverse = pow(coefficient, -1, MOD)
                basis[i] = tuple(x * inverse % MOD for x in row[i:])
                yield column
                break
            for j, x in enumerate(basis[i], i):
                row[j] = (row[j] - coefficient * x) % MOD


class EndpointWord:
    """A verified gap word, with the final rule as root and delay len(initial).

    A rule is a gap count or a pair of earlier rule indices. The optional
    final queue specifies all its bits. A finite list needs no next start.
    """

    def __init__(self, h, jump, initial, rules, final=None):
        initial = tuple(initial)
        s = len(initial)
        _check_parameters(h, jump, s)
        if any(not isinstance(x, int) or x not in (0, 1) for x in initial):
            raise ValueError("nonbinary initial queue")
        self.h, self.jump = h, jump
        self.rules = tuple(rules)
        if not self.rules:
            raise ValueError("missing root rule")
        self.initial = (*initial, 1)
        self.sizes, self.maps = [], []
        for i, rule in enumerate(self.rules):
            if isinstance(rule, int):
                size = rule
                matrix = section_matrix(h, jump, s, rule)
            elif (
                isinstance(rule, tuple)
                and len(rule) == 2
                and all(isinstance(j, int) and 0 <= j < i for j in rule)
            ):
                left, right = rule
                size = self.sizes[left] + self.sizes[right]
                matrix = compose(self.maps[right], self.maps[left])
            else:
                raise ValueError("expected a gap count or two earlier rule indices")
            self.sizes.append(size)
            self.maps.append(matrix)
        self.size = self.sizes[-1]
        self._verify(s)
        self.final = apply(self.maps[-1], self.initial)[:-1]
        if final is not None and tuple(final) != self.final:
            raise ValueError("incompatible final queue")

    def _verify(self, s):
        pending = [set() for _ in self.rules]
        pending[-1].add(self.initial)
        for i in reversed(range(len(self.rules))):
            rule = self.rules[i]
            if isinstance(rule, int):
                first = _first_row(self.h, self.jump, s, rule)
                for q in pending[i]:
                    if q[0] != 1 or _dot(first, q) not in (0, 1):
                        raise ValueError("incompatible section input")
            else:
                left, right = rule
                for q in _representatives(pending[i]):
                    pending[left].add(q)
                    pending[right].add(apply(self.maps[left], q))
            pending[i].clear()

    def gap(self, k):
        """Return the size of zero-based gap k without expanding the word."""
        if not isinstance(k, int) or not 0 <= k < self.size:
            raise IndexError(k)
        i, q = len(self.rules) - 1, self.initial
        while isinstance(self.rules[i], tuple):
            left, right = self.rules[i]
            if k < self.sizes[left]:
                i = left
            else:
                k -= self.sizes[left]
                q = apply(self.maps[left], q)
                i = right
        s = len(q) - 1
        residue = k % s
        long = (
            q[residue]
            if residue
            else _dot(_first_row(self.h, self.jump, s, self.rules[i]), q)
        )
        return self.h + self.jump * long
