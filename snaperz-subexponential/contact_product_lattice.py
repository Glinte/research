"""Contact row lattices of independent periodic factors and capped cycles.

Factor words are supplied explicitly. Their construction is not free in
a complete Snaperz computation. The cap-three description instead uses
the proved spatial normal form and performs no sweeps.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import gcd

from bounded_three import recognize


def _word(rows):
    rows = tuple(tuple(row) for row in rows)
    if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError('nonempty rectangular integer word required')
    if any(type(value) is not int for row in rows for value in row):
        raise ValueError('integer coordinates required')
    return rows


def product_generators(left, right):
    """Generate the lattice of (left[t % p], right[t % q]) in p+q-gcd rows.

Each witness is an integer combination of at most two actual product
phases. No lcm-length word is constructed. This also handles noncoprime
periods, including the phase correlations that a Cartesian product loses.
"""
    left, right = _word(left), _word(right)
    p, q = len(left), len(right)
    a, b, g = len(left[0]), len(right[0]), gcd(p, q)
    inverse = pow(p // g, -1, q // g) if q != g else 0

    def phase(i, j):
        assert (j - i) % g == 0
        return i + p * ((((j - i) // g) * inverse) % (q // g))

    rows, witnesses = [], []
    for r in range(g):
        rows.append(left[r] + right[r])
        witnesses.append(((r, 1),))
    for i in range(g, p):
        r = i % g
        rows.append(tuple(x - y for x, y in zip(left[i], left[r])) + (0,) * b)
        witnesses.append(((phase(i, r), 1), (r, -1)))
    for j in range(g, q):
        r = j % g
        rows.append((0,) * a + tuple(x - y for x, y in zip(right[j], right[r])))
        witnesses.append(((phase(r, j), 1), (r, -1)))
    assert len(rows) == p + q - g
    return {'rows': tuple(rows), 'witnesses': tuple(witnesses), 'gcd': g,
            'product_period': p * (q // g),
            'work': {'supplied_coordinates': p * a + q * b,
                     'generated_rows': len(rows), 'generated_coordinates': len(rows) * (a + b),
                     'crt_queries': p + q - 2 * g}}


@dataclass(frozen=True)
class CappedThreeLattice:
    width: int
    rank: int
    basis: tuple
    constant_columns: tuple
    phase_columns: tuple
    zero_columns: tuple
    tail_columns: tuple
    form: object

    def contains(self, vector):
        vector = tuple(vector)
        if len(vector) != self.width or any(type(x) is not int for x in vector):
            raise ValueError('integer vector of the stated width required')
        if not self.form.shields:
            return True
        if any(vector[i] for i in self.zero_columns):
            return False
        total = vector[self.constant_columns[0]]
        if any(vector[i] != total for i in self.constant_columns):
            return False
        values = []
        for group in self.phase_columns:
            if any(vector[i] != vector[group[0]] for i in group):
                return False
            values.append(vector[group[0]])
        return len(values) < 3 or sum(values) == total


def capped_three_lattice(state):
    """An integer basis and exact membership constraints, in O(width) work.

The returned basis has at most seven rows. A rejected input is outside
the entire-orbit occupancy cap, not a conclusion about erodibility.
"""
    form = recognize(state)
    if form is None:
        raise ValueError('the entire ordinary orbit must have occupancies at most three')
    n, tail = form.width, form.tail_width
    if not form.shields:
        basis = tuple(tuple(int(i == j) for i in range(n)) for j in range(n))
        return CappedThreeLattice(n, n, basis, (), (), (), tuple(range(n)), form)
    constants, groups, zeroes, start = [], {}, [], 0
    for width, phase in form.shields:
        constants.append(start + width - 1)
        groups.setdefault((1 - phase) % 3, []).append(start)
        zeroes.extend(range(start + 1, start + width - 1))
        start += width
    if tail:
        constants.append(n - 1)
    phase_columns = tuple(tuple(groups[key]) for key in sorted(groups))

    def indicator(indices):
        row = [0] * n
        for i in indices:
            row[i] = 1
        return row

    constant = indicator(constants)
    phases = [indicator(group) for group in phase_columns]
    if len(phases) == 3:
        last = phases[-1]
        basis = [tuple(x + y for x, y in zip(constant, last))]
        basis.extend(tuple(x - y for x, y in zip(row, last)) for row in phases[:-1])
    else:
        basis = [tuple(constant)] + [tuple(row) for row in phases]
    basis.extend(tuple(int(i == j) for i in range(n)) for j in range(start, n - 1))
    expected_rank = (tail or 1) + min(len(phases), 2)
    assert len(basis) == expected_rank
    return CappedThreeLattice(n, expected_rank, tuple(basis), tuple(constants),
                              phase_columns, tuple(zeroes), tuple(range(start, n)), form)


def determinant(matrix, work=None):
    """Exact Bareiss determinant, also used to verify saved minor certificates."""
    matrix = [list(row) for row in matrix]
    n = len(matrix)
    if any(len(row) != n for row in matrix):
        raise ValueError('square matrix required')
    work = Counter() if work is None else work
    work['determinant_calls'] += 1
    if not n:
        return 1
    sign = previous = 1
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if matrix[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
            sign = -sign
        value = matrix[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = matrix[i][j] * value - matrix[i][k] * matrix[k][j]
                assert numerator % previous == 0
                matrix[i][j] = numerator // previous
                work['bareiss_entries'] += 1
                work['peak_determinant_integer_bits'] = max(
                    work['peak_determinant_integer_bits'], abs(numerator).bit_length())
            matrix[i][k] = 0
        previous = value
    return sign * matrix[-1][-1]


def find_unit_minor(rows, trial_cap=100_000):
    """Bounded discovery, not a decision procedure for existence of a unit minor."""
    rows = _word(rows)
    if type(trial_cap) is not int or trial_cap < 0:
        raise ValueError('nonnegative integer trial cap required')
    width, chosen, basis, work = len(rows[0]), [], {}, Counter()
    for i, source in enumerate(rows):
        row = list(map(Fraction, source))
        work['rank_input_coordinates'] += width
        for k, pivot in sorted(basis.items()):
            coefficient = row[k]
            if coefficient:
                row = [a - coefficient * b for a, b in zip(row, pivot)]
                work['rational_elimination_coordinates'] += width
        if any(row):
            k = next(k for k, x in enumerate(row) if x)
            pivot = row[k]
            basis[k] = [x / pivot for x in row]
            chosen.append(i)
            if len(chosen) == width:
                break
    if len(chosen) < width:
        return {'status': 'rank_deficient', 'rank': len(chosen), 'work': dict(work)}
    if not trial_cap:
        return {'status': 'trial_cap', 'work': dict(work)}
    value = determinant([rows[i] for i in chosen], work)
    while abs(value) != 1:
        improved = False
        for position in range(width):
            for candidate in range(len(rows)):
                if candidate in chosen:
                    continue
                if work['determinant_calls'] == trial_cap:
                    return {'status': 'trial_cap', 'work': dict(work)}
                trial = chosen[:]
                trial[position] = candidate
                trial_value = determinant([rows[i] for i in trial], work)
                if 0 < abs(trial_value) < abs(value):
                    chosen, value, improved = trial, trial_value, True
                    break
            if improved:
                break
        if not improved:
            return {'status': 'no_unit_minor_found', 'work': dict(work)}
    return {'status': 'certified', 'row_indices': chosen,
            'determinant': value, 'work': dict(work)}
