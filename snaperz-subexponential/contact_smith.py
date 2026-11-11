"""Exact Smith certificates for finite supplied contact matrices.

Return U, D, V with U*A*V=D, using only unimodular row and column
operations. Trajectory discovery and matrix construction are separate.
The operation cap bounds the named integer-entry updates, not bit work.
"""


class SmithLimit(Exception):
    pass


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def multiply(a, b):
    if not a:
        return []
    if not b:
        return [[] for _ in a]
    return [[sum(x * y for x, y in zip(row, column)) for column in zip(*b)] for row in a]


def determinant(matrix):
    """Fraction-free determinant, also used to check unimodular witnesses."""
    a = [list(row) for row in matrix]
    n = len(a)
    if any(len(row) != n for row in a):
        raise ValueError('square matrix required')
    if not n:
        return 1
    sign, previous = 1, 1
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                value = a[i][j] * a[k][k] - a[i][k] * a[k][j]
                if value % previous:
                    raise ArithmeticError('nonexact Bareiss division')
                a[i][j] = value // previous
            a[i][k] = 0
        previous = a[k][k]
    return sign * a[-1][-1]


def smith(matrix, max_work=10000000):
    a = [list(row) for row in matrix]
    m, n = len(a), len(a[0]) if a else 0
    if any(len(row) != n or any(type(x) is not int for x in row) for row in a):
        raise ValueError('rectangular integer matrix required')
    if type(max_work) is not int or max_work < 1:
        raise ValueError('positive work budget required')
    u, v = identity(m), identity(n)
    work = dict(selected_work=0, entry_updates=0, pivot_checks=0,
                elementary_operations=0,
                peak_integer_bits=max(1, max((abs(x).bit_length() for row in a for x in row), default=0)))

    def charge(kind, amount):
        if work['selected_work'] + amount > max_work:
            raise SmithLimit('Smith construction budget; no certificate')
        work[kind] += amount
        work['selected_work'] += amount

    def peak(values):
        work['peak_integer_bits'] = max(work['peak_integer_bits'],
                                        max((abs(x).bit_length() for x in values), default=0))

    def swap_rows(i, j):
        charge('elementary_operations', 1)
        a[i], a[j] = a[j], a[i]
        u[i], u[j] = u[j], u[i]

    def swap_columns(i, j):
        charge('elementary_operations', 1)
        charge('entry_updates', 2 * (m + n))
        for row in a + v:
            row[i], row[j] = row[j], row[i]

    def add_row(i, j, coefficient):
        charge('elementary_operations', 1)
        charge('entry_updates', m + n)
        a[i] = [x + coefficient * y for x, y in zip(a[i], a[j])]
        u[i] = [x + coefficient * y for x, y in zip(u[i], u[j])]
        peak(a[i] + u[i])

    def add_column(i, j, coefficient):
        charge('elementary_operations', 1)
        charge('entry_updates', m + n)
        for row in a + v:
            row[i] += coefficient * row[j]
        peak(row[i] for row in a + v)

    rank = 0
    for k in range(min(m, n)):
        choices = []
        for i in range(k, m):
            for j in range(k, n):
                charge('pivot_checks', 1)
                if a[i][j]:
                    choices.append((abs(a[i][j]), i, j))
        if not choices:
            break
        _, i, j = min(choices)
        if i != k:
            swap_rows(i, k)
        if j != k:
            swap_columns(j, k)
        while True:
            restart = False
            for i in range(k + 1, m):
                charge('pivot_checks', 1)
                if a[i][k]:
                    quotient = a[i][k] // a[k][k]
                    add_row(i, k, -quotient)
                    if a[i][k]:
                        swap_rows(i, k)
                        restart = True
                        break
            if restart:
                continue
            for j in range(k + 1, n):
                charge('pivot_checks', 1)
                if a[k][j]:
                    quotient = a[k][j] // a[k][k]
                    add_column(j, k, -quotient)
                    if a[k][j]:
                        swap_columns(j, k)
                        restart = True
                        break
            if restart:
                continue
            bad = None
            for i in range(k + 1, m):
                for j in range(k + 1, n):
                    charge('pivot_checks', 1)
                    if a[i][j] % a[k][k]:
                        bad = i
                        break
                if bad is not None:
                    break
            if bad is None:
                break
            # Expose an entry not divisible by the pivot. The next
            # Euclidean column step strictly reduces its absolute value.
            add_row(k, bad, 1)
        if a[k][k] < 0:
            charge('elementary_operations', 1)
            charge('entry_updates', m + n)
            a[k] = [-x for x in a[k]]
            u[k] = [-x for x in u[k]]
        rank += 1
    diagonal = [a[k][k] for k in range(rank)]
    return dict(diagonal=diagonal, rank=rank, free_rank=n - rank,
                torsion=[d for d in diagonal if d > 1],
                left=u, normal=a, right=v, work=work)


def verify(matrix, certificate):
    """Check the integer identity, diagonal divisibility and unimodularity."""
    m, n = len(matrix), len(matrix[0]) if matrix else 0
    if any(len(row) != n or any(type(x) is not int for x in row) for row in matrix):
        return False
    u, d, v = (certificate[key] for key in ('left', 'normal', 'right'))
    for value, rows, columns in ((u, m, m), (d, m, n), (v, n, n)):
        if len(value) != rows or any(len(row) != columns or any(type(x) is not int for x in row)
                                      for row in value):
            return False
    if abs(determinant(u)) != 1 or abs(determinant(v)) != 1:
        return False
    if multiply(multiply(u, matrix), v) != d:
        return False
    diagonal = certificate['diagonal']
    if (len(diagonal) > min(m, n) or any(type(x) is not int or x <= 0 for x in diagonal)
            or any(b % a for a, b in zip(diagonal, diagonal[1:]))
            or certificate['rank'] != len(diagonal) or certificate['free_rank'] != n - len(diagonal)
            or certificate['torsion'] != [x for x in diagonal if x > 1]):
        return False
    return all(value == (diagonal[i] if i == j and i < len(diagonal) else 0)
               for i, row in enumerate(d) for j, value in enumerate(row))
