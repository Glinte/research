"""Recover moving strip boundaries from group differences to a hidden word."""

from itertools import combinations, product
from random import Random

from arithmetic_return_family import inverse_sweep
from rank_charge_decode import successors
from test_rank_clock_predict import adjusted, cycle


def sites(n, left, right):
    if left == 0:
        assert 2 <= right < n
        return [right - 1, right]
    assert 7 <= left < right <= n and left + 1 < n
    return list(range(left - 6, left + 2)) + ([right] if right < n else [])


def strips(n, h, m, x):
    groups = []
    for a in range(3):
        left = h - (a + 1) * m + x if h >= 3 * m + 7 else 0
        right = h + 1 + a * m + x if h + 3 * m < n else n
        assert left <= h < right and right - left <= 6 * m + 7
        groups.append(sites(n, left, right))
    return groups


def test_positions():
    for m in (16, 23, 257):
        n = 10 * m
        for h in range(n):
            first = strips(n, h, m, 1)
            last = strips(n, h, m, m - 1)
            assert last == [[i + m - 2 for i in group] for group in first]
            for a, b in combinations(first, 2):
                for i, j in product(a, b):
                    assert min(abs(abs(i - j) - d * m) for d in range(1, 5)) <= 7


def replay(rows, masses, left, right, start, reference):
    """Use the noncommutative group of affine maps z -> ±z + a."""
    n = len(rows[0])
    indices = sites(n, left, right)
    modulus = 2 * n + 1

    def encode(i, amount):
        return (-1 if (amount + i) % 2 else 1, (amount + i) % modulus)

    def multiply(x, y):
        return x[0] * y[0], (x[1] + x[0] * y[1]) % modulus

    def invert(x):
        return x[0], -x[0] * x[1] % modulus

    def read(t):
        def letter(i):
            return encode(i, masses[i][(t + 1) % len(rows)] - masses[i][t])

        hidden = invert(letter(reference))
        return {i: multiply(letter(i), hidden) for i in indices}

    initial = rows[start]
    strip = initial[left:right]
    if right < n:
        strip += (masses[right][start] - sum(initial[:right]),)
    if left:
        cuts = range(left - 6, left + 1)
        m = tuple(masses[i][start] for i in cuts)
        possible = {tuple(masses[i][start] - sum(initial[:i]) for i in cuts)}
        prefix = sum(initial[:left])
    for step in range(2 * n):
        t = (start + step) % len(rows)
        x = read(t)
        s = left if left else right - 1
        zero = s if strip[s - left] else s + 1
        key = multiply(invert(x[zero]), encode(zero, 0))
        u = {i: (multiply(x[i], key)[1] - i + n) % modulus - n for i in indices}

        incoming = 0
        if left:
            charge = tuple(u[i] for i in cuts)
            after = tuple(a + b for a, b in zip(m, charge, strict=True))
            possible = {z for y in possible for z in successors(n, m, y, charge, after)}
            (new_prefix,) = {after[-1] - y[-1] for y in possible}
            incoming = prefix - new_prefix
            prefix, m = new_prefix, after
        strip = list(inverse_sweep(strip))
        strip[0] += incoming
        if right < n:
            strip[-1] += u[right]
        assert tuple(strip[: right - left]) == rows[(t + 1) % len(rows)][left:right]


def test_hidden_input():
    random = Random(621)
    for n in (16, 21, 22):
        rows = cycle((n,) + (0,) * (n - 1))
        masses = [None] + [adjusted(rows, i) for i in range(1, n)]
        for left, right in [(0, 7), (7, 11), (11, n)]:
            outside = sorted(set(range(1, n)) - set(sites(n, left, right)))
            for _ in range(8):
                replay(
                    rows,
                    masses,
                    left,
                    right,
                    random.randrange(len(rows)),
                    random.choice(outside),
                )
