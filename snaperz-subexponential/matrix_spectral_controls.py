"""Exact controls separating full matrix, spectral, and conjugacy invariants.

The positive example encodes the already-known first-three-cell color.
It is a representation control, not a new conserved quantity or counter.
"""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path

from snaperz import states, sweep
from template_synthesis import prefix_color


def identity(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def multiply(a, b):
    columns = tuple(zip(*b))
    return tuple(tuple(sum(x * y for x, y in zip(row, column)) for column in columns) for row in a)


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def transvection(n, i, j, value):
    matrix = [list(row) for row in identity(n)]
    matrix[i][j] += value
    return tuple(map(tuple, matrix))


def spectral_block(f, g, h):
    return ((1 + f*g*h, f, f*g, f*g*h),
            (g*h, 1, g, g*h), (h, 0, 1, h), (1, 0, 0, 1))


def characteristic(matrix):
    """Exact integer characteristic coefficients from Newton identities."""
    n, power, traces, elementary = len(matrix), identity(len(matrix)), [0], [1]
    for k in range(1, n + 1):
        power = multiply(power, matrix)
        traces.append(trace(power))
        numerator = sum((-1)**(i - 1) * elementary[k - i] * traces[i] for i in range(1, k + 1))
        assert numerator % k == 0
        elementary.append(numerator // k)
    return tuple((-1)**k * elementary[k] for k in range(n + 1))


def polynomial_product(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return tuple(result)


def color_parameters(state):
    a, b, c = state[:3]
    return ((int(a == 1), int(b >= 2), int(c > 0)),
            (int(a >= 3), int(b == 0), int(c > 0)),
            (int(a >= 2), int(b >= 2), 1))


def block_diagonal(blocks):
    size = sum(len(block) for block in blocks)
    result, offset = [[0] * size for _ in range(size)], 0
    for block in blocks:
        for i, row in enumerate(block):
            result[offset + i][offset:offset + len(block)] = row
        offset += len(block)
    return tuple(map(tuple, result))


def color_matrix(state):
    return block_diagonal([spectral_block(*parameters) for parameters in color_parameters(state)])


def local_factor(i, value, n):
    """Position-dependent invertible labels, each reading only one cell."""
    if n < 3 or not 0 <= i < n:
        raise ValueError("at least three cells required")
    blocks = [identity(4)] * 3
    if i == 0:
        values, edge = (value == 1, value >= 3, value >= 2), (0, 1)
    elif i == 1:
        values, edge = (value >= 2, value == 0, value >= 2), (1, 2)
    elif i == 2:
        values, edge = (value > 0, value > 0, True), (2, 3)
    else:
        values, edge = (False,) * 3, (0, 1)
    blocks = [transvection(4, *edge, int(v)) for v in values]
    if i == n - 1:
        blocks = [multiply(block, transvection(4, 3, 0, 1)) for block in blocks]
    return block_diagonal(blocks)


def literal_color_product(state):
    result = identity(12)
    for i, value in enumerate(state):
        result = multiply(result, local_factor(i, value, len(state)))
    return result


def color_characteristic(state):
    result = (1,)
    for f, g, h in color_parameters(state):
        result = polynomial_product(result, (1, -4 - f*g*h, 6, -4, 1))
    return result


def rational_rank(matrix):
    rows, rank = [list(map(Fraction, row)) for row in matrix], 0
    for column in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        divisor = rows[rank][column]
        rows[rank] = [v / divisor for v in rows[rank]]
        for i in range(rank + 1, len(rows)):
            multiple = rows[i][column]
            rows[i] = [a - multiple * b for a, b in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def rank_minus_identity(matrix):
    return rational_rank([[v - int(i == j) for j, v in enumerate(row)] for i, row in enumerate(matrix)])


def flat_multiply(a, b, modulus):
    x, y, z, w = a
    p, q, r, s = b
    return ((x*p + y*r) % modulus, (x*q + y*s) % modulus,
            (z*p + w*r) % modulus, (z*q + w*s) % modulus)


def flat_trace(a, modulus):
    return (a[0] + a[3]) % modulus


def two_generator_audit(modulus):
    group = [x for x in product(range(modulus), repeat=4) if (x[0]*x[3] - x[1]*x[2]) % modulus == 1]
    domains = [list(states(n)) for n in range(1, 7)]
    admitted, checked = 0, 0
    for u, v in product(group, repeat=2):
        uv = flat_multiply(u, v, modulus)
        u2v2 = flat_multiply(flat_multiply(u, u, modulus), flat_multiply(v, v, modulus), modulus)
        if flat_trace(u2v2, modulus) != flat_trace(flat_multiply(uv, uv, modulus), modulus):
            continue
        admitted += 1
        powers = [(1, 0, 0, 1)]
        for _ in range(6):
            powers.append(flat_multiply(powers[-1], u, modulus))
        for domain in domains:
            values = set()
            for state in domain:
                result = (1, 0, 0, 1)
                for a in state:
                    result = flat_multiply(result, flat_multiply(powers[a], v, modulus), modulus)
                values.add(flat_trace(result, modulus))
                checked += 1
            assert len(values) == 1
    return {"modulus": modulus, "SL2_size": len(group), "pairs": len(group)**2,
            "pairs_passing_width_two": admitted, "state_products_checked": checked}


def audit():
    blocks = []
    for f, g, h in product(range(2), repeat=3):
        matrix = identity(4)
        for i, j, value in ((0, 1, f), (1, 2, g), (2, 3, h), (3, 0, 1)):
            matrix = multiply(matrix, transvection(4, i, j, value))
        assert matrix == spectral_block(f, g, h)
        coefficients = characteristic(matrix)
        assert coefficients == (1, -4 - f*g*h, 6, -4, 1)
        blocks.append({"parameters": [f, g, h], "matrix": matrix, "characteristic": coefficients})
    checked, factor_checks = 0, 0
    for n in range(3, 11):
        for state in states(n):
            matrix = color_matrix(state)
            assert trace(matrix) == 12 + prefix_color(state[:3])
            assert color_characteristic(state) == color_characteristic(sweep(state))
            checked += 1
            if n <= 6:
                assert literal_color_product(state) == matrix
                factor_checks += 1
    before, after = (1, 1, 1), sweep((1, 1, 1))
    ranks = [rank_minus_identity(color_matrix(x)) for x in (before, after)]
    assert ranks[0] != ranks[1]
    assert characteristic(color_matrix(before)) == characteristic(color_matrix(after))
    color_zero = {state for state in states(5) if prefix_color(state[:3]) == 0}
    remaining, cycle_lengths = set(color_zero), []
    while remaining:
        state, length = min(remaining), 0
        while state in remaining:
            remaining.remove(state)
            state, length = sweep(state), length + 1
        cycle_lengths.append(length)
    assert sorted(cycle_lengths) == [5, 11, 13]
    return {"scope": "known-color spectral control and finite audit of the two-generator obstruction",
            "blocks": blocks, "spectral_states_checked": checked,
            "literal_factor_products_checked": factor_checks,
            "nonconjugacy_witness": {"before": before, "after": after,
                                      "ranks_P_minus_identity": ranks,
                                      "common_characteristic": characteristic(color_matrix(before))},
            "root_spectrum_levelset_at_width_five": {"cardinality": len(color_zero),
                                                      "cycle_lengths": sorted(cycle_lengths)},
            "two_generator_audits": [two_generator_audit(p) for p in (2, 3)],
            "limitations": ["the conserved color was already known",
                            "spectrum preservation does not imply matrix conjugacy",
                            "no new root-cycle isolation or fast iterator"]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + "\n")
