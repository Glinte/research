"""Integer certificates closing the modular additive-invariant exception.

The all-length argument is in modular-invariant-obstruction.md. Finite base
certificates use integer combinations of literal sweep equations, so they
apply in every abelian target group, including composite moduli.
"""

from collections import Counter
import json
from math import gcd
from pathlib import Path

from snaperz import states, sweep
from template_synthesis import Template, catalan_domain, prefix_color


SHIELDED = {
    3: {
        4: (1, 2, 1, 0),
        5: (1, 2, 2, 0, 0),
        6: (1, 2, 2, 0, 1, 0),
        7: (1, 2, 2, 0, 1, 1, 0),
    },
    4: {
        6: (1, 3, 1, 1, 0, 0),
        7: (1, 3, 1, 1, 0, 1, 0),
        8: (1, 3, 3, 1, 0, 0, 0, 0),
        9: (1, 3, 3, 1, 0, 0, 0, 1, 0),
        10: (1, 3, 3, 3, 0, 0, 0, 0, 0, 0),
        11: (1, 3, 3, 3, 0, 0, 0, 1, 0, 0, 0),
    },
}


def valid(state):
    height = 0
    for value in state:
        if value < 0:
            return False
        height += value - 1
        if height < 0:
            return False
    return height == 0


def exact_cycle(seed, period, shielded=False):
    orbit, state = [], tuple(seed)
    for _ in range(period):
        if not valid(state) or state in orbit or (shielded and state[-1] != 0):
            raise AssertionError("invalid period or shielding certificate")
        orbit.append(state)
        state = sweep(state)
    if state != tuple(seed):
        raise AssertionError("cycle did not close")
    return orbit


def tiled_cycle_seed(n, period):
    blocks = SHIELDED[period]
    base = min(blocks)
    if n < base:
        raise ValueError("width too small for this block family")
    remainder = base + (n - base) % base
    return blocks[remainder] + blocks[base] * ((n - remainder) // base)


def coprime_cycle_seeds(n):
    if n == 4:
        return [(3, SHIELDED[3][4]), (5, (1, 1, 2, 0))]
    if n == 5:
        return [(3, SHIELDED[3][5]), (7, (1, 2, 1, 1, 0))]
    if n >= 6:
        return [(period, tiled_cycle_seed(n, period)) for period in (3, 4)]
    raise ValueError("coprime cycles are asserted only at widths at least four")


def literal_equations(n, color=None):
    diagram, domain = catalan_domain(n, color=color)
    template = Template(diagram, domain)
    inputs = [state for state in states(n)
              if color is None or prefix_color(state[:3]) == color]
    matrix = []
    for state in inputs:
        before = template.path_features(state)
        after = template.path_features(sweep(state))
        matrix.append([after.get(j, 0) - before.get(j, 0) for j in range(template.variables)])
    return template, inputs, matrix


def bezout(a, b):
    old_r, r, old_s, s, old_t, t = a, b, 1, 0, 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def integer_left_inverse(matrix):
    """Return B with B M=I, or None if the integer row lattice is not full."""
    rows = [list(row) for row in matrix]
    height, width = len(rows), len(rows[0])
    proof = [[int(i == j) for j in range(height)] for i in range(height)]

    def combine(a, x, b, y):
        return [a * u + b * v for u, v in zip(x, y)]

    for k in range(width):
        candidates = [i for i in range(k, height) if rows[i][k]]
        if not candidates:
            return None
        pivot = min(candidates, key=lambda i: abs(rows[i][k]))
        rows[k], rows[pivot] = rows[pivot], rows[k]
        proof[k], proof[pivot] = proof[pivot], proof[k]
        for j in range(k + 1, height):
            a, b = rows[k][k], rows[j][k]
            if not b:
                continue
            if b % a == 0:
                rows[j] = combine(1, rows[j], -b // a, rows[k])
                proof[j] = combine(1, proof[j], -b // a, proof[k])
            else:
                g, u, v = bezout(a, b)
                rows[k], rows[j] = (combine(u, rows[k], v, rows[j]),
                                    combine(-b // g, rows[k], a // g, rows[j]))
                proof[k], proof[j] = (combine(u, proof[k], v, proof[j]),
                                      combine(-b // g, proof[k], a // g, proof[j]))
        if rows[k][k] == -1:
            rows[k] = [-v for v in rows[k]]
            proof[k] = [-v for v in proof[k]]
        if rows[k][k] != 1:
            return None
        for j in range(height):
            if j != k and rows[j][k]:
                q = rows[j][k]
                rows[j] = combine(1, rows[j], -q, rows[k])
                proof[j] = combine(1, proof[j], -q, proof[k])
    certificate = proof[:width]
    verify_left_inverse(matrix, certificate)
    return certificate


def verify_left_inverse(matrix, certificate):
    width = len(matrix[0])
    if len(certificate) != width or any(len(row) != len(matrix) for row in certificate):
        raise AssertionError("wrong certificate shape")
    for i, coefficients in enumerate(certificate):
        if any(type(c) is not int for c in coefficients):
            raise AssertionError("certificate must use integers")
        for j in range(width):
            if sum(c * row[j] for c, row in zip(coefficients, matrix)) != int(i == j):
                raise AssertionError("integer left-inverse identity failed")


def binary_kernel(matrix):
    width, pivots = len(matrix[0]), {}
    for row in matrix:
        bits = sum(1 << j for j, value in enumerate(row) if value % 2)
        while bits:
            pivot = (bits & -bits).bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = bits
                break
            bits ^= pivots[pivot]
    basis = []
    for free in range(width):
        if free in pivots:
            continue
        bits = 1 << free
        for pivot in sorted(pivots, reverse=True):
            if (pivots[pivot] & bits).bit_count() % 2:
                bits ^= 1 << pivot
        basis.append([(bits >> j) & 1 for j in range(width)])
    return basis


def audit():
    blocks = [{"period": period, "width": n,
               "orbit": exact_cycle(seed, period, shielded=True)}
              for period, words in SHIELDED.items() for n, seed in words.items()]
    for n in range(4, 257):
        seeds = coprime_cycle_seeds(n)
        assert gcd(*(p for p, _ in seeds)) == 1
        for period, seed in seeds:
            assert len(seed) == n
            exact_cycle(seed, period)
    bases = []
    for color in (None, 0):
        for n in (5, 6):
            template, inputs, matrix = literal_equations(n, color=color)
            certificate = integer_left_inverse(matrix)
            assert certificate is not None
            bases.append({"width": n, "color": color, "variables": template.variables,
                          "input_states_lexicographic": inputs, "literal_equation_matrix": matrix,
                          "integer_left_inverse_sparse": [
                              [[j, c] for j, c in enumerate(row) if c] for row in certificate],
                          "identity_verified": True,
                          "largest_coefficient": max(abs(c) for row in certificate for c in row)})
    template, inputs, matrix = literal_equations(4)
    basis = binary_kernel(matrix)
    assert len(basis) == 1
    values = []
    for state in inputs:
        phi = sum(basis[0][j] * c for j, c in template.path_features(state).items()) % 2
        values.append({"state": state, "value": phi})
    assert Counter(r["value"] for r in values) == {0: 9, 1: 5}
    return {"scope": "exact finite certificates used by an all-length abelian-group theorem",
            "shielded_blocks": blocks, "tiled_cycle_audit_widths": [4, 256],
            "base_certificates": bases,
            "width_four_exception": {"edge_weights_mod_two": basis[0], "values": values},
            "limitations": ["prefix-sum additive path functions only",
                            "nonlinear combinations and noncommutative embeddings remain open",
                            "no canonical-period growth theorem or counting algorithm"]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + "\n")
