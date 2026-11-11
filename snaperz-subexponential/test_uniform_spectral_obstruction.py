from collections import deque
from fractions import Fraction
import json
from pathlib import Path
import unittest

from matrix_spectral_controls import characteristic, identity, multiply, trace
from snaperz import states, sweep
from uniform_spectral_obstruction import BinaryGeneralLinear, cyclic_components


def rational_inverse(matrix):
    n = len(matrix)
    rows = [[Fraction(v) for v in left+right] for left, right in zip(matrix, identity(n))]
    for i in range(n):
        pivot = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        divisor = rows[i][i]
        rows[i] = [value/divisor for value in rows[i]]
        for j in range(n):
            if i != j:
                multiplier = rows[j][i]
                rows[j] = [a-multiplier*b for a, b in zip(rows[j], rows[i])]
    return tuple(tuple(row[n:]) for row in rows)


def power(matrix, exponent):
    if exponent < 0:
        matrix, exponent = rational_inverse(matrix), -exponent
    result = identity(len(matrix))
    for _ in range(exponent):
        result = multiply(result, matrix)
    return result


def tensor(left, right):
    return tuple(tuple(a*b for a in row_left for b in row_right)
                 for row_left in left for row_right in right)


def literal_word(u, v, state):
    result = identity(len(u))
    for value in state:
        result = multiply(multiply(result, power(u, value)), v)
    return result


def independent_dyck_closure(group, u, v):
    """Grammar saturation: empty, concatenate, and nest; no root generators."""
    product, uv = group.product, group.product[u][v]
    start = group.identity, group.identity
    seen, queue = {start}, deque([start])

    def add(pair):
        if pair not in seen:
            seen.add(pair)
            queue.append(pair)

    while queue:
        left, phase = queue.popleft()
        add((product[product[u][left]][v], product[phase][uv]))
        for right, other_phase in tuple(seen):
            add((product[left][right], product[phase][other_phase]))
            add((product[right][left], product[other_phase][phase]))
    return seen


class UniformSpectralTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.group = BinaryGeneralLinear(3)

    def test_root_padding_identity_on_arbitrary_catalan_tails(self):
        tails = [()]+[x for n in range(1, 7) for x in states(n)]
        for length in range(3, 10):
            root = (length,)+(0,)*(length-1)
            cone = (length-1, 1)+(0,)*(length-2)
            for tail in tails:
                self.assertEqual(sweep(root+tail), cone+(sweep(tail) if tail else ()))
        # L=2 would couple at the boundary and is intentionally excluded.
        self.assertNotEqual(sweep((2, 0, 1)), (1, 1, 1))

    def test_root_identity_extrapolates_by_an_invertible_recurrence(self):
        u, v = ((1, 1), (0, 1)), ((2, 0), (1, 1))
        x, after = (2, 0, 1), sweep((2, 0, 1))
        px, pa = literal_word(u, v, x), literal_word(u, v, after)
        coefficients = characteristic(tensor(u, v))
        self.assertNotEqual(coefficients[-1], 0)

        def difference(t):
            left = multiply(multiply(power(u, t), power(v, t)), px)
            right = multiply(multiply(multiply(multiply(power(u, t-1), v), u), power(v, t-1)), pa)
            return trace(left)-trace(right)

        degree = len(coefficients)-1
        for t in range(-7, 9):
            self.assertEqual(sum(c*difference(t+degree-j) for j, c in enumerate(coefficients)), 0)
        c = multiply(multiply(multiply(power(u, -1), v), u), power(v, -1))
        self.assertEqual(difference(0), trace(px)-trace(multiply(c, pa)))

    def test_group_identities_and_balanced_word_factorization(self):
        group = self.group
        examples = list(group.pair_classes())[::11]
        for u, v, _ in examples:
            uv = group.product[u][v]
            wk = lambda k: group.conjugate(group.power(u, k), uv)
            c = group.product[group.product[group.product[group.inverse[u]][v]][u]][group.inverse[v]]
            self.assertEqual(c, group.product[wk(-2)][group.inverse[wk(-1)]])
            for k in range(8):
                root_next = group.product[group.power(u, k+1)][group.power(v, k+1)]
                root_now = group.product[group.power(u, k)][group.power(v, k)]
                self.assertEqual(wk(k), group.product[root_next][group.inverse[root_now]])
            for n in range(1, 7):
                for state in states(n):
                    product, height = group.identity, 0
                    for value in state:
                        height += value
                        product = group.product[product][wk(height-1)]
                        height -= 1
                    self.assertEqual(height, 0)
                    self.assertEqual(product, group.word(u, v, state))

    def test_finite_range_against_independent_context_free_saturation(self):
        group = self.group
        examples, sizes = [], set()
        for u, v, _ in group.pair_classes():
            reachable = group.dyck_range(u, v)
            if len(reachable) not in sizes:
                sizes.add(len(reachable))
                examples.append((u, v, reachable))
        self.assertIn(1176, sizes)
        for u, v, expected in examples:
            self.assertEqual(independent_dyck_closure(group, u, v), expected)

    def test_saved_exhaustive_matrix_audit_and_literal_witnesses(self):
        group = self.group
        result = json.loads(Path(__file__).with_name('results').joinpath('uniform-spectral-obstruction.json').read_text())
        index = {matrix: i for i, matrix in enumerate(group.matrices)}
        covered, constant = set(), 0
        self.assertEqual(len(group.matrices), 168)
        self.assertEqual(len(result['classes']), 197)
        for record in result['classes']:
            u, v = index[tuple(record['u'])], index[tuple(record['v'])]
            orbit = {(group.conjugate(h, u), group.conjugate(h, v)) for h in range(168)}
            self.assertEqual(len(orbit), record['simultaneous_conjugacy_class_size'])
            self.assertTrue(covered.isdisjoint(orbit))
            covered.update(orbit)
            possible = group.dyck_range(u, v)
            self.assertEqual(len(possible), record['dyck_range_size'])
            all_constant = all(group.spectra[a] == group.spectra[b] for a, b in possible)
            self.assertEqual(all_constant, record['all_width_spectrum_constant'])
            if all_constant:
                constant += len(orbit)
            else:
                witness = record['invariance_failure']
                state = tuple(witness['state'])
                self.assertEqual(sweep(state), tuple(witness['after']))
                matrices = [tuple(tuple(row >> j & 1 for j in range(3)) for row in group.matrices[a])
                            for a in (u, v)]
                polynomials = [tuple(int(c) % 2 for c in characteristic(literal_word(*matrices, x)))
                               for x in (state, sweep(state))]
                self.assertNotEqual(*polynomials)
                self.assertEqual(polynomials[0], tuple(witness['before_spectrum']))
                self.assertEqual(polynomials[1], tuple(witness['after_spectrum']))
        self.assertEqual(len(covered), 28224)
        self.assertEqual(constant, 2856)

    def test_noncommuting_factors_can_have_constant_spectrum(self):
        u = ((1, 1, 0), (0, 1, 0), (0, 0, 1))
        v = ((1, 0, 0), (0, 1, 1), (0, 0, 1))
        self.assertNotEqual(multiply(u, v), multiply(v, u))
        for n in range(1, 7):
            for state in states(n):
                self.assertEqual(characteristic(literal_word(u, v, state)), (1, -3, 3, -1))

    def test_cyclic_graph_claim_is_checked_only_on_a_finite_domain(self):
        for n in range(1, 10):
            self.assertEqual(cyclic_components(n)['components'], 1)


if __name__ == '__main__':
    unittest.main()
