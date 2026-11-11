from fractions import Fraction
from itertools import combinations, permutations
import json
from math import comb
from pathlib import Path
import unittest

from canonical_spectral_obstruction import (
    SignedPermutationGroup, audit, binary_three_dimensional_audit,
)
from matrix_spectral_controls import characteristic, identity, multiply, trace
from scalar_counter import _advance
from snaperz import states
from test_uniform_spectral_obstruction import literal_word, power, tensor


def difference(left, right):
    return tuple(tuple(a-b for a, b in zip(row, other))
                 for row, other in zip(left, right))


def determinant(matrix):
    """Small exact determinant, independent of Newton trace identities."""
    result = 0
    for perm in permutations(range(len(matrix))):
        inversions = sum(perm[i] > perm[j] for i in range(len(perm))
                         for j in range(i+1, len(perm)))
        term = (-1)**inversions
        for i, j in enumerate(perm):
            term *= matrix[i][j]
        result += term
    return result


def exterior(matrix, degree):
    subsets = list(combinations(range(len(matrix)), degree))
    return tuple(tuple(determinant(tuple(tuple(matrix[i][j] for j in columns)
                                          for i in rows)) for columns in subsets)
                 for rows in subsets)


def commutator(u, v):
    return multiply(multiply(multiply(power(u, -1), v), u), power(v, -1))


def adjoint(matrix):
    return tuple(tuple(value.conjugate() for value in row) for row in zip(*matrix))


def norm_squared(matrix):
    return sum((value.conjugate()*value).real for row in matrix for value in row)


def binary_matrix(rows):
    return tuple(tuple(row >> j & 1 for j in range(len(rows))) for row in rows)


def mod_two(matrix):
    return tuple(tuple(int(value) % 2 for value in row) for row in matrix)


class CanonicalSpectralTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = json.loads(Path(__file__).with_name('results').joinpath(
            'canonical-spectral-obstruction.json').read_text())

    def test_physical_first_root_edge_and_formal_commutator(self):
        pairs = [(((2, 1), (0, 1)), ((1, 0), (1, 1))),
                 (((2, 1, 0), (0, 1, 1), (1, 0, 1)),
                  ((1, 1, 0), (0, 2, 1), (1, 0, 1)))]
        for u, v in pairs:
            c = commutator(u, v)
            for n in range(2, 11):
                root = (n,)+(0,)*(n-1)
                after = list(root)
                _advance(after)
                self.assertEqual(tuple(after), (n-1, 1)+(0,)*(n-2))
                self.assertEqual(literal_word(u, v, root), multiply(power(u, n), power(v, n)))
                self.assertEqual(literal_word(u, v, after),
                                 multiply(multiply(power(u, n), c), power(v, n)))

    def test_exterior_recurrence_including_backward_extrapolation(self):
        u = ((2, 1, 0), (0, 1, 1), (1, 0, 1))
        v = ((1, 1, 0), (0, 2, 1), (1, 0, 1))
        c = commutator(u, v)
        for k in range(1, 4):
            eu, ev, ec = exterior(u, k), exterior(v, k), exterior(c, k)
            r = comb(3, k)
            self.assertEqual(exterior(multiply(u, v), k), multiply(eu, ev))
            coefficients = characteristic(tensor(eu, ev))
            degree = len(coefficients)-1
            self.assertEqual(degree, r*r)
            self.assertNotEqual(coefficients[-1], 0)
            sequence = {}
            for n in range(-4, degree+3):
                root = multiply(power(u, n), power(v, n))
                image = multiply(multiply(power(u, n), c), power(v, n))
                sequence[n] = trace(exterior(root, k))-trace(exterior(image, k))
                from_powers = multiply(multiply(power(eu, n), difference(identity(r), ec)),
                                       power(ev, n))
                self.assertEqual(sequence[n], trace(from_powers))
            self.assertEqual(sequence[1], 0)
            self.assertEqual(sequence[0], r-trace(ec))
            for start in range(-4, 3):
                self.assertEqual(sum(coefficient*sequence[start+degree-j]
                                     for j, coefficient in enumerate(coefficients)), 0)
            # Consecutive positive indices determine index zero, since the
            # recurrence constant is nonzero. No negative-width state is used.
            recovered = -sum(coefficient*sequence[degree-j]
                             for j, coefficient in enumerate(coefficients[:-1]))
            self.assertEqual(Fraction(recovered, coefficients[-1]), sequence[0])

    def test_signed_permutation_tables_against_literal_matrices(self):
        for d in (2, 3):
            group = SignedPermutationGroup(d)
            matrices = [group.matrix(i) for i in range(len(group.elements))]
            for i, u in enumerate(matrices):
                self.assertEqual(multiply(adjoint(u), u), identity(d))
                self.assertEqual(matrices[group.inverse[i]], adjoint(u))
                self.assertEqual(group.traces[i], trace(u))
                for j, v in enumerate(matrices):
                    self.assertEqual(matrices[group.product[i][j]], multiply(u, v))

    def test_exhaustive_orthogonal_counts_and_delayed_literal_failures(self):
        for record in self.result['exact_orthogonal_controls']:
            d = record['dimension']
            computed = json.loads(json.dumps(audit(d)))
            self.assertEqual(computed, record)
            self.assertEqual(record['ordered_pairs'], record['commuting_pairs']+record['noncommuting_pairs'])
            for example in record['representative_failures']:
                u, v = (tuple(map(tuple, example[key])) for key in ('u', 'v'))
                self.assertNotEqual(multiply(u, v), multiply(v, u))
                for n in range(2, example['width']+1):
                    root = (n,)+(0,)*(n-1)
                    after = list(root)
                    _advance(after)
                    before, later = trace(literal_word(u, v, root)), trace(literal_word(u, v, after))
                    if n == example['width']:
                        self.assertEqual(before, example['root_trace'])
                        self.assertEqual(later, example['first_image_trace'])
                        self.assertNotEqual(before, later)
                    else:
                        self.assertEqual(before, later)
        self.assertIn('6', self.result['exact_orthogonal_controls'][1]['first_failure_width_counts'])
        self.assertIn('8', self.result['exact_orthogonal_controls'][2]['first_failure_width_counts'])

    def test_unitary_and_singular_hermitian_norm_identities(self):
        # Rational orthogonal and genuinely complex unitary controls.
        orthogonal = (((Fraction(3, 5), -Fraction(4, 5)),
                       (Fraction(4, 5), Fraction(3, 5))), ((1, 0), (0, -1)))
        unitary = (((1j, 0, 0), (0, 1, 0), (0, 0, -1j)),
                   ((0, 0, 1), (1, 0, 0), (0, 1, 0)))
        for u, v in (orthogonal, unitary):
            d = len(u)
            for matrix in (u, v):
                self.assertEqual(multiply(adjoint(matrix), matrix), identity(d))
            # Use adjoints, so complex controls never pass through Fraction.
            c = multiply(multiply(multiply(adjoint(u), v), u), adjoint(v))
            gap = norm_squared(difference(multiply(u, v), multiply(v, u)))
            self.assertGreater(gap, 0)
            self.assertEqual(gap, 2*d-2*trace(c).real)

        hermitian_pairs = [(((0, 0), (0, 2)), ((1, 3), (3, -1))),
                           (((0, 1j), (-1j, 2)), ((2, 1), (1, 0)))]
        for u, v in hermitian_pairs:
            self.assertEqual(adjoint(u), u)
            self.assertEqual(adjoint(v), v)
            uv = multiply(u, v)
            gap = trace(multiply(power(u, 2), power(v, 2)))-trace(multiply(uv, uv))
            self.assertGreater(gap.real, 0)
            self.assertEqual(2*gap, norm_squared(difference(uv, multiply(v, u))))

    def test_nonidentity_unipotent_commutator_can_have_constant_spectrum(self):
        u = ((1, 1, 0), (0, 1, 0), (0, 0, 1))
        v = ((1, 0, 0), (0, 1, 1), (0, 0, 1))
        c = commutator(u, v)
        self.assertEqual(c, ((1, 0, -1), (0, 1, 0), (0, 0, 1)))
        self.assertNotEqual(c, identity(3))
        self.assertEqual(power(difference(c, identity(3)), 2), ((0, 0, 0),)*3)
        for n in range(1, 7):
            for state in states(n):
                self.assertEqual(characteristic(literal_word(u, v, state)), (1, -3, 3, -1))

    def test_binary_exhaustion_and_unipotence_insufficiency(self):
        record = self.result['binary_three_dimensional_control']
        self.assertEqual(json.loads(json.dumps(binary_three_dimensional_audit())), record)
        self.assertEqual(record['ordered_pairs'], 28224)
        self.assertEqual(record['all_width_constant_spectrum_pairs'], 2856)
        self.assertEqual(record['unipotent_commutator_pairs'], 13608)
        for example in record['representative_failures']+[record['unipotence_is_not_sufficient']]:
            u, v = (binary_matrix(example[key]) for key in ('u', 'v'))
            for n in range(2, example['width']+1):
                root = (n,)+(0,)*(n-1)
                after = list(root)
                _advance(after)
                before, later = [tuple(int(c) % 2 for c in characteristic(literal_word(u, v, state)))
                                 for state in (root, after)]
                if n == example['width']:
                    self.assertEqual(before, tuple(example['root_spectrum']))
                    self.assertEqual(later, tuple(example['first_image_spectrum']))
                    self.assertNotEqual(before, later)
                else:
                    self.assertEqual(before, later)
        example = record['unipotence_is_not_sufficient']
        u, v, c = (binary_matrix(example[key]) for key in ('u', 'v', 'commutator'))
        # Directly solve U C V = V U over F_2, independently of the group's
        # inverse and characteristic-polynomial implementations.
        self.assertEqual(mod_two(multiply(multiply(u, c), v)), mod_two(multiply(v, u)))
        self.assertNotEqual(c, identity(3))
        self.assertEqual(mod_two(power(difference(c, identity(3)), 3)), ((0, 0, 0),)*3)


if __name__ == '__main__':
    unittest.main()
