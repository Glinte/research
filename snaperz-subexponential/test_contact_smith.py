from itertools import combinations, permutations
from math import gcd
from random import Random
import unittest

from contact_smith import SmithLimit, determinant, smith, verify


def permutation_determinant(a):
    n = len(a)
    answer = 0
    for p in permutations(range(n)):
        inversions = sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
        term = (-1) ** inversions
        for i in range(n):
            term *= a[i][p[i]]
        answer += term
    return answer


class SmithTests(unittest.TestCase):
    def test_independent_determinantal_divisors(self):
        random = Random(210018)
        for m, n in ((1, 4), (4, 1), (2, 3), (3, 2), (3, 3), (4, 4)):
            for _ in range(15):
                matrix = [[random.randrange(-4, 5) for _ in range(n)] for _ in range(m)]
                result = smith(matrix)
                self.assertTrue(verify(matrix, result))
                product = 1
                for k in range(1, min(m, n) + 1):
                    divisor = 0
                    for rows in combinations(range(m), k):
                        for columns in combinations(range(n), k):
                            minor = [[matrix[i][j] for j in columns] for i in rows]
                            divisor = gcd(divisor, permutation_determinant(minor))
                    product *= result['diagonal'][k - 1] if k <= result['rank'] else 0
                    self.assertEqual(product, divisor)

    def test_rank_deficiency_and_composite_torsion(self):
        for matrix, diagonal in (([[2, 0], [0, 3]], [1, 6]),
                                 ([[2, 4, 0], [4, 8, 0]], [2]),
                                 ([[0, 0], [0, 0]], []),
                                 ([[4, 0, 0], [0, 6, 0], [0, 0, 8]], [2, 4, 24])):
            actual = smith(matrix)
            self.assertEqual(actual['diagonal'], diagonal)
            self.assertTrue(verify(matrix, actual))

    def test_bareiss_against_permutations(self):
        random = Random(21)
        for n in range(5):
            for _ in range(20):
                a = [[random.randrange(-5, 6) for _ in range(n)] for _ in range(n)]
                self.assertEqual(determinant(a), permutation_determinant(a))

    def test_caps_and_bad_inputs(self):
        with self.assertRaises(SmithLimit):
            smith([[1, 2], [3, 4]], max_work=1)
        with self.assertRaises(ValueError):
            smith([[1], [2, 3]])
        with self.assertRaises(ValueError):
            smith([[True]])
        matrix = [[1, 2], [3, 4]]
        result = smith(matrix)
        result['right'][0][0] += 1
        self.assertFalse(verify(matrix, result))
        result = smith(matrix)
        result['left'] = [[1]]
        result['normal'] = [result['normal'][0]]
        self.assertFalse(verify(matrix, result))
        result = smith(matrix)
        result['free_rank'] += 1
        self.assertFalse(verify(matrix, result))


if __name__ == '__main__':
    unittest.main()
