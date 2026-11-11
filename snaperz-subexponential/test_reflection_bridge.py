from collections import Counter
import unittest

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import retiming_word_fast
from crossing_duality import retiming_word
from cut_reflection import contact_conjugator, opposite, reflection, triangle
from reflection_bridge import (contact_reflection_diagonal, suffix_triangle,
                               tail_suffix_triangle)
from reflection_fixed_points import ReflectionTable
from snaperz import states, sweep


def prime(x):
    return (x[0] + 1,) + x[1:] + (0,) if x else (1,)


class ReflectionBridgeTests(unittest.TestCase):
    def test_all_small_catalan_states_including_foreign_cycles(self):
        table = ReflectionTable(9)
        for n in range(1, 10):
            fixed = 0
            for x in states(n):
                f = contact_conjugator(x)
                d = retiming_word_fast(x)
                self.assertEqual(suffix_triangle(f), d)
                self.assertEqual(tail_suffix_triangle(f), inverse_sweep(d))
                work = Counter()
                k = contact_reflection_diagonal(x, work)
                self.assertEqual(k, reflection(x))
                self.assertEqual(work['forward_sweeps'], n - 1)
                self.assertEqual(work['forward_gates'], (n - 1)**2)
                self.assertEqual(k[-1], x[-1])
                fixed += k == x
            self.assertEqual(fixed, table.count(n, 1 - n))

    def test_separator_lemma_including_empty_inner_and_suffix(self):
        for m in range(6):
            for size in range(6 - m):
                for w in states(m):
                    for v in states(size):
                        tail = suffix_triangle(v)
                        for _ in range(m):
                            tail = sweep(tail)
                        self.assertEqual(tail_suffix_triangle(prime(w) + v),
                                         prime(tail_suffix_triangle(w)) + tail)

    def test_triangular_words_use_only_disjoint_commutations(self):
        for n in range(1, 31):
            u = [j for start in range(n - 2, -1, -1)
                 for j in range(start, n - 1)]
            sb = list(range(n - 2, -1, -1)) + [
                j for start in range(n - 2, 0, -1)
                for j in range(start, n - 1)]
            # Equal projections onto every dependent pair characterize the
            # same commutation trace. This does not assume a braid relation.
            for i in range(n - 1):
                for j in (i, i + 1):
                    self.assertEqual([a for a in u if a in (i, j)],
                                     [a for a in sb if a in (i, j)])

    def test_triangle_identities_and_independent_particle_definition(self):
        for n in range(1, 8):
            for x in states(n):
                work = Counter()
                u = suffix_triangle(x, work)
                self.assertEqual(work['triangle_gates'], n * (n - 1) // 2)
                self.assertEqual(u, tail_suffix_triangle(opposite(x)))
                power = triangle(x, inverse=True)
                for _ in range(n - 1):
                    power = sweep(power)
                self.assertEqual(u, power)
                self.assertEqual(suffix_triangle(contact_conjugator(x)), retiming_word(x))

    def test_fixed_point_ranks_transfer_to_contact_reflection(self):
        table = ReflectionTable(32)
        for n in range(1, 33):
            count = table.count(n, 1 - n)
            for rank in sorted({0, count // 2, count - 1}):
                x = table.unrank(n, 1 - n, rank)
                self.assertEqual(contact_reflection_diagonal(x), x)
                self.assertEqual(reflection(x), x)
                self.assertEqual(table.rank(x, 1 - n), rank)

    def test_larger_structured_states_without_orbit_traversal(self):
        for n in (20, 51, 100):
            seeds = ((n,) + (0,) * (n - 1), (1,) * n,
                     (2, 0) * (n // 2) + (1,) * (n % 2))
            for seed in seeds:
                x = seed
                for _ in range(13):
                    x = sweep(x)
                k = contact_reflection_diagonal(x)
                self.assertEqual(k, reflection(x))
                self.assertEqual(contact_reflection_diagonal(k), x)
                self.assertEqual(contact_reflection_diagonal(sweep(x)), inverse_sweep(k))
                self.assertEqual(suffix_triangle(contact_conjugator(x)), retiming_word_fast(x))

    def test_validation_and_empty_conventions(self):
        self.assertEqual(contact_reflection_diagonal(()), ())
        self.assertEqual(suffix_triangle(()), ())
        self.assertEqual(tail_suffix_triangle(()), ())
        for x in ((True,), (-1,), (1.5,), (0,), (2,), (0, 2)):
            with self.assertRaises(ValueError):
                contact_reflection_diagonal(x)
        for x in ((True,), (-1,), (1.5,)):
            with self.assertRaises(ValueError):
                suffix_triangle(x)


if __name__ == '__main__':
    unittest.main()
