import unittest

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import retiming_word_fast
from crossing_duality import retiming_word
from mass_shell_reflections import (MassShellReflections, fixed_counts,
                                    mass_shell_parities, reversible_cycle_count)
from test_family_reversal import compositions
from snaperz import sweep


class MassShellReflectionTests(unittest.TestCase):
    def test_exhaustive_counts_membership_and_ranks(self):
        table = MassShellReflections(6)
        for width in range(7):
            for mass in range(11):
                expected = {'D': set(), 'H': set()}
                for x in compositions(width, mass):
                    dx = retiming_word(x)
                    if dx == x:
                        expected['D'].add(x)
                    if inverse_sweep(dx) == x:
                        expected['H'].add(x)
                    for kind in ('D', 'H'):
                        if x in expected[kind]:
                            rank = table.rank(x, kind)
                            self.assertEqual(table.unrank(width, mass, rank, kind), x)
                        else:
                            with self.assertRaises(ValueError):
                                table.rank(x, kind)
                for kind in ('D', 'H'):
                    count = table.count(width, mass, kind)
                    self.assertEqual(count, len(expected[kind]))
                    actual = [table.unrank(width, mass, rank, kind) for rank in range(count)]
                    self.assertEqual(set(actual), expected[kind])
                    self.assertEqual([table.rank(x, kind) for x in actual], list(range(count)))

    def test_independent_mass_table_recurrences(self):
        table = MassShellReflections(30)
        limit = 80
        f = [[int(m == 0) for m in range(limit + 1)], [1] * (limit + 1)]
        h = [f[0][:], f[1][:]]
        for n in range(2, 31):
            f.append([f[n-1][m] + sum(h[n-2][m-2*k+1] for k in range(1, (m+1)//2+1)) for m in range(limit+1)])
            h.append([h[n-1][m] + (f[n][m-1] if m else 0) for m in range(limit+1)])
        for n in range(31):
            for m in range(limit + 1):
                self.assertEqual((table.count(n, m), table.count(n, m, 'H')), (f[n][m], h[n][m]))
                self.assertEqual((table.coefficient_count(n, m), table.coefficient_count(n, m, 'H')), (f[n][m], h[n][m]))

    def test_huge_mass_counts_and_supplied_ranks(self):
        table = MassShellReflections(40)
        for mass in (10**80, 10**80 + 1):
            self.assertEqual(table.count(2, mass), 1 + mass % 2)
            self.assertEqual(table.count(2, mass, 'H'), 3 - mass % 2)
            self.assertEqual(table.count(3, mass), mass // 2 + (3 if mass % 2 else 1))
            for width in (4, 8, 12):
                for kind in ('D', 'H'):
                    count = table.count(width, mass, kind)
                    for rank in (0, count // 2, count - 1):
                        x = table.unrank(width, mass, rank, kind)
                        self.assertEqual((len(x), sum(x)), (width, mass))
                        self.assertEqual(table.rank(x, kind), rank)
                        image = retiming_word_fast(x)
                        if kind == 'H':
                            image = inverse_sweep(image)
                        self.assertEqual(image, x)

    def test_eventual_period_two_polynomials(self):
        table = MassShellReflections(20)
        for n in range(1, 21):
            degree = (n - 1) // 2
            for kind in ('D', 'H'):
                for parity in (0, 1):
                    values = [table.count(n, 2*n + parity + 2*k, kind) for k in range(degree + 5)]
                    for _ in range(degree + 1):
                        values = [b-a for a, b in zip(values, values[1:])]
                    self.assertEqual(set(values), {0})

    def test_binary_width_with_small_mass(self):
        n = 2**10000
        self.assertEqual(fixed_counts(n, 0), (1, 1))
        self.assertEqual(fixed_counts(n, 1), (n, n))
        f, h = fixed_counts(n, 2)
        self.assertEqual(f, 1 + (n - 1)*(n - 2)//2)
        self.assertEqual(h - f, 2*(n - 1))

    def test_complete_cycle_census_and_binary_parities(self):
        for width in range(1, 6):
            for mass in range(11):
                domain = tuple(compositions(width, mass))
                labels, roots = {}, []
                for x in domain:
                    if x in labels:
                        continue
                    y = x
                    roots.append(x)
                    while y not in labels:
                        labels[y] = len(roots) - 1
                        y = sweep(y)
                    self.assertEqual(y, x)
                preserved = sum(labels[retiming_word(x)] == i for i, x in enumerate(roots))
                self.assertEqual(preserved, reversible_cycle_count(width, mass))
                parity = mass_shell_parities(width, mass)
                self.assertEqual(parity['all_cycles_mod2'], len(roots) % 2)
                self.assertEqual(parity['permutation_sign'], (-1)**((len(domain)-len(roots)) % 2))
        huge = 2**10000
        self.assertEqual(mass_shell_parities(huge, huge), dict(all_cycles_mod2=1, permutation_sign=1))
        self.assertEqual(mass_shell_parities(huge, 2), dict(all_cycles_mod2=1, permutation_sign=-1))

    def test_validation_and_empty_domain(self):
        table = MassShellReflections(3)
        self.assertEqual(table.count(0, 0), 1)
        self.assertEqual(table.count(0, 1), 0)
        for args in ((4, 0), (3, -1), (True, 0)):
            with self.assertRaises(ValueError):
                table.count(*args)
        with self.assertRaises(ValueError):
            table.unrank(0, 1, 0)
        with self.assertRaises(ValueError):
            table.rank((True,))
        with self.assertRaises(ValueError):
            table.unrank(2, 10, 1)


if __name__ == '__main__':
    unittest.main()
