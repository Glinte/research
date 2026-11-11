from collections import Counter
import unittest

from arithmetic_return_family import Family, inverse_sweep
from crossing_duality import retiming, retiming_word
from family_reversal import family_reflection, half_lap_count
from exploratory_leads import signed_family_step
from reflection_fixed_points import (ReflectionTable, algebraic_counts,
                                     family_algebraic_counts, forest_blocks)
from snaperz import states, sweep
from test_family_reversal import compositions


def literal_phase(x, phase):
    y = retiming_word(x)
    action = sweep if phase >= 0 else inverse_sweep
    for _ in range(abs(phase)):
        y = action(y)
    return y


class ReflectionFixedPointsTests(unittest.TestCase):
    def test_all_small_fixed_sets_and_exact_ranks(self):
        table = ReflectionTable(9)
        for n in range(10):
            for phase in (-2, -1, 0, 1, 3):
                expected = {x for x in states(n) if literal_phase(x, phase) == x}
                count = table.count(n, phase)
                actual = [table.unrank(n, phase, rank) for rank in range(count)]
                self.assertEqual(set(actual), expected)
                self.assertEqual(len(set(actual)), count)
                self.assertEqual([table.rank(x, phase) for x in actual], list(range(count)))
                # Ranking also recognizes membership, without an orbit oracle.
                for x in states(n):
                    if x not in expected:
                        with self.assertRaises(ValueError):
                            table.rank(x, phase)

    def test_deficient_forests_and_mass_dependent_phases(self):
        table = ReflectionTable(6)
        for width in range(7):
            for mass in range(width + 1):
                zeros = width - mass
                domain = []
                for x in compositions(width, mass):
                    try:
                        forest_blocks(x)
                    except ValueError:
                        continue
                    domain.append(x)
                for phase in (-1, 0, 1, 4):
                    expected = {x for x in domain if literal_phase(x, phase) == x}
                    count = table.forest_count(mass, zeros, phase)
                    actual = [table.unrank_forest(mass, zeros, phase, r) for r in range(count)]
                    self.assertEqual(set(actual), expected)
                    self.assertEqual([table.rank_forest(x, phase) for x in actual], list(range(count)))

    def test_family_fixed_sets_and_phase_parity_counts(self):
        table = ReflectionTable(8)
        for n in range(1, 9):
            for d in (-2, 0, 1, 3, 31):
                expected = {x for x in states(n) if family_reflection(x, d) == x}
                count = table.family_count(n, d)
                actual = [table.unrank_family(n, d, rank) for rank in range(count)]
                self.assertEqual(set(actual), expected)
                self.assertEqual([table.rank_family(x, d) for x in actual], list(range(count)))
            self.assertEqual(table.family_count(n, 10**100 + 31), table.family_count(n, 1))

    def test_algebraic_counts_against_independent_forest_recurrence(self):
        table = ReflectionTable(80)
        self.assertEqual(tuple(table.fixed), algebraic_counts(80))
        family = family_algebraic_counts(80)
        for n in range(1, 81):
            for d in (0, 1):
                self.assertEqual(family[d][n], table.family_count(n, d))
        f, h = algebraic_counts(1000)
        self.assertEqual(f[:11], [1, 1, 0, 1, 2, 6, 8, 29, 46, 166, 272])
        self.assertEqual(h[:11], [1, 1, 2, 1, 4, 6, 20, 29, 104, 166, 604])
        self.assertEqual(f[1::2], h[1::2])
        self.assertTrue(all(h[n] - f[n] == 2 * f[n - 1] for n in range(2, 1001, 2)))
        self.assertEqual((len(str(f[-1])), len(str(h[-1]))), (447, 447))

    def test_edge_fixed_sets_and_reversible_cycle_census(self):
        table = ReflectionTable(8)
        for n in range(1, 9):
            domain = tuple(states(n))
            for d, q in ((0, 0), (0, 1), (1, 0), (1, 1), (-2, 3), (31, 435)):
                f = {x: signed_family_step(x, d, q) for x in domain}
                c = {x: family_reflection(x, d) for x in domain}
                expected = {x for x in domain if f[c[x]] == x}
                actual = [table.unrank_edge(n, d, q, r) for r in range(table.count(n, q))]
                self.assertEqual(set(actual), expected)
                self.assertEqual([table.rank_edge(x, d, q) for x in actual], list(range(len(actual))))
                labels, representatives = {}, []
                for x in domain:
                    if x in labels:
                        continue
                    representatives.append(x)
                    y = x
                    while y not in labels:
                        labels[y] = len(representatives) - 1
                        y = f[y]
                    self.assertEqual(y, x)
                reversible = sum(labels[c[x]] == labels[x] for x in representatives)
                self.assertEqual(table.reversible_cycles(n, d, q), reversible)

    def test_large_rank_construction_without_period_or_state_tables(self):
        work = Counter()
        table = ReflectionTable(100, work)
        before = dict(work)
        for n in (40, 64, 100):
            for phase in (0, -1, 1, 31):
                count = table.count(n, phase)
                for rank in (0, count // 2, count - 1):
                    x = table.unrank(n, phase, rank)
                    self.assertEqual(literal_phase(x, phase), x)
                    self.assertEqual(table.rank(x, phase), rank)
            count = table.family_count(n, 31)
            for rank in (0, count // 2, count - 1):
                x = table.unrank_family(n, 31, rank)
                self.assertEqual(family_reflection(x, 31), x)
                self.assertEqual(table.rank_family(x, 31), rank)
        self.assertEqual(work['forest_convolution_terms'], before['forest_convolution_terms'])
        self.assertGreater(work['gate_evaluations'], 0)
        self.assertNotIn('orbit_steps', work)

    def test_canonical_endpoint_is_only_one_of_many_candidates(self):
        table = ReflectionTable(34)
        result = half_lap_count(50, 16)
        self.assertEqual(result['meeting'], 'fixed_vertex')
        self.assertEqual(table.family_count(34, 31), 22580402265772)
        rank = table.rank_family(result['endpoint'], 31)
        self.assertEqual(rank, 9474616509235)
        self.assertEqual(table.unrank_family(34, 31, rank), result['endpoint'])
        # A fixed point on a completely different family cycle.
        foreign = (2, 1, 0)
        self.assertEqual(family_reflection(foreign, 31), foreign)
        self.assertEqual(Family(31, 435).step(foreign)[0], foreign)
        self.assertNotEqual(foreign, (3, 0, 0))

    def test_validation_and_nonfixed_rejection(self):
        table = ReflectionTable(4)
        for x in ((0, 0, 2), (-1, 1), (True,)):
            with self.assertRaises(ValueError):
                forest_blocks(x)
        for x in ((3, 0, 0), (1, 1, 1)):
            with self.assertRaises(ValueError):
                table.rank(x, 0)
        with self.assertRaises(ValueError):
            table.unrank(2, 0, 0)
        with self.assertRaises(ValueError):
            table.unrank_family(4, 31, table.family_count(4, 31))
        with self.assertRaises(ValueError):
            table.count(5)


if __name__ == '__main__':
    unittest.main()
