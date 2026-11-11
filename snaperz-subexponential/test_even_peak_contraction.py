from collections import Counter
from fractions import Fraction
import unittest

from eco_splice_probe import domain_table, lower_cycle_probe
from even_peak_contraction import count, lift, step
from local_score_obstruction import sector
from mass_prefix import project
from snaperz import reference_count, states, sweep


def determinant(matrix):
    """Independent rational Gaussian elimination, with no cycle factorization."""
    a = [list(map(Fraction, row)) for row in matrix]
    value, size = Fraction(1), len(a)
    for i in range(size):
        pivot = next((j for j in range(i, size) if a[j][i]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            value = -value
        value *= a[i][i]
        for j in range(i+1, size):
            if a[j][i]:
                scale = a[j][i]/a[i][i]
                a[j] = [x-scale*y for x, y in zip(a[j], a[i])]
    return value


class EvenPeakContractionTests(unittest.TestCase):
    def test_complete_sector_bijections_and_excursion_observables(self):
        for n in range(2, 11, 2):
            row = domain_table(n)
            self.assertEqual(row['sector_states'], row['contracted_states']+1)
            self.assertEqual(row['literal_conjugacy_sweeps'], row['sector_states'])
            self.assertEqual(sum(k % 2 for k, _ in row['cycle_length_and_sign']), 1)

    def test_domain_membership_uses_no_orbit(self):
        for m in (1, 3, 5, 7):
            expected = {project(x, m) for x in states(m+1) if sector(x) in (0, 1)}
            actual = {x for x in states(m) if lift(x) is not None}
            self.assertEqual(actual, expected)
            for x in actual:
                self.assertEqual(project(lift(x), m), x)

    def test_full_domain_extension_is_not_a_permutation(self):
        inputs = list(states(5))
        self.assertEqual(len({step(x, validate=False)[0] for x in inputs}), 36)
        outside = next(x for x in inputs if lift(x) is None)
        with self.assertRaises(ValueError):
            step(outside)

    def test_root_contraction_and_width_two_boundary(self):
        for n in (2, 4, 6, 8, 16):
            m = n-1
            before = (1,) if m == 1 else (1, m-1)+(0,)*(m-2)
            target, duration, observable = step(before)
            self.assertEqual(target, (m,)+(0,)*(m-1))
            self.assertEqual(duration, 2)
            physical = lift(before)
            self.assertEqual(sweep(physical), (n,)+(0,)*(n-1))
            self.assertEqual(sweep(sweep(physical)), lift(target))
            self.assertEqual(observable, int(n == 2))

    def test_exact_canonical_counts_and_honest_caps(self):
        for n in range(2, 27, 2):
            result, expected = count(n), reference_count(n)
            self.assertEqual(result['status'], 'exact')
            self.assertTrue(all(result[k] == v for k, v in expected.items()))
            self.assertEqual(result['work']['contracted_steps'], result['period']-1)
        capped = count(16, max_steps=20)
        self.assertEqual(capped['status'], 'step_budget')
        self.assertNotIn('period', capped)
        self.assertNotIn('pulses', capped)

    def test_signed_determinants_by_independent_matrix_elimination(self):
        for n in (2, 4, 6, 8):
            domain = [x for x in states(n-1) if lift(x) is not None]
            index, size = {x: i for i, x in enumerate(domain)}, len(domain)
            expected = reference_count(n)
            ell, sigma = expected['period']-1, (-1)**expected['epsilon']
            for z in (Fraction(2), Fraction(3, 2)):
                minus = [[int(i == j) for j in range(size)] for i in range(size)]
                plus = [[int(i == j) for j in range(size)] for i in range(size)]
                for y, j in index.items():
                    target, _, q = step(y)
                    minus[index[target]][j] -= z*(-1)**q
                    plus[index[target]][j] += z*(-1)**q
                self.assertEqual(determinant(minus)/determinant(plus),
                                 (1-sigma*z**ell)/(1+sigma*z**ell))

    def test_second_deletion_needs_additional_state(self):
        domain = [x for x in states(5) if lift(x) is not None]
        multiplicities = Counter(project(x, 4) for x in domain)
        self.assertEqual(max(multiplicities.values()), 5)
        self.assertGreater(len(set(multiplicities.values())), 1)

    def test_probe_charges_discovery_and_does_not_treat_cap_as_closure(self):
        completed = lower_cycle_probe(8, lower_cap=10000)
        self.assertEqual(completed['status'], 'complete')
        self.assertEqual(completed['distinct_projected_states'], completed['canonical_period']-1)
        self.assertEqual(completed['lower_atlas_sweeps'], completed['lower_states_constructed'])
        self.assertGreater(completed['additional_join_classification_sweeps'], 0)
        capped = lower_cycle_probe(8, lower_cap=3)
        self.assertEqual(capped['status'], 'lower_state_cap')
        self.assertEqual(capped['lower_states_constructed'], 3)
        stopped = lower_cycle_probe(8, upper_cap=2)
        self.assertEqual(stopped['status'], 'upper_discovery_cap')
        self.assertNotIn('canonical_period', stopped)

    def test_invalid_inputs(self):
        for y in ((), (1, 1), (0, 3, 0), (True,), (-1, 2, 2)):
            with self.assertRaises(ValueError):
                lift(y)
        for n in (1, 3, 0, True):
            with self.assertRaises(ValueError):
                count(n)
        with self.assertRaises(ValueError):
            count(4, max_steps=0)


if __name__ == '__main__':
    unittest.main()
