import copy
from fractions import Fraction
import unittest

from joint_factor_obstruction import factor_statistics, observable_factor
from potential_factor import (cycle_means, mean_level_bound,
                              potential_certificate,
                              verify_potential_certificate)
from recursive_invariant_obstruction import leading_one_return
from snaperz import states, sweep


class PotentialFactorTests(unittest.TestCase):
    def test_nonconstant_clock_can_collapse_with_a_potential(self):
        # The width-two Snaperz F-cycle has clocks 2 and 3. Its rational
        # clock quotient has one state; its integer-clock quotient cannot.
        f, clock = [1, 0], [2, 3]
        certificate = potential_certificate(f, clock, [0, 0])
        self.assertEqual(certificate['clock'], [Fraction(5, 2)])
        self.assertEqual(certificate['potential'], [0, Fraction(1, 2)])
        with self.assertRaises(ValueError):
            potential_certificate(f, clock, [0, 0], integral=True)

    def test_equal_cycle_means_are_sufficient_with_different_cycle_lengths(self):
        # An A update joins a two-cycle and a four-cycle under F. The
        # trivial common quotient still works when both have mean three.
        f = [1, 0, 3, 4, 5, 2]
        a = [2, 3, 4, 5, 0, 1]
        clock, labels = [1, 5, 0, 0, 0, 12], [0]*6
        self.assertTrue(factor_statistics([a, f], labels)['jointly_transitive'])
        certificate = potential_certificate(f, clock, labels, integral=True)
        self.assertEqual(certificate['clock'], [3])
        self.assertTrue(verify_potential_certificate(f, clock, certificate))
        with self.assertRaises(ValueError):
            potential_certificate(f, [1, 5, 0, 0, 0, 16], labels)

    def test_isolated_unit_cycle_excludes_integer_wrapping(self):
        # Both generators are transitive together; the common mod-three
        # factor wraps the sole F-cycle twice. A unit charge fails, while
        # charge two succeeds. Thus the divisibility theorem is sharp.
        f = [(i+1) % 6 for i in range(6)]
        a, labels = [(i+2) % 6 for i in range(6)], [i % 3 for i in range(6)]
        self.assertTrue(factor_statistics([a, f], labels)['jointly_transitive'])
        marker = [1, 0, 0, 0, 0, 0]
        with self.assertRaises(ValueError):
            potential_certificate(f, marker, labels, integral=True)
        rational = potential_certificate(f, marker, labels)
        self.assertEqual(sum(rational['clock']), Fraction(1, 2))
        integer = potential_certificate(f, [2*x for x in marker], labels, integral=True)
        self.assertEqual(sum(integer['clock']), 1)

    def test_unmarked_cycles_cannot_share_a_marked_quotient_cycle(self):
        f = [1, 0, 3, 2]
        with self.assertRaises(ValueError):
            potential_certificate(f, [1, 0, 0, 0], [0, 1, 0, 1])
        # Without joint transitivity, unrelated unmarked cycles may merge.
        f = [1, 0, 3, 2, 5, 4]
        cert = potential_certificate(f, [1, 0, 0, 0, 0, 0],
                                     [0, 1, 2, 2, 2, 2], integral=True)
        self.assertEqual(len(cert['quotient']), 3)

    def test_integer_criterion_depends_on_quotient_cycle_length(self):
        f, weights = [1, 2, 3, 0], [1, 0, 1, 0]
        cert = potential_certificate(f, weights, [0, 1, 0, 1], integral=True)
        self.assertEqual(cert['clock'], [1, 0])
        self.assertEqual(cycle_means(f, weights), [Fraction(1, 2)]*4)
        with self.assertRaises(ValueError):
            potential_certificate(f, weights, [0]*4, integral=True)

    def test_cycle_mean_factors_on_complete_small_snaperz_domains(self):
        for n in range(1, 9):
            domain = list(states(n))
            index = {x: i for i, x in enumerate(domain)}
            a = [index[sweep(x)] for x in domain]
            f = [index[leading_one_return(x)[0]] for x in domain]
            clock = [x[0]+1 for x in domain]
            means = cycle_means(f, clock)
            labels, statistics = observable_factor([a, f], means)
            self.assertEqual(statistics['factor_states'], 1 if n == 2 else len(domain))
            cert = potential_certificate(f, clock, labels)
            self.assertTrue(verify_potential_certificate(f, clock, cert))
            bound = mean_level_bound(means)
            self.assertEqual(bound['fibre_size_divides'], 2 if n in (2, 4) else 1)

    def test_certificate_tampering_and_invalid_inputs(self):
        f, weights = [1, 0], [2, 3]
        cert = potential_certificate(f, weights, [0, 0])
        damaged = copy.deepcopy(cert)
        damaged['potential'][1] += 1
        with self.assertRaises(ValueError):
            verify_potential_certificate(f, weights, damaged)
        with self.assertRaises(ValueError):
            cycle_means(f, [2.0, 3.0])
        with self.assertRaises(ValueError):
            potential_certificate([1, 2, 0], [1]*3, [0, 0, 1])
        with self.assertRaises(ValueError):
            cycle_means([0, 0], [1, 2])


if __name__ == '__main__':
    unittest.main()
