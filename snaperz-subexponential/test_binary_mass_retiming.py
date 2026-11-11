from collections import Counter
import unittest

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import creation_gate_count, injection_power, retiming_word_fast
from crossing_duality import retiming_word
from family_reversal import family_reflection, half_lap_count
from snaperz import states, sweep
from test_family_reversal import compositions


class BinaryMassRetimingTests(unittest.TestCase):
    def test_every_small_mass_word_matches_particle_diagonal(self):
        for width in range(6):
            for mass in range(11):
                for x in compositions(width, mass):
                    work = Counter()
                    self.assertEqual(retiming_word_fast(x, work), retiming_word(x))
                    self.assertEqual(work['retiming_gate_evaluations'], creation_gate_count(x))

    def test_injection_saturation_on_arbitrary_words(self):
        for width in range(1, 6):
            for mass in range(6):
                for x in compositions(width, mass):
                    current = x
                    for count in range(2 * width + 3):
                        self.assertEqual(injection_power(x, count), current)
                        current = sweep((current[0] + 1,) + current[1:])

    def test_complete_catalan_domains_and_family_reflections(self):
        for n in range(1, 9):
            for x in states(n):
                dx = retiming_word_fast(x)
                self.assertEqual(dx, retiming_word(x))
                self.assertEqual(retiming_word_fast(dx), x)
                for d in (-2, 0, 3):
                    self.assertEqual(family_reflection(x, d, retiming_method='creation'), family_reflection(x, d))

    def test_huge_binary_mass_algebraic_identities(self):
        large = 2**10000
        for x in ((large,), (large, 0, 1, 0, 3),
                  (0, large, 0, large + 1, 2),
                  (large + 3, large + 2, large + 1, large)):
            work = Counter()
            dx = retiming_word_fast(x, work)
            self.assertEqual(sum(dx), sum(x))
            self.assertEqual(retiming_word_fast(dx), x)
            self.assertEqual(retiming_word_fast(inverse_sweep(x)), sweep(dx))
            lx = (x[0] + 1,) + x[1:]
            self.assertEqual(retiming_word_fast(lx), injection_power(dx, 1))
            self.assertEqual(retiming_word_fast(sweep(lx)), (dx[0] + 1,) + dx[1:])
            self.assertLessEqual(work['retiming_gate_evaluations'], sum(i*i for i in range(len(x))))

    def test_complete_canonical_count_uses_same_endpoint_and_readout(self):
        for n in (17, 18, 21, 24, 35):
            old = half_lap_count(n)
            new = half_lap_count(n, retiming_method='creation')
            for key in ('status', 'period', 'epsilon', 'pulses', 'endpoint', 'meeting',
                        'elapsed_sweeps', 'family_period', 'midpoint', 'midpoint_rewind'):
                self.assertEqual(new[key], old[key])
            self.assertEqual(new['reflection_work'].get('inverse_gates', 0), 0)

    def test_validation(self):
        for x in ((True,), (-1,), (1.5,)):
            with self.assertRaises(ValueError):
                retiming_word_fast(x)
        with self.assertRaises(ValueError):
            injection_power((), 1)
        with self.assertRaises(ValueError):
            injection_power((0,), -1)
        with self.assertRaises(ValueError):
            half_lap_count(20, retiming_method='unknown')


if __name__ == '__main__':
    unittest.main()
