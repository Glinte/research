import unittest

from seven_boundary_bulk_audit import ordinary_return
from seven_boundary_corner_counter import compile_profile, count, profile
from seven_boundary_corner_transfers_audit import independent_separated_counts
from seven_boundary_separated import compile_separated, verify_prefix


OPTIONS = dict(three_lower=0, extra_transfers=True)


class SeparatedCornerTests(unittest.TestCase):
    def test_primitive_prefix(self):
        self.assertEqual(verify_prefix(), dict(prefix_period=6, prefix_head_one_visits=2, prefix_Q_phases=1))

    def test_ordinary_first_returns(self):
        for c in range(150):
            answer = count(1, 0, c, **OPTIONS)
            expected = ordinary_return(1, 0, c)
            self.assertEqual(expected, independent_separated_counts(c))
            self.assertEqual(answer, dict(event='cycle', boundary_returns=1, sigma_visits=1, **expected))

    def test_residue_rays_and_binary_clocks(self):
        for residue in range(36):
            for c in (36+residue, 36*2**1000+residue):
                proof = compile_profile(profile((1, 0, c), modulus=36), 0, True)
                self.assertIsNone(proof.unfinished)
                self.assertEqual(len(proof.pieces), 1)
                expected = independent_separated_counts(c)
                self.assertEqual(proof.pieces[0].apply((1, 1, 1, 0, c, 1)), expected)
                self.assertEqual(count(1, 0, c, **OPTIONS),
                                 dict(event='cycle', boundary_returns=1, sigma_visits=1, **expected))

    def test_previous_stop(self):
        self.assertEqual(count(1, 0, 59, three_lower=0)['event'], 'exit')
        self.assertEqual(count(1, 0, 59, **OPTIONS),
                         dict(event='cycle', boundary_returns=1, sigma_visits=1, **independent_separated_counts(59)))

    def test_domain_guards(self):
        initial = ((1, 1),)*3+((0, 0), (18, None), (1, 1))
        for modulus in (0, 4, True):
            with self.assertRaises(ValueError):
                compile_separated(initial, {4: 0}, modulus)
        with self.assertRaises(ValueError):
            compile_separated(initial, {}, 36)
        with self.assertRaises(ValueError):
            compile_separated(((1, 1),)*6, {}, 36)


if __name__ == '__main__':
    unittest.main()
