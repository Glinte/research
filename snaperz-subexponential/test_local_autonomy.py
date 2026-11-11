import unittest

from local_autonomy import decode_profile, profile_collision, twisted_peel_certificate
from local_density import bounded_words, profile
from sixteen_section import is_catalan
from snaperz import states, sweep


class LocalAutonomyTests(unittest.TestCase):
    def test_twisted_identity_is_formal_in_the_update_operator(self):
        for support in range(2, 8):
            for prefix in bounded_words(support-1, 4):
                for u, v in ((0, 1), (3, 0)):
                    result = twisted_peel_certificate(prefix, u, v)
                    self.assertLessEqual(result['transfers'], support-1)

    def test_every_profile_collision_is_catalan_and_has_the_claimed_endpoints(self):
        for width in range(3, 41):
            for support in range(1, width-1):
                row = profile_collision(width, support)
                x, y = row['inputs']
                ax, ay = row['outputs']
                self.assertTrue(all(is_catalan(word) for word in (x, y, ax, ay)))
                self.assertEqual(sweep(x), ax)
                self.assertEqual(sweep(y), ay)
                self.assertEqual(profile(x, support), profile(y, support))
                self.assertNotEqual(profile(ax, support), profile(ay, support))
                marker = row['distinguishing_window']
                self.assertEqual(abs(profile(ax, support)[marker]-profile(ay, support)[marker]), 1)

    def test_large_occupancy_formal_control(self):
        result = twisted_peel_certificate((10**80+1, 0, 1, 1), 10**100, 10**120)
        self.assertLessEqual(result['transfers'], 4)

    def test_collision_constructor_rejects_missing_hypotheses(self):
        for n, r in ((2, 1), (8, 0), (8, 7), (8.0, 3)):
            with self.assertRaises(ValueError):
                profile_collision(n, r)

    def test_the_full_profile_threshold_is_sharp(self):
        for width in range(1, 10):
            for state in states(width):
                for support in {max(1, width-1), width, width+2}:
                    self.assertEqual(decode_profile(profile(state, support), width), state)

    def test_decoder_rejects_incomplete_or_ineligible_profiles(self):
        with self.assertRaises(ValueError):
            decode_profile(profile((3, 0, 1, 0), 2), 4)
        with self.assertRaises(ValueError):
            decode_profile({(0, 0, 0): 1}, 4)
        with self.assertRaises(ValueError):
            decode_profile({(4, 0, 0): 1}, 4)


if __name__ == '__main__':
    unittest.main()
