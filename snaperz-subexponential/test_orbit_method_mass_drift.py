import unittest

from orbit_method_mass import passage
from orbit_method_mass_drift import DRIFTS, Ray, affine_passage, certify, period_lower_bound
from peak_gap_four_count import count


class DriftTest(unittest.TestCase):
    def test_ray_certificates(self):
        for width in DRIFTS:
            _, steps = certify(width)
            for p in steps:
                for x in (0, 1, 23, 431):
                    actual = passage(p.source.shifted(x))
                    self.assertEqual(p.partner.shifted(x), actual.partner)
                    self.assertEqual(p.target.shifted(x), actual.target)
                    self.assertEqual((p.marker_time + x, p.wait),
                                     (actual.marker_time, actual.wait))

    def test_against_independent_counter(self):
        for width, masses in ((12, (12, 23, 24, 55, 56, 97, 98, 111, 112, 113, 2200, 10**40)),
                              (20, (20, 452, 489, 490, 919, 920, 923, 924, 1351, 1352, 2000))):
            for m in masses:
                self.assertLessEqual(period_lower_bound(width, m), count(width, m).period)

    def test_quadratic(self):
        for m in (924, 1352, 10**300 + 17):
            blocks = 1 + (m - 98)//74
            self.assertGreater(period_lower_bound(12, m), m + 10 + blocks*(4*m + 78))
            blocks = 1 + (m - 924)//434
            self.assertGreater(period_lower_bound(20, m), 4*m + 908 + blocks*(2*m + 474))

    def test_guards(self):
        with self.assertRaises(ValueError):
            period_lower_bound(12, 5)
        with self.assertRaises(ValueError):
            affine_passage(Ray((1, 1), 0), 2)
        with self.assertRaises(ValueError):
            affine_passage(Ray((1,)*8 + (3, 1, 11), 10), 30)


if __name__ == "__main__":
    unittest.main()
