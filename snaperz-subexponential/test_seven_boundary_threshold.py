import unittest

from seven_boundary_bulk import compiled_rules as bulk_rules, controllers
from seven_boundary_faces import compiled_rules as face_rules
from seven_boundary_interval import FIELDS, count_until_corner
from seven_boundary_interval_audit import closed_family, ordinary_count
from seven_boundary_threshold_audit import ORDINARY_CASES, certificate


class BoundaryThresholdTests(unittest.TestCase):
    def test_full_unbounded_certificates(self):
        proof = certificate()
        self.assertEqual(proof['faces']['rules'], 945)
        self.assertEqual(proof['faces']['symbolic_pre_states'], 74844)
        self.assertEqual(proof['bulk']['maximum_guard'], 33)
        self.assertEqual(proof['maximum_source_group'], 5)
        self.assertEqual(len(controllers(18)), 64)

    def test_ordinary_new_sources(self):
        for point in ORDINARY_CASES:
            self.assertEqual(count_until_corner(*point, bound=18), ordinary_count(point, bound=18))

    def test_previously_stopped_cycles_and_passage(self):
        for point in ((66, 9871, 59), (67, 3, 926)):
            old = count_until_corner(*point)
            self.assertEqual(old['event'], 'exit')
            new = count_until_corner(*point, bound=18)
            self.assertEqual(new['event'], 'cycle')
            phase = tuple(old['endpoint'][i] for i in (2, 4, 5))
            other = count_until_corner(*phase, bound=18)
            self.assertEqual([new[name] for name in FIELDS], [other[name] for name in FIELDS])
        point = (5001, 3, 4992)
        old = count_until_corner(*point)
        phase = tuple(old['endpoint'][i] for i in (2, 4, 5))
        later = count_until_corner(*phase, bound=18)
        new = count_until_corner(*point, bound=18)
        self.assertEqual(new['endpoint'], later['endpoint'])
        for name in FIELDS[:4]:
            self.assertEqual(new[name], old[name]+later[name])

    def test_binary_closed_families(self):
        q, s = 2**200+17, 2**300+25
        for r in (2, 3):
            for j in (0, s//2):
                point, expected = closed_family(q, s, r, j)
                expected['sigma_visits'] = 7 if r == 2 else 6
                self.assertEqual(count_until_corner(*point, bound=18), expected)

    def test_only_certified_thresholds(self):
        for bound in (17, 19, True, 18.0):
            for function in (bulk_rules, face_rules):
                with self.assertRaises(ValueError):
                    function(bound)
                with self.assertRaises(ValueError):
                    function(bound=bound)
            with self.assertRaises(ValueError):
                count_until_corner(100, 2, 100, bound=bound)


if __name__ == '__main__':
    unittest.main()
