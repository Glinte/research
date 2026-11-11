import unittest

from polynomial_interval_orbits import marked_orbit_sum, pairing
from seven_boundary_interval import SectionModel, count_until_corner
from seven_boundary_interval_audit import (ORDINARY_CASES, closed_family, explicit_model_count,
                                           numerical_count, ordinary_count)


class BoundaryIntervalTests(unittest.TestCase):
    def test_ordinary_periods_and_first_corner_passages(self):
        for point in ORDINARY_CASES:
            self.assertEqual(count_until_corner(*point), ordinary_count(point))

    def test_directed_graph_and_numeric_dynamics(self):
        for point in ((66, 9871, 59), (5001, 3, 4992), (5001, 7, 4988)):
            model = SectionModel(point)
            self.assertEqual(model.count(), explicit_model_count(model))
            self.assertEqual(model.count(), numerical_count(point))

    def test_cut_excludes_the_preceding_path(self):
        model = SectionModel((5001, 3, 4992))
        answer = model.count()
        self.assertEqual(answer, explicit_model_count(model))
        self.assertEqual(answer['event'], 'exit')
        uncut = [pairing(arc.lo, arc.hi, *arc.image, arc.sign) for arc in model.arcs]
        whole = marked_orbit_sum(model.size, [g for g in uncut if not g.identity], model.weights, model.root)
        self.assertGreater(whole[0]//model.denominator, answer['elapsed'])

    def test_binary_closed_families_and_bulk_entrance(self):
        q, s = 2**200+17, 2**300+25
        for r in (2, 3):
            for j in (0, s//2):
                point, expected = closed_family(q, s, r, j)
                self.assertEqual(count_until_corner(*point), expected)

    def test_input_and_construction_caps(self):
        for point in ((0, 100, 100), (63, 63, 100), (100, True, 100), (100, -1, 100)):
            with self.assertRaises(ValueError):
                count_until_corner(*point)
        with self.assertRaises(ValueError):
            count_until_corner(80, 84, 90, max_charts=0)
        with self.assertRaises(RuntimeError):
            count_until_corner(66, 2, 130, max_charts=1)


if __name__ == '__main__':
    unittest.main()
