import unittest

from pair_charge_clock import phase_trade
from tree_charge_audit import geometry_controls, graft_controls, scope_control
from tree_charge_obstruction import (
    base_certificate, charge_cancellation, dyck_coordinates,
    grafted_dyck_coordinates, grafted_tree_coordinates,
    lifted_certificate, tree_coordinates,
)


class TreeChargeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.history, cls.certificate = base_certificate()

    def test_independent_tree_and_parenthesis_parsers(self):
        rows = geometry_controls(8)
        self.assertEqual(sum(row['states'] for row in rows), 2055)
        self.assertEqual(tree_coordinates((2, 0)),
                         ((2, 0, -1, 2, 0), (0, 2, 0, 1, 1), (0, 2, 0, 2, 1)))
        self.assertEqual(dyck_coordinates((2, 0)),
                         ((1, 0, 3), (1, 1, 2), (0, 2, 1), (0, 1, 0)))

    def test_generic_graft_laws_include_cross_copy_ancestry(self):
        self.assertEqual(graft_controls()['cases'], 1728)
        chain = grafted_tree_coordinates((1,), 6)
        self.assertEqual([row[4] for row in chain], list(range(7)))
        self.assertTrue(all(row[3] == 6 for row in chain))
        star_copies = grafted_tree_coordinates((3, 0, 0), 3, (1,))
        self.assertEqual(star_copies[3][2], 0)
        self.assertEqual(star_copies[6][2], 3)
        self.assertEqual(star_copies[9][2], 6)

    def test_integer_certificate_and_corrupted_trade(self):
        record = self.certificate
        self.assertEqual(record['time_moment'], 4)
        self.assertEqual(record['cancellation']['descriptor_checks'], 49)
        self.assertEqual(record['cancellation']['histogram_insertions'], 686)
        self.assertEqual(record['terminal_leaf_parent_on_trade_support'], 8)
        trade = phase_trade()
        changed = ((trade[0][0], trade[0][1] + 1),) + trade[1:]
        self.assertFalse(charge_cancellation(self.history, changed)['cancels'])

    def test_lifted_histograms_at_each_tail_and_larger_width(self):
        for width in (16, 17, 18, 32, 33, 34, 64, 65, 66, 128, 129, 130):
            with self.subTest(width=width):
                row = lifted_certificate(width, self.history)
                self.assertTrue(row['cancellation']['cancels'])
                self.assertEqual(row['cancellation']['descriptor_checks'], 3 * width + 1)

    def test_nonlinear_depth_is_not_silently_included(self):
        record = scope_control(self.history)
        self.assertEqual(record['indicator_trade_sum'], -19)
        self.assertEqual(record['squared_depth_trade_sum'], -26)

    def test_invalid_geometry_and_graft_inputs(self):
        for state in ((), (0,), (0, 2), (2, 1), (True,), (1.0,)):
            for parser in (tree_coordinates, dyck_coordinates):
                with self.subTest(state=state, parser=parser.__name__):
                    with self.assertRaises(ValueError):
                        parser(state)
        for copies in (0, -1, True, 1.5):
            for parser in (grafted_tree_coordinates, grafted_dyck_coordinates):
                with self.assertRaises(ValueError):
                    parser((1,), copies)
        with self.assertRaises(ValueError):
            charge_cancellation(self.history, ())
        with self.assertRaises(ValueError):
            lifted_certificate(19, self.history)


if __name__ == '__main__':
    unittest.main()
