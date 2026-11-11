import unittest

from boolean_pair_obstruction import (
    BLOCKS_14, BLOCKS_14_PARITY, BLOCKS_16, cube_vertices, finite_erodible_certificate,
    finite_erodible_parity_certificate,
    lift_block, lift_changes, trace_arc, verify_base, verify_boolean_subset,
    verify_lift, verify_marginal_charge,
)
from pair_marginal_obstruction import canonical_cycle


class BooleanPairTests(unittest.TestCase):
    def test_erodible_boolean_counterexample(self):
        result = finite_erodible_certificate()
        self.assertEqual((result['states'], result['true_period']), (196, 198))
        self.assertEqual((result['terminal_states'], result['true_terminal_states']), (73, 12))
        self.assertTrue(result['all_states_erodible'])

    def test_seed_is_boolean_and_preserves_exact_terminal_count(self):
        result = verify_base()
        self.assertEqual((result['states'], result['true_period']), (288, 466))
        self.assertEqual(result['terminal_states'], result['true_terminal_states'])
        self.assertEqual(result['auxiliary_cycle_periods'], [28, 328])

    def test_erodibility_and_correct_parity_are_still_insufficient(self):
        result = finite_erodible_parity_certificate()
        self.assertEqual((result['states'], result['true_period']), (126, 198))
        self.assertEqual((result['terminal_states'], result['true_terminal_states']), (44, 12))
        self.assertEqual(result['false_epsilon'], result['true_epsilon'])
        self.assertEqual((result['raw_count'], result['added_cycle_states']), (100, 26))
        self.assertTrue(result['all_states_erodible'])

    def test_lift_replays_actual_sweeps(self):
        for n in (16, 17, 18, 32, 33, 34, 48, 49, 50, 64, 65, 66):
            row = verify_lift(n)
            self.assertEqual(row['count_deficit'], 178)
            self.assertEqual(row['terminal_deficit'], {0: 0, 1: 178, 2: 89}[n % 16])

    def test_complete_small_cycles_check_the_subset_directly(self):
        for n in (16, 17, 18, 32):
            orbit = set(canonical_cycle(n))
            removed, added = map(set, lift_changes(n))
            self.assertLessEqual(removed, orbit)
            self.assertFalse(added & orbit)
            result = verify_boolean_subset((orbit-removed) | added)
            self.assertEqual(result['states'], len(orbit)-178)

    def test_cubes_have_pair_balance_but_not_triple_balance(self):
        for blocks in (BLOCKS_14, BLOCKS_14_PARITY, BLOCKS_16):
            vertices = cube_vertices(blocks)
            charge = {x: -(-1)**i.bit_count() for i, x in enumerate(vertices)}
            verify_marginal_charge(charge)
            with self.assertRaises(ValueError):
                verify_marginal_charge(charge, maximum_order=3)

    def test_invalid_certificates_are_rejected(self):
        vertices = cube_vertices(BLOCKS_16)
        with self.assertRaises(ValueError):
            trace_arc(vertices[3], vertices[2], 23)
        with self.assertRaises(ValueError):
            lift_block(vertices[0], 19, 0)
        with self.assertRaises(ValueError):
            verify_boolean_subset(canonical_cycle(4)*2)
        with self.assertRaises(ValueError):
            verify_boolean_subset(canonical_cycle(4)[1:])
        with self.assertRaises(ValueError):
            verify_boolean_subset(canonical_cycle(4)[:-1])


if __name__ == '__main__':
    unittest.main()
