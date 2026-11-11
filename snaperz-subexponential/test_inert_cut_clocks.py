import unittest

from inert_cut_clocks import CutLimit, first_interaction
from snaperz import states, sweep


def check_product(state, cut, horizon):
    left, right, full = state[:cut], state[cut:], state
    first = None
    for t in range(1, horizon+1):
        left, right, full = sweep(left), sweep(right), sweep(full)
        if full != left+right and first is None:
            first = t
    return first


class InertCutTests(unittest.TestCase):
    def test_every_small_catalan_cut(self):
        for width in range(2, 7):
            for state in states(width):
                for cut in range(1, width):
                    result = first_interaction(state, cut, cap=1000)
                    horizon = result['first_interaction'] or 2*result['no_interaction_cycle_period']+3
                    self.assertEqual(check_product(state, cut, horizon), result['first_interaction'])

    def test_threshold_hit_at_returning_phase_is_not_infinity(self):
        result = first_interaction((1, 2, 0), 2)
        self.assertEqual(result['first_interaction'], 3)
        self.assertEqual(result['prefix_after_isolated_step'], (1, 2))

    def test_nonbalanced_permanent_product(self):
        result = first_interaction((1, 2, 1, 0), 3)
        self.assertIsNone(result['first_interaction'])
        self.assertEqual(result['no_interaction_cycle_period'], 3)
        self.assertIsNone(check_product((1, 2, 1, 0), 3, 100))

    def test_tail_magnitude_does_not_change_clock(self):
        prefix = (4, 1, 0, 2, 0)
        for positive in (False, True):
            tails = ((1, 0), (7, 3, 1), (10**30,)) if positive else ((0,), (0, 7), (0, 3, 2))
            results = [first_interaction(prefix+tail, len(prefix)) for tail in tails]
            self.assertEqual(len({r['first_interaction'] for r in results}), 1)
            self.assertEqual(len({r['source_sweeps'] for r in results}), 1)

    def test_invalid_inputs_and_budget_expiry(self):
        with self.assertRaises(CutLimit):
            first_interaction((1, 2, 0), 2, cap=2)
        for state, cut, cap in (((1,), 1, 1), ((1, 1), 0, 1),
                                ((1, -1), 1, 1), ((1, True), 1, 1),
                                ((1, 1), 1, 0)):
            with self.assertRaises(ValueError):
                first_interaction(state, cut, cap)


if __name__ == '__main__':
    unittest.main()
