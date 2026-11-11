"""Verify support reconstruction against physical gates and complete fibres."""

from collections import Counter, defaultdict
import unittest

from arithmetic_return_family import inverse_sweep
from snaperz import states, sweep
from support_history import (AmbiguousHistory, grammar_bound, reconstruct,
                             separating_frames, support)


def history(state, frames):
    result = []
    for _ in range(frames):
        result.append(support(state))
        state = inverse_sweep(state)
    return tuple(result)


class SupportHistoryTests(unittest.TestCase):
    def test_full_domain_reconstruction_without_sweep_evaluation(self):
        for n in range(1, 10):
            for state in states(n):
                observed = history(state, separating_frames(n))
                work = Counter()
                self.assertEqual(reconstruct(observed, work), state)
                self.assertEqual(work['constraint_cells'], n * len(observed))
                self.assertEqual(work['affine_cells'], n * (len(observed) - 1))
                self.assertEqual(work['prefix_interval_steps'], n)
                self.assertEqual(work['backtrack_steps'], n)

    def test_short_histories_against_all_exact_compatibility_classes(self):
        for n in range(2, 8):
            xs = list(states(n))
            for frames in range(1, separating_frames(n) + 1):
                groups = defaultdict(list)
                for state in xs:
                    groups[history(state, frames)].append(state)
                for observed, group in groups.items():
                    if len(group) == 1:
                        self.assertEqual(reconstruct(observed), group[0])
                    else:
                        with self.assertRaises(AmbiguousHistory) as caught:
                            reconstruct(observed)
                        left, right = caught.exception.witnesses
                        self.assertNotEqual(left, right)
                        self.assertIn(left, group)
                        self.assertIn(right, group)

    def test_forward_window_separation_and_large_states(self):
        for n in (7, 20, 100, 250):
            state = (n,) + (0,) * (n - 1)
            for _ in range(2 * n + 7):
                state = sweep(state)
            observed, endpoint = [], state
            for _ in range(separating_frames(n)):
                observed.append(support(endpoint))
                last = endpoint
                endpoint = sweep(endpoint)
            self.assertEqual(reconstruct(reversed(observed)), last)

    def test_long_aliases_do_not_get_guessed(self):
        left = (1, 3, 2, 0, 1, 2, 0, 1, 2, 0, 0, 0)
        right = (2, 2, 2, 0, 1, 2, 0, 1, 2, 0, 0, 0)
        observed = history(left, 17)
        self.assertEqual(observed, history(right, 17))
        with self.assertRaises(AmbiguousHistory):
            reconstruct(observed)
        self.assertEqual(reconstruct(history(left, 18)), left)
        self.assertEqual(reconstruct(history(right, 18)), right)

    def test_validation_and_grammar_rounding(self):
        for observed in ((), ((),), ((0, 1),), ((1, 2),), ((1, 0), (1,)),
                         ((1, 0), (1, 0))):
            with self.assertRaises(ValueError):
                reconstruct(observed)
        self.assertEqual(separating_frames(50), 96)
        self.assertEqual(grammar_bound(50, 439822), 4629)
        self.assertEqual(grammar_bound(50, 439822, serialized=True), 91)
        self.assertEqual(grammar_bound(50, 10), 0)


if __name__ == '__main__':
    unittest.main()
