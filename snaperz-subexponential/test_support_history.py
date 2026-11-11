"""Verify support reconstruction against physical gates and complete fibres."""

from collections import Counter, defaultdict
import unittest

from arithmetic_return_family import inverse_sweep
from snaperz import states, sweep
from support_history import (AmbiguousHistory, grammar_bound, reconstruct,
                             separating_frames, support)
from support_history_audit import decoder_audit, saved_job_audit, separation_audit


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

    def test_independent_finite_optimality_and_work_accounting(self):
        result = separation_audit(8)
        self.assertEqual([r['finite_optimal_frames'] for r in result['widths']],
                         [1, 1, 2, 3, 5, 6, 8, 10])
        self.assertEqual(result['work']['catalogue_inverse_sweeps'], 2055)
        checked = decoder_audit(6)
        self.assertEqual(checked['decoder_physical_sweeps'], 0)
        frames = sum(r['states_recovered'] * r['frames'] * r['width'] for r in checked['widths'])
        self.assertEqual(checked['decoder_work']['constraint_cells'], frames)

    def test_saved_long_waits_have_independently_checked_short_history_aliases(self):
        result = saved_job_audit()
        self.assertEqual([r['minimum_unique_frames_for_this_state'] for r in result['jobs']],
                         [9, 17, 17])
        for row in result['jobs']:
            a, b = row['previous_history_ambiguity_witnesses']
            frames = row['minimum_unique_frames_for_this_state'] - 1
            self.assertNotEqual(a, b)
            self.assertEqual(history(a, frames), history(b, frames))
        self.assertEqual(result['literal_observation_work']['inverse_sweeps'], 359)


if __name__ == '__main__':
    unittest.main()
