"""Independent checks of the mass projection and the binary branching proof."""

import unittest

from mass_prefix import (completion, composition_path, compositions, partial_sweep,
                         project, root_closure, successors)
from snaperz import states, sweep


def is_catalan(state):
    running = 0
    for index, value in enumerate(state, 1):
        running += value
        if value < 0 or running < index:
            return False
    return running == len(state)


def delete_peak(state):
    """Literal one-peak deletion, independent of cumulative clipping."""
    last = max(i for i, value in enumerate(state) if value)
    if state[last] == 1:
        return state[:last] + state[last + 1:]
    return state[:last] + (state[last] - 1,) + state[last + 1:-1]


class MassPrefixTests(unittest.TestCase):
    def test_projection_is_iterated_eco_deletion(self):
        for width in range(1, 9):
            for state in states(width):
                smaller = state
                for retained in range(width, 0, -1):
                    self.assertEqual(project(state, retained), smaller)
                    self.assertTrue(is_catalan(smaller))
                    if retained > 1:
                        smaller = delete_peak(smaller)

    def test_every_small_completion_has_one_of_the_two_outputs(self):
        for width in range(2, 10):
            for state in states(width):
                following = sweep(state)
                for retained in range(1, width):
                    self.assertIn(project(following, retained), successors(project(state, retained)))

    def test_both_edges_have_explicit_completions_at_every_tested_extra_width(self):
        for width in range(1, 8):
            for state in states(width):
                for hold, target in ((False, sweep(state)), (True, partial_sweep(state))):
                    for extra in (1, 2, 7):
                        larger = completion(state, hold, extra)
                        self.assertTrue(is_catalan(larger))
                        self.assertEqual(project(larger, width), state)
                        self.assertEqual(project(sweep(larger), width), target)

    def test_partial_sweep_differs_only_on_a_down_edge(self):
        for width in range(2, 9):
            for state in states(width):
                ordinary, partial = sweep(state), partial_sweep(state)
                last = max(i for i, value in enumerate(state) if value)
                next_last = max(i for i, value in enumerate(ordinary) if value)
                self.assertEqual(ordinary != partial, next_last == last + 1)

    def test_all_compositions_are_distinct_short_reachable_states(self):
        for width in range(2, 13):
            endpoints = set()
            for parts in compositions(width - 1):
                certificate = composition_path(parts)
                self.assertEqual(len(certificate["controls"]), width - 1)
                for before, after in zip(certificate["states"], certificate["states"][1:]):
                    self.assertTrue(is_catalan(after))
                    self.assertIn(after, successors(before))
                endpoints.add(certificate["endpoint"])
            self.assertEqual(len(endpoints), 1 << (width - 2))

    def test_recording_exact_head_does_not_remove_the_branching(self):
        for retained in range(2, 9):
            full_width = 2 * retained + 3
            actual = (full_width,) + (0,) * (full_width - 1)
            for _ in range(full_width - retained + 1):
                actual = sweep(actual)
            seed = (retained - 1, 1) + (0,) * (retained - 2)
            self.assertEqual(project(actual, retained), seed)
            for parts in compositions(retained - 1):
                certificate = composition_path(parts)
                for before, after, control in zip(certificate["states"][1:],
                                                   certificate["states"][2:],
                                                   certificate["controls"][1:]):
                    larger = completion(before, control == "hold", full_width - retained)
                    following = sweep(larger)
                    self.assertEqual(larger[0], before[0])
                    self.assertEqual(following[0], after[0])
                    self.assertEqual(project(following, retained), after)

    def test_closed_graph_counts_and_budgets(self):
        for width, count in enumerate((1, 2, 5, 14, 39, 116, 345, 1052), 1):
            result = root_closure(width)
            self.assertEqual(result["status"], "closed")
            self.assertEqual(len(result["states"]), count)
            closed = set(result["states"])
            self.assertTrue(all(set(successors(state)) <= closed for state in closed))
        refused = root_closure(100, state_budget=10**6)
        self.assertEqual(refused["status"], "state_budget_lower_bound")
        self.assertEqual(refused["proved_state_lower_bound"], 2**98)
        self.assertEqual(refused["state_expansions"], 0)
        partial = root_closure(8, state_budget=100)
        self.assertEqual(partial["status"], "state_budget")
        self.assertGreater(partial["proved_state_lower_bound"], 100)

    def test_validation(self):
        for args in (((1,), 0), ((1,), 2), ((0, 0), 2)):
            with self.assertRaises(ValueError):
                project(*args)
        for parts in ((), (0, 1), (-1, 2), (1.5,)):
            with self.assertRaises(ValueError):
                composition_path(parts)


if __name__ == "__main__":
    unittest.main()
