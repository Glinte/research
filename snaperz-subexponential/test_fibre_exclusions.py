"""Physical reduction and exact counting under correlated control constraints."""

from itertools import combinations, product
import random
import unittest

from fibre_exclusions import HistoryExclusions, grid_exclusions, path_exclusions, split_matching
from fibre_compatibility import physical_controls
from snaperz import sweep


def direct_count(length, edges):
    return sum(all(not (mask & (1 << u) and mask & (1 << v)) for u, v in edges)
               for mask in range(1 << length))


def fibonacci(index):
    a, b = 0, 1
    for _ in range(index):
        a, b = b, a + b
    return a


class FibreExclusionTests(unittest.TestCase):
    def test_all_small_graphs_against_literal_physical_completions(self):
        for length in range(1, 5):
            pairs = tuple(combinations(range(length), 2))
            for flags in product((0, 1), repeat=len(pairs)):
                edges = tuple(edge for edge, flag in zip(pairs, flags) if flag)
                problem = HistoryExclusions(length, edges)
                expected = direct_count(length, edges)
                self.assertEqual(problem.literal_count()["matching_physical_completions"], expected)
                self.assertEqual(problem.frontier_count()["matching_physical_completions"], expected)

    def test_random_orders_match_independent_enumeration(self):
        rng = random.Random(20261106)
        for length in range(2, 11):
            for _ in range(15):
                edges = tuple(edge for edge in combinations(range(length), 2) if rng.randrange(4) == 0)
                problem = HistoryExclusions(length, edges)
                order = list(range(length))
                rng.shuffle(order)
                result = problem.frontier_count(order)
                self.assertEqual(result["status"], "complete")
                self.assertEqual(result["matching_physical_completions"], direct_count(length, edges))
                self.assertLessEqual(result["peak_table_entries"], 1 << result["frontier_width"])

    def test_long_path_has_exact_fibonacci_count_and_small_frontier(self):
        for length in (1, 2, 12, 126, 1022):
            result = path_exclusions(length).frontier_count()
            self.assertEqual(result["matching_physical_completions"], fibonacci(length + 2))
            self.assertLessEqual(result["frontier_width"], 1)
            self.assertLessEqual(result["assignment_extensions"], 4 * length)
            self.assertEqual(result["physical_sweeps_in_counter"], 0)

    def test_order_can_change_exponential_table_into_a_constant_table(self):
        pairs = 30
        problem = split_matching(pairs)
        refused = problem.frontier_count(max_states=1024)
        self.assertEqual(refused["status"], "state_budget")
        self.assertNotIn("matching_physical_completions", refused)
        order = tuple(v for i in range(pairs) for v in (i, i + pairs))
        result = problem.frontier_count(order)
        self.assertEqual(result["matching_physical_completions"], 3**pairs)
        self.assertEqual(result["frontier_width"], 1)
        self.assertEqual(result["peak_table_entries"], 2)

    def test_grid_counter_and_transposition(self):
        for rows, columns in ((1, 5), (2, 3), (3, 3), (4, 4)):
            problem = grid_exclusions(rows, columns)
            result = problem.frontier_count()
            self.assertEqual(result["matching_physical_completions"], direct_count(rows * columns, problem.edges))
            transposed = grid_exclusions(columns, rows).frontier_count()
            self.assertEqual(result["matching_physical_completions"], transposed["matching_physical_completions"])
            self.assertLessEqual(result["frontier_width"], columns)

    def test_free_bits_and_complete_graph(self):
        for length in range(1, 12):
            self.assertEqual(HistoryExclusions(length, ()).frontier_count()["matching_physical_completions"], 1 << length)
            clique = HistoryExclusions(length, tuple(combinations(range(length), 2)))
            self.assertEqual(clique.frontier_count()["matching_physical_completions"], length + 1)

    def test_known_canonical_checkpoint_is_always_accepted(self):
        for length in range(1, 25):
            problem = HistoryExclusions(length, tuple(combinations(range(length), 2)))
            witness = problem.witness((1 << length) - 1)
            state = (problem.physical_width,) + (0,) * (problem.physical_width - 1)
            for _ in range(length + 1):
                state = sweep(state)
            self.assertEqual(state, witness.physical_at(0))
            word, _ = physical_controls(state, length + 2, length)
            self.assertEqual(word, (1,) * length)
            self.assertTrue(problem.accepts(word))
            if length >= 2:
                self.assertFalse(problem.accepts((0, 0) + word[2:]))

    def test_budget_and_validation(self):
        problem = path_exclusions(8)
        limited = problem.frontier_count(max_transitions=3)
        self.assertEqual(limited["status"], "transition_budget")
        self.assertNotIn("matching_physical_completions", limited)
        self.assertEqual(HistoryExclusions(3, ((1, 0), (0, 1))).edges, ((0, 1),))
        for length, edges in ((0, ()), (3, ((0, 0),)), (3, ((1, 3),)), (3, ((True, 2),))):
            with self.assertRaises(ValueError):
                HistoryExclusions(length, edges)
        for action in (lambda: problem.frontier_count((0,) * 8),
                       lambda: problem.frontier_count(max_states=0),
                       lambda: problem.literal_count(max_words=10),
                       lambda: problem.accepts((1,) * 7 + (True,))):
            with self.assertRaises(ValueError):
                action()


if __name__ == "__main__":
    unittest.main()
