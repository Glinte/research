import unittest

from contact_prefix_completion import (PrefixCompletionGraph, canonical_prefix,
                                        completion_graph)
from eroding_prefix import ErasureClassifier
from snaperz import states, sweep


class ContactPrefixCompletionTests(unittest.TestCase):
    def test_completed_graph_against_literal_all_width_prefix_matches(self):
        classifier = ErasureClassifier()
        for width, cut in ((3, 1), (4, 2), (5, 1)):
            supplied = canonical_prefix(width, cut)
            graph = completion_graph(supplied)
            self.assertIsInstance(graph, PrefixCompletionGraph)
            root = current = (width,)+(0,)*(width-1)
            trace = []
            for _ in range(supplied["period"]):
                trace.append(current[:cut])
                current = sweep(current)
            self.assertEqual(current, root)
            expected = [0]*8
            for n in range(cut, 8):
                for x in states(n):
                    y = x
                    for prefix in trace:
                        if y[:cut] != prefix:
                            break
                        y = sweep(y)
                    else:
                        expected[n] += y == x and classifier.classify(x)[0] == 0
            self.assertEqual(graph.counts(7), expected)

    def test_old_and_new_complete_graphs_agree(self):
        for width, cut in ((3, 1), (4, 2), (5, 1), (6, 1), (18, 17)):
            supplied = canonical_prefix(width, cut)
            old = completion_graph(supplied, generator="walk")
            new = completion_graph(supplied)
            self.assertIsInstance(old, PrefixCompletionGraph)
            self.assertIsInstance(new, PrefixCompletionGraph)
            self.assertEqual(old.counts(25), new.counts(25))
            self.assertEqual(old.summary()["maximum_width"], new.summary()["maximum_width"])

    def test_symbolic_pruning_matches_full_spatial_enumeration(self):
        for width, cut in ((3, 1), (4, 2), (5, 1), (6, 1)):
            supplied = canonical_prefix(width, cut)
            full = completion_graph(supplied, spatial_pruning=False)
            pruned = completion_graph(supplied)
            self.assertIsInstance(full, PrefixCompletionGraph)
            self.assertIsInstance(pruned, PrefixCompletionGraph)
            self.assertEqual(full.counts(25), pruned.counts(25))

    def test_period_470_prefix_is_completed_symbolically(self):
        graph = completion_graph(canonical_prefix(20, 17))
        self.assertIsInstance(graph, PrefixCompletionGraph)
        summary = graph.summary()
        self.assertEqual(summary["frontiers"], 4)
        self.assertEqual(summary["counts_by_total_width"], [0]*20+[1])
        self.assertEqual(summary["work"]["motif_reductions"], 1)
        self.assertEqual(summary["work"]["discarded_profile_count"], 2**73-2)

    def test_period_468_fixed_prefix_has_unique_completion(self):
        graph = completion_graph(canonical_prefix(18, 17))
        summary = graph.summary()
        self.assertEqual(summary["frontiers"], 2)
        self.assertEqual(summary["maximum_width"], 18)
        self.assertEqual(summary["counts_by_total_width"], [0]*18+[1])

    def test_reference_and_construction_budgets(self):
        self.assertEqual(canonical_prefix(18, 17, max_sweeps=10)["status"], "reference_budget")
        supplied = canonical_prefix(5, 1)
        self.assertEqual(completion_graph(supplied, max_frontiers=1)["status"], "frontier_budget")
        self.assertEqual(completion_graph(supplied, max_dp_rows=1)["status"], "dp_budget")


if __name__ == "__main__":
    unittest.main()
