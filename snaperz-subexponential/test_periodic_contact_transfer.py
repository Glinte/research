"""Independent checks of the uniform contact theorem and weighted quotient."""

import unittest

from erodible_short_cycles import all_width_certificate, erodible_fixed_counts
from eroding_prefix import ErasureClassifier
from periodic_contact_transfer import (ContactGraph, accepts, can_continue,
                                       canonical_frontier, contact_columns,
                                       contact_graph, contact_heights)
from snaperz import states, sweep


class ContactTransferTests(unittest.TestCase):
    def test_core_from_orbit_minima_on_full_domains(self):
        classifier = ErasureClassifier()
        for n in range(1, 11):
            seen = set()
            for x in states(n):
                if x in seen:
                    continue
                y, minima = x, [n]*n
                while y not in seen:
                    seen.add(y)
                    height = 0
                    for i, value in enumerate(y):
                        height += value-1
                        minima[i] = min(minima[i], height)
                    y = sweep(y)
                positive_lengths = [i+1 for i, value in enumerate(minima) if value]
                predicted = 1+max(positive_lengths) if positive_lengths else 0
                self.assertEqual(classifier.classify(x)[0], predicted)
                if predicted:
                    self.assertEqual(minima[predicted-2], 1)

    def test_flux_heights_and_rotation(self):
        flux = (1, 1, -2, 0)
        heights = contact_heights(flux)
        self.assertEqual(heights, (2, 1, 0, 2))
        for shift in range(4):
            rotated = flux[shift:]+flux[:shift]
            self.assertEqual(contact_heights(rotated), heights[shift:]+heights[:shift])
        with self.assertRaises(ValueError):
            contact_heights((1, 0))

    def test_two_graphs_against_existing_height_transfer(self):
        for period in range(1, 10):
            plain = contact_graph(period, rotation_quotient=False)
            quotient = contact_graph(period)
            self.assertIsInstance(plain, ContactGraph)
            self.assertIsInstance(quotient, ContactGraph)
            expected = erodible_fixed_counts(14, period)
            self.assertEqual(plain.counts(14), expected)
            self.assertEqual(quotient.counts(14), expected)
            for graph in (plain, quotient):
                result = graph.all_width_summary()
                self.assertEqual(result["coefficients"],
                                 all_width_certificate(period)["coefficients"])

    def test_weighted_rotation_retains_state_counts(self):
        graph = contact_graph(5)
        # The quotient has nine successful vertices but counts fifteen
        # nontrivial physical states across widths three, four, and five.
        result = graph.all_width_summary()
        self.assertEqual(result["successful_frontiers"], 9)
        self.assertEqual(result["coefficients"], [1, 1, 0, 5, 5, 5])
        self.assertTrue(any(m > 1 for row in graph.rows for _, m in row))

    def test_integrated_generator_preserves_every_weighted_edge(self):
        def edge_map(graph):
            return {graph.frontiers[source]:
                    {graph.frontiers[target]: multiplicity for target, multiplicity in row}
                    for source, row in enumerate(graph.rows)}
        for period in range(1, 13):
            original = contact_graph(period, integrated_columns=False)
            integrated = contact_graph(period)
            self.assertEqual(edge_map(original), edge_map(integrated))

    def test_budgets_are_inconclusive(self):
        self.assertEqual(contact_graph(5, max_frontiers=1)["status"], "frontier_budget")
        self.assertEqual(contact_graph(5, max_columns=1)["status"], "column_budget")
        result = contact_graph(5, max_nodes=1)
        self.assertEqual(result["status"], "node_budget")
        self.assertEqual(result["work"]["temporal_walk_nodes"], 1)

    def test_infinite_support_detection_on_a_control_graph(self):
        # Exercise the graph-theoretic branch; this is not claimed to be
        # the transfer graph of an actual Snaperz period.
        graph = ContactGraph(1, False, (None, None, None),
                             (((1, 1),), ((1, 1), (2, 1)), ()),
                             frozenset({0, 2}), {})
        self.assertEqual(graph.all_width_summary()["status"], "infinitely_many_widths")
        self.assertEqual(graph.counts(5), [1, 0, 1, 1, 1, 1])

    def test_period_468_canonical_prefix_has_only_one_tail(self):
        root = (18,)+(0,)*17
        orbit, current = [], root
        while not orbit or current != root:
            orbit.append(current)
            current = sweep(current)
            self.assertLessEqual(len(orbit), 468)
        self.assertEqual(len(orbit), 468)
        cut, period = 17, len(orbit)
        flux = tuple(sum(orbit[t][:cut])-sum(orbit[(t+1) % period][:cut])
                     for t in range(period))
        required = tuple(orbit[t][cut]
                         if orbit[(t+1) % period][cut-1]+flux[t] == 1 else -1
                         for t in range(period))
        flux, required = canonical_frontier(flux, required)
        self.assertFalse(accepts((flux, required)))
        work = {"temporal_walk_nodes": 0, "terminal_checks": 0}
        columns = list(contact_columns(period, flux, required, work, 10000))
        self.assertEqual(len(columns), 1)
        outgoing, following, _ = columns[0]
        self.assertTrue(accepts((outgoing, following)))
        self.assertFalse(can_continue(contact_heights(outgoing), following))


if __name__ == "__main__":
    unittest.main()
