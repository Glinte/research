from collections import defaultdict
import unittest

from root_return_circuits import (PrefixGraph, StoppedCertificate, StoppedCircuit,
                                  compile_stopped_graph, count_from_stopped_prefix,
                                  decode_stopped_certificate, evaluate_stopped_circuit,
                                  stopped_prefix_graph)
from snaperz import catalan_number, reference_count, states, sweep


class RootReturnCircuitTests(unittest.TestCase):
    def test_prefix_edges_equal_projections_of_full_catalan_transitions(self):
        for width in range(2, 8):
            for cut in range(1, width):
                expected = defaultdict(set)
                for state in states(width):
                    following = sweep(state)
                    flux = sum(state[:cut])-sum(following[:cut])
                    required = state[cut] if following[cut-1]+flux == 1 else -1
                    expected[state[:cut]].add((following[:cut], (flux, required)))
                graph = stopped_prefix_graph(width, cut)
                self.assertIsInstance(graph, PrefixGraph)
                kept = set(graph.states)
                root = graph.states[0]
                for source, edges in enumerate(graph.rows):
                    prefix = graph.states[source]
                    if prefix is None:
                        self.assertEqual(edges, ((1, None),))
                        continue
                    actual = {(root if target == 1 else graph.states[target], letter)
                              for target, letter in edges}
                    self.assertEqual(actual, {(following, letter) for following, letter in expected[prefix]
                                              if following == root or following in kept})
                    self.assertEqual(len({letter for _, letter in edges}), len(edges))

    def test_complete_counts_use_the_catalan_horizon_without_a_period_input(self):
        cases = [(1, 0)] + [(n, cut) for n in range(2, 6) for cut in range(1, n)]
        cases += [(6, 1), (6, 4), (8, 7), (12, 11), (16, 15), (20, 19)]
        for width, cut in cases:
            result = count_from_stopped_prefix(width, cut)
            self.assertEqual(result["status"], "complete")
            self.assertEqual({key: result[key] for key in ("period", "epsilon", "pulses")},
                             reference_count(width))
            if width > 1:
                self.assertEqual(result["horizon"], catalan_number(width))
                self.assertEqual(result["contraction"]["count_residue"], 1)
                self.assertEqual(result["contraction"]["modulus"], 2*catalan_number(width)+1)

    def test_first_return_stops_and_padding_does_not_change_clock_or_parity(self):
        for width, cut in ((3, 1), (4, 2), (5, 3)):
            reference = reference_count(width)
            period = reference["period"]
            graph = stopped_prefix_graph(width, cut)
            for horizon in (1, period-1, period, period+1, 2*period, 5*period):
                certificate = compile_stopped_graph(graph, horizon)
                self.assertIsInstance(certificate, StoppedCertificate)
                result = evaluate_stopped_circuit(certificate.circuit, certificate.root, width-cut, horizon)
                decoded = decode_stopped_certificate(certificate, result)
                if horizon < period:
                    self.assertEqual(decoded["status"], "no_return_by_horizon")
                    self.assertEqual(result["count_residue"], 0)
                else:
                    self.assertEqual(decoded["status"], "complete")
                    self.assertEqual({key: decoded[key] for key in reference}, reference)

    def test_generic_triplet_algebra_preserves_duration_and_derivation_weights(self):
        circuit = StoppedCircuit()
        real_lap = circuit.word(((1, -1), (-1, 1)))
        padded = circuit.join(real_lap, circuit.power(circuit.stop(), 10**30))
        doubled = circuit.add(padded, padded)
        horizon = circuit.nodes[doubled].length
        result = evaluate_stopped_circuit(circuit, doubled, 1, horizon)
        self.assertEqual(result["count_residue"], 2)
        self.assertEqual(result["duration_residue"], 4)
        self.assertEqual(result["terminal_sign_residue"], result["modulus"]-2)
        # The generic evaluator reports residues, not a false canonical period.
        self.assertNotIn("period", result)

    def test_uniform_automaton_dimensions_satisfy_the_rank_bound(self):
        for width in range(2, 9):
            period = reference_count(width)["period"]
            for cut in range(1, width):
                graph = stopped_prefix_graph(width, cut)
                self.assertIsInstance(graph, PrefixGraph)
                self.assertGreaterEqual(len(graph.states)*catalan_number(width-cut+1), period+1)
            one_cell_suffix = stopped_prefix_graph(width, width-1)
            self.assertEqual(len(one_cell_suffix.states), period+1)

    def test_budget_results_are_incomplete_and_cannot_be_decoded(self):
        state_cap = count_from_stopped_prefix(6, 4, max_prefix_states=3)
        self.assertEqual(state_cap["status"], "prefix_state_budget")
        edge_cap = count_from_stopped_prefix(6, 4, max_prefix_edges=2)
        self.assertEqual(edge_cap["status"], "prefix_edge_budget")
        circuit_cap = count_from_stopped_prefix(7, 5, max_circuit_nodes=1000)
        self.assertEqual(circuit_cap["status"], "circuit_budget")
        graph = stopped_prefix_graph(5, 3)
        product_cap = compile_stopped_graph(graph, 42, max_products=1)
        self.assertEqual(product_cap["status"], "circuit_product_budget")
        certificate = compile_stopped_graph(graph, 42)
        for options, status in (({"max_states": 2}, "suffix_state_budget"),
                                ({"max_products": 1}, "suffix_product_budget"),
                                ({"max_matrix_rows": 5}, "suffix_matrix_budget")):
            result = evaluate_stopped_circuit(certificate.circuit, certificate.root, 2, 42, **options)
            self.assertEqual(result["status"], status)
            self.assertNotIn("duration_residue", result)
            with self.assertRaises(ValueError):
                decode_stopped_certificate(certificate, result)


if __name__ == "__main__":
    unittest.main()
