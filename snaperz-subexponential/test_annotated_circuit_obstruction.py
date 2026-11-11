import unittest

from annotated_circuit_obstruction import (ExtractionBudget, SupportWitness, WordGrammar,
                                           counter_coordinate_grammars, extract_certified_support,
                                           extract_support_word, support_mask)
from root_return_circuits import (StoppedCertificate, compile_stopped_graph,
                                  evaluate_stopped_circuit, stopped_prefix_graph)
from snaperz import catalan_number, sweep


def reference_masks(width):
    root = state = (width,)+(0,)*(width-1)
    masks = []
    while True:
        masks.append(support_mask(state))
        state = sweep(state)
        if state == root:
            return tuple(masks)


class AnnotatedCircuitTests(unittest.TestCase):
    def test_extracted_word_is_the_complete_primitive_support_lap(self):
        for width, cut in ((2, 1), (3, 1), (4, 2), (5, 3), (6, 4),
                           (8, 7), (12, 11), (16, 15), (20, 19)):
            graph = stopped_prefix_graph(width, cut)
            certificate = compile_stopped_graph(graph, catalan_number(width), support_annotations=True)
            self.assertIsInstance(certificate, StoppedCertificate)
            result = extract_certified_support(certificate)
            self.assertIsInstance(result, SupportWitness)
            expected = reference_masks(width)
            self.assertEqual(result.grammar.materialize(result.root), expected)
            summary = result.summary()
            self.assertLessEqual(summary["output_concatenations"],
                                 summary["output_concatenation_upper_bound"])
            self.assertLessEqual(summary["work"]["chosen_concatenation_entries"],
                                 summary["output_concatenation_upper_bound"])
            counted = evaluate_stopped_circuit(certificate.circuit, certificate.root, width-cut,
                                               certificate.horizon)
            self.assertEqual(counted["count_residue"], 1)
            self.assertEqual(counted["duration_residue"], len(expected))

    def test_padding_is_erased_and_ambiguous_derivations_are_allowed(self):
        graph = stopped_prefix_graph(4, 2)
        for horizon in (6, 14, 1000000):
            certificate = compile_stopped_graph(graph, horizon, support_annotations=True)
            doubled = certificate.circuit.add(certificate.root, certificate.root)
            result = extract_support_word(certificate.circuit, doubled, 2, 2)
            self.assertIsInstance(result, SupportWitness)
            self.assertEqual(result.grammar.materialize(result.root), reference_masks(4))
            counted = evaluate_stopped_circuit(certificate.circuit, doubled, 2, horizon)
            self.assertEqual(counted["count_residue"], 2)

    def test_missing_annotations_and_incomplete_extracts_are_not_certificates(self):
        graph = stopped_prefix_graph(4, 2)
        bare = compile_stopped_graph(graph, 14)
        with self.assertRaisesRegex(ValueError, "support-annotated"):
            extract_certified_support(bare)
        with self.assertRaisesRegex(ValueError, "every real terminal"):
            extract_support_word(bare.circuit, bare.root, 2, 2)
        annotated = compile_stopped_graph(graph, 14, support_annotations=True)
        for options, status in (({"max_states": 1}, "suffix_state_budget"),
                                ({"max_products": 1}, "pair_product_budget"),
                                ({"max_output_nodes": 1}, "output_grammar_budget"),
                                ({"max_matrix_rows": 5}, "suffix_matrix_budget")):
            result = extract_certified_support(annotated, **options)
            self.assertIsInstance(result, dict)
            self.assertEqual(result["status"], status)
            self.assertNotIn("output_length", result)
        early = compile_stopped_graph(graph, 1, support_annotations=True)
        self.assertEqual(extract_certified_support(early)["status"], "no_suffix_witness")

    def test_word_grammar_shares_huge_repetitions_without_materializing(self):
        grammar = WordGrammar()
        root = grammar.power(grammar.terminal(3), 10**100)
        self.assertEqual(grammar.length(root), 10**100)
        self.assertEqual(grammar.at(root, 0), 3)
        self.assertEqual(grammar.at(root, 10**100-1), 3)
        self.assertLess(len(grammar.nodes), 500)
        with self.assertRaises(ExtractionBudget):
            grammar.materialize(root, max_symbols=1000)

    def test_coordinate_grammars_have_exponentially_many_joint_masks(self):
        for bits in range(1, 9):
            grammar, roots, bounds = counter_coordinate_grammars(bits)
            self.assertEqual(len(grammar.nodes), (bits*bits+5*bits+4)//2)
            joint = set()
            for time in range(1 << bits):
                state = tuple(value for j in range(bits)
                              for value in (2-((time >> j) & 1), (time >> j) & 1))
                masks = tuple(grammar.at(root, time) for root in roots)
                self.assertEqual(masks, tuple(int(value > 0) for value in state))
                self.assertEqual(sum(state), 2*bits)
                self.assertTrue(all(sum(state[:j]) >= j for j in range(1, 2*bits+1)))
                joint.add(masks)
            self.assertEqual(len(joint), 1 << bits)
            self.assertEqual(bounds["joint_mask_concatenation_lower_bound"], (1 << bits)-1)
            self.assertFalse(bounds["dynamical_trajectory_claimed"])
            if bits >= 2:
                initial = (2, 0)*bits
                next_counter = (1, 1)+(2, 0)*(bits-1)
                self.assertNotEqual(sweep(initial), next_counter)


if __name__ == "__main__":
    unittest.main()
