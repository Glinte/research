"""Exact small physical checks and large compressed-word checks."""

from random import Random
import unittest

from reset_word_grammar import Grammar, TEMPLATE, reset_heights
from reset_word_grammar_audit import cyclic_factor_statistics
from snaperz import sweep


def literal_lap(root):
    lap, state = [], root
    while True:
        lap.append(state)
        state = sweep(state)
        if state == root:
            return lap


class ResetWordGrammarTests(unittest.TestCase):
    def test_weighted_physical_access(self):
        for width in range(3, 25):
            lap = literal_lap((width,) + (0,) * (width - 1))
            word = reset_heights([x[0] for x in lap])
            grammar = Grammar()
            root = grammar.from_word(word)
            self.assertEqual(grammar.nodes[root].weight, len(lap))
            for time, state in enumerate(lap):
                self.assertEqual(grammar.head_pair(root, time), state[:2])
            for time in (-1, len(lap), 10 ** 40 + 7):
                self.assertEqual(grammar.head_pair(root, time), lap[time % len(lap)][:2])

    def test_all_residues_and_unbalanced_boundaries(self):
        rng = Random(20261106)
        for length in range(1, 40):
            word = [rng.randrange(1, 10) for _ in range(length)]
            grammar = Grammar()
            root = grammar.from_word(word)
            for modulus in range(1, 9):
                for residue in range(modulus):
                    result, start = grammar.project(root, modulus, residue)
                    expected = word[residue::modulus]
                    actual = [] if start is None else [
                        result.at(start, i) for i in range(result.nodes[start].length)]
                    self.assertEqual(actual, expected)

    def test_canonical_template(self):
        self.assertEqual((len(TEMPLATE), sum(TEMPLATE)), (111, 450))
        for width in range(17, 25):
            lap = literal_lap((width,) + (0,) * (width - 1))
            word = reset_heights([x[0] for x in lap])
            self.assertEqual(len(word) % 112, 0)
            for i in range(0, len(word), 112):
                self.assertEqual(tuple(word[i + 1:i + 112]), TEMPLATE)
            grammar = Grammar()
            root = grammar.from_word(word)
            residual, start = grammar.residual(root)
            inflated, end = residual.inflate(start)
            self.assertEqual([inflated.at(end, i) for i in range(len(word))], word)
            node = residual.nodes[start]
            self.assertEqual(466 * node.length + node.weight, len(lap))

    def test_exponential_length_without_expansion(self):
        grammar = Grammar()
        root = grammar.from_word([1, 4, 2])
        for _ in range(120):
            root = grammar.join(root, root)
        count = 1 << 120
        self.assertEqual(grammar.nodes[root].length, 3 * count)
        inflated, start = grammar.inflate(root)
        self.assertEqual(inflated.nodes[start].weight, (3 * 466 + 7) * count)
        residual, end = inflated.residual(start)
        self.assertEqual(residual.nodes[end].length, 3 * count)
        self.assertLess(residual.size(end), 200)
        for i in (0, 1, 2, 10 ** 30 + 2, 3 * count - 1):
            self.assertEqual(residual.at(end, i), (1, 4, 2)[i % 3])
        j, height, offset = inflated.locate(start, inflated.nodes[start].weight - 1)
        self.assertEqual((j, height, offset), (336 * count - 1, 2, 1))

    def test_equal_head_histories_do_not_decode_the_terminal(self):
        a = literal_lap((1, 2, 1, 0, 1))
        b = literal_lap((1, 2, 2, 0, 0))
        self.assertEqual(len(a), 3)
        self.assertEqual([x[0] for x in a], [x[0] for x in b])
        self.assertTrue(all(x[-1] > 0 for x in a))
        self.assertTrue(all(x[-1] == 0 for x in b))

    def test_template_and_prefix_constraints_do_not_certify_a_lap(self):
        grammar = Grammar()
        root = grammar.from_word([2, 1])
        candidate, start = grammar.inflate(root)
        self.assertEqual(candidate.nodes[start].weight, 935)
        heads = []
        for time in range(935):
            first, second = candidate.head_pair(start, time)
            self.assertGreaterEqual(first, 1)
            self.assertGreaterEqual(second, 0)
            self.assertTrue(2 <= first + second <= 18)
            heads.append(first)
        self.assertEqual(heads.count(18), 1)
        actual = literal_lap((18,) + (0,) * 17)
        self.assertEqual(len(actual), 468)
        self.assertNotEqual(heads[468], actual[0][0])

    def test_invalid_requests(self):
        grammar = Grammar()
        self.assertIsNone(grammar.from_word([]))
        for value in (0, -1, 1.5):
            with self.assertRaises(ValueError):
                grammar.terminal(value)
        root = grammar.terminal(2)
        for index in (-1, 1):
            with self.assertRaises(IndexError):
                grammar.at(root, index)
        with self.assertRaises(IndexError):
            grammar.locate(root, 2)
        with self.assertRaises(ValueError):
            grammar.project(root, 0)

    def test_exact_cyclic_factor_counts(self):
        rng = Random(56)
        for length in range(1, 40):
            word = [99] + [rng.randrange(1, 5) for _ in range(length - 1)]
            stats = cyclic_factor_statistics(word)
            doubled = word + word
            counts = {k: len({tuple(doubled[i:i + k]) for i in range(length)})
                      for k in range(1, length + 1)}
            self.assertEqual(stats["separating_window"],
                             min(k for k, count in counts.items() if count == length))
            if length > 1:
                self.assertEqual(stats["concat_rule_lower_bound"], max(
                    (count + k - 2) // (k - 1) - 1 for k, count in counts.items() if k > 1))
            grammar = Grammar()
            root = grammar.from_word(word)
            self.assertLessEqual(stats["concat_rule_lower_bound"],
                                 sum(node.value is None for node in grammar.nodes))
        with self.assertRaises(ValueError):
            cyclic_factor_statistics([1, 2, 1, 2])
        with self.assertRaises(ValueError):
            cyclic_factor_statistics([])


if __name__ == "__main__":
    unittest.main()
