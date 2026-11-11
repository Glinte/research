import unittest

from flow_grammar_obstruction import construct_example, count_symbol, sweep_with_trace
from snaperz import catalan_number, sweep


class FlowGrammarTests(unittest.TestCase):
    def test_every_small_row_and_pre_gate_word(self):
        for bits in range(1, 6):
            example = construct_example(bits)
            for time in range(example.horizon):
                row = example.row(time)
                self.assertEqual(sum(row), example.width)
                self.assertTrue(all(sum(row[:i]) >= i for i in range(1, example.width+1)))
                output, pre, flow = sweep_with_trace(row)
                self.assertEqual(output, sweep(row))
                self.assertEqual(example.output(time), output)
                self.assertEqual(example.pre(time), pre)
                self.assertEqual(example.coded_flow(time), example.width+flow[1])
                self.assertEqual(example.coded_flow(time), example.width+pre[1]-output[1])

    def test_flow_factors_force_exponential_concatenation_count(self):
        for bits in range(1, 7):
            example = construct_example(bits, anchored=False)
            word = tuple(example.coded_flow(t) for t in range(example.horizon))
            length = example.metadata["flow_factor_length"]
            factors = {word[t:t+length] for t in range(example.horizon-length)}
            self.assertEqual(len(factors), example.horizon-length)
            self.assertEqual((len(factors)+length-2)//(length-1), 1 << bits)

    def test_large_example_is_short_and_rooted_but_not_a_trajectory(self):
        example = construct_example(64)
        self.assertLess(len(example.grammar.nodes), 100*example.width**2)
        self.assertEqual(example.metadata["flow_concatenation_lower_bound"], 1 << 64)
        self.assertFalse(example.metadata["large_flow_grammar_constructed"])
        self.assertFalse(example.metadata["temporal_trajectory_claimed"])
        self.assertEqual(example.row(0), (example.width,)+(0,)*(example.width-1))
        self.assertEqual(count_symbol(example.grammar, example.coordinates[0], example.width), 1)
        self.assertLessEqual(example.horizon, catalan_number(example.width))
        self.assertNotEqual(sweep(example.row(example.anchor_length)), example.row(example.anchor_length+1))
        for t in (example.anchor_length, example.anchor_length+(1 << 64)-1,
                  example.anchor_length+(1 << 64), example.horizon-1):
            row = example.row(t)
            output, pre, flow = sweep_with_trace(row)
            self.assertEqual(example.output(t), output)
            self.assertEqual(example.pre(t), pre)
            self.assertEqual(example.coded_flow(t), example.width+flow[1])


if __name__ == "__main__":
    unittest.main()
