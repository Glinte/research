from itertools import product
import unittest

from all_one_erasure import discover
from binary_sweep_transducer import cascade_feed, encode_catalan
from erasure_block_transforms import BLOCKS, TAIL_PREFIX, TAIL_BLOCK
from eroding_prefix import erase_step
from snaperz import states, sweep
from unary_dyadic import STATES, trace
from unary_layer_compiler import BinaryGrammar, CompilerLimit, LayerCompiler, Ledger


class LayerCompilerTests(unittest.TestCase):
    def test_all_small_words_and_arbitrary_initial_states(self):
        for size in range(5):
            for bits in product('01', repeat=size):
                word = ''.join(bits)
                for depth in range(7):
                    configurations = [('N',) * depth,
                                      tuple(STATES[(3 * j + size) % 4] for j in range(depth))]
                    for configuration in configurations:
                        compiler = LayerCompiler(word, depth, configuration=configuration)
                        reference = trace(word, configuration, 100)
                        self.assertEqual(compiler.layers[-1].period, reference.period)
                        self.assertGreaterEqual(compiler.layers[-1].preperiod, reference.preperiod)
                        for copies in range(12):
                            expected_state, expected_word = cascade_feed(configuration, word * copies)
                            actual = compiler.grammar.materialize(compiler.raw(copies))
                            self.assertEqual(''.join(map(str, actual)), expected_word)
                            self.assertEqual(compiler.configuration(copies), expected_state)

    def test_physical_ordinary_erasure_and_visit_readouts(self):
        for n in range(1, 6):
            for block in states(n):
                for depth in (0, 1, 2, 3, 5, 9, 16):
                    compiler = LayerCompiler(encode_catalan(block), depth)
                    for copies in range(5):
                        ordinary = erasing = block * copies
                        visits = 0
                        for _ in range(depth):
                            ordinary, erasing = sweep(ordinary), erase_step(erasing)
                            visits += ordinary[-1] if ordinary else 0
                        interval = compiler.ordinary(copies)
                        self.assertEqual(interval.endpoint.materialize(), ordinary)
                        self.assertEqual(interval.terminal_visits, visits)
                        self.assertEqual(interval.clock, depth)
                        self.assertEqual(interval.terminal_parity, visits % 2)
                        endpoint = compiler.erasure(copies)
                        self.assertEqual(endpoint.materialize(), erasing)
                        for i, value in enumerate(erasing):
                            self.assertEqual(endpoint.at(i), value)

    def test_nonminimal_aligned_start(self):
        compiler = LayerCompiler('0110', 4)
        self.assertEqual(compiler.layers[-1].preperiod, 2)
        self.assertEqual(trace('0110', ('N',) * 4, 20).preperiod, 1)

    def test_readout_uses_adjusted_flush_states(self):
        compiler = LayerCompiler('10', 2)
        self.assertEqual(compiler.configuration(1), ('R', 'T'))
        self.assertEqual(compiler.ordinary(1).terminal_visits, 2)

    def test_previous_uniform_certificates(self):
        for time in (1, 3, 9, 23, 475):
            compiler, reference = LayerCompiler('10', time), discover(time, 100)
            for width in (0, 1, 2, 7, 16, 31, 32, 63, 64, 100, 200):
                self.assertEqual(compiler.erasure(width).materialize(), reference.endpoint(width).state())
        compiler = LayerCompiler(encode_catalan(BLOCKS[-1]), 9907)
        for copies in (1, 2, 3, 6):
            expected = () if copies == 1 else TAIL_PREFIX + TAIL_BLOCK * (copies - 2)
            self.assertEqual(compiler.erasure(copies).materialize(), expected)
        enormous = 10**100 + 17
        endpoint = compiler.erasure(enormous)
        self.assertEqual(endpoint.width, 36 + 24 * (enormous - 2))
        for i in (0, 35, 36, 59, endpoint.width - 1):
            expected = TAIL_PREFIX[i] if i < 36 else TAIL_BLOCK[(i - 36) % 24]
            self.assertEqual(endpoint.at(i), expected)

    def test_binary_grammar_queries_and_identity(self):
        grammar = BinaryGrammar(Ledger(100000), 10000)
        for word in ('', '0', '1', '00110', '111000', '10101100'):
            root = grammar.word(word)
            for a in range(len(word) + 1):
                for b in range(a, len(word) + 1):
                    actual = grammar.materialize(grammar.slice(root, a, b))
                    self.assertEqual(''.join(map(str, actual)), word[a:b])
            trimmed = grammar.materialize(grammar.trim_ones(root))
            self.assertEqual(''.join(map(str, trimmed)), word.rstrip('1'))
            for state in STATES:
                after, output = grammar.feed(state, root)
                expected_after, expected = cascade_feed((state,), word)
                self.assertEqual(after, expected_after[0])
                self.assertEqual(''.join(map(str, grammar.materialize(output))), expected)

    def test_caps_and_scope(self):
        with self.assertRaises(CompilerLimit) as raised:
            LayerCompiler('10', 1000, max_nodes=20)
        self.assertEqual(raised.exception.statistics['requested_depth'], 1000)
        self.assertLess(raised.exception.statistics['depth'], 1000)
        with self.assertRaises(CompilerLimit):
            LayerCompiler('10', 1000, max_work=10)
        compiler = LayerCompiler('10', 23)
        with self.assertRaises(CompilerLimit):
            compiler.ordinary(10**100).endpoint.materialize()
        for bad in (-1, True, 1.5):
            with self.assertRaises(ValueError):
                compiler.raw(bad)
        with self.assertRaises(ValueError):
            LayerCompiler('01', 3).ordinary(4)
        with self.assertRaises(ValueError):
            LayerCompiler('10', 3, configuration=('S',) * 3).erasure(4)
        with self.assertRaises(ValueError):
            LayerCompiler('10', 3, configuration=('N',))


if __name__ == '__main__':
    unittest.main()
