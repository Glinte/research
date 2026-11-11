import unittest
from math import lcm

from packet_return_counter import count_packet_cycle
from snaperz import sweep
from universal_clock import (ClockWitness, SilentBlock, embed_permutation,
                             modulus_witness)
from wave_suffix_return import PacketState


def verify_cycle(test, witness):
    source = witness.materialize()
    test.assertEqual(len(source), witness.width)
    height = 0
    for value in source:
        height += value - 1
        test.assertGreaterEqual(height, 0)
    test.assertEqual(height, 0)
    state = source
    for time in range(witness.period):
        if time:
            test.assertNotEqual(state, source)
        test.assertLessEqual(max(state, default=0), 5)
        test.assertFalse(state and state[-1])
        state = sweep(state)
    test.assertEqual(state, source)


class UniversalClockTests(unittest.TestCase):
    def test_complete_small_witness_cycles(self):
        for modulus in range(1, 101):
            witness = modulus_witness(modulus)
            self.assertEqual(witness.period % modulus, 0)
            self.assertLessEqual(witness.width, 4 * modulus)
            verify_cycle(self, witness)

    def test_exact_powers_of_three(self):
        for exponent in range(3, 7):
            period = 3 ** exponent
            witness = modulus_witness(period)
            self.assertEqual(witness.period, period)
            self.assertEqual(witness.width, (period + 21) // 6)
            verify_cycle(self, witness)

    def test_whole_permutation_order_and_independent_boundaries(self):
        for lengths in ((), (1,), (2, 3), (4, 9), (5, 9), (7, 27),
                        (2, 3, 4, 5), (9, 9)):
            witness = embed_permutation(lengths)
            self.assertEqual(witness.modulus, lcm(*lengths))
            self.assertEqual(witness.period % witness.modulus, 0)
            self.assertLessEqual(witness.width, 4 * sum(lengths))
            verify_cycle(self, witness)

    def test_padding_preserves_period_divisor(self):
        # Padding is used in the order-of-A_n consequence. Its suffix is
        # not silent, so check the actual independent product each step.
        for modulus in range(2, 13):
            witness = modulus_witness(modulus)
            for added in range(1, 5):
                left, right = witness.materialize(), (1,) * added
                state = left + right
                for _ in range(2 * witness.period):
                    state = sweep(state)
                    left, right = sweep(left), sweep(right)
                    self.assertEqual(state, left + right)

    def test_binary_descriptions_and_independent_packet_counter(self):
        for exponent in (10, 100, 1000):
            modulus = 3 ** exponent * (2 ** 1001 + 1)
            witness = modulus_witness(modulus)
            self.assertEqual(witness.period % modulus, 0)
            self.assertLessEqual(witness.width, 4 * modulus)
            self.assertLessEqual(len(witness.blocks), 2)
            # Verify the huge packet's primitive period with the older
            # exact controller, without constructing the physical source.
            for block in witness.blocks:
                if block.kind == 'packet':
                    result = count_packet_cycle(PacketState(block.size, 1, (1, 0)))
                    self.assertEqual(result['status'], 'complete')
                    self.assertEqual(result['period'], block.period)
                    self.assertEqual(result['terminal_visits'], 0)
                    self.assertEqual(result['returns'], 2)
                    self.assertLessEqual(result['tail_work']['sweeps'], 7)

    def test_invalid_inputs(self):
        for bad in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                modulus_witness(bad)
            with self.assertRaises(ValueError):
                embed_permutation((2, bad))
        for kind, size in (('other', 7), ('wave', 4), ('packet', 3),
                           ('shield', 5), ('packet', True)):
            with self.assertRaises(ValueError):
                SilentBlock(kind, size)
        with self.assertRaises(ValueError):
            ClockWitness(2, (SilentBlock('shield', 4),))


if __name__ == '__main__':
    unittest.main()
