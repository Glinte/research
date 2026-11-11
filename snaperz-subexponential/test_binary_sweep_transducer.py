from itertools import product
import unittest

from binary_sweep_transducer import (FINAL, LAG, MASS, TRANSITIONS, binary_power,
                                     binary_sweep, cascade_feed, check_witness,
                                     control_word, decode_composition, encode_composition,
                                     inverse_binary_sweep, witness)
from snaperz import sweep


class BinaryTransducerTests(unittest.TestCase):
    def test_gate_conjugacy_and_inverse_on_arbitrary_binary_words(self):
        for length in range(10):
            for bits in product("01", repeat=length):
                word = "".join(bits)
                expected = encode_composition(sweep(decode_composition(word)))
                self.assertEqual(binary_sweep(word), expected)
                self.assertEqual(inverse_binary_sweep(expected), word)

    def test_local_length_and_mass_accounts_include_terminal_output(self):
        for state, row in TRANSITIONS.items():
            self.assertEqual(len(FINAL[state]), LAG[state])
            self.assertEqual(FINAL[state].count("1"), MASS[state])
            for bit, (output, after) in row.items():
                self.assertEqual(len(output), 1 + LAG[state] - LAG[after])
                self.assertEqual(output.count("1") - int(bit), MASS[state] - MASS[after])

    def test_cascade_flush_matches_separate_finite_sweeps(self):
        for length in range(8):
            for bits in product("01", repeat=length):
                word = "".join(bits)
                expected = word
                for k in range(7):
                    self.assertEqual(binary_power(word, k), expected)
                    expected = binary_sweep(expected)

    def test_constructed_controls_reset_and_dyck_distinguishers(self):
        for k in range(1, 8):
            responses = set()
            for signature in product("SR", repeat=k):
                control = control_word(signature)
                after, _ = cascade_feed(("N",)*k, control)
                self.assertEqual(after, signature)
                self.assertEqual(len(control), k+1+signature.count("R"))
                response = check_witness(witness(signature, padding=3))
                self.assertNotIn(response, responses)
                responses.add(response)
        for k in range(1, 6):
            for configuration in product("NTSR", repeat=k):
                after, _ = cascade_feed(configuration, "0"*(3*k))
                self.assertEqual(after, ("N",)*k)


if __name__ == "__main__":
    unittest.main()
