from itertools import product
import unittest

from arithmetic_return_family import Family, decode_canonical
from binary_sweep_transducer import encode_catalan, feed
from cut_reflection import inverse_sweep, reflection
from eroding_prefix import (ErasureClassifier, ErasureLimit, decode_erodible_witness,
                             erase_step, erodible_witness, root_erasure)
from snaperz import states, sweep
from scalar_counter import _advance, streaming_count


class ErodingPrefixTests(unittest.TestCase):
    def test_binary_infinite_one_boundary_and_prefix_coupling(self):
        for n in range(1, 9):
            for state in states(n):
                after = erase_step(state)
                _, output = feed("N", encode_catalan(state) + "11")
                self.assertEqual(output.rstrip("1"), encode_catalan(after))
        for m in range(1, 7):
            for extra in range(1, 9-m):
                for prefix in states(m):
                    shorter = erase_step(prefix)
                    for tail in states(extra):
                        full = prefix + tail
                        self.assertEqual(sweep(full)[:len(shorter)], shorter)
                        self.assertEqual(erase_step(full)[:len(shorter)], shorter)

    def test_core_width_is_invariant_and_append_one_preserves_it(self):
        classifier = ErasureClassifier()
        for n in range(1, 9):
            for state in states(n):
                core = classifier.classify(state)[0]
                self.assertEqual(core, classifier.classify(sweep(state))[0])
                self.assertEqual(core, classifier.classify(state+(1,))[0])
        self.assertEqual(classifier.classify((1, 2, 1, 0))[0], 4)
        self.assertEqual(classifier.classify((1, 1, 1, 2, 1, 0))[0], 6)

    def test_reflection_preserves_terminal_bit_and_the_same_core(self):
        classifier = ErasureClassifier()
        for n in range(1, 10):
            for state in states(n):
                reflected = reflection(state)
                self.assertEqual(reflected[-1], state[-1])
                self.assertEqual(classifier.classify(reflected)[0], classifier.classify(state)[0])
                if n < 9:
                    self.assertEqual(reflection(state+(1,)), inverse_sweep(reflected)+(1,))

    def test_reflected_first_deletion_is_the_backward_terminal_wait(self):
        def first_terminal(state, step):
            initial, elapsed = state, 0
            while True:
                state = step(state)
                elapsed += 1
                if state[-1] == 1:
                    return elapsed
                if state == initial:
                    return None

        for n in range(1, 9):
            for state in states(n):
                self.assertEqual(first_terminal(reflection(state), sweep),
                                 first_terminal(state, inverse_sweep))

    def test_exponential_family_decodes_without_enumerated_inverse(self):
        for rounds in range(1, 7):
            values = set()
            for bits in product((0, 1), repeat=rounds):
                state = erodible_witness(bits)
                self.assertEqual(decode_erodible_witness(state, rounds), ((4, 0, 0, 0), bits))
                values.add(state)
            self.assertEqual(len(values), 1 << rounds)
        bits = (0, 1, 1, 0)*64
        state = erodible_witness(bits)
        self.assertEqual(decode_erodible_witness(state, len(bits)), ((4, 0, 0, 0), bits))

    def test_budgets_do_not_claim_nontermination_or_membership(self):
        with self.assertRaises(ErasureLimit):
            ErasureClassifier(max_states=2).classify((3, 0, 0))
        capped = root_erasure(17, max_sweeps=10)
        self.assertEqual(capped["status"], "sweep_limit")
        self.assertGreater(capped["remaining_width"], 0)

    def test_return_map_has_a_physically_shielded_nonroot_control(self):
        residual = (2, 1, 1, 0)
        after, duration = Family(31, 435).step(residual)
        self.assertEqual(after, residual)
        self.assertEqual(duration, 468)
        physical = decode_canonical(residual, 16)
        state = list(physical)
        for t in range(1, duration+1):
            _advance(state)
            self.assertEqual(state[-1], 0)
            self.assertEqual(tuple(state) == physical, t == duration)
        classifier = ErasureClassifier()
        self.assertEqual(classifier.classify(physical)[0], 20)
        self.assertEqual(classifier.classify((20,)+(0,)*19)[0], 0)
        self.assertEqual(root_erasure(20)["elapsed_sweeps"], streaming_count(20)["period"])


if __name__ == "__main__":
    unittest.main()
