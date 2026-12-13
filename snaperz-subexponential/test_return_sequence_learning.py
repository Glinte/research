"""Validate the representation and interventions before interpreting ML scores."""

import unittest
from collections import Counter
from importlib.util import find_spec

HAS_LEARNING = all(find_spec(name) is not None for name in ("numpy", "sklearn", "torch"))
if HAS_LEARNING:
    import numpy as np
    import torch

    from return_learning import section
    from return_sequence_learning import (
        ReturnGRU,
        encode,
        from_section,
        sibling_swaps,
        tokens,
        valid_state,
    )
    from snaperz import states


@unittest.skipUnless(HAS_LEARNING, "Optional NumPy, scikit-learn and PyTorch required")
class SequenceLearningTests(unittest.TestCase):
    def test_tree_swaps_preserve_domain_and_degrees_exhaustively(self):
        checked = 0
        for n in range(1, 9):
            domain = set(states(n))
            for state in domain:
                for start, other in sibling_swaps(state):
                    self.assertIn(other, domain)
                    self.assertEqual(Counter(state), Counter(other))
                    self.assertEqual(state[:start], other[:start])
                    self.assertEqual(state[0], other[0])
                    self.assertNotEqual(state, other)
                    for mode in (0, 1):
                        lifted = from_section(mode, other)
                        self.assertTrue(valid_state(lifted))
                        self.assertEqual(section(lifted), (mode, other))
                    checked += 1
        self.assertGreater(checked, 1000)

    def test_padding_and_batch_order_do_not_change_predictions(self):
        torch.set_num_threads(2)
        torch.manual_seed(42)
        model = ReturnGRU().eval()
        samples = [(1, 1), (5, 0, 0, 0, 0), (1, 2, 0, 1)]
        batch = encode(samples)
        with torch.no_grad():
            together = model(*batch)
            separately = torch.cat([model(*encode([s])) for s in samples])
            reversed_output = model(*encode(list(reversed(samples)))).flip(0)
        torch.testing.assert_close(together, separately, atol=1e-6, rtol=1e-6)
        torch.testing.assert_close(together, reversed_output, atol=1e-6, rtol=1e-6)

    def test_encoding_retains_occupancies_and_rejects_invalid_states(self):
        for n in range(2, 8):
            for state in states(n):
                if section(state) is None:
                    continue
                x, meta = tokens(state)
                mode, reduced = section(state)
                np.testing.assert_allclose(x[:, 1] * len(reduced), reduced, atol=1e-6)
                self.assertEqual(meta[0], mode)
                self.assertEqual(x[-1, -1], 0)
        for state in ((0, 2), (3, 0), (1, -1), (2, 1, 0)):
            with self.assertRaises(ValueError):
                tokens(state)


if __name__ == "__main__":
    unittest.main()
