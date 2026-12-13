"""Controls distinguish exact invariants, collapsed outputs and slow modes."""

import contextlib
import io
import unittest
from importlib.util import find_spec

HAS_LEARNING = all(find_spec(name) is not None for name in ("numpy", "sklearn", "torch"))
if HAS_LEARNING:
    import numpy as np
    import torch
    from sklearn.tree import DecisionTreeClassifier

    from invariant_learning import (
        FEATURE_NAMES,
        InvariantGRU,
        dataset,
        encode,
        exact_rule_score,
        loss_for_width,
        rule_features,
        variance_components,
    )


@unittest.skipUnless(HAS_LEARNING, "Optional NumPy, scikit-learn and PyTorch required")
class InvariantLearningTests(unittest.TestCase):
    def test_variance_rejects_constants_and_slow_phase(self):
        self.assertIsNone(variance_components([7]*8, [4, 4])['within_fraction'])
        self.assertEqual(variance_components([0]*4+[1]*4, [4, 4])['within_fraction'], 0)
        # Adjacent changes can be tiny on a long cycle, while no orbit-level
        # conserved information is present at all.
        phase = np.sin(2*np.pi*np.arange(1000)/1000)
        self.assertLess(np.mean(np.diff(phase)**2), 0.0001)
        self.assertAlmostEqual(variance_components(phase, [1000])['within_fraction'], 1)

    def test_equal_cycle_weights_and_torch_loss(self):
        v = np.array([0, 2, 10, 10, 10, 10], dtype=np.float32)
        c = variance_components(v, [2, 4])
        self.assertEqual(c['mean'], 5.5)
        self.assertEqual(c['within'], 0.5)
        self.assertEqual(c['between'], 20.25)
        ids = torch.tensor([0, 0, 1, 1, 1, 1])
        actual = loss_for_width(torch.tensor(v), ids, torch.tensor([2., 4.]))
        expected = c['within']/(c['total']+1e-6)+max(0, 1-np.sqrt(c['total']+1e-6))**2+c['mean']**2
        self.assertAlmostEqual(float(actual), expected, places=5)

    def test_data_known_cycle_counts_and_independent_inverse_checks(self):
        with contextlib.redirect_stdout(io.StringIO()):
            groups, record = dataset(7)
        self.assertEqual([len(groups[n]) for n in (4, 5, 6, 7)], [1, 1, 2, 3])
        self.assertEqual(sorted(map(len, groups[6])), [13, 14])
        self.assertEqual(record['generation_work']['independent_inverse_sweeps'], sum(len(o) for os in groups.values() for o in os))
        encoded = encode(groups[7])
        self.assertEqual(tuple(encoded[0].shape), (69, 7, 7))
        np.testing.assert_allclose(encoded[0][:, :, 0].numpy()*7,
                                   np.array([s for o in groups[7] for s in o]), atol=1e-6)
        for os in groups.values():
            for o in os:
                for s in o:
                    self.assertEqual(len(rule_features(s)), len(FEATURE_NAMES))

    def test_rule_audit_rejects_nonconstant_head_rule(self):
        with contextlib.redirect_stdout(io.StringIO()):
            groups, _ = dataset(6)
        samples = [s for o in groups[6] for s in o]
        rule = DecisionTreeClassifier(max_depth=1, random_state=0)
        rule.fit([rule_features(s) for s in samples], [s[0] == 1 for s in samples])
        row = exact_rule_score(rule, {6: groups[6]})[0]
        self.assertTrue(row['nonconstant'])
        self.assertGreater(row['changed_edges'], 0)
        self.assertFalse(row['exact_nonconstant_invariant'])
        self.assertTrue(row['witnesses'])

    def test_prediction_independent_of_batch_and_order(self):
        torch.set_num_threads(2)
        torch.manual_seed(1)
        model = InvariantGRU().eval()
        x = encode([((3, 0, 0), (1, 1, 1), (2, 0, 1))])[0]
        with torch.no_grad():
            together = model(x)
            separately = torch.cat([model(s[None]) for s in x])
            reverse = model(x.flip(0)).flip(0)
        torch.testing.assert_close(together, separately, atol=1e-6, rtol=1e-6)
        torch.testing.assert_close(together, reverse, atol=1e-6, rtol=1e-6)

    def test_threshold_diagnostic_and_small_symbolic_counterexample(self):
        from invariant_learning_diagnostic import simplified_rule, threshold_components
        self.assertEqual(threshold_components([0, 2, 1, 3], [2, 2])['cycle_interval_components'], 1)
        separated = threshold_components([0, 1, 2, 3], [2, 2])
        self.assertEqual(separated['separating_gaps'], [[1., 2.]])
        from cubic_boolean_invariants import second_color
        from eroding_prefix import ErasureClassifier
        from snaperz import sweep
        from template_synthesis import prefix_color
        x = (2, 0, 2, 0, 2, 0)
        self.assertEqual(sweep(x), (1, 3, 0, 0, 1, 1))
        self.assertEqual(ErasureClassifier().classify(x)[0], 0)
        self.assertEqual((prefix_color(x[:3]), second_color(x)), (0, 0))
        self.assertTrue(simplified_rule(x))
        self.assertFalse(simplified_rule(sweep(x)))


if __name__ == '__main__':
    unittest.main()
