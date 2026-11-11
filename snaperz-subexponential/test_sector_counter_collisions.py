import copy
import unittest

from balanced_block_filter_audit import deterministic_sector_model
from balanced_block_filters import DeterministicAutomaton
from binary_sweep_transducer import encode_catalan
from local_score_obstruction import sector
from sector_counter_collisions import (
    canonical_phase, common_features, construct_foreign, foreign_count,
    loop_certificate, verify_loop_certificate,
)
from sector_counter_obstruction import edge_counts
from snaperz import states, sweep
from template_synthesis import prefix_color


class CounterCollisionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model, _ = deterministic_sector_model()
        cls.certificate = loop_certificate(cls.model)

    def test_canonical_phase_is_exactly_two_sweeps(self):
        for n in range(8, 102, 2):
            x = canonical_phase(n)
            self.assertEqual(x, sweep(sweep((1,)*n)))
            self.assertEqual(prefix_color(x[:3]), 0)
            self.assertEqual(sector(x), 0)

    def test_complete_small_foreign_families_share_all_features(self):
        for m in range(2, 7):
            paths = [encode_catalan(x) for x in states(m) if encode_catalan(x).startswith('11')]
            for remainder in (0, 2):
                n = 4*m+remainder
                expected = common_features(self.certificate, n)
                canonical = canonical_phase(n)
                self.assertEqual(edge_counts(self.model, canonical)[1], expected['transition_counts'])
                seen = set()
                for path in paths:
                    x = construct_foreign(n, path)
                    self.assertNotIn(x, seen)
                    seen.add(x)
                    self.assertEqual(sum(x), n)
                    self.assertTrue(all(sum(x[:k]) >= k for k in range(1, n+1)))
                    self.assertEqual(sector(x), 0)
                    self.assertEqual(prefix_color(x[:3]), 1)
                    self.assertEqual(prefix_color(sweep(x)[:3]), 1)
                    final, counts = edge_counts(self.model, x)
                    self.assertEqual(counts, expected['transition_counts'])
                    self.assertEqual(final, expected['final_state'])
                    self.assertEqual(x[-1], expected['terminal_coordinate'])
                    self.assertNotEqual(x, (n,)+(0,)*(n-1))
                self.assertEqual(len(seen), foreign_count(n)['exact_count'])

    def test_loop_condition_is_sufficient_for_other_base_automata(self):
        models = [DeterministicAutomaton((0,), (0,)),
                  DeterministicAutomaton((0, 0), (1, 0)),
                  DeterministicAutomaton((0, 1), (1, 0))]
        for model in models:
            record = loop_certificate(model)
            verify_loop_certificate(record)
            for n in (8, 10, 16, 18):
                m = n//4
                x = construct_foreign(n, '1'*m+'0'*m)
                self.assertEqual(edge_counts(model, x), edge_counts(model, canonical_phase(n)))

    def test_products_preserve_the_two_loop_condition(self):
        model = self.model
        zero = tuple(model.zero[s]*2+r for s in range(model.size) for r in range(2))
        one = tuple(model.one[s]*2+(1-r) for s in range(model.size) for r in range(2))
        product = DeterministicAutomaton(zero, one, model.start*2)
        record = loop_certificate(product)
        verify_loop_certificate(record)
        for n in (8, 10, 20):
            x = construct_foreign(n, '1'*(n//4)+'0'*(n//4))
            self.assertEqual(edge_counts(product, x), edge_counts(product, canonical_phase(n)))

    def test_bounds_are_exact_and_large_cases_stay_symbolic(self):
        for n in range(8, 202, 2):
            report = foreign_count(n)
            self.assertGreaterEqual(report['exact_count'], 1 << report['power_of_two_lower_bound_exponent'])
        large = foreign_count(1000000, materialize=False)
        self.assertNotIn('exact_count', large)
        self.assertEqual(large['power_of_two_lower_bound_exponent'], 499962)
        features = common_features(self.certificate, 10**50)
        self.assertEqual(sum(features['transition_counts']), 2*10**50)

    def test_invalid_widths_and_paths_are_rejected(self):
        for n in (0, 6, 9, True):
            with self.assertRaises(ValueError):
                canonical_phase(n)
        for path in ('1010', '1110', '1101', '11ab', '110000', [1, 1, 0, 0]):
            with self.assertRaises(ValueError):
                construct_foreign(8, path)

    def test_failed_loop_condition_is_inconclusive(self):
        model = DeterministicAutomaton((1, 2, 0), (0, 1, 2))
        record = loop_certificate(model)
        self.assertEqual(record['status'], 'inconclusive')
        with self.assertRaises(ValueError):
            common_features(record, 8)

    def test_forged_loop_and_count_certificates_are_rejected(self):
        for mutate in (
            lambda r: r.__setitem__('loop_state', 0),
            lambda r: r['loop_P_counts'].__setitem__(0, 2),
            lambda r: r.__setitem__('suffix_state', 0),
        ):
            record = copy.deepcopy(self.certificate)
            mutate(record)
            with self.assertRaises(ValueError):
                verify_loop_certificate(record)


if __name__ == '__main__':
    unittest.main()
