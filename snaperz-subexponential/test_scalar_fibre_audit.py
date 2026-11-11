from collections import Counter
import json
from pathlib import Path
import unittest

from eroding_prefix import ErasureClassifier
from event_fiber_counting import endpoint_table
from scalar_fibre_audit import (affine_target, bounded_inverse_clock,
                                erodible_scalar_matrix, modular_rank,
                                normalize_saved_exceptions, timer_collapse)
from snaperz import sweep


class ScalarFibreTests(unittest.TestCase):
    def test_timer_formula_against_forward_fibres(self):
        for width in range(2, 10):
            table, _ = endpoint_table(width)
            for target, clock in Counter(table.values()).items():
                trailing = 0
                for value in reversed(target):
                    if value != 1:
                        break
                    trailing += 1
                if trailing >= 2:
                    removed = timer_collapse(target, Counter())
                    self.assertGreaterEqual(clock, 2*trailing-2)
                    self.assertEqual(removed == 0, clock == 2*trailing-2)

    def test_affine_witness_horizons_and_scope(self):
        for m in range(3, 15):
            for prefix in ((), (1,), (4, 0, 0, 0)):
                for a in range(1, m+1):
                    clock = bounded_inverse_clock(affine_target(m, a, prefix),
                                                  2*m-2, Counter())
                    self.assertEqual(clock, None if a == 1 else 2*m-2)
        classifier = ErasureClassifier()
        self.assertEqual(classifier.classify((2, 0, 2, 11)+(0,)*11)[0], 15)
        self.assertGreater(classifier.classify(affine_target(4, 2, (4, 0, 0, 0)))[0], 0)
        for args in ((2, 1), (4, 0), (4, 5), (4, 2, (0, 2))):
            with self.assertRaises(ValueError):
                affine_target(*args)

    def test_saved_scalar_ranks_and_independent_fibre_labels(self):
        saved = json.loads((Path(__file__).with_name('results')/'scalar-fibre-audit.json').read_text())
        for row in saved['erodible_scalar_matrices']:
            self.assertEqual(row['rank_mod_prime'], row['dimension'])
            self.assertEqual(modular_rank(row['clocks'], row['prime']), row['dimension'])
            self.assertEqual(row['work']['inverse_sweeps'], sum(map(sum, row['clocks'])))
            self.assertEqual(row['work']['inverse_gates'],
                             (row['width']-1)*row['work']['inverse_sweeps'])
        self.assertEqual(erodible_scalar_matrix(1), saved['erodible_scalar_matrices'][0])
        # Independent forward cycles, without constructing the full C_13.
        for i, left in enumerate((0, 1)):
            for j, right in enumerate((0, 1)):
                target = (4, 0, 0, 0, 1+left, 1-left,
                          1+right, 1-right, 2, 0, 1, 1, 1)
                state, preceding = target, 0
                for elapsed in range(1, 200001):
                    state = sweep(state)
                    if state == target:
                        break
                    if state[-1] == 1:
                        preceding = elapsed
                else:
                    self.fail('independent forward-cycle verification exceeded its budget')
                self.assertEqual(saved['erodible_scalar_matrices'][0]['clocks'][i][j],
                                 elapsed-preceding)
        self.assertEqual(erodible_scalar_matrix(1, limit=1)['status'], 'clock_limit')

    def test_saved_canonical_normalization(self):
        saved = json.loads((Path(__file__).with_name('results')/'scalar-fibre-audit.json').read_text())
        normalized = normalize_saved_exceptions()
        self.assertEqual(normalized, saved['normalized_canonical_exceptions'])
        self.assertEqual([row['suffix_deficit'] for row in normalized['records']], [3, 1, 1])
        self.assertEqual(normalized['normalization_work']['inverse_sweeps'], 23)


if __name__ == '__main__':
    unittest.main()
