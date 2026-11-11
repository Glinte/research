import unittest

from completion_from_code import assemble_code, deletion_code
from erasure_completion_counter import completion
from eroding_prefix import ErasureClassifier, erase_step
from local_score_obstruction import sector
from paired_erasure_clocks import (
    assemble_pairs, closed_pair_step, decode_pairs, encode_pairs,
    erasure_parity, paired_code, paired_step,
)
from snaperz import states, sweep


class PairedErasureTests(unittest.TestCase):
    def test_paired_map_on_all_small_sector_states(self):
        for width in (2, 4, 6, 8):
            for state in states(width):
                if sector(state) != 1:
                    continue
                following, deleted = paired_step(state)
                self.assertEqual(following, erase_step(erase_step(state)))
                self.assertEqual(len(state) - len(following), 2 * deleted)
                self.assertTrue(not following or sector(following) == 1)
                closed, visits = closed_pair_step(state)
                self.assertEqual(closed, sweep(sweep(state)))
                self.assertEqual(visits, sweep(state)[-1])

    def test_all_small_finite_codes_and_completions(self):
        classifier = ErasureClassifier()
        for width in (2, 4, 6, 8, 10):
            for state in states(width):
                if sector(state) is None or classifier.classify(state)[0]:
                    continue
                full = deletion_code(state, 10000)
                paired = paired_code(state, 5000)
                self.assertEqual(paired['status'], 'complete')
                self.assertEqual(paired['code'], full['events'])
                sigma = state[0] % 2
                self.assertEqual(erasure_parity(state), paired['clock'] % 2)
                self.assertEqual(encode_pairs(full['events'], sigma), paired['pair_times'])
                for j, event in enumerate(full['events'], 1):
                    self.assertEqual(event % 2, (j + sigma) % 2)
                result = assemble_pairs(paired['pair_times'], sigma)
                expected = completion(state, 10000)
                for key in ('state', 'clock', 'terminal_visits'):
                    self.assertEqual(result[key], expected[key])
                self.assertEqual(sector(result['state']), 1)

    def test_paired_arrivals_on_supplied_schedules(self):
        for sigma in (0, 1):
            for times in ((1,), (7,), (1, 2, 3), (1, 8, 13), (5, 9, 19, 35)):
                pair = assemble_pairs(times, sigma)
                full = assemble_code(decode_pairs(times, sigma), 10000)
                for key in ('state', 'clock', 'terminal_visits'):
                    self.assertEqual(pair[key], full[key])

    def test_scope_and_mod_four_counterexample(self):
        classifier = ErasureClassifier()
        odd = (2, 0, 1)
        self.assertEqual(classifier.classify(odd)[1], 7)
        with self.assertRaises(ValueError):
            erasure_parity(odd)
        first, second = (2, 1, 1, 1, 1, 0), (2, 0, 2, 0, 2, 0)
        self.assertEqual(classifier.classify(first)[1], 10)
        self.assertEqual(classifier.classify(second)[1], 8)
        self.assertEqual(erasure_parity(first), erasure_parity(second))

    def test_all_one_and_root_parity_corollaries(self):
        classifier = ErasureClassifier()
        for width in range(1, 41):
            self.assertEqual(classifier.classify((1,) * width)[1] % 2, 1)
            root = (width,) + (0,) * (width - 1)
            self.assertEqual(classifier.classify(root)[1] % 2, width % 2)
        for half in range(1, 13):
            even = deletion_code((1,) * (2 * half), 10000)['events']
            odd = deletion_code((1,) * (2 * half + 1), 10000)['events']
            self.assertEqual(odd, (1,) + even)

    def test_caps_and_validation(self):
        self.assertEqual(paired_code((2, 0), 0)['status'], 'pair_step_cap')
        self.assertNotIn('clock', paired_code((2, 0), 0))
        self.assertEqual(paired_code((2, 0), 1)['clock'], 2)
        self.assertEqual(paired_code((1, 1), 1)['clock'], 3)
        self.assertEqual(assemble_pairs((1,), sweep_cap=1)['status'], 'sweep_cap')
        for code in ((1,), (1, 3), (2, 3), (1, 2, 2, 3), (True, 2)):
            with self.assertRaises(ValueError):
                encode_pairs(code)
        for state in ((), (0, 2), (1, 2, 1, 0)):
            with self.assertRaises(ValueError):
                erasure_parity(state)
        with self.assertRaises(ValueError):
            paired_step((1, 1))
        with self.assertRaises(ValueError):
            encode_pairs((1, 2), sigma='one')
        with self.assertRaises(ValueError):
            assemble_pairs((), sigma=1)


if __name__ == '__main__':
    unittest.main()
