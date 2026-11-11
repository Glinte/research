from collections import Counter
import json
from pathlib import Path
import unittest

from arithmetic_return_family import inverse_sweep
from event_fiber_counting import endpoint_table
from inverse_silence_counting import InverseSilenceCounter, easy_fibre_clock, canonical_fibre_coverage
from inverse_silence_audit import link_saved_lazy_job
from snaperz import reference_count, states


class InverseSilenceCountingTests(unittest.TestCase):
    def test_complete_counts_and_clock_conservation(self):
        for width in range(1, 14):
            expected = reference_count(width)
            for block, memo in ((2, False), (4, True), (6, True)):
                result = InverseSilenceCounter(block, memo).count(width)
                self.assertEqual(result['status'], 'verified')
                for key in ('period', 'epsilon', 'pulses'):
                    self.assertEqual(result[key], expected[key])
                work = result['work']
                self.assertEqual(work['literal_sweeps']+work.get('cache_reused_clock', 0),
                                 result['required_elapsed_clock'])
                if not memo:
                    self.assertEqual(work['literal_sweeps'], result['required_elapsed_clock'])

    def test_bounded_events_including_shielded_inputs(self):
        solver = InverseSilenceCounter(4)
        for width in range(1, 8):
            for initial in states(width):
                for limit in (0, 1, 7, 19):
                    state, elapsed, hit = initial, 0, False
                    while elapsed < limit:
                        state = inverse_sweep(state)
                        elapsed += 1
                        if state[-1]:
                            hit = True
                            break
                    self.assertEqual(solver.event(initial, limit), (elapsed, state, hit))

    def test_easy_rule_against_complete_fibres(self):
        for width in range(1, 10):
            table, _ = endpoint_table(width)
            for target, clock in Counter(table.values()).items():
                predicted, cost = easy_fibre_clock(target)
                trailing = cost['trailing_ones']
                minimum = 1 if trailing == 1 else 2*trailing-2
                self.assertGreaterEqual(clock, minimum)
                self.assertEqual(predicted is not None, clock == minimum)
                if predicted is not None:
                    self.assertEqual(predicted, clock)
        self.assertIsNone(easy_fibre_clock((2, 0, 1, 1, 1))[0])
        self.assertEqual(easy_fibre_clock((4, 0, 0, 0, 1, 1))[0], 2)

    def test_saved_coverage_and_limits(self):
        saved = json.loads((Path(__file__).with_name('results')/'inverse-silence-counting.json').read_text())
        self.assertEqual(canonical_fibre_coverage(16), saved['scalar_fibre_coverage'][0])
        linked = link_saved_lazy_job(saved['scalar_fibre_coverage'])
        self.assertEqual(linked, saved['existing_lazy_job_link'])
        self.assertEqual(linked['inverse_wait_to_preceding_section'], 205)
        self.assertEqual(InverseSilenceCounter(sweep_limit=1).count(5)['status'], 'sweep_limit')
        self.assertEqual(canonical_fibre_coverage(4, sweep_limit=1)['status'], 'sweep_limit')
        for bad in (0, -1):
            with self.assertRaises(ValueError):
                InverseSilenceCounter(bad)
            with self.assertRaises(ValueError):
                InverseSilenceCounter().count(bad)
        with self.assertRaises(ValueError):
            easy_fibre_clock((2, 0))


if __name__ == '__main__':
    unittest.main()
