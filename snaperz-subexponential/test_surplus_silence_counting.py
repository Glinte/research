from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from snaperz import reference_count, states
from surplus_silence_counting import SurplusSilenceCounter, WorkLimit


def literal_event(initial, limit, threshold=1):
    state = initial
    for elapsed in range(1, limit+1):
        state = inverse_sweep(state)
        if state[-1] >= threshold:
            return elapsed, state, True
    return limit, state, False


class SurplusSilenceTests(unittest.TestCase):
    def test_bounded_queries_on_arbitrary_small_words(self):
        solver = SurplusSilenceCounter(3)
        for width in range(1, 6):
            for state in product(range(4), repeat=width):
                if sum(state) > 6:
                    continue
                for limit in (0, 1, 2, 7, 19):
                    for threshold in (1, 2):
                        self.assertEqual(solver.event(state, limit, threshold), literal_event(state, limit, threshold))

    def test_general_silence_includes_positive_prefix_endpoint(self):
        for nu in range(1, 4):
            for u in product(range(4), repeat=nu):
                if u[-1] or not sum(u):
                    continue
                for v in product(range(3), repeat=3):
                    whole, prefix, tail = u+v, u, v
                    for _ in range(10):
                        whole, prefix, tail = inverse_sweep(whole), inverse_sweep(prefix), inverse_sweep(tail)
                        self.assertEqual(whole, prefix+tail)
                        if prefix[-1]:
                            break

    def test_leading_zero_suffix_permits_unit_boundary(self):
        for nu in range(1, 4):
            for u in product(range(4), repeat=nu):
                if u[-1] > 1:
                    continue
                for tail in product(range(3), repeat=2):
                    v = (0,)+tail
                    whole, prefix, suffix = u+v, u, v
                    for _ in range(10):
                        whole, prefix, suffix = inverse_sweep(whole), inverse_sweep(prefix), inverse_sweep(suffix)
                        self.assertEqual(whole, prefix+suffix)
                        self.assertEqual(suffix[0], 0)
                        if prefix[-1] >= 2:
                            break

    def test_complete_counts_and_shifted_midpoint(self):
        for n in range(1, 19):
            expected = reference_count(n)
            for b, memo, units in ((2, False, True), (2, True, False), (4, True, True)):
                result = SurplusSilenceCounter(b, memoize=memo, allow_unit_boundary=units).count(n)
                self.assertEqual(result['status'], 'verified')
                for key in ('period', 'epsilon', 'pulses'):
                    self.assertEqual(result[key], expected[key])
                w = result['work']
                self.assertEqual(w['literal_sweeps']+w.get('cache_reused_clock', 0), result['required_elapsed_clock'])
        # At width four, the physical midpoint is the chosen all-one marker.
        self.assertEqual(SurplusSilenceCounter().count(4)['midpoint_inverse_phase_from_ones'], 0)

    def test_catalan_events_and_cold_clock_ledger(self):
        for n in range(1, 8):
            for state in states(n):
                for memo in (False, True):
                    solver = SurplusSilenceCounter(3, memoize=memo)
                    actual = solver.event(state, 23)
                    self.assertEqual(actual, literal_event(state, 23))
                    self.assertEqual(solver.work['literal_sweeps']+solver.work['cache_reused_clock'], actual[0])

    def test_positive_is_not_terminal_one_and_limits(self):
        solver = SurplusSilenceCounter()
        self.assertEqual(solver.event((0, 2), 4), (1, (0, 2), True))
        self.assertEqual(solver.event((1, 1), 7, 1), (2, (1, 1), True))
        self.assertEqual(solver.event((1, 1), 7, 2), (7, (2, 0), False))
        self.assertEqual(SurplusSilenceCounter(sweep_limit=1).count(7)['status'], 'work_limit')
        with self.assertRaises(WorkLimit):
            SurplusSilenceCounter(call_limit=1).event((5, 0, 0, 0, 0), 20)
        for args in ({'block_limit': 0}, {'mass_limit': 0}, {'call_limit': 0}):
            with self.assertRaises(ValueError):
                SurplusSilenceCounter(**args)


if __name__ == '__main__':
    unittest.main()
