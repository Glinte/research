import unittest

from analytic_profiles import AnalyticProfileEngine, count_with_analytic_profiles
from bounded_four_wave import wave_period, wave_state
from bounded_three import shield_block
from erasure_profiles import ProfileLimit, Shield
from scalar_counter import _advance
from silent_prefix_kernels import known_silent_power, prefix_profile, silent_prefix, wave_phase
from snaperz import states
from test_erasure_profiles import reference_code, reference_profile


class AnalyticProfilesTests(unittest.TestCase):
    def test_all_phase_wave_recognition(self):
        known = {}
        for n in range(5, 101):
            for phase in range(wave_period(n)):
                source = wave_state(n, phase)
                self.assertEqual(wave_phase(source), phase)
                self.assertEqual(silent_prefix(source), ((('wave', n, phase),), n))
                if n <= 9:
                    known[source] = phase
        for n in range(1, 10):
            for source in states(n):
                self.assertEqual(wave_phase(source), known.get(source))
        self.assertIsNone(wave_phase((False,) * 5))

    def test_silent_prefix_profiles(self):
        for s in range(3):
            for t in range(wave_period(5)):
                source = shield_block(4, s) + wave_state(5, t)
                blocks, cut = silent_prefix(source + (4, 0, 0, 0))
                self.assertEqual(cut, len(source))
                for clock in (0, 1, 2, 7, 100):
                    end, events = prefix_profile(blocks, clock, lambda *_: None)
                    expected_end, visits, expected_events = reference_profile(source, clock)
                    self.assertEqual((end, events), (expected_end, expected_events))
                    self.assertEqual(visits, 0)

    def test_small_recursive_powers_and_codes(self):
        for rule in ('largest', 'balanced'):
            engine = AnalyticProfileEngine(cut_rule=rule)
            for n in range(1, 8):
                for source in states(n):
                    answer = engine.code(source)
                    events, residual = reference_code(source)
                    if isinstance(answer, Shield):
                        self.assertTrue(residual)
                        deleted, remaining = reference_code(source[:answer.width])
                        self.assertFalse(deleted)
                        self.assertEqual(len(remaining), answer.width)
                    else:
                        self.assertFalse(residual)
                        self.assertEqual(answer.events[n], events)
                        for k, times in answer.events.items():
                            self.assertEqual(times, reference_code(source[:k])[0])
                    for clock in (0, 1, 2, 7, 31):
                        result = engine.power(source, clock)
                        self.assertEqual((result.state, result.visits, result.events),
                                         reference_profile(source, clock))
            self.assertEqual((engine.active_records, engine.depth), (0, 0))

    def test_cold_counters_and_cache_options(self):
        for cache in (False, True):
            for n in range(1, 21):
                result = count_with_analytic_profiles(n, power_cache=cache)
                self.assertEqual(result['status'], 'complete')
                root, period, visits = (n,) + (0,) * (n - 1), 0, 0
                current = list(root)
                while True:
                    _advance(current)
                    period += 1
                    visits += current[-1]
                    if tuple(current) == root:
                        break
                self.assertEqual((result['period'], result['terminal_visits']), (period, visits))

    def test_long_known_prefix_and_arbitrary_suffix(self):
        clock = 10**50 + 13
        suffix = (6, 0, 0, 0, 0, 0)
        source = wave_state(336, 5) + wave_state(337, 10) + suffix
        engine = AnalyticProfileEngine(sweep_cap=1000)
        result = engine.power(source, clock)
        end, visits, events = reference_profile(suffix, clock)
        self.assertEqual(result.state, wave_state(336, 5 + clock) + wave_state(337, 10 + clock) + end)
        self.assertEqual(result.visits, visits)
        for k, times in events.items():
            self.assertEqual(result.events[673 + k], times)
        self.assertLess(engine.work['literal_sweeps'], 100)
        self.assertEqual(engine.code(source), Shield(673))
        closed = known_silent_power(source[:-6], clock)
        self.assertEqual(closed['primitive_period'], 1_003_000)
        self.assertEqual(closed['endpoint'], result.state[:-6])
        self.assertEqual(closed['literal_sweeps'], 0)
        self.assertIsNone(known_silent_power((4, 0, 0, 0), clock))
        self.assertEqual(known_silent_power((), clock)['primitive_period'], 1)
        with self.assertRaises(ValueError):
            known_silent_power((True, 2, 1, 0), 1)
        pure = AnalyticProfileEngine(sweep_cap=0).power(wave_state(1000, 17), 10**100)
        self.assertEqual(pure.state, wave_state(1000, 17 + 10**100))
        self.assertEqual(pure.visits, 0)

    def test_caps_cleanup_and_fallback(self):
        for name in ('sweep_cap', 'operation_cap', 'record_cap'):
            engine = AnalyticProfileEngine(**{name: 0})
            with self.assertRaises(ProfileLimit):
                engine.power((4, 0, 0, 0), 100)
            self.assertEqual((engine.active_records, engine.depth), (0, 0))
            result = count_with_analytic_profiles(4, **{name: 0})
            self.assertEqual(result['status'], name)
            self.assertNotIn('period', result)
        engine = AnalyticProfileEngine()
        result = engine.power((4, 0, 0, 0), 17)
        self.assertEqual((result.state, result.visits, result.events),
                         reference_profile((4, 0, 0, 0), 17))
        self.assertGreater(engine.work['literal_sweeps'], 0)
        self.assertEqual(engine.power((), 100).clock, 100)
        self.assertEqual(engine.code(()).clock, 0)


if __name__ == '__main__':
    unittest.main()
