import unittest

from coupled_profile_counter import CoupledProfileEngine, count_with_coupled_profiles
from erasure_profiles import ProfileLimit, Shield
from periodic_prefix_profiles import PeriodicPrefixEngine
from snaperz import states
from test_erasure_profiles import reference_code, reference_profile
from test_periodic_prefix_profiles import HARD_PREFIX_SOURCE
from test_reset_coupling import HARD_SOURCES


class CoupledProfileTests(unittest.TestCase):
    def test_complete_small_codes_and_profiles_with_forced_coupling(self):
        for cache in (False, True):
            engine = CoupledProfileEngine(power_cache=cache, coupled_minimum_width=6,
                                          coupled_minimum_horizon=1, prefix_period=0,
                                          operation_cap=300_000_000)
            for width in range(1, 9):
                for source in states(width):
                    code = engine.code(source)
                    events, residual = reference_code(source)
                    if isinstance(code, Shield):
                        self.assertTrue(residual)
                    else:
                        self.assertFalse(residual)
                        self.assertEqual(code.events[width], events)
                    for horizon in (0, 1, 7, 31):
                        result = engine.power(source, horizon)
                        self.assertEqual((result.state, result.visits, result.events),
                                         reference_profile(source, horizon))
            self.assertGreater(engine.work['coupled_profile_answers'], 0)
            self.assertEqual(engine.reset.tail, engine)
            self.assertEqual(engine.reset.records, 0)
            self.assertEqual(len(engine.reset.kernels), 0)
            self.assertEqual(engine.work['released_kernel_entries'], engine.reset.work['kernel_sweeps'])
            engine.accounting()

    def test_actual_queries_preserve_all_markers_and_previous_shortcuts(self):
        for source in (HARD_PREFIX_SOURCE,) + HARD_SOURCES:
            engine = CoupledProfileEngine(operation_cap=300_000_000)
            result = engine.power(source, 435)
            self.assertEqual((result.state, result.visits, result.events), reference_profile(source, 435))
            baseline = PeriodicPrefixEngine(operation_cap=300_000_000)
            self.assertEqual(result, baseline.power(source, 435))
            if source == HARD_PREFIX_SOURCE:
                self.assertEqual(engine.work['coupled_profile_answers'], 0)
                self.assertEqual(engine.work['prefix_periodic_power_answers'], 1)
            else:
                self.assertGreater(engine.work['coupled_profile_answers'], 0)
                self.assertLess(engine.work['selected_operations'], baseline.work['selected_operations'])
            engine.accounting()

    def test_persistent_cache_and_arbitrary_time(self):
        engine = CoupledProfileEngine(kernel_cache='persistent', operation_cap=300_000_000)
        for horizon in (435, 434):
            result = engine.power(HARD_SOURCES[0], horizon)
            self.assertEqual((result.state, result.visits, result.events),
                             reference_profile(HARD_SOURCES[0], horizon))
        self.assertGreater(engine.reset.records, 0)
        self.assertGreater(engine.reset.work['kernel_hits'], 0)
        self.assertEqual(engine.reset.work['kernel_sweeps'], len(engine.reset.kernels))
        engine.accounting()
        # Disable the preceding silent-prefix compiler to exercise coupling.
        engine = CoupledProfileEngine(coupled_minimum_width=6, prefix_period=0,
                                      coupled_block_horizon=32)
        source = (1,3,1,1,0,0)
        steps = 10**30 + 7
        result = engine.power(source, steps)
        self.assertEqual((result.state, result.visits, result.events), reference_profile(source, steps))
        self.assertGreater(engine.work['coupled_profile_answers'], 0)
        self.assertGreater(engine.work['coupled_endpoint_loop_clock'], 10**29)
        engine.accounting()

    def test_shared_caps_and_cleanup(self):
        source = (1,3,1,1,0,0)
        engine = CoupledProfileEngine(sweep_cap=3, coupled_minimum_width=6,
                                      coupled_minimum_horizon=1, prefix_period=0)
        engine.literal((2, 0))
        engine.literal((2, 0))
        with self.assertRaisesRegex(ProfileLimit, 'shared_sweep_cap'):
            engine.power(source, 435)
        self.assertEqual(engine.sweeps_used(), 3)
        self.assertEqual(engine.reset.work['kernel_sweeps'], 1)
        engine.accounting()
        for options in (dict(operation_cap=0), dict(operation_cap=5000),
                        dict(record_cap=0), dict(record_cap=30), dict(sweep_cap=50)):
            engine = CoupledProfileEngine(**options)
            with self.assertRaises(ProfileLimit):
                engine.power(HARD_SOURCES[0], 435)
            engine.accounting()
            self.assertEqual(engine.reset.records, 0)
            self.assertLessEqual(engine.records_used(), engine.record_cap)
        result = count_with_coupled_profiles(50, record_cap=30)
        self.assertNotEqual(result['status'], 'complete')
        self.assertNotIn('period', result)
        self.assertNotIn('pulses', result)
        with self.assertRaises(ValueError):
            CoupledProfileEngine(kernel_cache='unknown')

    def test_canonical_counts(self):
        from erasure_profile_audit import Reference
        reference = Reference()
        for width in range(1, 24):
            result = count_with_coupled_profiles(width, operation_cap=300_000_000)
            self.assertEqual(result['status'], 'complete')
            self.assertEqual((result['period'], result['terminal_visits']),
                             reference.cycle((width,) + (0,) * (width - 1)))


if __name__ == '__main__':
    unittest.main()
