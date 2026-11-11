import unittest

from coupled_profile_audit import check_accounting
from coupled_profile_counter import CoupledProfileEngine
from coupled_reach_profiles import (CoupledReachEngine, GuardedCoupledReachEngine,
                                    count_with_coupled_reaches)
from erasure_profiles import ProfileLimit
from snaperz import states
from test_erasure_profiles import reference_profile
from test_periodic_prefix_profiles import HARD_PREFIX_SOURCE
from test_reach_guard_profiles import reference_reaches
from test_reset_coupling import HARD_SOURCES


FORCED = dict(coupled_minimum_width=6, coupled_minimum_horizon=1,
              prefix_period=0, operation_cap=300_000_000)


class CoupledReachTests(unittest.TestCase):
    def assert_profile(self, part, source, horizon):
        self.assertEqual((part.state, part.visits, part.events), reference_profile(source, horizon))
        self.assertEqual(part.reaches, reference_reaches(source, horizon))

    def clean(self, engine):
        check_accounting(engine)
        if isinstance(engine, GuardedCoupledReachEngine):
            self.assertEqual((engine.guard_depth, engine.native_guard_remainder), (0, 0))

    def test_complete_small_profiles_with_forced_coupling_and_guards(self):
        for constructor, options in ((CoupledReachEngine, {}),
                (GuardedCoupledReachEngine, dict(guard_minimum_width=4,
                    guard_minimum_horizon=2, nested_guards=True))):
            for cache in (False, True):
                engine = constructor(power_cache=cache, **options, **FORCED)
                for width in range(1, 9):
                    for source in states(width):
                        for horizon in (0, 1, 7, 31):
                            self.assert_profile(engine.power(source, horizon), source, horizon)
                self.assertGreater(engine.work['coupled_profile_answers'], 0)
                if options:
                    self.assertGreater(engine.work['coupled_guard_answers'], 0)
                self.clean(engine)

    def test_direct_kernels_all_small_cuts_births_and_empty_suffixes(self):
        engine = CoupledReachEngine(**FORCED)
        checked = 0
        for width in range(2, 9):
            for source in states(width):
                for cut in sorted({1, width // 2, width - 1}):
                    engine.reset.prefix_width = cut
                    for horizon in (1, 7, 31):
                        part = engine.reset.power(source, horizon)
                        expected = reference_profile(source, horizon)
                        self.assertEqual((part['state'], part['visits']), expected[:2])
                        reach = part['reach']
                        self.assertEqual(tuple(reach.first(i) for i in range(width + 1)),
                                         reference_reaches(source, horizon))
                        engine.release_kernels()
                        checked += 1
        self.assertGreater(checked, 12000)
        self.assertGreater(engine.reset.work['reach_kernel_state_inspections'], 0)
        self.assertGreater(engine.reset.work['reach_edited_tree_offsets'], 0)
        self.clean(engine)

    def test_actual_powers_preserve_schedule_and_earlier_shortcuts(self):
        for source in (HARD_PREFIX_SOURCE,) + HARD_SOURCES:
            baseline, engine = CoupledProfileEngine(), CoupledReachEngine()
            before, part = baseline.power(source, 435), engine.power(source, 435)
            self.assertEqual((part.state, part.visits, part.events),
                             (before.state, before.visits, before.events))
            self.assert_profile(part, source, 435)
            a, b = baseline.accounting(), engine.accounting()
            self.assertEqual((a['total_sweeps'], a['total_gates']),
                             (b['total_sweeps'], b['total_gates']))
            for key in ('coupled_blocks', 'pulls', 'unit_arrivals', 'deferred_power_queries'):
                self.assertEqual(baseline.reset.work[key], engine.reset.work[key])
            if source == HARD_PREFIX_SOURCE:
                self.assertEqual(engine.work['prefix_periodic_power_answers'], 1)
            else:
                guarded = GuardedCoupledReachEngine()
                result = guarded.power(source, 435)
                self.assertEqual(result, part)
                self.assertGreater(guarded.work['coupled_guard_answers'], 0)
                self.clean(guarded)
            self.clean(engine)

    def test_huge_horizons_with_native_guard_and_coupled_loop_skipping(self):
        from reach_guard_audit import ReachReference
        scalar = ReachReference()
        horizon = 10**50 + 13
        for nested in (False, True):
            engine = GuardedCoupledReachEngine(guard_minimum_width=4,
                guard_minimum_horizon=2, nested_guards=nested,
                coupled_block_horizon=32, **FORCED)
            source = (1, 3, 0, 2, 0, 0)
            part = engine.power(source, horizon)
            self.assertEqual((part.state, part.visits, part.events), scalar.profile(source, horizon))
            self.assertEqual(part.reaches, scalar.reaches(source, horizon))
            self.assertGreater(engine.work['coupled_guard_answers'], 0)
            self.assertGreater(engine.work['coupled_endpoint_loop_clock'], 10**49)
            self.clean(engine)

    def test_shared_caps_and_constructor_cleanup(self):
        for constructor in (CoupledReachEngine, GuardedCoupledReachEngine):
            for options in (dict(operation_cap=0), dict(operation_cap=5000),
                            dict(record_cap=0), dict(record_cap=30), dict(sweep_cap=50)):
                engine = constructor(**options)
                with self.assertRaises(ProfileLimit):
                    engine.power(HARD_SOURCES[0], 435)
                self.clean(engine)
        # Exercise failures immediately before/after ledger and forest holds.
        failures = 0
        for options in ([dict(operation_cap=i) for i in range(121)]
                        + [dict(record_cap=i) for i in range(36)]):
            engine = CoupledReachEngine(**options)
            try:
                engine.reset.power((6, 0, 0, 0, 0, 0), 7)
            except ProfileLimit:
                failures += 1
            finally:
                engine.release_kernels(enforce_cap=False)
            self.clean(engine)
        self.assertGreater(failures, 100)
        result = count_with_coupled_reaches(50, record_cap=30)
        self.assertNotEqual(result['status'], 'complete')
        self.assertNotIn('period', result)
        self.assertNotIn('pulses', result)

    def test_stopping_queries_and_persistent_kernels(self):
        engine = CoupledReachEngine(kernel_cache='persistent', **FORCED)
        for source in HARD_SOURCES:
            for horizon in (435, 434):
                self.assert_profile(engine.power(source, horizon), source, horizon)
        self.assertGreater(engine.reset.work['kernel_hits'], 0)
        self.clean(engine)
        engine = CoupledReachEngine(**FORCED)
        for width in range(2, 8):
            for source in states(width):
                initial, expected = reference_reaches(source, 0), reference_reaches(source, 31)
                for cut in range(1, width + 1):
                    if initial[cut] is None:
                        part, contact = engine.before_contact(source, cut, 31)
                        self.assertEqual(contact, expected[cut])
                        self.assert_profile(part, source, 31 if contact is None else contact - 1)
        self.clean(engine)

    def test_small_canonical_counts(self):
        from erasure_profile_audit import Reference
        scalar = Reference()
        for guards in (False, True):
            for width in range(1, 24):
                result = count_with_coupled_reaches(width, guards=guards, operation_cap=300_000_000)
                self.assertEqual(result['status'], 'complete')
                self.assertEqual((result['period'], result['terminal_visits']),
                                 scalar.cycle((width,) + (0,) * (width - 1)))


if __name__ == '__main__':
    unittest.main()
