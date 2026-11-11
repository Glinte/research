import unittest

from erasure_profiles import ProfileLimit
from reach_guard_profiles import ReachProfileEngine, VacuumGuardEngine, count_with_reach_guards
from snaperz import states, sweep
from test_erasure_profiles import reference_profile
from test_reset_coupling import HARD_SOURCES


def reference_reaches(source, horizon):
    result = [None] * (len(source) + 1)
    current = source
    for time in range(horizon + 1):
        last = max((i for i, value in enumerate(current, 1) if value), default=0)
        for cut in range(last + 1):
            if result[cut] is None:
                result[cut] = time
        if time < horizon:
            current = sweep(current)
    return tuple(result)


class ReachGuardTests(unittest.TestCase):
    def test_all_small_full_profiles_and_reach_times(self):
        for constructor, options in ((ReachProfileEngine, {}),
                (VacuumGuardEngine, dict(guard_minimum_width=4, guard_minimum_horizon=2,
                                         nested_guards=True))):
            for cache in (False, True):
                engine = constructor(power_cache=cache, operation_cap=300_000_000, **options)
                for width in range(1, 9):
                    for source in states(width):
                        for horizon in (0, 1, 7, 31):
                            part = engine.power(source, horizon)
                            self.assertEqual((part.state, part.visits, part.events), reference_profile(source, horizon))
                            self.assertEqual(part.reaches, reference_reaches(source, horizon))
                self.assertEqual(engine.active_records, 0)
                if isinstance(engine, VacuumGuardEngine):
                    self.assertGreater(engine.work['guard_answers'], 0)
                    self.assertEqual(engine.guard_depth, 0)

    def test_stopping_profiles_at_every_small_cut(self):
        engine = ReachProfileEngine(operation_cap=300_000_000)
        checked = 0
        for width in range(1, 9):
            for source in states(width):
                initial = reference_reaches(source, 0)
                expected = reference_reaches(source, 31)
                for cut in range(1, width + 1):
                    if initial[cut] is not None:
                        continue
                    part, contact = engine.before_contact(source, cut, 31)
                    self.assertEqual(contact, expected[cut])
                    duration = 31 if contact is None else contact - 1
                    self.assertEqual(part.clock, duration)
                    self.assertEqual((part.state, part.visits, part.events), reference_profile(source, duration))
                    self.assertEqual(part.reaches, reference_reaches(source, duration))
                    checked += 1
        self.assertGreater(checked, 1000)
        self.assertGreater(engine.work['stop_truncation_queries'], 0)
        self.assertEqual(engine.active_records, 0)

    def test_every_small_surplus_zero_cut(self):
        engine = VacuumGuardEngine(guard_minimum_width=1000, operation_cap=300_000_000)
        accepted = 0
        for width in range(1, 9):
            for source in states(width):
                mass = 0
                for cut, value in enumerate(source, 1):
                    mass += value
                    if value or not cut < mass < width:
                        continue
                    completion = source[:cut] + (0,) * (mass - cut)
                    contact = reference_reaches(completion, 31)[cut]
                    duration = 31 if contact is None else contact - 1
                    part = engine.guarded(source, mass, cut, 31)
                    if duration < 2:
                        self.assertIsNone(part)
                    else:
                        self.assertEqual(part.clock, duration)
                        self.assertEqual((part.state, part.visits, part.events), reference_profile(source, duration))
                        self.assertEqual(part.reaches, reference_reaches(source, duration))
                        accepted += 1
        self.assertGreater(accepted, 100)
        self.assertEqual(engine.guard_depth, 0)
        self.assertEqual(engine.active_records, 0)

    def test_constructed_long_buffer_guard_and_cold_powers(self):
        source = HARD_SOURCES[0]
        for _ in range(53):
            source = sweep(source)
        engine = VacuumGuardEngine(operation_cap=300_000_000)
        part = engine.guarded(source, 22, 19, 435)
        self.assertEqual(part.clock, 173)
        self.assertEqual((part.state, part.visits, part.events), reference_profile(source, 173))
        self.assertEqual(part.reaches, reference_reaches(source, 173))
        self.assertLess(engine.work['literal_gates'], (len(source) - 1) * 173)
        for source in HARD_SOURCES:
            baseline = ReachProfileEngine(operation_cap=300_000_000)
            engine = VacuumGuardEngine(operation_cap=300_000_000)
            expected, result = baseline.power(source, 435), engine.power(source, 435)
            self.assertEqual(result, expected)
            self.assertLess(engine.work['literal_gates'], baseline.work['literal_gates'])

    def test_large_horizons_caps_and_validation(self):
        engine = ReachProfileEngine()
        source = (1, 3, 1, 1, 0, 0)
        horizon = 10**30 + 7
        part, contact = engine.before_contact(source, 5, horizon)
        self.assertIsNone(contact)
        self.assertEqual(part.clock, horizon)
        self.assertEqual((part.state, part.visits, part.events), reference_profile(source, horizon))
        self.assertGreater(engine.work['stop_loop_clock'], 10**29)
        part, contact = engine.before_contact((8,) + (0,) * 7, 8, horizon)
        self.assertEqual((part.clock, contact), (6, 7))
        for options in (dict(operation_cap=0), dict(operation_cap=5000),
                        dict(record_cap=0), dict(record_cap=10), dict(sweep_cap=20)):
            engine = VacuumGuardEngine(**options)
            with self.assertRaises(ProfileLimit):
                engine.power(HARD_SOURCES[0], 435)
            self.assertEqual((engine.active_records, engine.depth, engine.guard_depth), (0, 0, 0))
        result = count_with_reach_guards(50, record_cap=10)
        self.assertNotEqual(result['status'], 'complete')
        self.assertNotIn('period', result)
        with self.assertRaises(ValueError):
            ReachProfileEngine().before_contact((2, 0), 1, 10)
        with self.assertRaises(ValueError):
            VacuumGuardEngine(guard_cut_rule='unknown')

    def test_small_canonical_counts(self):
        from erasure_profile_audit import Reference
        reference = Reference()
        for width in range(1, 24):
            result = count_with_reach_guards(width, operation_cap=300_000_000)
            self.assertEqual(result['status'], 'complete')
            self.assertEqual((result['period'], result['terminal_visits']),
                             reference.cycle((width,) + (0,) * (width - 1)))


if __name__ == '__main__':
    unittest.main()
