import unittest

from color_floor_profiles import ColorFloorEngine
from erasure_profiles import ProfileLimit
from periodic_prefix_profiles import PeriodicPrefixEngine, count_with_periodic_prefixes
from scalar_counter import _advance
from snaperz import states
from test_erasure_profiles import reference_profile


HARD_PREFIX_SOURCE = (3,3,0,0,3,1,3,1,1,1,0,0,1,1,1,1,1,3,1,1,0,2,0,0,1,1,0,0,1,1,1,1,0,0)


class PeriodicPrefixTests(unittest.TestCase):
    def test_complete_small_profiles(self):
        for cache in (False, True):
            engine = PeriodicPrefixEngine(power_cache=cache, minimum_horizon=1,
                                          operation_cap=300_000_000)
            for n in range(1, 9):
                for source in states(n):
                    for steps in (0, 1, 7, 129):
                        result = engine.power(source, steps)
                        self.assertEqual((result.state, result.visits, result.events),
                                         reference_profile(source, steps))
            self.assertGreater(engine.work['prefix_closed_cycles'], 0)
            self.assertGreater(engine.work['prefix_periodic_power_answers'], 0)
            self.assertEqual(engine.active_records, 0)
            self.assertEqual(engine.probe_requests, [])

    def test_actual_long_query_and_arbitrary_time(self):
        source = HARD_PREFIX_SOURCE
        for cache in (False, True):
            engine = PeriodicPrefixEngine(power_cache=cache)
            result = engine.power(source, 435)
            self.assertEqual((result.state, result.visits, result.events), reference_profile(source, 435))
            old = ColorFloorEngine()
            old.power(source, 435)
            self.assertLess(engine.work['selected_operations'], old.work['selected_operations'] // 2)
            self.assertEqual(engine.work['prefix_closed_cycles'], 1)
            q = source[:12]
            cycle, phase = engine.prefix_memo[q]
            self.assertEqual((len(cycle), phase), (30, 0))
            # Reuse every phase of the certified surplus prefix with a
            # different, erodible suffix after its four separating zeros.
            for j in range(len(cycle)):
                current = cycle[j] + (0,) * 4 + (1, 1)
                result = engine.power(current, 10**30 + 7)
                leading = cycle[(j + 10**30 + 7) % 30] + (0,) * 4
                self.assertEqual(result.state, leading + (2, 0))
                self.assertEqual(result.visits, (10**30 + 7) // 2)

    def test_rejection_is_only_a_bounded_kernel_result(self):
        q = (1, 3, 1, 1, 0)
        small = PeriodicPrefixEngine(prefix_period=1)
        self.assertFalse(small._probe(q))  # Silent period four, beyond this cap.
        full = PeriodicPrefixEngine(prefix_period=4)
        cycle, phase = full._probe(q)
        self.assertEqual((len(cycle), phase), (4, 0))
        for state in cycle:
            self.assertIsNot(full._probe(state), False)
        leaking = (4, 0, 0, 0)
        self.assertFalse(full._probe(leaking))
        current = list(leaking)
        for _ in range(3):
            self.assertIs(full.prefix_memo[tuple(current)], False)
            _advance(current)
        self.assertGreater(current[-1], 0)

    def test_caps_cleanup_and_canonical_controls(self):
        for options in (dict(sweep_cap=0), dict(operation_cap=50), dict(record_cap=0),
                        dict(record_cap=1)):
            engine = PeriodicPrefixEngine(**options)
            with self.assertRaises(ProfileLimit):
                engine.power(HARD_PREFIX_SOURCE, 435)
            self.assertEqual(engine.depth, 0)
            self.assertEqual(engine.active_records, 0)
            self.assertEqual(engine.probe_requests, [])
        for n, period, epsilon in ((4, 6, 1), (16, 466, 0), (21, 1874, 1)):
            result = count_with_periodic_prefixes(n)
            self.assertEqual(result['status'], 'complete')
            self.assertEqual((result['period'], result['epsilon']), (period, epsilon))


if __name__ == '__main__':
    unittest.main()
