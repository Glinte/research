import unittest

from deferred_reset_coupling import DeferredForest, DeferredResetPowers
from erasure_profiles import ProfileLimit
from reset_coupling import ResetCoupledPowers, deficit_factors
from snaperz import states
from test_reset_coupling import HARD_SOURCES, reference


class DeferredResetTests(unittest.TestCase):
    def test_all_small_powers_with_terminal_changes(self):
        for cut in (1, 2, 3, 4):
            engine = DeferredResetPowers(prefix_width=cut)
            clock = 0
            for n in range(1, 8):
                for source in states(n):
                    for steps in (0, 1, 7, 31):
                        result = engine.power(source, steps)
                        self.assertEqual((result['state'], result['visits']), reference(source, steps))
                        self.assertEqual(result['clock'], steps)
                        self.assertEqual(engine.active, 0)
                        clock += steps if n >= 2 else 0
            self.assertEqual(engine.work['deferred_terminal_clock'], clock)
            self.assertEqual(engine.work['deferred_materialization_checks'],
                             2 * engine.work['unit_arrivals'] + engine.work['pulls']
                             + engine.work['deferred_final_tree_references'])

    def test_scripted_forests_observe_only_the_current_last_tree(self):
        # Intermediate inspection changes the batching but not observations.
        for width in range(1, 7):
            engine = DeferredResetPowers()
            for full in states(width + 1):
                source = full[1:]
                forest = DeferredForest(engine, deficit_factors(source))
                current, count = source, 0
                try:
                    for step in range(12):
                        if step % 3 == 0:
                            gap = step + 1
                            forest.advance(gap)
                            current, visits = reference(current, gap)
                        elif step % 3 == 1 and len(forest.parts) > 1:
                            forest.arrival()
                            current, visits = reference((current[0] + 1,) + current[1:], 1)
                        else:
                            self.assertEqual(forest.pull(), current[0])
                            current, visits = reference((0,) + current[1:], 1)
                        count += visits
                        if step in (4, 11):
                            self.assertEqual(forest.finish(), current)
                            self.assertEqual(forest.visits, count)
                finally:
                    forest.close()
                self.assertEqual(engine.active, 0)

    def test_batched_powers_keep_the_actual_controller(self):
        for source in HARD_SOURCES:
            eager = ResetCoupledPowers(prefix_width=17)
            deferred = DeferredResetPowers(prefix_width=17)
            old, result = eager.power(source, 435), deferred.power(source, 435)
            self.assertEqual(result, old)
            self.assertEqual((result['state'], result['visits']), reference(source, 435))
            for key in ('kernel_sweeps', 'pulls', 'zero_payload_pulls', 'unit_arrivals', 'coupled_blocks'):
                self.assertEqual(deferred.work[key], eager.work[key])
            self.assertGreater(deferred.work['maximum_deferred_duration'], 300)
            self.assertLess(deferred.statistics()['total_selected_operations'],
                            eager.statistics()['total_selected_operations'])

    def test_arbitrary_time_and_reused_engine(self):
        engine = DeferredResetPowers(prefix_width=5)
        cycle = ((2,2,0,1,0), (1,2,2,0,0), (3,0,1,1,0))
        steps = 10**30 + 7
        for index, prefix in enumerate(cycle):
            result = engine.power(prefix + (2, 0), steps)
            self.assertEqual(result['state'], cycle[(index + steps) % 3] + (1, 1))
            self.assertEqual(result['visits'], (steps + 1) // 2)
        self.assertEqual(engine.work['deferred_terminal_clock'], 3 * steps)
        self.assertEqual(engine.work['kernel_sweeps'], 3)
        self.assertEqual(engine.active, 0)

    def test_caps_release_live_trees_and_do_not_corrupt_kernels(self):
        for options in (dict(sweep_cap=0), dict(operation_cap=0),
                        dict(operation_cap=100), dict(record_cap=0),
                        dict(record_cap=20), dict(tail_options=dict(operation_cap=0))):
            engine = DeferredResetPowers(prefix_width=17, **options)
            with self.assertRaises(ProfileLimit):
                engine.power(HARD_SOURCES[0], 435)
            self.assertEqual(engine.active, 0)
            engine.operation_cap = engine.tail.operation_cap = 300_000_000
            engine.sweep_cap = engine.tail.sweep_cap = 2_000_000
            engine.record_cap = engine.tail.record_cap = 200_000
            result = engine.power(HARD_SOURCES[0], 435)
            self.assertEqual((result['state'], result['visits']), reference(HARD_SOURCES[0], 435))
            self.assertEqual(engine.active, 0)
        with self.assertRaises(ValueError):
            DeferredResetPowers().power((2, 0, 0), 10)
        with self.assertRaises(ValueError):
            DeferredResetPowers().power((1,), -1)


if __name__ == '__main__':
    unittest.main()
