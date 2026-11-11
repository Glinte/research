import unittest

from arithmetic_return_family import inverse_sweep
from erasure_profiles import ProfileLimit
from reset_coupling import ResetCoupledPowers, deficit_factors
from scalar_counter import _advance
from snaperz import states


HARD_SOURCES = (
    (3,13,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,5,0,2,0,0,0,2,0,4,0,0,1,1,0,0,0,0),
    (3,11,0,0,0,0,0,0,0,0,0,0,3,3,1,1,0,0,0,2,1,1,0,0,1,1,3,1,0,2,0,0,0,0),
)


def unpack(parts):
    return tuple(value for i, part in enumerate(parts) for value in ((0,) if i else ()) + part)


def reference(source, steps):
    state, visits = list(source), 0
    for _ in range(steps):
        _advance(state)
        visits += state[-1] if state else 0
    return tuple(state), visits


class ResetCouplingTests(unittest.TestCase):
    def test_open_map_injectivity_across_masses(self):
        def words(width, budget):
            if not width:
                yield ()
            else:
                for head in range(budget + 1):
                    for tail in words(width - 1, budget - head):
                        yield (head,) + tail
        for width in range(1, 5):
            predecessors = {}
            for source in words(width, 8):
                after, _ = reference(source, 1)
                if after[-1] == 1:
                    continue
                output = int(after[-1] >= 2)
                target = after[:-1] + (after[-1] - output,)
                self.assertNotIn(target, predecessors)
                predecessors[target] = source
                restored = target[:-1] + (target[-1] + int(target[-1] > 0),)
                self.assertEqual(inverse_sweep(restored), source)

    def test_deficit_forest_and_surgery(self):
        engine = ResetCoupledPowers()
        for width in range(8):
            for full in states(width + 1):
                source = full[1:]
                parts = deficit_factors(source)
                self.assertEqual(unpack(parts), source)
                self.assertEqual(len(parts), width - sum(source) + 1)
                for steps in (0, 1, 7):
                    result, visits = engine.forest_power(parts, steps)
                    self.assertEqual((unpack(result), visits), reference(source, steps))
                if not source:
                    continue
                payload, result, visits = engine.forest_pull(parts)
                self.assertEqual(payload, source[0])
                self.assertEqual((unpack(result), visits), reference((0,) + source[1:], 1))
                if len(parts) > 1:
                    result, visits = engine.forest_arrival(parts)
                    self.assertEqual((unpack(result), visits),
                                     reference((source[0] + 1,) + source[1:], 1))

    def test_complete_small_powers_and_kernel_sharing(self):
        for cut in (1, 2, 3, 4):
            engine = ResetCoupledPowers(prefix_width=cut)
            for n in range(1, 8):
                for source in states(n):
                    for steps in (0, 1, 7, 31):
                        result = engine.power(source, steps)
                        self.assertEqual((result['state'], result['visits']), reference(source, steps))
                        self.assertEqual(result['clock'], steps)
            self.assertEqual(engine.work['kernel_sweeps'], len(engine.kernels))
            self.assertEqual(engine.active, 0)
            for source, (trace, index) in engine.kernels.items():
                after, _ = reference(source, 1)
                output = trace.outputs[index]
                if output is None:
                    self.assertEqual(after, trace.pending)
                    self.assertEqual(after[-1], 1)
                else:
                    self.assertEqual(after[-1] >= 2, output == 1)
                    self.assertEqual(trace.endpoint(index, 1), after[:-1] + (after[-1] - output,))
                self.assertLessEqual(sum(t <= index for t in trace.emissions), sum(source) - len(source))

    def test_actual_interacting_powers(self):
        for source in HARD_SOURCES:
            engine = ResetCoupledPowers(prefix_width=17)
            result = engine.power(source, 435)
            self.assertEqual((result['state'], result['visits']), reference(source, 435))
            self.assertGreater(engine.work['pulls'], 1)
            self.assertGreater(engine.work['zero_payload_pulls'], 0)
            self.assertLess(engine.statistics()['total_gates'], 435 * 33 // 2)

    def test_quiet_cycle_arbitrary_time(self):
        engine = ResetCoupledPowers(prefix_width=5)
        cycle = ((2,2,0,1,0), (1,2,2,0,0), (3,0,1,1,0))
        steps = 10**30 + 7
        for index, prefix in enumerate(cycle):
            result = engine.power(prefix + (2, 0), steps)
            self.assertEqual(result['state'], cycle[(index + steps) % 3] + (1, 1))
            self.assertEqual(result['visits'], (steps + 1) // 2)
        self.assertEqual(engine.work['kernel_sweeps'], 3)
        self.assertEqual(engine.work['pulls'], 0)

    def test_caps_and_invalid_domains(self):
        for options in (dict(sweep_cap=0), dict(operation_cap=0),
                        dict(operation_cap=100), dict(record_cap=0), dict(record_cap=1)):
            engine = ResetCoupledPowers(prefix_width=17, **options)
            with self.assertRaises(ProfileLimit):
                engine.power(HARD_SOURCES[0], 435)
            self.assertEqual(engine.active, 0)
        for word in ((0, 2), (1, -1), (True,)):
            with self.assertRaises(ValueError):
                deficit_factors(word)
        with self.assertRaises(ValueError):
            ResetCoupledPowers(prefix_width=0)
        with self.assertRaises(ValueError):
            ResetCoupledPowers().power((2, 0, 0), 10)


if __name__ == '__main__':
    unittest.main()
