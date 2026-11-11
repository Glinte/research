import unittest

from erasure_profiles import Code, ProfileEngine, ProfileLimit, Shield, count_with_profiles
from scalar_counter import _advance
from snaperz import states


def reference_code(source, horizon=None):
    current = list(source)
    events, seen = [], set()
    elapsed = 0
    while current and (horizon is None or elapsed < horizon):
        key = tuple(current)
        if key in seen:
            return tuple(events), tuple(current)
        seen.add(key)
        _advance(current)
        elapsed += 1
        if current[-1] == 1:
            current.pop()
            events.append(elapsed)
    return tuple(events), tuple(current)


def reference_profile(source, horizon):
    current = list(source)
    elapsed = visits = 0
    while elapsed < horizon:
        _advance(current)
        elapsed += 1
        visits += current[-1] if current else 0
        if tuple(current) == source:
            copies = (horizon - elapsed) // elapsed
            visits *= copies + 1
            elapsed *= copies + 1
            break
    while elapsed < horizon:
        _advance(current)
        elapsed += 1
        visits += current[-1] if current else 0
    events, mass = {0: ()}, 0
    for k, value in enumerate(source, 1):
        mass += value
        if mass == k:
            events[k] = reference_code(source[:k], horizon)[0]
    return tuple(current), visits, events


class ErasureProfilesTests(unittest.TestCase):
    def test_recursive_profiles_and_classifications(self):
        for rule in ('largest', 'balanced'):
            engine = ProfileEngine(cut_rule=rule)
            for n in range(1, 8):
                for source in states(n):
                    code = engine.code(source)
                    expected_events, residual = reference_code(source)
                    if isinstance(code, Shield):
                        self.assertTrue(residual)
                        prefix_events, prefix_residual = reference_code(source[:code.width])
                        self.assertEqual(prefix_events, ())
                        self.assertEqual(len(prefix_residual), code.width)
                    else:
                        self.assertFalse(residual)
                        self.assertEqual(code.events[n], expected_events)
                        for k, events in code.events.items():
                            self.assertEqual(events, reference_code(source[:k])[0])
                    for horizon in (0, 1, 2, 7, 31):
                        result = engine.power(source, horizon)
                        expected = reference_profile(source, horizon)
                        self.assertEqual((result.state, result.visits, result.events), expected)
            self.assertGreater(engine.work['shield_splits'], 0)
            self.assertGreater(engine.work['cycle_skipped_clock'], 0)
            self.assertEqual(engine.active_records, 0)
            self.assertEqual(engine.depth, 0)

    def test_every_full_and_truncated_jump(self):
        engine = ProfileEngine()
        for n in range(2, 8):
            for source in states(n):
                for cut in engine.labels(source)[1:-1]:
                    code = engine.code(source[:cut])
                    if isinstance(code, Shield):
                        continue
                    for horizon in {1, max(1, code.clock // 2), code.clock}:
                        result = engine.jump(source, cut, code, horizon)
                        self.assertEqual((result.state, result.visits, result.events),
                                         reference_profile(source, horizon))

    def test_composition_and_large_loop_profiles(self):
        engine = ProfileEngine()
        for source in ((1,), (2, 0, 1), (3, 0, 0, 2, 0), (2, 2, 0, 0, 1)):
            first = engine.power(source, 7)
            second = engine.power(first.state, 11)
            composed = engine.compose(first, second)
            self.assertEqual((composed.state, composed.visits, composed.events),
                             reference_profile(source, 18))
            steps = 10**50 + 13
            before = engine.work['literal_sweeps']
            result = engine.power(source, steps)
            self.assertEqual((result.state, result.visits, result.events),
                             reference_profile(source, steps))
            self.assertLess(engine.work['literal_sweeps'] - before, 100)
        with self.assertRaises(ValueError):
            engine.compose(engine.power((1,), 1), engine.power((2, 0), 1))
        with self.assertRaises(ValueError):
            engine.repeat(engine.power((2, 0), 1), 2)

    def test_cold_counters_and_cache_options(self):
        for cache in (False, True):
            for n in range(1, 21):
                result = count_with_profiles(n, power_cache=cache)
                self.assertEqual(result['status'], 'complete')
                root = (n,) + (0,) * (n - 1)
                current = list(root)
                period = visits = 0
                while True:
                    _advance(current)
                    period += 1
                    visits += current[-1]
                    if tuple(current) == root:
                        break
                self.assertEqual((result['period'], result['terminal_visits']), (period, visits))
        self.assertEqual(count_with_profiles(1)['pulses'], 1)
        self.assertEqual(count_with_profiles(1)['epsilon'], 0)

    def test_loop_monoid_and_core_stabilization(self):
        engine = ProfileEngine()
        for n in range(1, 8):
            for source in states(n):
                current, period = list(source), 0
                while True:
                    _advance(current)
                    period += 1
                    if tuple(current) == source:
                        break
                loop = engine.power(source, period)
                labels = sorted(loop.events)
                image = [k - len(loop.events[k]) for k in labels]
                self.assertEqual(image, sorted(image))
                self.assertTrue(all(m <= k for k, m in zip(labels, image)))
                fixed = [k for k, m in zip(labels, image) if k == m]
                stable = engine.repeat(loop, len(labels) - 1)
                for k in labels:
                    expected = max(c for c in fixed if c <= k)
                    self.assertEqual(k - len(stable.events[k]), expected)
                    self.assertEqual(expected, len(reference_code(source[:k])[1]))
                    self.assertEqual(k in fixed, not reference_code(source[:k])[0])

    def test_caps_do_not_supply_completed_answers(self):
        for options, status in (({'sweep_cap': 0}, 'sweep_cap'),
                                ({'operation_cap': 0}, 'operation_cap'),
                                ({'record_cap': 0}, 'record_cap')):
            result = count_with_profiles(4, **options)
            self.assertEqual(result['status'], status)
            self.assertNotIn('period', result)
            engine = ProfileEngine(**options)
            with self.assertRaises(ProfileLimit):
                engine.power((2, 0), 100)
            self.assertEqual(engine.active_records, 0)
            self.assertEqual(engine.depth, 0)
            self.assertLessEqual(engine.work['peak_record_references'], engine.record_cap)
        with self.assertRaises(ValueError):
            ProfileEngine(cut_rule='unknown')
        with self.assertRaises(ValueError):
            ProfileEngine().power((1,), -1)
        with self.assertRaises(ValueError):
            ProfileEngine().code((0, 2))
        self.assertEqual(ProfileEngine().power((), 100).clock, 100)
        self.assertIsInstance(ProfileEngine().code(()), Code)


if __name__ == '__main__':
    unittest.main()
