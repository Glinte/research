import unittest

from contact_trace import TraceLimit
from contact_trace_counter import ContactTraceEngine, TraceCode, count_with_contact_traces
from erasure_profiles import ProfileLimit, Shield
from scalar_counter import _advance
from snaperz import states
from test_erasure_profiles import reference_code, reference_profile


def row(state):
    return sum(1 << (k - 1) for k in range(1, len(state) + 1) if sum(state[:k]) == k)


def literal_rows(source, clock, erasing=False):
    current, rows = list(source), []
    for _ in range(clock):
        _advance(current)
        if erasing and current and current[-1] == 1:
            current.pop()
        rows.append(row(current))
    return rows


class ContactTraceCounterTests(unittest.TestCase):
    def check_profile(self, engine, source, result):
        expected_state, expected_visits, expected_events = reference_profile(source, result.clock)
        self.assertEqual((result.state, result.visits), (expected_state, expected_visits))
        for k, events in expected_events.items():
            self.assertEqual(engine.traces.events(result.trace, k), events)
        if result.clock <= 100:
            expected = literal_rows(source, result.clock)
            actual = [engine.traces.range_or(result.trace, t, t + 1)
                      for t in range(result.clock)]
            self.assertEqual(actual, expected)

    def test_all_small_states(self):
        for rule in ('largest', 'balanced'):
            engine = ContactTraceEngine(cut_rule=rule)
            for n in range(1, 8):
                for source in states(n):
                    code = engine.code(source)
                    events, residual = reference_code(source)
                    if isinstance(code, Shield):
                        self.assertTrue(residual)
                        prefix_events, prefix_residual = reference_code(source[:code.width])
                        self.assertEqual(prefix_events, ())
                        self.assertEqual(len(prefix_residual), code.width)
                    else:
                        self.assertFalse(residual)
                        self.assertEqual(code.events, events)
                        self.assertEqual(code.clock, events[-1])
                        self.assertEqual(
                            [engine.traces.range_or(code.trace, t, t + 1)
                             for t in range(code.clock)],
                            literal_rows(source, code.clock, erasing=True))
                        for k in engine.labels(source):
                            self.assertEqual(engine.traces.events(code.trace, k),
                                             reference_code(source[:k])[0])
                    for horizon in (0, 1, 2, 7, 31):
                        self.check_profile(engine, source, engine.power(source, horizon))
            self.assertGreater(engine.work['shield_splits'], 0)
            self.assertGreater(engine.work['cycle_skipped_clock'], 0)
            self.assertEqual((engine.active_records, engine.depth), (0, 0))

    def test_full_and_truncated_jumps(self):
        engine = ContactTraceEngine()
        for n in range(2, 8):
            for source in states(n):
                for cut in engine.labels(source)[1:-1]:
                    code = engine.code(source[:cut])
                    if isinstance(code, Shield):
                        continue
                    for horizon in {1, max(1, code.clock // 2), code.clock}:
                        self.check_profile(engine, source, engine.jump(source, cut, code, horizon))

    def test_composition_and_huge_powers(self):
        engine = ContactTraceEngine()
        for source in ((1,), (2, 0, 1), (3, 0, 0, 2, 0), (2, 2, 0, 0, 1)):
            first = engine.power(source, 7)
            second = engine.power(first.state, 11)
            self.check_profile(engine, source, engine.compose(first, second))
            before = engine.work['literal_sweeps']
            result = engine.power(source, 10**50 + 13)
            self.check_profile(engine, source, result)
            self.assertLess(engine.work['literal_sweeps'] - before, 100)
        with self.assertRaises(ValueError):
            engine.compose(engine.power((1,), 1), engine.power((2, 0), 1))
        with self.assertRaises(ValueError):
            engine.repeat(engine.power((2, 0), 1), 2)

    def test_cold_counters(self):
        for cache in (False, True):
            for n in range(1, 21):
                result = count_with_contact_traces(n, power_cache=cache)
                self.assertEqual(result['status'], 'complete')
                root = (n,) + (0,) * (n - 1)
                current, period, visits = list(root), 0, 0
                while True:
                    _advance(current)
                    period += 1
                    visits += current[-1]
                    if tuple(current) == root:
                        break
                self.assertEqual((result['period'], result['terminal_visits']), (period, visits))
        self.assertEqual(count_with_contact_traces(1)['epsilon'], 0)
        self.assertEqual(count_with_contact_traces(1)['pulses'], 1)

    def test_caps_and_empty_inputs(self):
        for name in ('sweep_cap', 'operation_cap', 'record_cap', 'node_cap'):
            result = count_with_contact_traces(4, **{name: 0})
            self.assertEqual(result['status'], name)
            self.assertNotIn('period', result)
            engine = ContactTraceEngine(**{name: 0})
            with self.assertRaises((ProfileLimit, TraceLimit)):
                engine.power((2, 0), 100)
            self.assertEqual((engine.active_records, engine.depth), (0, 0))
            self.assertLessEqual(engine.work['peak_record_references'], engine.record_cap)
            self.assertLessEqual(engine.work['peak_live_trace_nodes'], engine.traces.node_cap)
        engine = ContactTraceEngine()
        self.assertEqual(engine.power((), 100).clock, 100)
        self.assertIsInstance(engine.code(()), TraceCode)
        with self.assertRaises(ValueError):
            ContactTraceEngine(cut_rule='unknown')
        with self.assertRaises(ValueError):
            engine.power((1,), -1)
        with self.assertRaises(ValueError):
            engine.code((0, 2))


if __name__ == '__main__':
    unittest.main()
