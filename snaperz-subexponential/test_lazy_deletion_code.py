import unittest

from deletion_code_counter import CodeLimit
from eroding_prefix import ErasureClassifier
from lazy_deletion_code import Event, LazyCodes, Need, Through, lazy_count
from scalar_counter import streaming_count
from snaperz import states
from test_deletion_code_counter import literal_code


class LazyDeletionTests(unittest.TestCase):
    def test_erasure_and_insertion_on_all_small_erodible_states(self):
        arena, classifier = LazyCodes(9), ErasureClassifier()
        for n in range(1, 9):
            for state in states(n):
                if classifier.classify(state)[0]:
                    continue
                stream = arena.erode(state)
                expected = literal_code(state)
                for i, time in enumerate(expected):
                    event, through = arena.request(stream, i, time-1)
                    self.assertTrue(event == time or (event is None and through >= time-1))
                    self.assertEqual(arena.event(stream, i), time)
                inserted = arena.insert(stream)
                self.assertEqual(tuple(arena.event(inserted, i) for i in range(n+1)),
                                 literal_code(state+(1,)))

    def test_horizon_does_not_force_a_later_event_and_tail_shifts_compose(self):
        arena, forced = LazyCodes(4), []
        stream = arena.node(3)

        def delayed_root_code():
            yield Through(1)
            forced.append(True)
            for value in literal_code((3, 0, 0)):
                yield Event(value)

        stream.generator = delayed_root_code()
        inserted = arena.insert(stream)
        self.assertEqual(arena.event(inserted, 0), 1)
        self.assertEqual(forced, [])
        view = arena.view(arena.joined((1,), arena.view(inserted, 1, 10)), 1, -9)
        expected = tuple(t+1 for t in literal_code((3, 0, 0)))
        self.assertEqual(tuple(arena.event(view, i) for i in range(3)), expected)
        self.assertEqual(forced, [True])

    def test_explicit_stack_handles_deep_nested_requests(self):
        arena = LazyCodes(1)
        stream = arena.literal((1,))

        def successor(source):
            value, _ = yield Need(source, 0)
            yield Event(value+1)

        for _ in range(2000):
            node = arena.node(1)
            node.generator = successor(stream)
            stream = node
        self.assertEqual(arena.event(stream, 0), 2001)
        self.assertEqual(arena.metrics["max_dependency_depth"], 2001)

    def test_driven_queue_can_cross_a_shielded_state(self):
        arena = LazyCodes(8)
        driver = arena.literal((1, 2, 3, 6, 7, 8, 9))
        seen, original = [], arena.step

        def traced_step(state):
            after, bit = original(state)
            seen.append(after)
            return after, bit

        arena.step = traced_step
        output = arena.insert(driver)
        self.assertEqual(tuple(arena.event(output, i) for i in range(8)), literal_code((1,)*8))
        self.assertIn((3, 0, 2, 0, 0), seen)

    def test_driven_composition_and_dynamic_balanced_splitting(self):
        classifier = ErasureClassifier()
        pieces = [state for n in range(1, 4) for state in states(n)]
        arena = LazyCodes(10, split_eroders=True, split_queues=True)
        checks = 0
        for prefix in [()]+pieces:
            if classifier.classify(prefix)[0]:
                continue
            for left in pieces:
                for right in pieces:
                    full = prefix+left+right
                    if classifier.classify(full)[0]:
                        continue
                    driver = arena.literal(literal_code(prefix))
                    nested = arena.drive(arena.drive(driver, left), right)
                    direct = arena.drive(driver, left+right)
                    expected = literal_code(full)
                    for stream in (nested, direct):
                        self.assertEqual(tuple(arena.event(stream, i) for i in range(len(full))), expected)
                    checks += 1
        self.assertGreater(checks, 100)
        self.assertGreater(arena.metrics["driven_splits"], 0)

    def test_discovered_shielded_cycle_skips_to_query_horizon(self):
        arena = LazyCodes(8)
        stream = arena.drive(arena.literal((1000000,)), (3, 0, 2, 0, 0))
        before = arena.oracle.work.literal_queue_steps
        event, through = arena.request(stream, 0, 100000)
        self.assertIsNone(event)
        self.assertGreaterEqual(through, 100000)
        self.assertLess(arena.oracle.work.literal_queue_steps-before, 20)
        self.assertGreater(arena.metrics["live_cycle_states"], 0)
        stream.generator.close()
        self.assertEqual(arena.metrics["live_cycle_states"], 0)

    def test_complete_counter_and_ablation_midpoint_bits(self):
        for n in (*range(1, 29), 31, 35, 50):
            actual, expected = lazy_count(n), streaming_count(n)
            for key in ("period", "epsilon", "pulses"):
                self.assertEqual(actual[key], expected[key], (n, key))
        for bounded, cache in ((False, False), (True, True)):
            actual, expected = lazy_count(33, bounded_queries=bounded, cache_edges=cache), streaming_count(33)
            for key in ("period", "epsilon", "pulses"):
                self.assertEqual(actual[key], expected[key])
        for split_queues in (False, True):
            for n in (8, 16, 28, 35):
                actual = lazy_count(n, split_eroders=True, split_queues=split_queues)
                expected = streaming_count(n)
                for key in ("period", "epsilon", "pulses"):
                    self.assertEqual(actual[key], expected[key])

    def test_budget_and_input_failures_are_not_counting_conclusions(self):
        with self.assertRaises(CodeLimit):
            lazy_count(50, max_queue_steps=2000)
        with self.assertRaises(CodeLimit):
            lazy_count(18, max_actions=1)
        for width in (0, -1, 1.5):
            with self.assertRaises(ValueError):
                lazy_count(width)


if __name__ == "__main__":
    unittest.main()
