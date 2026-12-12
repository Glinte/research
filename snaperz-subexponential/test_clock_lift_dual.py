import unittest

from arithmetic_return_family import inverse_sweep
from clock_lift_dual import jump, lap
from erasure_completion_counter import count_completions
from eroding_prefix import ErasureClassifier
from reflection_bridge import contact_reflection_diagonal
from snaperz import reference_count, states, sweep


class ClockLiftDualTests(unittest.TestCase):
    def test_adjunction(self):
        classifier = ErasureClassifier()
        checked = 0
        for n in range(1, 9):
            for x in states(n):
                if classifier.classify(x)[0]:
                    continue
                for offset in {0, n // 2, n - 1}:
                    result = jump(x, 1000, offset)
                    s = result.sweeps
                    self.assertGreater(s, offset)
                    self.assertEqual(sum(v.wait for v in result.stages), s - offset)
                    widths = [v.width for v in result.stages]
                    self.assertEqual(widths, sorted(set(widths)))
                    self.assertEqual(widths[-1], n)
                    y, visits = x, 0
                    for _ in range(s):
                        y = sweep(y)
                        visits += y[-1]
                    self.assertEqual((y, visits), (result.state, result.terminals))
                    self.assertEqual(y[-1], 1)
                    self.assertIsNone(jump(x, s - 1, offset))
                    z = contact_reflection_diagonal(y)
                    _, h = classifier.classify(z)
                    _, prev = classifier.classify(inverse_sweep(z))
                    self.assertLessEqual(prev - s - 1, n - 2 - offset)
                    self.assertGreater(h - s, n - 2 - offset)
                    checked += 1
        self.assertGreater(checked, 2000)

    def test_default_laps(self):
        for n in range(1, 33):
            reference = reference_count(n)
            p = reference["period"]
            actual = lap(n, p)
            for name in reference:
                self.assertEqual(actual[name], reference[name])
            forward = count_completions(n, 2 * p)
            self.assertEqual(actual["terminal_visits"], forward["terminal_visits"])
            self.assertEqual(actual["jumps"], forward["completed_cycle_jumps"])
            self.assertEqual(actual["jumps"] == 1, p - forward["seed"]["clock"] < n)
            self.assertIsNone(lap(n, p - 1))

    def test_other_offsets(self):
        for n in range(1, 23):
            answer = reference_count(n)
            p = answer["period"]
            default = lap(n, p)
            for offset in range(n):
                result = lap(n, p, offset)
                for name in (*answer, "terminal_visits"):
                    self.assertEqual(result[name], default[name])
                self.assertGreaterEqual(result["jumps"], default["jumps"])
        self.assertEqual(lap(31, 115318, 0)["jumps"], 44)
        self.assertEqual(lap(31, 115318)["jumps"], 42)

    def test_bad_arguments(self):
        for n, cap, offset in [(0, 0, 0), (1, -1, 0), (4, 9, 4), (3, 5, True)]:
            with self.assertRaises(ValueError):
                lap(n, cap, offset)
        for x in ((), (0,), (0, 2)):
            with self.assertRaises(ValueError):
                jump(x, 10)
