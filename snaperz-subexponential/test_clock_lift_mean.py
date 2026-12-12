import unittest

from clock_lift_mean import jump_limit, margin
from clock_lift_positive import logstar
from erasure_completion_counter import count_completions
from eroding_prefix import ErasureClassifier
from local_score_obstruction import sector
from snaperz import states, sweep


class ClockLiftMeanTests(unittest.TestCase):
    def test_erodible_orbits(self):
        c = ErasureClassifier()
        for n in range(1, 11):
            seen = set()
            for x in states(n):
                if x in seen or c.classify(x)[0]:
                    continue
                times = []
                native = sector(x) is not None
                while x not in seen:
                    seen.add(x)
                    times.append(c.classify(x)[1])
                    x = sweep(x)
                s = margin(n, native)
                p = len(times)
                self.assertGreaterEqual(2*sum(times), p*(4*n-3+s))
                for i, t in enumerate(times):
                    if 1+t > times[i-1]:
                        self.assertGreaterEqual(t+times[i-1], 4*n-3+s)
                    u = times[(i+t) % p]
                    self.assertGreaterEqual(2*t+u, 4*n-2+s)

    def test_canonical_jumps(self):
        for n in range(1, 30):
            result = count_completions(n)
            self.assertLessEqual(result["completed_cycle_jumps"],
                                 jump_limit(n, result["period"]))

    def test_native_margin(self):
        self.assertEqual(margin(2, True), 0)
        self.assertEqual(margin(8, True), 2)
        for n in (10, 4*521, 4*521+2, 1 << 30, 1 << 200000):
            s = margin(n, True)
            self.assertGreaterEqual(s, 2)
            self.assertEqual(s % 2, 0)
            self.assertGreaterEqual(s, logstar((n+3)//4+24)-5)

    def test_validation(self):
        for n in (False, 0, -3, 0.5):
            with self.assertRaises(ValueError):
                margin(n)
            with self.assertRaises(ValueError):
                jump_limit(n, 100)
        with self.assertRaises(ValueError):
            margin(3, native=True)
        with self.assertRaises(ValueError):
            jump_limit(4, 0)


if __name__ == "__main__":
    unittest.main()
