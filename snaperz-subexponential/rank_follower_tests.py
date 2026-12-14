"""Check both ways of reading a cut on packed laps and untied intervals."""

from unittest import TestCase

from pruned_forest import positions
from rank_follower import cut, follower, free_bits, restore, tagged


class FollowerTest(TestCase):
    def test_motion(self):
        for n in range(1, 21):
            paths = positions(n)
            for i in paths:
                y, s = cut(paths, i)
                _, j = tagged(paths, i)
                bits = free_bits(y, j, s)
                self.assertEqual(restore(y, j, bits, s[-1]), s)
                if n % 2 == 0 and i % 2 == 0:
                    self.assertFalse(any(bits))

    def test_windows(self):
        cases = set()
        for n in range(2, 20):
            paths = positions(n)
            pad = n+1
            for i in range(1, n):
                y, s = cut(paths, i)
                z, j = tagged(paths, i+1)
                for start in range(pad, len(y)):
                    for k in (1, 5, n):
                        a, b = start-pad, start+k
                        actual = follower(y[a:b], s[a:b], n)
                        expected = list(zip(z[start:b], j[start:b]))
                        if actual is None:
                            self.assertEqual(set(expected), {(z[start], False)})
                            cases.add("constant")
                        else:
                            self.assertEqual(actual, expected)
                            if all(s[a:start]):
                                cases.add("late")
                            else:
                                cases.add("early")
        self.assertEqual(cases, {"early", "late", "constant"})

    def test_distant_close(self):
        # The follower waits at 4 while Y stays far below, then Y
        # reaches 3 and pulls it left. The other positions are unknown.
        y = [0]*10+[1, 2, 3]
        s = [1]*12+[0]
        self.assertEqual(follower(y, s, 6), [(4, False)]*5+[(3, False)])
        self.assertIsNone(follower(y[:-1], s[:-1], 6))
        with self.assertRaises(ValueError):
            follower(y[:7], s[:7], 6)
