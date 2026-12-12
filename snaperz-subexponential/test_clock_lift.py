from bisect import bisect_left
import unittest

from clock_lift import Window, gap_at_width, section, window
from eroding_prefix import ErasureClassifier
from snaperz import states, sweep


def cycle(x):
    first = x
    while True:
        yield x
        x = sweep(x)
        if x == first:
            return


def endpoint_gaps(xs, classifier):
    """Independent full-lap control from direct forward erasure times."""
    images = set()
    for i, x in enumerate(xs):
        core, h = classifier.classify(x)
        if core:
            return None
        images.add((i+h) % len(xs))
    phases = sorted(images)
    return [((i-phases[bisect_left(phases, i)-1]-1) % len(xs))+1
            for i in range(len(xs))]


class ClockLiftTests(unittest.TestCase):
    def test_examples(self):
        for expected in [Window(1, 0, 1, 1, 1), Window(2, 1, 2, 2, 2),
                         Window(4, 5, 4, 4, 6), Window(8, 15, 8, 8, 14),
                         Window(16, 435, 16, 16, 428),
                         Window(32, 1871, 24, 24, 1404)]:
            self.assertEqual(window(expected.width, expected.horizon), expected)
            self.assertIsNone(window(expected.width, expected.horizon+1))

    def test_sections(self):
        checked = 0
        classifier = ErasureClassifier()
        for n in range(1, 10):
            gaps = [0]+[max(w.gap for t in range(17)
                            if (w := window(b, t))) for b in range(1, n+1)]
            seen = set()
            for u in states(n):
                if u in seen:
                    continue
                xs = list(cycle(u))
                seen.update(xs)
                actual = endpoint_gaps(xs, classifier)
                if actual is None:
                    continue
                for x, distance in zip(xs, actual):
                    for b in range(1, n+1):
                        if section(x, b):
                            self.assertGreaterEqual(distance, gaps[b])
                            checked += 1
        self.assertGreater(checked, 100)

    def test_root_control(self):
        classifier = ErasureClassifier()
        for n in range(1, 26):
            xs = list(cycle((n,)+(0,)*(n-1)))
            exact = endpoint_gaps(xs, classifier)[0]
            self.assertEqual(gap_at_width(n), min(n, exact))
            self.assertGreaterEqual(exact, n)

    def test_invalid(self):
        for b, h in ((0, 0), (1, -1), (True, 1), (1, 0.5)):
            with self.assertRaises(ValueError):
                window(b, h)
        with self.assertRaises(ValueError):
            gap_at_width(0)
