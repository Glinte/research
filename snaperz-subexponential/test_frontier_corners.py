from collections import Counter
import unittest

from frontier_corner_audit import literal_cycle
from frontier_corners import count, first_q, physical, rays
from frontier_nested import literal_q


class CornerTests(unittest.TestCase):
    def test_partition(self):
        parts = list(rays((None, 3, 8)))
        self.assertEqual([(m, r) for m, r, _ in parts],
                         [(4, 0), (4, 1), (4, 2), (12, 3), (12, 7), (12, 11)])
        for b in (2, 17, 18, 19, 20, 35, 43, 47, 50):
            self.assertEqual(first_q((b, 3, 8)), literal_q(b, 3, 8))

    def test_cycles(self):
        for point in ((1, 25, 34), (2, 0, 0), (3, 2, 55), (4, 7, 49), (49, 4, 7),
                      (50, 4, 6), (55, 4, 1), (43, 3, 8), (47, 3, 8), (20, 20, 20)):
            _, weights = literal_cycle(point, Counter())
            expected = dict(event="cycle", endpoint=physical(point), **weights)
            self.assertEqual(count(*point), expected)

    def test_large(self):
        for d in (0, 4):
            t = 10**120
            b = 12*t+7+d
            work = Counter()
            source = count(b, 3, 8, work)
            self.assertEqual(work["nested_queries"], 1)
            target = count(b, 2, 9)
            self.assertEqual(target.pop("endpoint"), physical((b, 2, 9)))
            self.assertEqual(source.pop("endpoint"), physical((b, 3, 8)))
            self.assertEqual(source, target)
            self.assertGreater(source["elapsed"], 216*t**3)

    def test_validation(self):
        for point in ((0, 0, 1), (2, -1, 4), (True, 1, 2), (1, 2.5, 3)):
            with self.assertRaises(ValueError):
                count(*point)
        for point in ((1, 0, 1), (2, 18, 18)):
            with self.assertRaises(ValueError):
                first_q(point)
