"""Cross-width productive lifts and finite bounds on their alternatives."""

import unittest
from collections import defaultdict

from rank_gap_root import graph
from rank_strip_lifts import audit, pooled, segments, trace


class PrefixLifts(unittest.TestCase):
    def test_dictionary(self):
        for limit in (3, 10, 19):
            birth, child, _, _ = pooled(limit)
            expected = {}
            for n in range(2, limit + 1):
                for v in graph(n)[0]:
                    expected.setdefault(v, n)
            self.assertEqual(expected, birth)
            for v, x in child.items():
                self.assertEqual(len(x.row), v.cut)
                self.assertLessEqual(birth[x], birth[v])

    def test_excursions(self):
        birth, child, source, fan = pooled(20)
        options = defaultdict(set)
        for v in child:
            segment = next(segments(v, child, 1))
            x, y, top = segment
            self.assertEqual(y, top)
            left, right = trace(segment, child, source)
            self.assertEqual(len(x.row), y.cut)
            options[left, right[0][0]].add(v)
        self.assertEqual(max(map(len, options.values())), fan)
        self.assertTrue(any(len(v.row) < birth[v] for v in child))

    def test_grouped_steps(self):
        self.assertEqual(audit(15, 1), (246, 159, 24, 4))
        self.assertEqual(audit(18, 2), (381, 237, 38, 6))
        self.assertEqual(audit(22, 3), (509, 331, 47, 6))
        with self.assertRaises(ValueError):
            audit(7, 0)


if __name__ == "__main__":
    unittest.main()
