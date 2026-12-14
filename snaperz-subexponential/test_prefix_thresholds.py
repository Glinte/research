"""Compare the threshold closure with literal hidden-suffix choices."""

from collections import Counter
import unittest

from canonical_period_bounds import completion_count, prefix_successors
from peak_gap_terminal import slack
from prefix_thresholds import arc, component, new_laps, section
from snaperz import sweep


def visible(m, d):
    root = (m+d,) + (0,)*(m-1)
    rows = {root}
    todo = [root]
    while todo:
        for y in prefix_successors(m+d, todo.pop()):
            if y not in rows:
                rows.add(y)
                todo.append(y)
    return rows


class PrefixThresholdTest(unittest.TestCase):
    def test_components(self):
        for m in range(2, 12):
            for d in (0, *range(2, 13-m)):
                expected = visible(m, d)
                c = component(m, d)
                self.assertEqual(c.completions(), sum(completion_count(m+d, x)
                                                      for x in expected))
                positives = Counter(slack(x) for x in expected if x[-1])
                sizes = Counter(map(slack, expected))
                self.assertEqual(c.positive, tuple(positives[s] for s in range(d+1)))
                self.assertEqual(c.rows, tuple(sizes[s] for s in range(d+1)))
                for v in c.labels:
                    for s in range(slack(v), d+1):
                        x = section(v, s)
                        a = arc(v, s)
                        for i in range(a.ticks):
                            expected.remove(x)
                            self.assertEqual(bool(x[-1]), i >= a.zeros)
                            self.assertEqual(x[-2] >= 2 and not x[-1], i == 0)
                            x = sweep(x)
                        self.assertEqual(x, section(a.end, s))
                self.assertFalse(expected)

    def test_three_hidden(self):
        self.assertEqual(new_laps(16, 2, 3), [
            ((2, 0, 4, 0, 0, 1, 1, 0, 2, 0, 2, 0, 2, 0), 100, 2),
            ((2, 1, 1, 0, 2, 1, 1, 0, 2, 0, 1, 1, 1, 1), 163, 65)
        ])

    def test_bounds(self):
        for args in [(1, 3), (2, 1), (2, -1), (2.0, 0)]:
            with self.assertRaises(ValueError):
                component(*args)
        for f in (arc, section):
            with self.assertRaises(ValueError):
                f((3, 0), 0)
