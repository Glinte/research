"""Check path coding, sorted samples and exact average prediction cost."""

from collections import Counter
import unittest

from rank_gap_exposure import Predictor, codes, peak, suffix
from rank_gap_root import graph
from rank_release_images import Lap


def paths(children, top):
    if not children[top]:
        yield (top,)
    for x in children[top]:
        for path in paths(children, x):
            yield path+(top,)


class ExposureTests(unittest.TestCase):
    def check_model(self, n, children, model):
        histogram = Counter()
        for v in model.tops:
            for path in paths(children, v):
                values = [z for x in path[1:] for z in suffix(x)]
                self.assertEqual(values, sorted(values))
                errors = model.encode(path)
                self.assertEqual(model.decode(path[0], errors), path)
                self.assertEqual(len(dict(errors)), len(errors))
                self.assertLessEqual(1 << len(errors), model.weight[path[0]])
                histogram[path[0], len(errors)] += 1
        for (_, k), count in histogram.items():
            self.assertLessEqual(count, codes(n, k))
        self.assertEqual(model.statistics(),
                         (sum(histogram.values()),
                          sum(k*m for (_, k), m in histogram.items()),
                          max(k for _, k in histogram)))
        return sum(histogram.values())

    def test_packed(self):
        for n in range(2, 23):
            children, hits = graph(n)
            model = Predictor(children)
            self.assertEqual(model.weight, hits)
            self.assertEqual(self.check_model(n, children, model), len(Lap(n).rows))

    def test_single_top(self):
        for n in range(2, 18):
            children, _ = graph(n)
            for x in children:
                self.check_model(n, children, Predictor(children, x))

    def test_peak(self):
        self.assertIsNone(peak(2))
        self.assertEqual(peak(19), (14, 8, 16, 14, 13, 1/14, 1))

    def test_threshold(self):
        # Distinct parents with a common height must have a common left row.
        examples = 0
        for n in range(2, 27):
            model = Predictor(graph(n)[0])
            for x in model.weight:
                left = {}
                for y in model.parents[x]:
                    c = len(x.row)
                    self.assertEqual(y.cut, c)
                    self.assertEqual(y.row[c-1], y.row[c])
                    self.assertGreater(y.row[c], x.row[-1])
                    examples += y.row[c] in left
                    self.assertEqual(left.setdefault(y.row[c], y.row[:c]), y.row[:c])
        self.assertGreater(examples, 20)
