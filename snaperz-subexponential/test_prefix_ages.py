import unittest

from defect_front import front
from erasure_bulk import bulks
from eroding_prefix import ErasureClassifier, erase_step
from prefix_ages import age_bound, cutoff, next_ages, next_oldest, stages
from reverse_erasure import record
from snaperz import reference_count, states, sweep


class AgeTests(unittest.TestCase):
    def test_reverse_labels(self):
        classifier = ErasureClassifier()
        for n in range(1, 10):
            for x in states(n):
                if classifier.classify(x)[0]:
                    continue
                def literal(y):
                    d = {0: 0}
                    for k in range(1, n+1):
                        if sum(y[:k]) == k:
                            d[k] = record(y[:k], 5000)[-1]
                    return d
                labels = literal(x)
                self.assertEqual(list(labels.values()), sorted(labels.values()))
                self.assertEqual(next_ages(labels, sweep(x)), literal(sweep(x)))
                if front(x) is None:
                    self.assertLessEqual(labels[n], age_bound(n))

    def test_finite_loss(self):
        for n in range(1, 32):
            p = reference_count(n)['period']
            path = stages(n, p)
            x = (1,)*n
            ages = dict.fromkeys(range(n+1), 0)
            widths = []
            for t in range(p):
                m = next(j for j in range(1, n+1) if ages.get(j) == t)
                if not widths or widths[-1][1] != m:
                    widths.append((t, m, x))
                x = sweep(x)
                ages = next_ages(ages, x)
                if ages[n] != t+1:
                    break
            self.assertEqual([(s.begin, len(s.left), s.left+s.right) for s in path], widths)
            self.assertEqual(sum(s.wait for s in path), t+1)
            self.assertTrue(all(b[1] > a[1] for a, b in zip(widths, widths[1:])))
            if t:
                self.assertIsNone(stages(n, t))

    def test_infinite_growth(self):
        changes = []
        k = 1
        for t, b in enumerate(bulks(5000)):
            if not t:
                continue
            x = b.cap+b.tile*((k//b.period)+2)
            m = next_oldest(k, x)
            if m != k:
                changes.append((t, m))
            self.assertEqual(m % 2, 0)
            self.assertGreaterEqual(age_bound(m), t)
            if t < 100:
                self.assertEqual(record(x[:m], t)[-1], t)
            k = m
        self.assertEqual(changes, [(1, 2), (2, 4), (6, 8), (16, 10), (32, 16),
                                   (436, 18), (468, 24), (1872, 28), (1890, 42)])

    def test_cutoff(self):
        for n in range(1, 18):
            x = (1,)*n
            for t in range(1, 2001):
                x = erase_step(x)
                if not x or record(x, t)[-1] < t:
                    break
            self.assertEqual(cutoff(n, 2000), t-1)
        for n in (32, 63):
            self.assertEqual(cutoff(n, 2000), 1871)
        self.assertEqual(cutoff(64, 366776), 366775)
        self.assertIsNone(cutoff(224, 5000))

    def test_bad_arguments(self):
        for x in (0, -1, True):
            with self.assertRaises(ValueError):
                stages(x, 5)
            with self.assertRaises(ValueError):
                cutoff(10, x)
        with self.assertRaises(ValueError):
            age_bound(5)
