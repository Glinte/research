"""Run with python -m unittest peak_gap_three_test."""

from unittest import TestCase

from peak_gap_observe import observed_wall
from peak_gap_three import Three, three_wall
from peak_gap_wide import Segment, _add, wide_wall


def direct_toward(f, x, step):
    y = x
    total = (0,)*5
    while not f.deep(y):
        r = step(y)
        y, total = r.target, _add(total, r.weights)
        if y == x:
            return Segment(y, total, True)
    return Segment(y, total)


class ThreeTest(TestCase):
    def test_translate(self):
        for y in [(5543, 5553, 10, 5573, 5583, 46),
                  (12571, 12581, 7, 12601, 12611, 12621, 74, 12641)]:
            f = Three(len(y), 7, 5)
            r = f.toward(y)
            self.assertEqual(r, direct_toward(f, y, f.direct))
            self.assertGreater(f.skipped, 400)
            self.assertTrue(f.deep(r.target))
            v = tuple(a + (a >= f.high)*10**90 for a in y)
            z = f.toward(v)
            self.assertTrue(f.deep(z.target))
            self.assertGreater(z.weights[1], 10**88)
            self.assertLess(f.calls, 100)

    def test_two_layers(self):
        f = Three(4, 7, 5)
        y = (2517, 36, 8, 2547)
        r = f.toward(y)
        self.assertTrue(f.deep(r.target))
        self.assertGreater(f.skipped, 3000)
        self.assertGreater(r.weights[1], 150000)
        self.assertEqual(r, direct_toward(f, y, f.first))
        k = 10**40
        f = Three(4, 7, 5)
        z = f.toward((2517+k, 36, 8, 2547+k))
        self.assertTrue(f.deep(z.target))
        self.assertGreater(f.skipped, k)
        self.assertGreater(z.weights[1], k*k//100)
        self.assertLess(f.calls, 2000)

    def test_closed(self):
        f = Three(6, 3, 1)
        y = (5543, 5553, 10, 5573, 5583, 46)
        r = f.toward(y)
        self.assertTrue(r.closed)
        self.assertEqual(r, direct_toward(f, y, f.direct))

    def test_wall(self):
        for kernel, width in [(1, 5), (1, 6), (1, 7), (2, 7), (2, 8),
                              (3, 9), (4, 12), (8, 14), (16, 22)]:
            for m in range(width, width+8):
                r = three_wall(kernel, width, m)
                if width != 22:
                    self.assertEqual(r[0], observed_wall(width, m))
                self.assertEqual(r, wide_wall(kernel, width, m))
