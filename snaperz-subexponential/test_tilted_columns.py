import unittest
from itertools import product

from paired_layers import step, masks, paired_count
from tilted_columns import (advance, column, mark, pulse_mask, row, shadows,
                            slack, tilted_count, trim)


def words(m, w=1, j=1, start=1):
    if j == m:
        yield w
        return
    for s in range(start, 3*j+1):
        yield from words(m, w | (1 << s), j+1, s+1)


class TiltedTests(unittest.TestCase):
    def test_column_conjugacy(self):
        for m in range(1, 8):
            schedules = masks(m)
            image = set()
            for word in words(m):
                y = column(word, m)
                u = pulse_mask(y)
                self.assertEqual(slack(y), 0)
                self.assertEqual(mark(u, m), y)
                if m <= 6:
                    self.assertEqual(row(u, m), word)
                a, b = schedules
                self.assertEqual(advance(y), column(step(step(word, a), b), m))
                image.add(u)
            self.assertEqual(image, set(words(m)))

    def test_unmarked_start(self):
        for m in range(1, 55):
            c = (1 << m)-1
            self.assertEqual(advance((2,)*m), advance(mark(c, m)))

    def test_excess_controls(self):
        for width in range(1, 10):
            for tail in product(range(3), repeat=width-1):
                y = trim((2,)+tail)
                bound = slack(y)
                m = y.count(2)
                for _ in range(m + (bound+2)//3):
                    a = advance(y)
                    self.assertLessEqual(slack(a), slack(y))
                    self.assertEqual(a.count(2), m)
                    y = a
                size = 3*m+bound
                c = [int(i < len(y) and y[i] == 2) for i in range(size)]
                self.assertEqual(y, trim([2 if b else h for b, h in zip(c, shadows(c))]))

    def test_complete_counter(self):
        for n in range(2, 45, 2):
            self.assertEqual(tilted_count(n), paired_count(n))
