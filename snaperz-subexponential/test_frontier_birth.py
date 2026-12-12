from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from defect_front import front
from facilitated_sweep import gaps
from frontier_birth import births, extension_time, reduced_tail
from frontier_reach import first_extension
from snaperz import states


class FrontierBirthTests(unittest.TestCase):
    def test_deadlines(self):
        for n in range(1, 10):
            for x in states(n):
                y = inverse_sweep(x)
                a, b = gaps(x)[:-1], gaps(y)[:-1]
                events = list(births(a))
                self.assertEqual([p.rank for p in events], [
                    i for i in range(1, n) if a[i-1] < 2 <= b[i-1]
                ])
                if front(x) is None:
                    for i in range(1, n):
                        if a[i-1] >= 2:
                            self.assertEqual(i % 2, 0)
                            self.assertEqual(abs(a[i-1]-b[i-1]), 1)
                for p in events:
                    i, j = p.rank, p.left
                    self.assertEqual(b[i-1], 2)
                    self.assertGreaterEqual(p.run[0], 2)
                    self.assertEqual(sum(p.run), i-j)
                    self.assertLessEqual(p.deadline, 2*(i-j)-3)
                    self.assertLessEqual(p.guard, i-j-2)
                    w = y
                    for t in range(p.deadline+1):
                        z = gaps(w)
                        if j and t < p.guard and z[j-1] < 2:
                            break
                        self.assertEqual(z[i-1] >= 2, t < p.deadline)
                        w = inverse_sweep(w)

    def test_mass_reduction(self):
        for m in range(6):
            for u in product(range(1, 6), repeat=m):
                self.assertEqual(extension_time(u), first_extension(u))
                r = len(reduced_tail(u))
                self.assertLessEqual(extension_time(u), (r+1)*(r+2)//2)
                if all(t % 2 for t in u):
                    self.assertEqual(extension_time(u) % 2, 1)
        self.assertEqual(extension_time((10**1000, 1, 1, 1)), 7)
        with self.assertRaises(ValueError):
            extension_time((0,))

    def test_sharp_deadline(self):
        for i in range(2, 70):
            event, = births((1,)*(i-1)+(0,))
            self.assertEqual((event.rank, event.left), (i, 0))
            self.assertEqual(event.deadline, 2*i-3)
