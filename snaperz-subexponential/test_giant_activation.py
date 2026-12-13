from fractions import Fraction
from itertools import pairwise, product
from math import isqrt
from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from carry_return_alignment import idle_limits
from giant_activation import (
    delay, maxima, run_bound, silent_capacity, tower_budget, upper_bound,
)
from rank_history import FAR, U, sweep


class GiantActivationTests(unittest.TestCase):
    def check_marks(self, v):
        k = len(v)+1
        x = (k+1,) + v + (0,)
        y = x
        marks = {i: i for i in range(k) if x[i]}
        for t in range(1, k*(k+1)//2+1):
            marks = {
                i: j + int(y[j+1] == 0) for i, j in marks.items()
                if y[j+1] or y[j] > 1
            }
            y = inverse_sweep(y)
            self.assertTrue(all(y[j] for j in marks.values()))
            self.assertEqual(list(marks.values()), sorted(set(marks.values())))
            if y[-1]:
                break
        self.assertTrue(y[-1])
        self.assertEqual(t, delay(v))
        self.assertEqual(marks[0] == k, t == k+sum(v))
        self.assertLessEqual(t, upper_bound(k))
        waits = b = 0
        for i in range(k-1, 0, -1):
            w = x[i] - (y[marks[i]] if i in marks else 0)
            h = min(b, x[i-1]) if x[i] >= 2 else 0
            self.assertLessEqual(w, k-i-h, (v, i))
            waits += w
            b = b+1 if x[i] >= 2 else 0
        self.assertLessEqual(t, k+waits)

    def test_literal(self):
        for m in range(6):
            for v in product(range(5), repeat=m):
                self.check_marks(v)
        rng = Random(231)
        for k in range(6, 40):
            for _ in range(10):
                self.check_marks(tuple(rng.randrange(2+d) for d in range(k-1, 0, -1)))
            for a in range(2, 8):
                self.check_marks((a,)*(k-1))
        self.assertEqual(delay((0, 10**1000, 1, 1, 1)), 7)
        with self.assertRaises(ValueError):
            delay((-1,))

    def test_exact(self):
        times, pushes = zip(*maxima(8))
        self.assertEqual(times, (1, 3, 6, 9, 13, 18, 23, 29))
        self.assertEqual(pushes, tuple(idle_limits(8)[0][1:]))

    def test_savings(self):
        charges = 0
        for k in range(1, 10001):
            a = (isqrt(8*(k-1)+49)-7)//2
            charges += a
            self.assertEqual(run_bound(k), k*(k+1)//2-charges+a*(a+1)//2)
            self.assertLessEqual(upper_bound(k), run_bound(k))
        self.assertEqual(upper_bound(10000), (5*10000**2 + 606*10000)//12)
        with self.assertRaises(ValueError):
            upper_bound(0)

    def test_labels(self):
        # Test all cuts of arbitrary intervals, even when the leftmost
        # initial mark dies. Each row has an additional empty target.
        for v in product(range(4), repeat=5):
            x = v + (0,)
            labels = list(range(len(x)))
            marks = {i: i for i in labels if x[i]}
            y = x
            for t in range(1, 21):
                old = marks
                marks = {
                    i: j + int(y[j+1] == 0) for i, j in old.items()
                    if y[j+1] or y[j] > 1
                }
                labels = [a if y[j] else labels[j-1] for j, a in enumerate(labels)]
                y = inverse_sweep(y)
                occupied = [a for a, b in zip(labels, y) if b]
                self.assertEqual(occupied, sorted(occupied))
                for i in range(len(x)-1):
                    loss = sum(x[i+1:])-sum(b for a, b in zip(labels, y) if a > i)
                    self.assertTrue(0 <= loss <= t)
                    if i in old:
                        j = marks.get(i, old[i]+1)
                        self.assertEqual(loss, t-(j-i))
                        self.assertEqual(sum(y[j+1:]), sum(x[i+1:])-loss)
                for a, b in pairwise(marks):
                    i, j = marks[a], marks[b]
                    gap = j-i-1 + sum(y[i+1:j])
                    self.assertEqual(gap, b-a-1 + sum(x[a+1:b]) + x[b]-y[j])
                if y[-1]:
                    break

    def test_integral(self):
        bounds = [Fraction(v, 1000) for v in (800, 723, 641, 554, 456)]
        for i, b in enumerate(bounds):
            u = Fraction(i, 20)
            self.assertLessEqual(b*b, Fraction(16, 25)-Fraction(6, 5)*(2*u-u*u))
        lower = sum(a+b for a, b in pairwise(bounds))/40 - Fraction(1, 10)
        self.assertEqual(lower, Fraction(273, 10000))
        self.assertGreater(lower, (1-Fraction(4, 5)**3)/18)

    def test_silence(self):
        for j in range(1, 7):
            for v in product(*(range(d+1) for d in range(j, 0, -1))):
                for left in (0, 3):
                    y = (left,) + v + (0,)
                    for _ in range(j*(j+1)//2):
                        y = inverse_sweep(y)
                        if y[-1]:
                            break
                    else:
                        self.assertLessEqual(sum(v), silent_capacity(j))

    def test_packed_towers(self):
        for n in range(2, 24):
            root = x = (0,)*n
            seen = set()
            towers = set()
            cost = [0]*(n+1)
            while True:
                y, visits = sweep(x)
                for (rank, j), record in visits.items():
                    if record.move != U or record.right != FAR:
                        continue
                    i = rank+1
                    if x[:i] in seen:
                        continue
                    seen.add(x[:i])
                    z = y[:i]
                    self.assertEqual(z, sweep(x[:i])[0])
                    h = 1
                    while z[-1] < j:
                        self.assertNotIn((j, z), towers)
                        towers.add((j, z))
                        h += 1
                        z = sweep(z)[0]
                    if i > silent_capacity(j):
                        self.assertLessEqual(h, 1+j*(j+1)//2)
                    cost[i] += h-1
                x = y
                if x == root:
                    break
            for i in range(1, n):
                self.assertLessEqual(cost[i], tower_budget(i, even=n % 2 == 0))
