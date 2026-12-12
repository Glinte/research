import unittest

from arithmetic_return_family import inverse_sweep
from eroding_prefix import ErasureClassifier, erase_step
from reverse_erasure import dual, jump, lap, record, reverse_step, triangle
from snaperz import reference_count, states, sweep


class ReverseErasureTests(unittest.TestCase):
    def test_intertwining(self):
        for n in range(10):
            for x in states(n):
                y = dual(x)
                self.assertEqual(dual(y), x)
                self.assertEqual(dual(erase_step(x)), reverse_step(y))
                self.assertEqual(dual(sweep(x)), inverse_sweep(y))
                if n:
                    self.assertEqual(y[-1], sweep(x)[-1])

    def test_clocks_and_prefixes(self):
        classifier = ErasureClassifier()
        for n in range(1, 10):
            for x in states(n):
                _, h = classifier.classify(dual(x))
                if h is None:
                    self.assertIsNone(record(x, 500))
                    self.assertIsNone(jump(x, 500))
                    continue
                times = record(x, h-n)
                self.assertEqual(times[-1], h-n)
                if h > n:
                    self.assertIsNone(record(x, h-n-1))
                self.assertEqual(h == n, x == (1,)*n)
                self.assertEqual(jump(x, h-n).sweeps, h-n)
                y = x
                for t in range(h-n):
                    y = inverse_sweep(y)
                self.assertEqual(jump(x, h-n).state, y)
                self.assertEqual(y[0], 1)
                for k in range(1, n):
                    if sum(x[:k]) == k:
                        self.assertIsNotNone(record(x[:k], h-n))

    def test_universal_prefixes(self):
        u = ()
        ones = (1,)*86
        rows = [ones]
        for _ in range(85):
            rows.append(sweep(rows[-1]))
        for n in range(1, 86):
            u = inverse_sweep(u+(1,))
            for m in range(1, n+1):
                prefix = rows[n-m][:m]
                self.assertEqual(sum(u[:m]) == m, sum(prefix) == m)
                if sum(prefix) == m:
                    self.assertEqual(u[:m], dual(prefix))

    def test_triangular_path(self):
        for n in range(32):
            w = (1,)*n
            drops = []
            for t in range(1, 452):
                y = erase_step(w)
                if len(y) != len(w):
                    drops.append(t)
                w = y
            self.assertFalse(w)
            self.assertEqual(triangle(n, 451), tuple(drops))
            if drops:
                self.assertIsNone(triangle(n, drops[-1]-1))

    def test_full_lap(self):
        for n in range(1, 33):
            answer = reference_count(n)
            self.assertEqual(lap(n, answer['period']), answer)
            if n > 1:
                self.assertIsNone(lap(n, answer['period']-1))

    def test_section(self):
        for n in range(17, 33):
            x = inverse_sweep((1,)*n)
            t = 1
            while x != (1,)*n:
                j = jump(x, 120000-t)
                self.assertEqual(j.state[:16], (1,)*16)
                self.assertGreaterEqual(j.sweeps, 466 if t == 1 else 467)
                t += j.sweeps
                x = j.state
