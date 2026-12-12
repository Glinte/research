import unittest

from arithmetic_return_family import inverse_sweep
from bounded_four_wave import wave_state
from snaperz import states
from support_wave import background, horizon, pair, row, site


def word(x, length):
    for _ in range(length):
        yield sum(1 << i for i, a in enumerate(x) if a)
        x = inverse_sweep(x)


class WaveTest(unittest.TestCase):
    def test_wave(self):
        for n in range(6, 65):
            for t in range(3):
                x = tuple(background(n, t, j) for j in range(n))
                self.assertEqual(sum(x), n-1)
                self.assertEqual(inverse_sweep(x), tuple(background(n, t+1, j)
                                                         for j in range(n)))
            for t in range(3*n-8):
                x = row(n, t)
                self.assertEqual(x, wave_state(n, -2-t))
                self.assertEqual(inverse_sweep(x), row(n, t+1))
                self.assertEqual(x[-2:], (int(t == 2*n-7), 0))
            self.assertEqual(inverse_sweep(row(n, -1)), row(n, 0))
        n = 2**1000+17
        self.assertEqual(site(n, -(3*n-8)**9+2*n-7, n-2), 1)

    def test_pair(self):
        for n in range(3, 101):
            x, y = pair(n)
            self.assertNotEqual(x, y)
            for z in (x, y):
                self.assertEqual(sum(z), n)
                self.assertTrue(all(sum(z[:i]) >= i for i in range(n+1)))
            h = horizon(n)
            a, b = tuple(word(x, h)), tuple(word(y, h))
            self.assertEqual(a[:-1], b[:-1])
            self.assertNotEqual(a[-1], b[-1])

    def test_uniqueness(self):
        for n in range(1, 11):
            seen = {}
            matches = []
            for x in states(n):
                y = tuple(word(x, horizon(n)))
                if y[:-1] in seen:
                    w, last = seen[y[:-1]]
                    self.assertNotEqual(last, y[-1])
                    matches.append((w, x))
                seen[y[:-1]] = (x, y[-1])
            if n >= 7:
                self.assertEqual(matches, [pair(n)])

    def test_validation(self):
        for n in (1, 0, -1, 2, 3.5):
            with self.assertRaises(ValueError):
                pair(n)
        with self.assertRaises(ValueError):
            site(9, 0, 9)


if __name__ == "__main__":
    unittest.main()
