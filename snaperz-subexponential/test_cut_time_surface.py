import unittest
from itertools import accumulate, product
from random import Random

from arithmetic_return_family import inverse_sweep
from cut_time_surface import cells, count, extend, recover, sample
from snaperz import catalan_number, states, sweep


def surfaces(n):
    order = [(i, j) for i in range(n - 1) for j in reversed(range(i + 1, n))]
    data = {}

    def visit():
        if len(data) == len(order):
            yield dict(data)
            return
        i, j = order[len(data)]
        if (i, j + 1) in data:
            t = data[i, j + 1]
            choices = [t, t + 1]
        elif i:
            t = data[i - 1, j]
            choices = [t - 1, t, t + 1]
        else:
            choices = [0]
        for t in choices:
            if not i or abs(t - data[i - 1, j]) <= 1:
                data[i, j] = t
                yield from visit()
                del data[i, j]

    yield from visit()


def bit(x, i, j, t):
    step = sweep if t > 0 else inverse_sweep
    for _ in range(abs(t)):
        x = step(x)
    return sum(x[: i + 1]) > j


class SurfaceTests(unittest.TestCase):
    def test_all_small(self):
        for n, how_many in enumerate((1, 1, 6, 60, 1020), 1):
            words = list(states(n))
            for k, d in enumerate(surfaces(n), 1):
                images = {sample(x, d): x for x in words}
                self.assertEqual(len(images), len(words))
                for y, x in images.items():
                    self.assertEqual(recover(y, d), x)
                    if n > 1:
                        seen = bit(x, n - 2, n - 1, d[n - 2, n - 1])
                        self.assertEqual(seen, not y[-1])
            self.assertEqual(k, how_many)

    def test_alternating_guard(self):
        n = 64
        times = [(0, n - 1, 0)]
        t = -1
        for i in reversed(range(n - 1)):
            times.append((i, i + 1, t))
            t += 2 if i % 2 == 0 else -1
        d = extend(n, times)
        x = (1,) * n
        self.assertEqual(recover(sample(x, d), d), x)
        root = (n,) + (0,) * (n - 1)
        self.assertEqual(sample(root, d), root)

    def test_distances(self):
        n = 6
        for (i, j), (k, l) in product(cells(n), repeat=2):
            for t in (-4, -1, 0, 1, 4):
                points = ((i, j, 0), (k, l, t))
                if t <= abs(i - k) + max(j - l, 0) and -t <= abs(i - k) + max(l - j, 0):
                    d = extend(n, points)
                    self.assertEqual(d[i, j], 0)
                    self.assertEqual(d[k, l], t)
                else:
                    with self.assertRaises(ValueError):
                        extend(n, points)

    def test_counts(self):
        rng = Random(519)
        for n in range(2, 9):
            words = list(states(n))
            pts = list(cells(n))
            for _ in range(35):
                d = extend(n, [(*rng.choice(pts), rng.randint(-n, n))])
                queries = rng.sample(pts, min(5, len(pts)))
                x = rng.choice(words)
                y = sample(x, d)
                self.assertEqual(recover(y, d), x)
                row = tuple(accumulate(y))
                v = [(i, j, d[i, j], row[i] > j) for i, j in queries]
                self.assertEqual(
                    count(n, v),
                    sum(all(bit(w, i, j, t) == z for i, j, t, z in v) for w in words),
                )

    def test_contacts(self):
        t = 1 << 2000
        self.assertEqual(
            count(45, [(i, i + 1, t - 2 * i, 0) for i in (6, 23, 37)]),
            catalan_number(7)
            * catalan_number(17)
            * catalan_number(14)
            * catalan_number(7),
        )
        self.assertEqual(count(7, [(0, 1, 4, 0), (0, 1, 4, 1)]), 0)
