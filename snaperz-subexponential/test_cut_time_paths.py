import unittest
from itertools import product
from random import Random

from arithmetic_return_family import inverse_sweep
from cut_time_paths import join, paths, root_split, split
from cut_time_surface import extend, sample
from eroding_prefix import ErasureClassifier
from snaperz import states, sweep


def advance(x, s):
    for _ in range(abs(s)):
        x = (sweep if s > 0 else inverse_sweep)(x)
    return x


def root(n):
    return (n,) + (0,) * (n - 1)


def generate(n, single):
    tables = [{()}]
    for m in range(1, n + 1):
        next_table = set()
        for r in range(1, (1 if single else m) + 1):
            for x in tables[m - r]:
                y = advance(x + root(r), -2 * r)
                for _ in range(3 * r + 1):
                    next_table.add(y)
                    y = sweep(y)
        tables.append(next_table)
    return tables


class PathsTests(unittest.TestCase):
    def test_autonomy(self):
        for m in range(2, 6):
            for a, b in product(states(m), states(3)):
                for t in range(-m, 2 * m):
                    y, z = advance(a, t), advance(a + b, t)
                    for i in range(m - 1):
                        for j in range(i + 1, m):
                            if i + 1 - m <= t < 2 * m - i - j:
                                self.assertEqual(
                                    sum(y[: i + 1]) > j, sum(z[: i + 1]) > j
                                )

    def test_random_chains(self):
        rng = Random(31)
        for _ in range(100):
            contacts, blocks = [], []
            n = m = rng.randrange(2, 46)
            t = 0
            while m:
                r = min(rng.randrange(1, 6), m)
                m -= r
                t += rng.randint(-r, 2 * r)
                contacts.append((m, t))
                blocks.append(rng.choice(list(states(r))))
            x = join(blocks, contacts)
            self.assertEqual(split(x, contacts), tuple(blocks))
            m = n
            for (k, t), z in zip(contacts, blocks, strict=True):
                y = advance(x, t)
                self.assertEqual(sum(y[:k]), k)
                # Extraction uses the isolated evolution of the prefix
                # at its own previous contact. Only that prefix is autonomous.
                self.assertEqual(len(z), m - k)
                m = k

    def test_singleton_chains(self):
        for n in range(1, 7):
            by_state = {}
            for delays in product(range(-1, 3), repeat=n - 1):
                ts = [0]
                for delay in delays:
                    ts.append(ts[-1] + delay)
                c = tuple(zip(range(n - 1, 0, -1), ts[1:], strict=True))
                x = join([(1,)] * n, c)
                by_state.setdefault(x, []).append(c)
            for x in states(n):
                p = paths(x)
                choices = by_state.get(x, ())
                self.assertEqual(p.count, len(choices))
                if not p.count:
                    continue
                self.assertEqual(p.least, min(choices))
                self.assertEqual(p.greatest, max(choices))
                d = extend(n, [(k - 1, k, t) for k, t in p.least])
                self.assertEqual(sample(x, d), (1,) * n)

    def test_packed(self):
        e = ErasureClassifier()
        singles, packed = generate(7, True), generate(7, False)
        for n in range(1, 8):
            for x in states(n):
                c = root_split(x)
                self.assertEqual(c is not None, x in packed[n])
                self.assertEqual(bool(paths(x).count), x in singles[n])
                if c is not None:
                    self.assertEqual(e.classify(x)[0], 0)
                    self.assertTrue(all(b[0] == len(b) for b in split(x, c)))

    def test_missing_and_invalid(self):
        for c in [[(3, 0)], [(1, 0), (1, 0)], [(2, 3)], [(2, -2)], [(2, 0)]]:
            with self.assertRaises(ValueError):
                split(root(3), c)
        with self.assertRaises(ValueError):
            join([root(1), root(2)], [(1, 0)])
