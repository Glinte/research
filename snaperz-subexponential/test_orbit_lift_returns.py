import unittest
from collections import Counter
from itertools import combinations_with_replacement, product

from orbit_lift_flow import flow, send
from orbit_lift_returns import (
    _trace, first_count, first_series, return_graph, transfer,
)


def direct(w, e):
    u, v = 1-e, e
    result = []
    for t in range(2*len(w)):
        result.extend([t]*u)
        u, v = send((u, v), w.count(t))
    x = tuple(result)
    if u+v == 1 and len(x) == len(w) and all(t <= 2*j+1 for j, t in enumerate(x)):
        return x, v
    return None


def census(d, limit):
    counts = Counter()
    for e in product(range(2), repeat=d):
        z = tuple((1-i, i) for i in e)
        for t in range(1, limit+1):
            z = flow(z)
            if all(a+b == 1 for a, b in z):
                counts[t] += 1
                break
    return counts


class CriticalReturns(unittest.TestCase):
    def test_transfer(self):
        for r in range(1, 6):
            for w in combinations_with_replacement(range(2*r), r):
                if all(t <= 2*j+1 for j, t in enumerate(w)):
                    for e in (0, 1):
                        self.assertEqual(transfer(w, e), direct(w, e))

    def test_census(self):
        data = {t: first_series(t//2) for t in range(2, 21, 2)}
        for d in range(1, 9):
            counts = census(d, 20)
            for t in range(1, 21):
                if t % 2:
                    total = first_count(d, t)
                else:
                    total = sum(m*_trace(coeff, d, None)
                                for coeff, m in data[t].items())
                self.assertEqual(total, counts[t])

    def test_small_languages(self):
        self.assertEqual([len(return_graph(r)) for r in range(1, 9)],
                         [1, 2, 4, 3, 4, 3, 44, 20])
        self.assertEqual(first_series(1), {})
        self.assertEqual(first_series(2), {(1, 0, -1): 1})
        self.assertEqual(first_series(3), {(1, 0, -1, -1): 1, (1, 0, -1): -1})
        self.assertEqual(first_series(4), {(1, 0, 0, -1): 1})
        self.assertEqual(first_series(5), {(1, 0, 0, 0, -1): 1})
        self.assertEqual(first_series(6), {})
        self.assertEqual(first_series(7), {
            (1, 0, 0, -1, -3, 0, 0, 3, -1): 1,
            (1, 0, 0, -1): -1,
            (1, 0, 0, 0, -1): -1,
        })

    def test_arithmetic(self):
        traces = [3, 0, 2]
        for _ in range(1000):
            traces.append(traces[-2]+traces[-3])
        for d in (1, 2, 3, 4, 8, 11, 42, 127, 1000):
            count = traces[d]-2*(not d % 2)
            self.assertEqual(first_count(d, 6), count)
            for modulus in (1, 51, 101):
                self.assertEqual(first_count(d, 6, modulus), count % modulus)
        self.assertEqual(first_count(10**300, 10, 5), 4)
        self.assertEqual(first_count(10**300+1, 10, 5), 0)

    def test_guards(self):
        for args in ((1, 0), (0, 2), (3, 6, -1)):
            with self.assertRaises(ValueError):
                first_count(*args)
        with self.assertRaises(ValueError):
            return_graph(0)
