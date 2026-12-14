from collections import Counter
import unittest

from cut_reflection import inverse_sweep
from erasure_intervals import contract, extend, inverse_layers, layer, shorten, split, swap, unswap
from erasure_polynomials import diagonal, levels
from peak_gap_moments import activation_parts
from reverse_erasure import reverse_step
from snaperz import states, sweep


def first_times(x, h):
    times = [h]*len(x)
    for t in range(h):
        for i, count in enumerate(x):
            if count and times[i] == h:
                times[i] = t
        x = inverse_sweep(x)
    return times


def pops(x, h):
    w = []
    for _ in range(h):
        w.append(int(bool(x) and x[-1] == 1))
        x = reverse_step(x)
    return tuple(w)


class IntervalTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = [x for n in range(9) for x in states(n)]
        cls.covered = [set() for _ in range(10)]
        cls.left = [set() for _ in range(9)]
        cls.right = [set() for _ in range(9)]
        for x in cls.rows:
            times = first_times(x, 10)
            for h in range(10):
                if max(times, default=-1) < h:
                    cls.covered[h].add(x)
                if h < 9 and (not x or times[-1] >= h):
                    if max(times, default=-1) <= h:
                        cls.right[h].add(x)
                    if max(first_times(sweep(x), h+1), default=-1) <= h:
                        cls.left[h].add(x)

    def test_extensions(self):
        for h in range(9):
            for earlier, layers in enumerate((self.right, self.left)):
                self.assertEqual({x for x in self.rows if layer(x, h, earlier)},
                                 layers[h])
                counts = Counter()
                for x in layers[h]:
                    for y in self.covered[h]:
                        if len(x)+len(y) <= 8:
                            z = extend(y, x, earlier)
                            self.assertEqual(contract(z, h, earlier), (x, y))
                            counts[z] += 1
                self.assertEqual(counts, Counter(self.covered[h+1]))

    def test_swap(self):
        for h in range(8):
            got = set()
            for a in self.right[h]:
                for b in self.left[h+1]:
                    if len(a)+len(b) > 8:
                        continue
                    c, d = swap(h, a, b)
                    self.assertEqual(unswap(h, c, d), (a, b))
                    self.assertEqual(b+a, inverse_sweep(d)+c)
                    self.assertNotIn((c, d), got)
                    got.add((c, d))
                    for y in self.covered[h]:
                        if len(y)+len(a)+len(b) <= 8:
                            self.assertEqual(extend(extend(y, a), b, True),
                                             extend(extend(y, c, True), d))
            self.assertEqual(got, {(c, d) for c in self.left[h] for d in self.right[h+1]
                                   if len(c)+len(d) <= 8})

    def test_sweep(self):
        def encode(parts):
            layers = [()]*(parts[0][0]+1) if parts else []
            for h, row in parts:
                layers[h] += row
            return layers

        for x in self.rows:
            parts = activation_parts(x)
            if parts is not None:
                self.assertEqual(inverse_layers(encode(parts)),
                                 encode(activation_parts(inverse_sweep(x))))

    def test_shortening(self):
        for h, rows in enumerate(self.covered):
            for x in rows:
                if not x:
                    continue
                t, y = shorten(x, h)
                self.assertLess(t, h)
                self.assertIn(y, rows)
                self.assertEqual(t, first_times(x, h)[-1])
                for _ in range(t):
                    y = inverse_sweep(y)
                y += (1,)
                for _ in range(t):
                    y = sweep(y)
                self.assertEqual(y, x)
        with self.assertRaises(ValueError):
            shorten((2, 0), 1)
        with self.assertRaises(ValueError):
            split((), -1)

    def test_record_law(self):
        for h, table in enumerate(levels(9)):
            coeff = Counter((len(x), pops(x, h)) for x in self.covered[h])
            delta = table[(0,)*h]
            self.assertFalse({w for n, w in coeff} - table.keys())
            for w, q in table.items():
                for n in range(9):
                    self.assertEqual(sum(a * coeff[n-i, w] for i, a in enumerate(delta)),
                                     q[n] if n <= h else 0)

    def test_triangular_stop(self):
        for u in range(1, 5):
            counts = [0]*9
            for x in self.rows:
                parts = activation_parts(x)
                if parts is None:
                    continue
                mass = Counter()
                for h, row in parts:
                    mass[h] += len(row)
                length = 0
                for h in range(len(x)+u+1):
                    if h-length == u:
                        counts[len(x)] += (length == len(x))
                        break
                    length += mass[h]
            self.assertEqual(counts, diagonal(8, u))
