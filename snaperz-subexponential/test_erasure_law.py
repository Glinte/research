from collections import Counter
import unittest

from erasure_polynomials import levels, terminal_polynomials
from height_queue import singleton
from queue_cycles import drive
from reverse_erasure import dual
from snaperz import states, sweep


def coverage(x, h):
    seen = set()
    for _ in range(h):
        x = sweep(x)
        seen.update(i for i, a in enumerate(x) if a)
    return len(seen) == len(x)


def move(x, a):
    if a:
        return x+(1,), 0
    y = sweep(x)
    return (y[:-1], 1) if y and y[-1] else (y, 0)


class ErasureLawTest(unittest.TestCase):
    def test_covered_quotients_and_append(self):
        for h, layer in enumerate(levels(8)):
            counts = Counter()
            exposed = Counter()
            for n in range(9):
                for x in states(n):
                    if coverage(x, h):
                        w = drive(x, (0,)*h)
                        counts[n, w] += 1
                        if not coverage(x+(1,), h):
                            exposed[n] += 1
                            self.assertFalse(any(singleton(w)))
            silence = layer[(0,)*h]
            for w, q in layer.items():
                for n in range(9):
                    self.assertEqual(sum(c*counts[n-i, w] for i, c in enumerate(silence)),
                                     q[n] if n <= h else 0)
            for n in range(9):
                self.assertEqual(exposed[n], sum(c for (m, w), c in counts.items()
                                                 if m == n and not any(singleton(w))))

    def test_reversal(self):
        for n in range(9):
            for x in states(n):
                for a in range(2):
                    y, b = move(x, a)
                    self.assertEqual(len(y)-len(x), a-b)
                    self.assertEqual(move(dual(y), b), (dual(x), a))

    def test_arrival_stationarity(self):
        # The closed sequence has the same cylinder law at either end.
        for h, layer in enumerate(levels(9)):
            if not h:
                previous = layer
                continue
            targets = {}
            for w, q in layer.items():
                word = singleton(w[1:]) if w[0] else w[1:]
                dst = targets.setdefault(word, [0]*(h+1))
                for i, c in enumerate(q):
                    dst[i] += c
            self.assertEqual(targets, {w: list(q)+[0] for w, q in previous.items()})
            ordinary = terminal_polynomials(h)
            self.assertEqual(ordinary[(0,)*h], layer[(0,)*h])
            previous = layer
