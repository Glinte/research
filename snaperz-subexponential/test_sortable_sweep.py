from itertools import permutations
import unittest

from depth_layers import depths
from prime_slices import unpack
from snaperz import states, sweep
from sortable_sweep import (avoids, first, heap_signature, heap_word, inverse,
                            permutation, scan, separated, swap)


def sub(p):
    return permutation(p) if p else ()


class SortableTests(unittest.TestCase):
    def test_domain(self):
        for n in range(1, 9):
            image = {permutation(x) for x in states(n)}
            for p in permutations(range(n)):
                ok = not any(p[k] < p[i] < p[j] for i in range(n)
                             for j in range(i+1, n) for k in range(j+1, n))
                self.assertEqual(p in image, ok)
                self.assertEqual(avoids(p), ok)
                if not ok:
                    with self.assertRaises(ValueError):
                        inverse(p)

    def test_gate_and_scan(self):
        for n in range(1, 10):
            for x in states(n):
                p = permutation(x)
                self.assertEqual(inverse(p), x)
                self.assertEqual(scan(p), permutation(sweep(x)))
                self.assertEqual(scan(p, 1), permutation(separated(x)))
                self.assertEqual(p[-1] == n-1, bool(x[-1]))
                for i in range(n-1):
                    q = p[:i]+p[i:i+2][::-1]+p[i+2:]
                    self.assertEqual(swap(p, i), q if avoids(q) else p)

    def test_prime_decompositions(self):
        for n in range(1, 10):
            for x in states(n):
                p = permutation(x)
                a, b = first(x)
                self.assertEqual(p, (len(a),)+sub(a)+tuple(
                    i+len(a)+1 for i in sub(b)))
                u, v = unpack(x)
                self.assertEqual(p, sub(u)+(n-1,)+tuple(
                    i+len(u) for i in sub(v)))

    def test_heap_edges(self):
        for n in range(1, 9):
            for x in states(n):
                p = permutation(x)
                word = heap_word(depths(x))
                q = tuple(range(n))
                for i in word:
                    r = swap(q, i-1)
                    self.assertNotEqual(q, r)
                    q = r
                self.assertEqual(p, q)
                for i in range(1, n):
                    q = swap(p, i-1)
                    if q == p:
                        continue
                    target = heap_word(depths(inverse(q)))
                    a, b = sorted((word, target), key=len)
                    self.assertEqual(heap_signature(a+(i,), n),
                                     heap_signature(b, n))
