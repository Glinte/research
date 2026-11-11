from collections import Counter, defaultdict
from math import comb
import unittest

from arithmetic_return_family import inverse_sweep
from ring_dynamics import (carrier_monoid, critical_certificate, decompose_subcritical, predecessors,
                           preimage_count, ring_inverse, shell_preimage_counts)
from snaperz import states
from test_bulk_stationary import compositions


class RingDynamicsTests(unittest.TestCase):
    def test_complete_preimage_sets(self):
        for n in range(1, 8):
            for mass in range(9):
                inputs = list(compositions(mass, n))
                actual = defaultdict(set)
                for x in inputs:
                    actual[ring_inverse(x)].add(x)
                counts = Counter()
                for x in inputs:
                    work = Counter()
                    result = predecessors(x, work)
                    self.assertEqual(set(result), actual[x])
                    self.assertEqual(len(result), len(set(result)))
                    self.assertEqual(preimage_count(x), len(result))
                    self.assertLessEqual(work['carrier_gates'] + work['predecessor_gates'], 6 * n)
                    counts[len(result)] += 1
                self.assertEqual(dict(counts), {k: v for k, v in shell_preimage_counts(n, mass).items() if v})

    def test_intrinsic_forest_and_autonomy(self):
        for n in range(1, 9):
            for mass in range(n):
                for x in compositions(mass, n):
                    blocks = decompose_subcritical(x)
                    result = list(x)
                    for block in blocks:
                        y = inverse_sweep(block['state'])
                        for j, a in enumerate(y):
                            result[(block['start'] + j) % n] = a
                    self.assertEqual(tuple(result), ring_inverse(x))
                    expected = {b['separator'] for b in blocks}
                    observed = {b['separator'] for b in decompose_subcritical(result)}
                    self.assertEqual(observed, expected)
                    rotated = x[1:] + x[:1]
                    self.assertEqual({b['separator'] for b in decompose_subcritical(rotated)},
                                     {(i - 1) % n for i in expected})

    def test_one_vacancy_conjugacy(self):
        for n in range(10):
            for x in states(n):
                word = x + (0,)
                expected = inverse_sweep(x) + (0,)
                for j in range(n + 1):
                    rotated = word[j:] + word[:j]
                    self.assertEqual(ring_inverse(rotated), expected[j:] + expected[:j])
                    parsed = decompose_subcritical(rotated)
                    self.assertEqual(len(parsed), 1)
                    self.assertEqual(parsed[0]['state'], x)

    def test_critical_closed_counts_and_large_mass(self):
        for n in range(1, 101):
            counts = shell_preimage_counts(n, n)
            self.assertEqual(counts[0], 2 ** (n - 1) - (n % 2))
            self.assertEqual(counts[3], 1 - n % 2)
            for mass in (n - 1, n + 1, 10 ** 60 + n):
                counts = shell_preimage_counts(n, mass)
                total = comb(mass + n - 1, n - 1)
                self.assertTrue(all(v >= 0 for v in counts.values()))
                self.assertEqual(sum(counts.values()), total)
                self.assertEqual(sum(k * v for k, v in counts.items()), total)

    def test_critical_controls_and_monoid(self):
        self.assertEqual(len(carrier_monoid()), 23)
        self.assertEqual(preimage_count((1, 1)), 3)
        self.assertEqual(preimage_count((1, 1, 1)), 1)
        self.assertEqual(preimage_count((0, 2, 1)), 0)
        self.assertEqual(preimage_count((0, 1, 2)), 2)
        x = (2, 0, 1)
        cycle = (x, ring_inverse(x), ring_inverse(ring_inverse(x)))
        self.assertEqual(ring_inverse(cycle[-1]), x)
        self.assertFalse(any(all(y[i] == 0 for y in cycle) for i in range(3)))
        self.assertEqual(ring_inverse((2, 0)), (1, 1))
        with self.assertRaises(ValueError):
            decompose_subcritical((2, 0))

    def test_critical_binary_height_certificate(self):
        for n in range(1, 11):
            exceptional = Counter()
            for x in compositions(n, n):
                result = critical_certificate(x)
                self.assertEqual(result['preimages'], preimage_count(x))
                if result['height_span'] == 1:
                    exceptional[result['minimum_positions']] += 1
            self.assertEqual(exceptional, {k: comb(n, k) for k in range(1, n)})


if __name__ == '__main__':
    unittest.main()
