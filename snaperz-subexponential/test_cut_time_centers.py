import unittest
from itertools import product

from cut_time_centers import center, key, largest, schedule
from cut_time_peaks import extend, gamma, power, rho
from defect_front import front
from reflection_bridge import contact_reflection_diagonal
from snaperz import sweep


class CenterTests(unittest.TestCase):
    def test_histories(self):
        for n, r in [(64, 1), (131, 2), (192, 3)]:
            histories = {}
            centers = set()
            H = n - 2 * r
            radius = n + r - 1
            base = power((H,) + (0,) * (H - 1), -n - 2 * r + 1)
            for bits in product(range(2), repeat=r):
                q = schedule(n, bits)
                self.assertEqual(sum(q), 2 * r)
                self.assertEqual(rho(q), q)
                self.assertTrue(all(i % 2 for i, a in enumerate(q) if a))
                p = gamma(q)
                self.assertEqual(p[:17], (H,) + (0,) * 16)
                m = center(n, bits)
                self.assertEqual(contact_reflection_diagonal(m), m)
                if n % 2 == 0:
                    self.assertIsNone(front(m))
                centers.add(m)
                x = power(m, -radius)
                y = base
                suffix = []
                for i in range(2 * radius + 1):
                    self.assertEqual(x[-1], int(i in (0, 2 * radius)))
                    self.assertEqual(x[:n // 4], y[:n // 4])
                    suffix.append(x[-r:])
                    if i < 2 * radius:
                        x, y = sweep(x), sweep(y)
                self.assertEqual(x, extend((), q))
                group = key(n, bits, r)
                self.assertEqual(suffix, histories.setdefault(group, suffix))
            self.assertEqual(len(centers), 2 ** r)

    def test_right_class(self):
        group = largest(256, 4, 1)
        self.assertGreaterEqual(len(group), 8)
        self.assertEqual(len({key(256, b, 1) for b in group}), 1)

    def test_validation(self):
        for n, bits in [(20, ()), (63, (0,)), (128, (1, 2))]:
            with self.assertRaises(ValueError):
                schedule(n, bits)


if __name__ == "__main__":
    unittest.main()
