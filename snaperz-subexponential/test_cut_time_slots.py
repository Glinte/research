import unittest
from itertools import product

from arithmetic_return_family import inverse_sweep
from cut_time_native import reflection
from cut_time_peaks import admissible, extend, gamma, power, rho
from cut_time_slots import (
    binary, center, exterior_schedules, long_schedules, lower_count, short_arc, tag,
)
from defect_front import front
from snaperz import sweep


class SlotsTests(unittest.TestCase):
    def validate(self, q):
        self.assertTrue(admissible(q))
        self.assertEqual(rho(q), q)
        w = extend((), q)
        self.assertIsNotNone(w)
        p = gamma(q)
        self.assertGreaterEqual(p[0], 17)
        self.assertEqual(p[1:17], (0,) * 16)
        self.assertEqual(power(p, len(q) - 1), w)
        if len(q) % 2 == 0:
            self.assertIsNone(front(p))

    def test_binary(self):
        for n in range(2, 15):
            for q in product((0, 2), repeat=n):
                ok = admissible(q) and extend((), q) is not None
                positions = [i for i in range(n) if q[i]]
                expect = all(i % 4 == 3 and i <= n - 5 for i in positions)
                self.assertEqual(ok, expect)
                if expect:
                    self.assertEqual(q, binary(n, [(i + 1) // 4 for i in positions]))
                    self.assertEqual(q, rho(q))

    def test_adaptive(self):
        has_four = False
        for n in (22, 30, 39, 44, 49, 53):
            words = list(long_schedules(n))
            self.assertGreaterEqual(len(words), lower_count(n))
            self.assertEqual(len(words), len(set(words)))
            for q in words:
                has_four |= 4 in q
                self.validate(q)
        self.assertTrue(has_four)

    def test_shorter(self):
        for n in range(142, 184, 2):
            a = short_arc(n, [0])
            b = short_arc(n, [1])
            self.assertNotEqual(a, b)
            for arc in (a, b):
                self.assertEqual(arc.fx, arc.y)
                self.assertLess(arc.gap // 2, n - 1)
                self.assertIsNone(front(arc.y))
                y = arc.y
                for _ in range(arc.gap - 1):
                    y = inverse_sweep(y)
                    self.assertFalse(y[-1])
                self.assertEqual(reflection(inverse_sweep(y)), arc.y)

    def test_exterior(self):
        seen = {}
        roots = set()
        base = None
        for q in exterior_schedules(1):
            m = center(q)
            roots.add(m)
            self.assertEqual(m, reflection(m))
            x = power(m, -131)
            left, right = [], []
            for t in range(263):
                self.assertEqual(x[-1], int(t in (0, 262)))
                left.append(x[:32])
                right.append(x[-4:])
                x = sweep(x)
            if base is None:
                base = left
            self.assertEqual(left, base)
            key = tag(q)
            self.assertEqual(right, seen.setdefault(key, right))
        self.assertEqual(len(roots), 70)
        self.assertLessEqual(len(seen), 4)


if __name__ == "__main__":
    unittest.main()
