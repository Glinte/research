import unittest

from canonical69_shared_wait import SOURCE_42, suffix_source
from defect_front import front
from mass_prefix import project
from native_projection import first_exit
from sixteen_section import advance
from snaperz import states, sweep


def literal(x, m):
    y = x
    u = project(x, m)
    t = 0
    while True:
        y = sweep(y)
        u = sweep(u)
        t += 1
        if project(y, m) != u:
            return t
        if y == x:
            return None


class ProjectionTests(unittest.TestCase):
    def test_domain(self):
        for x, m in [((1,), 1), ((1, 1, 1), 1), ((0, 2, 1), 2),
                     ((3, 0, 1, 0, 1), 4), ((1, 1, 1), False)]:
            with self.assertRaises(ValueError):
                first_exit(x, m)

    def test_all_tails(self):
        for n in range(3, 10):
            for x in states(n):
                for m in range(2, n, 2):
                    if front(project(x, m)) is not None:
                        continue
                    result = first_exit(x, m)
                    self.assertEqual(result.clock, literal(x, m))
                    self.assertLessEqual(result.joint_steps, 2*m)
                    if result.contact is not None:
                        self.assertLessEqual(result.clock - result.contact, m)
                    if result.clock is None:
                        self.assertEqual(result.joint_steps, 0)

    def test_forever(self):
        x = (1, 3, 1, 1, 0, 0, 1)
        result = first_exit(x, 6)
        self.assertIsNone(result.clock)
        self.assertEqual(result.lower_steps, 4)

    def test_canonical_69_segment(self):
        x = advance(SOURCE_42, 102) + suffix_source()['orbit'][0]
        self.assertEqual(front(x).mass, 68)
        for m, clock in [(42, 71109), (68, 2577)]:
            result = first_exit(x, m)
            self.assertEqual(result.clock, clock)
            self.assertEqual(result.clock, literal(x, m))
        result = first_exit(x, 42)
        self.assertEqual(result.contact, 71107)
        self.assertEqual(result.joint_steps, 0)
