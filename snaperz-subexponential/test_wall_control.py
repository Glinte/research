import unittest
from collections import Counter

from defect_front import front
from snaperz import sweep
from wall_control import (
    BRIDGE,
    EXCLUDED,
    TARGET,
    advance,
    closure,
    physical,
    prefix,
    reached,
    survey,
)
from wall_even import Even


class ControlTests(unittest.TestCase):
    def test_isolated_component(self):
        u = prefix(TARGET)
        seen = closure(u, 15, lambda v: sum(v)//2+1, physical)
        self.assertEqual(Counter(map(sum, seen)), {27: 14, 28: 21, 29: 135})
        self.assertNotIn(prefix((0,)*26), seen)
        self.assertEqual({v for v in seen if sum(v) == 27}, set(map(prefix, EXCLUDED)))
        wall = Even()
        small = reached(wall, TARGET, 15)
        self.assertEqual({prefix(x) for x in small}, seen)
        total = 0
        for x in small:
            for r in range(wall.label(x).cost, 16):
                y, t = advance(wall, x, r)
                self.assertEqual(physical(prefix(x), r), (prefix(y), t))
                total += t
        self.assertEqual(total, 16420)

    def test_two_pairs(self):
        wall = Even()
        x = (0,)*26
        u = prefix(x)
        total = 0
        for move in BRIDGE:
            r = 14+int(move)
            u, t = physical(u, r)
            x, d = advance(wall, x, r)
            self.assertEqual((prefix(x), d), (u, t))
            total += t
        self.assertEqual((len(BRIDGE), x, total), (57, TARGET, 4260))
        self.assertEqual(reached(wall, x, 14), EXCLUDED)

    def test_ordinary_orbit(self):
        start = prefix(TARGET)+(1,)
        x = start
        positive = set()
        for t in range(1, 6095):
            x = sweep(x)
            if x[-1]:
                positive.add(x[:-1])
            if x == start:
                break
        self.assertEqual((t, x), (6094, start))
        self.assertEqual(positive, set(map(prefix, EXCLUDED)))
        for u in positive:
            x = u+(1,)
            self.assertIsNone(front(x))
            for _ in range(3749):
                x = sweep(x)
                if x[-1]:
                    x = x[:-1]
                if not x:
                    break
            self.assertFalse(x)

    def test_survey(self):
        self.assertEqual(survey(16), (1, 1, set()))
        self.assertEqual(survey(21), (703, 1617, set()))
        with self.assertRaises(ValueError):
            survey(15)
        with self.assertRaises(ValueError):
            advance(Even(), TARGET, 13)
        with self.assertRaises(ValueError):
            physical(prefix(TARGET), 13)


if __name__ == "__main__":
    unittest.main()
