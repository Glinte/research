from random import Random
import unittest

from frontier_box_jump import Observation, boxes_at, spaced_at
from frontier_boxes import count
from frontier_rotation import decode
from frontier_spaced import Spaced
from snaperz import sweep


def ordinary(w, time):
    x = (1,) + decode(w)
    v = h = 0
    for _ in range(time):
        v += int(x[-1] == 1)
        x = sweep(x)
        h += int(x[0] == 1)
    return Observation(x, v, h)


class BoxJumpTests(unittest.TestCase):
    def test_spaced(self):
        rng = Random(213)
        for q in range(2, 9):
            for _ in range(20):
                s = Spaced(rng.randrange(2, 7), tuple(rng.randrange(4) for _ in range(q)),
                           rng.randrange(2))
                time = rng.randrange(2000)
                self.assertEqual(spaced_at(s, time), ordinary(s.code(), time))

    def test_general(self):
        rng = Random(123)
        for q in range(3, 10):
            for _ in range(50):
                x = tuple(rng.randrange(5) for _ in range(q))
                f = rng.choice((0, 0, 1, 2, 2, 3, 4))
                w = tuple(v+2 for v in x[:-1]) + (0, x[-1], f)
                time = rng.randrange(1200)
                self.assertEqual(boxes_at(w, time), ordinary(w, time))

    def test_binary(self):
        m = 10**120
        s = Spaced(4, (0, m, 1, 2*m, 1, m, 1), 0)
        w = (2, 3, 3+2*m, 2, 5, 3+4*m, 5, 3+2*m, 0, 3, 0)
        for query, source, lap in ((spaced_at, s, s.count()), (boxes_at, w, count(w))):
            a = query(source, lap.period//2)
            b = query(source, m*lap.period+lap.period//2)
            self.assertEqual(a.endpoint, b.endpoint)
            self.assertEqual(b.terminal_ones-a.terminal_ones, m*lap.terminal_ones)
            self.assertEqual(b.head_one_returns-a.head_one_returns, m*lap.section_returns)
