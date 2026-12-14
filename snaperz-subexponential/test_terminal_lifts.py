from itertools import product
import unittest

from snaperz import states
from terminal_component import Vertex
from terminal_lifts import replace_tail, scan, step, tail_shift
from terminal_turns import Turn, rho
from test_terminal_turns import all_turns, parked


def literal(v, cross):
    label = v.turn.read()
    return (v.cross(label) if cross else v.mirror()), v.weight(label)


class LiftsTest(unittest.TestCase):
    def test_scan(self):
        for length in range(6):
            for x in product(range(4), repeat=length):
                h = scan(x)
                self.assertEqual(h.steps, 2*length+sum(x))
                self.assertEqual(h.image, rho(x))
                self.assertEqual(h.hit is None, scan(h.image).hit is None)
                if h.hit is not None:
                    r = h.witness()
                    self.assertLessEqual(len(r), h.steps)
                    self.assertGreater(sum(rho(x+r)[:length]), sum(x))
                    continue
                for m in range(4):
                    for y in product(range(3), repeat=m):
                        self.assertEqual(rho(x+y), h.image + tail_shift(rho(y), h.steps))

    def test_prepend(self):
        count = 0
        for d in range(6):
            for w in all_turns(d):
                for lower, cross in product((False, True), repeat=2):
                    v = Vertex(lower, w)
                    s = step(v, cross)
                    back = step(s.end, cross)
                    self.assertEqual(s.left, back.left)
                    self.assertEqual(back.end, v)
                    for m in range(1, 6):
                        for x in states(m):
                            target = s.prepend(x)
                            if target is None:
                                continue
                            count += 1
                            start = Vertex(lower, Turn(x+w.z, w.code))
                            result, weight = literal(start, cross)
                            self.assertEqual(result, target, (x, s))
                            self.assertEqual(back.prepend(target.turn.z[:m]), start)
                            if cross:
                                self.assertEqual(weight, s.weight)
        self.assertGreater(count, 1000)

    def test_append(self):
        count = 0
        suffixes = [y for m in range(1, 5) for y in parked(m) if sum(y)]
        for d in range(1, 7):
            for w in all_turns(d):
                for cross in (False, True):
                    v = Vertex(False, w)
                    for h in range(min(4, len(w.code))):
                        s = step(v, cross, h)
                        if s.tail is None or scan(s.tail).hit is not None:
                            continue
                        back = step(s.end, cross, h)
                        self.assertEqual(back.tail, rho(s.tail))
                        for y in suffixes:
                            if len(y)-sum(y) != h:
                                continue
                            start = replace_tail(v, h, y)
                            result, weight = literal(start, cross)
                            self.assertEqual(s.append(y), result)
                            if cross:
                                self.assertEqual(weight, s.weight)
                            count += 1
        self.assertGreater(count, 5000)
