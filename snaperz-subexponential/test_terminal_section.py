import unittest

from arithmetic_return_family import inverse_sweep
from snaperz import states
from terminal_component import Vertex
from terminal_lifts import step
from terminal_section import interval, locate, marker, phase
from test_terminal_turns import all_turns


class SectionTest(unittest.TestCase):
    def test_partition(self):
        for n in range(2, 11):
            missing = set(states(n))
            for lower in (False, True):
                for w in all_turns(n-2-int(lower)):
                    v = Vertex(lower, w)
                    arc = interval(v)
                    self.assertLessEqual(arc.ticks, 3*n-4)
                    self.assertGreater(arc.ticks, 0)
                    self.assertEqual(step(v, True).left-step(v, False).left, arc.ticks)
                    x = phase(v)
                    seen = 0
                    for t in range(arc.ticks):
                        missing.remove(x)
                        self.assertEqual(marker(x), v if not t else None)
                        self.assertEqual(arc.ones(t), seen)
                        if n <= 8:
                            self.assertEqual(locate(x), (arc, t))
                        seen += x[-1]
                        x = inverse_sweep(x)
                    self.assertEqual(arc.visits, seen)
                    self.assertEqual(x, phase(arc.end))
            self.assertFalse(missing)

    def test_no_terminal_changes(self):
        for x in ((3, 1, 0, 2, 0, 0), (3, 1, 0, 2, 0, 0, 1)):
            for _ in range(6):
                arc, _ = locate(x)
                self.assertEqual(arc.visits, arc.ticks*x[-1])
                x = inverse_sweep(x)

    def test_outside(self):
        with self.assertRaises(ValueError):
            locate((1,))
        with self.assertRaises(ValueError):
            locate((0, 2))
