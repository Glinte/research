"""Cross-check the native register and short literal tapes."""

from itertools import product
import unittest

from frontier_counter import catalan
from frontier_native import SHAPES, advance, scan, simulate, sizes, verify
from frontier_retention import untriangle
from frontier_rotation import decode
from snaperz import sweep


def physical(z, queue, n):
    d = n-len(queue)-2
    tail = untriangle(z+(0,)*(d-len(z)))
    w = tuple(2+x for x in queue[:-1]) + (0, queue[-1]) + tail
    return (1,) + decode(w)


def clock(taps, state):
    return (state[-1],) + tuple(x ^ (state[-1] & c)
                                for x, c in zip(state, taps))


class NativeTests(unittest.TestCase):
    def test_instruction_table(self):
        self.assertTrue(verify())

    def test_padding(self):
        for root, period in (((1, 3, 0, 2, 0, 0), 6),
                             ((1, 3, 0, 2, 0, 2, 0, 0), 14)):
            self.assertTrue(catalan(root))
            y = root
            for t in range(period):
                self.assertEqual(y == root, t == 0)
                self.assertFalse(y[-1])
                y = sweep(y)
            self.assertEqual(y, root)

    def test_short_tapes(self):
        for z in SHAPES:
            for a, b in product((0, 2, 4), repeat=2):
                queue = (a, 4, 2, 0, 4, b)
                n = 2*len(queue)+sum(queue)+sum(z)
                x = physical(z, queue, n)
                self.assertTrue(catalan(x))
                for u, v in zip(x[::2], x[1::2]):
                    self.assertTrue((not u and not v % 2) or (u % 2 and v % 2))
                self.assertEqual(x[0], 1)
                for j in range(4+a):
                    x = sweep(x)
                    self.assertEqual(x[0], 4+a-j)
                    self.assertFalse(x[-1])
                y, e = scan(z, a) if a else (advance(z, 1), 0)
                self.assertEqual(x, physical(y, queue[1:]+(e,), n))

    def test_companion_map(self):
        for taps in product((0, 1), repeat=3):
            for state in product((0, 1), repeat=4):
                self.assertEqual(simulate(taps, state), clock(taps, state))

    def test_primitive_examples(self):
        for r in (3, 4, 6, 7):
            taps = (1,) + (0,)*(r-2)
            n, elapsed, blocks = sizes(taps)
            self.assertEqual(elapsed, n+2*blocks-14)
            start = (1,) + (0,)*(r-1)
            state = start
            seen = set()
            while state not in seen:
                seen.add(state)
                state = simulate(taps, state)
            self.assertEqual(state, start)
            self.assertEqual(len(seen), 2**r-1)
            self.assertEqual(len({x[1:-1] for x in seen}), 2**(r-2))
