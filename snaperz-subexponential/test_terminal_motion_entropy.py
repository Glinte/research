"""Verify the finite terminal-motion code against ordinary physical sweeps."""

import unittest
from fractions import Fraction
from itertools import product

from frontier_rotation import decode, step
from snaperz import states, sweep


RUN = (1, 1, 2, 5, 2)


def read(motion):
    """Decode a complete message knowing only its signed increments."""
    i = e = 0
    result = []
    while i < len(motion):
        if motion[i+1] != (1 if e == 0 else -1):
            result.extend([1]*RUN[e])
            i += 3*RUN[e]
        else:
            a = 2
            while motion[i+a] == 1:
                a += 1
            result.append(a)
            e = a-2
            i += a+2
    if i != len(motion):
        raise ValueError("partial message")
    return tuple(result)


def height(x):
    return max(j for j, a in enumerate(x) if a)


class TerminalMotionTests(unittest.TestCase):
    def test_return_and_collision(self):
        for e, q in enumerate(RUN):
            root = (e,) + (0,)*7
            z = root
            for _ in range(3*q):
                z = sweep(z)
            self.assertEqual(z, root)
            code = (1,)*q + (6, 3, 0) + root
            for _ in range(q):
                code = step(code)
            self.assertEqual(code, (6, 3) + (1,)*q + (0,) + root)
            for a in range(2, 7):
                self.assertEqual(step((a, 3, 1, 0) + root),
                                 (3, 1, 2+e, 0, a-2) + (0,)*7)

    def check_message(self, body, padding=0):
        message = (6, 6) + body
        h = sum(message) + 2*len(message)
        tape = message + (1,)*(2*len(message)-2+padding)
        residual = h-3*len(message)
        x = (1,) + decode(tape + (0,)*(1+residual))
        self.assertEqual(len(x), h+padding)
        self.assertEqual(sum(x), len(x))
        mass = 0
        for i, a in enumerate(x, 1):
            mass += a
            self.assertGreaterEqual(mass, i)
        active = set()
        for _ in tape:
            active.update(i for i, a in enumerate(x) if a)
            x = sweep(x)
        self.assertEqual(height(x), len(tape)-1)
        self.assertTrue(set(range(len(tape))) <= active)
        motion = []
        for _ in range(h):
            y = sweep(x)
            motion.append(height(y)-height(x))
            x = y
        self.assertEqual(read(motion), message)

    def test_physical_messages(self):
        self.check_message(())
        for a, b, groups in product(range(2, 7), range(2, 7), range(3)):
            self.check_message((a,) + (1,)*(groups*RUN[a-2]) + (b,), groups)
        self.check_message((1, 1, 2, 1, 3, 1, 4, 1, 1, 5) + (1,)*5 + (6, 1, 1))

    def test_root_bracket(self):
        def weight(r):
            return sum(r**(-4-e)/(1-r**(-3*q)) for e, q in enumerate(RUN))

        self.assertGreater(weight(Fraction(1406111, 10**6)), 1)
        self.assertLess(weight(Fraction(1406112, 10**6)), 1)

    def test_erodible_suffixes(self):
        needed = {x for m in range(1, 8) for x in states(m)}
        for n in range(1, 12):
            unseen = set(states(n))
            while unseen:
                root = unseen.pop()
                cycle = [root]
                x = sweep(root)
                while x != root:
                    unseen.remove(x)
                    cycle.append(x)
                    x = sweep(x)
                if all(map(any, zip(*cycle))):
                    for x in cycle:
                        for k in range(1, min(n, 7)+1):
                            needed.discard(x[-k:])
        self.assertEqual(needed, set())
