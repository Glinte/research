import unittest
from functools import cache
from math import gcd, lcm

from frontier_retention import untriangle
from frontier_rotation import decode
from local_history_feedback import (FILLER, MARKER, REGISTER, certificate,
                                    instructions, parameters, port)
from local_history_seams import PRICE, SPACING, execute, size
from snaperz import sweep


@cache
def run(state, word):
    return execute(state, word, REGISTER, MARKER)


def advance(polynomial, value):
    d = polynomial.bit_length()-1
    value <<= 1
    return value ^ polynomial if value >> d else value


def turn(r, polynomial, value):
    d = polynomial.bit_length()-1
    state = (value & 1) + 2*(value >> (d-1))
    result = 0
    for j, word in enumerate(instructions(r, polynomial, value)):
        state, emitted = run(state, word)
        if word in (MARKER, FILLER):
            assert emitted == word
        else:
            c = polynomial >> j & 1
            h = 1 + (polynomial >> (d-1) & 1) if j == d-2 else 0
            result += (port(c, h, 0), port(c, h, 1)).index(emitted) << j
    return result + (state & 1) + ((state >> 1) << (d-1))


class Feedback(unittest.TestCase):
    def test_instruction_certificate(self):
        self.assertTrue(certificate())

    def test_arbitrary_feedback(self):
        for d in range(3, 9):
            for f in range((1 << d)+1, 2 << d, 2):
                for x in range(1, 1 << d):
                    self.assertEqual(turn(9, f, x), advance(f, x))

    def test_primitive_orbits(self):
        r = 10
        periods = []
        for d in range(3, r+1):
            for f in range((1 << d)+1, 2 << d, 2):
                x = 1
                states = set()
                while x not in states:
                    states.add(x)
                    x = advance(f, x)
                if len(states) == (1 << d)-1:
                    break
            self.assertEqual(states, set(range(1, 1 << d)))
            self.assertIn(2, states)  # low and high bits clear for the active marker
            x = 1
            for _ in range(len(states)):
                x = turn(r, f, x)
            self.assertEqual(x, 1)
            clock = sum(PRICE*a+b for a, b in map(size, instructions(r, f)))
            self.assertEqual(clock, parameters(r).turn)
            periods.append(clock*len(states))
        self.assertEqual(lcm(*periods), parameters(r).period)

    def test_physical_marker(self):
        i = SPACING+1
        for a, z in enumerate(REGISTER):
            code = (6,) + (1,)*SPACING + (0, 0) + untriangle(z+(0,)*(12-len(z)))
            row = (1,) + decode(code)
            hits = {i+13+111*h+u for h in range(15) for u in range(48)} if a == 0 else set()
            for t in range(i+PRICE+6):
                if t >= i+2:
                    self.assertEqual(row[i+12], int(t in hits))
                    self.assertFalse(any(row[i+13:]))
                if 10 <= t <= 10+3*539 and (t-10) % 3 == 0:
                    self.assertEqual(row[:3], (2, 2, 0))
                row = sweep(row)

    def test_arithmetic(self):
        for r in (3, 8, 24, 50, 100):
            data = parameters(r)
            self.assertEqual(data.min_endpoints*data.cover, data.period)
            self.assertEqual(data.width, (r-2)*(543*(27432 + 78306395*(r-2))
                                                 + 14 + 9*(r-2)))
            lower = sum(gcd(i, j) == 1 for i in range(1, r+1) for j in range(1, i+1))
            self.assertGreaterEqual(data.period // data.turn, 1 << max(0, lower-3*r))
        self.assertEqual(parameters(100).min_endpoints.bit_length(), 2946)
