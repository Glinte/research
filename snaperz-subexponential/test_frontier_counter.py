import unittest
from itertools import product

from frontier_counter import (
    CounterCycle, LENGTH, MARK, MASS, PRICE, SHAPES, SPACING, action, advance,
    pad, power, read, run, trim, verify,
)
from frontier_retention import triangle, untriangle
from frontier_rotation import carry
from snaperz import sweep


class CounterTests(unittest.TestCase):
    def test_scanner(self):
        self.assertTrue(verify())
        with self.assertRaises(AssertionError):
            power((9,)+(0,)*8, 1)
        expected = ((1, 2, 0, 3), (2, 1, 0, 3), (2, 1, 0, 3), (1, 2, 0, 3))
        for c, row in enumerate(expected):
            self.assertEqual(tuple(run(c, x) for x in range(4)), tuple((c, y) for y in row))

    def test_padded_formula(self):
        for z, x in product(SHAPES, (0, 1, 2)):
            y = z+(0,)*(17-len(z))
            q = carry(x, untriangle(y))
            # The triangle of R is one sweep after the injections.
            u = triangle(q)
            for _ in range(PRICE-2):
                u = sweep(u)
            target = read(z, x) if x else (0, trim(power(pad(z), PRICE)))
            self.assertEqual((u[0], trim(sweep(u[1:]))), target)

    def test_complete_counter(self):
        for n in range(1, 10):
            data = (0,)*n
            start = (MARK,) + data
            state = start
            seen = set()
            for _ in range(3**n):
                self.assertEqual(state, (MARK,) + data)
                self.assertNotIn(data, seen)
                seen.add(data)
                data = advance(data)
                for j in range(n+1):
                    c, x = state[:2]
                    self.assertEqual(c == MARK, j == 0)
                    state = (action(c, x),) + state[2:] + (c,)
            self.assertEqual(state, start)

    def test_clock_and_balance(self):
        for n in (1, 2, 37, 100):
            source = CounterCycle(n)
            length = mass = 0
            for unit, copies in source.code_parts():
                self.assertGreater(copies, 0)
                length += copies*len(unit)
                mass += copies*sum(unit)
                self.assertGreaterEqual(mass+1, length)
            self.assertEqual((length+1, mass+2), (source.width, source.width))
            self.assertEqual(source.width, 14594064130*n-206)
            count = source.count()
            macros = (n+1)*3**n
            self.assertEqual(count.section_returns, macros*LENGTH*(SPACING+1))
            self.assertEqual(count.period, macros*(PRICE*LENGTH+MASS))
            self.assertEqual(count.period, macros*43646433634)
            self.assertEqual(count.terminal_ones, 0)

    def test_validation(self):
        for n in (0, 3.0, -1):
            with self.assertRaises(ValueError):
                CounterCycle(n)
