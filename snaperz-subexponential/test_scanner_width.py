from itertools import product
from math import gcd
import unittest

from frontier_circuit import Circuit
from frontier_six import clock, compile_six
from frontier_six_register import PORTS
from scanner_width import HOLD, PAIR, SLACK, fit, spectrum_at


class ScannerWidthTests(unittest.TestCase):
    def test_constants(self):
        a, b, x, y = [543*p.length+p.mass for p in PORTS]
        self.assertEqual(a+b, PAIR)
        self.assertEqual(HOLD, 105*543)
        self.assertEqual(gcd(HOLD, PAIR), 3)
        gate = 12*(x-a)+(y-b)
        self.assertEqual(gate, 1349307457)
        self.assertLess((HOLD//3-1+467)*PAIR+4*gate, SLACK)

    def test_arbitrary_programs(self):
        for wires, gates in ((1, ()), (2, ((1,),)), (3, ((0, 1, 2),)), (80, ((79, 0),))):
            c = Circuit(wires, gates)
            base = clock(c)
            self.assertEqual(fit(c, base.width).clock(), base)
            for h in range(6):
                width = base.width+SLACK+h
                p = fit(c, width)
                self.assertEqual(p.clock().width, width)
                self.assertLess(p.extra_pairs, HOLD//3)
                self.assertLessEqual(p.circuit.wires, wires)
                self.assertLessEqual(len(p.circuit.gates), len(gates)+4)
                if wires <= 3:
                    for data in product(range(2), repeat=wires):
                        self.assertEqual(p.circuit.apply(data), c.apply(data))

    def test_longer_program(self):
        c = Circuit(2, ((0, 1),))
        p = compile_six(c, extra_pairs=7, extra_holds=10**30)
        for data in product(range(2), repeat=2):
            state = p.configuration(data)
            for _ in range(p.length):
                state = p.turn(state)
            self.assertEqual(state, p.configuration(c.apply(data)))
            length = mass = 0
            for unit, copies in p.code_parts(data):
                self.assertGreater(copies, 0)
                length += copies*len(unit)
                mass += copies*sum(unit)
                self.assertGreaterEqual(mass+1, length)
            self.assertEqual((length+1, mass+2), (p.width, p.width))

    def test_spectrum(self):
        for n in (5371790375028, 10**13, 10**13+1, 10**13+2, 10**14):
            b, p = spectrum_at(n)
            self.assertGreaterEqual(b, 2)
            self.assertEqual(p.clock().width, n)
            self.assertEqual(p.circuit.wires, 3*b)

    def test_errors(self):
        c = Circuit(1, ())
        for n in (False, 0, -1):
            self.assertRaises(ValueError, fit, c, n)
            self.assertRaises(ValueError, spectrum_at, n)
        self.assertRaises(ValueError, fit, c, 1)
        self.assertRaises(ValueError, spectrum_at, 5371790375027)
        self.assertRaises(ValueError, clock, c, -1)
        self.assertRaises(ValueError, compile_six, c, 0, -1)
