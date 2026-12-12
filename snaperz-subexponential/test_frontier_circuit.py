from itertools import product
import unittest

from frontier_circuit import Circuit
from frontier_register import verify


class CircuitTests(unittest.TestCase):
    def test_instruction_circuits(self):
        self.assertTrue(verify())
        for n, gates in ((1, ()), (1, ((0,),)), (2, ((1, 0),)),
                         (3, ((0, 1, 2),)), (3, ((2, 0, 1),)),
                         (3, ((2,), (1, 0), (0, 1, 2), (0,)))):
            circuit = Circuit(n, gates)
            program = circuit.compile()
            self.assertEqual(program.width, circuit.clock().width)
            self.assertEqual(program.counts(11), circuit.clock().counts(11))
            for data in product(range(2), repeat=n):
                initial = state = program.configuration(data)
                for i in range(program.length):
                    if i:
                        self.assertNotEqual(state, initial)
                    state = program.turn(state)
                self.assertEqual(state, program.configuration(circuit.apply(data)))

    def test_primitive_clock(self):
        circuit = Circuit(3, ((0, 1, 2), (0, 1), (0,)))
        program = circuit.compile()
        data = (0, 0, 0)
        state = initial = program.configuration(data)
        for i in range(8*program.length):
            if i:
                self.assertNotEqual(state, initial)
            state = program.turn(state)
        self.assertEqual(state, initial)
        self.assertEqual(program.counts(8).period, 8*program.period_factor)

    def test_balance(self):
        program = Circuit(3, ((2, 1, 0), (1,), (2, 1))).compile()
        for data in ((0, 0, 0), (1, 1, 1)):
            length = mass = 0
            for unit, copies in program.code_parts(data):
                self.assertGreater(copies, 0)
                length += copies*len(unit)
                mass += copies*sum(unit)
                self.assertGreaterEqual(mass+1, length)
            self.assertEqual((length+1, mass+2), (program.width, program.width))

    def test_local_width(self):
        for n in (3, 10, 100):
            circuit = Circuit(n, tuple((i, i+1, i+2) for i in range(n-2)))
            self.assertLess(circuit.compile().length, 100*n)

    def test_validation(self):
        for n, gates in ((0, ()), (1, ((1,),)), (3, ((0, 0),)), (3, ((),))):
            with self.assertRaises(ValueError):
                Circuit(n, gates)
