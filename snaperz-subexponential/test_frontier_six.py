from itertools import product
import unittest

from frontier_circuit import Circuit
from frontier_six import clock, compile_six, increment


class SixTests(unittest.TestCase):
    def test_instruction_circuits(self):
        for n, gates in ((1, ()), (1, ((0,),)), (2, ((1, 0),)),
                         (3, ((0, 1, 2),)), (3, ((2, 0, 1),)),
                         (3, ((2,), (1, 0), (0, 1, 2), (0,)))):
            circuit = Circuit(n, gates)
            program = compile_six(circuit)
            self.assertEqual(program.width, clock(circuit).width)
            for data in product(range(2), repeat=n):
                initial = state = program.configuration(data)
                for i in range(program.length):
                    if i:
                        self.assertNotEqual(state, initial)
                    state = program.turn(state)
                self.assertEqual(state, program.configuration(circuit.apply(data)))

    def test_balance(self):
        program = compile_six(increment(2))
        length = mass = 0
        for unit, copies in program.code_parts((0, 0, 0)):
            self.assertGreater(copies, 0)
            length += copies*len(unit)
            mass += copies*sum(unit)
            self.assertGreaterEqual(mass+1, length)
        self.assertEqual((length+1, mass+2), (program.width, program.width))

    def test_increment(self):
        for n in range(1, 10):
            circuit = increment(n)
            initial = state = (0,)*circuit.wires
            for i in range(2**n):
                self.assertEqual(sum(v << j for j, v in enumerate(state[::2])), i)
                self.assertEqual(sum(state[1::2]), 0)
                state = circuit.apply(state)
            self.assertEqual(initial, state)
        for n in (1, 2, 3, 10, 100):
            timing = clock(increment(n))
            if n >= 2:
                self.assertEqual(timing.length, 583*n-470)
                self.assertEqual(timing.scans, 215485460*n-172773312)
                self.assertEqual(timing.mass, 16464*n-13199)
                self.assertEqual(timing.width, 117008621244*n-93815922150)
            self.assertEqual(timing.counts(2**n).period, 2**n*timing.period_factor)
