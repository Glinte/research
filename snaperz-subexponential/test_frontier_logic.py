from itertools import product
import unittest

from frontier_logic import compile_permutation, counting_circuit


def bits(x, n):
    return tuple(x >> i & 1 for i in range(n))


class LogicTests(unittest.TestCase):
    def test_synthesis(self):
        for n in range(1, 5):
            def transform(logic, x, backwards):
                return logic.bounded_step(x[:n], x[n:], backwards)+x[n:]

            circuit = compile_permutation(2*n, transform)
            padding = (0,)*(circuit.wires-2*n)
            for x, y in product(range(2**n), repeat=2):
                run = circuit.apply(bits(x, n)+bits(y, n)+padding)
                target = x if x > y else (x+1) % (y+1)
                self.assertEqual(run, bits(target, n)+bits(y, n)+padding)

    def test_counting(self):
        for n, cnf in ((1, ()), (2, ((),)), (2, ((1,), (-1,))),
                       (3, ((1, -2), (2, 3), (3, 1))),
                       (6, ((1, 2), (-2, -3, 4), (5, -6)))):
            circuit = counting_circuit(n, cnf)
            x = start = (0,)*circuit.wires
            count = 0
            for assignment in product((False, True), repeat=n):
                count += all(any(assignment[abs(i)-1] == (i > 0) for i in row) for row in cnf)
            for i in range(2**n+count):
                if i:
                    self.assertNotEqual(x, start)
                x = circuit.apply(x)
                self.assertFalse(any(x[n+1:]))
            self.assertEqual(x, start)
