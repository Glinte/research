import unittest
from itertools import product

from facilitated_sweep import dyck, turn as tape_turn
from snaperz import reference_count, states, sweep
from sparse_register import count, lift, project, turn


class RegisterTests(unittest.TestCase):
    def test_intertwining(self):
        for size in range(3, 12):
            for tape in product((0, 1), repeat=size):
                s = sum(tape) % 2
                target = tuple(map(int, tape_turn(''.join(map(str, tape)))))
                for first in range(2):
                    z = lift(tape, first)
                    self.assertEqual(project(z, s), tape)
                    self.assertEqual(project(turn(z, s), s), target)

    def test_emissions(self):
        for n in range(1, 9):
            for x in states(n):
                y = sweep(x)
                for first in range(2):
                    z = lift(tuple(map(int, dyck(x) + '0')), first)
                    bits = ''
                    for _ in range(2 * n + 1):
                        bits += str(z[-2] ^ z[-1])
                        z = turn(z, n % 2)
                    self.assertEqual(bits, dyck(y) + '0')
                    self.assertEqual(project(z, n % 2), tuple(map(int, bits)))

    def test_period(self):
        for n in range(1, 22):
            ref = reference_count(n)
            self.assertEqual(count(n), ref)
            origin = z = lift((1,) * n + (0,) * (n + 1))
            p = ref['period']
            for j in range((2 * n + 1) * p * (1 + n * p % 2)):
                if j:
                    self.assertNotEqual(z, origin)
                z = turn(z, n % 2)
            self.assertEqual(z, origin)


if __name__ == '__main__':
    unittest.main()
