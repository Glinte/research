from math import comb
import unittest

from facilitated_sweep import dyck, turn
from prime_queue import count, deadline, emit, singleton, terminal
from snaperz import reference_count, states, sweep


class PrimeQueueTests(unittest.TestCase):
    def test_tape(self):
        for n in range(2, 9):
            words = {dyck(x) for x in states(n)}
            for x in states(n):
                y, k = emit(x)
                tape = dyck(x)
                for _ in range(2 * k - 1):
                    tape = turn(tape)
                    self.assertNotIn(tape, words)
                self.assertEqual(turn(tape), dyck(y))

    def test_deadlines(self):
        for n in range(2, 11):
            for x in states(n):
                w = 0
                y = x
                while y[0] != 1:
                    y, dt = emit(y)
                    w += dt
                self.assertEqual(w, deadline(x))

    def test_total(self):
        for n in range(2, 12):
            values = list(states(n - 1))
            table = [singleton(v) for v in values]
            self.assertEqual(set(values), {w for w, _ in table})
            self.assertEqual(sum(dt for _, dt in table), comb(2 * n - 1, n))
            self.assertEqual(max(dt for _, dt in table), n * n - 1)
            self.assertEqual(singleton((n - 1,) + (0,) * (n - 2)),
                             ((1,) * (n - 1), n * n - 1))
            self.assertLessEqual(max(singleton(v, True)[1] for v in values), n)

    def test_terminal(self):
        for n in range(2, 11):
            for v in states(n - 1):
                y = sweep(v + (1,))
                q = 1
                while not y[-1]:
                    y = sweep(y)
                    q += 1
                self.assertEqual(terminal(v)[:2], (y[:-1], q))

    def test_canonical(self):
        for n in range(1, 28):
            self.assertEqual(count(n), reference_count(n))


if __name__ == '__main__':
    unittest.main()
