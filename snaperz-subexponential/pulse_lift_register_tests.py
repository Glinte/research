import unittest
from itertools import product

from arithmetic_return_family import inverse_sweep
from pulse_lift_register import Register, batch, decode_zero_end, literal, pushes
from snaperz import sweep


def words(symbols, size):
    for i in range(size+1):
        yield from product(symbols, repeat=i)


class RegisterTests(unittest.TestCase):
    def test_pushes(self):
        for x in words(range(3), 5):
            y = (0,)+x
            for k in range(10):
                self.assertEqual(pushes(x, k), y)
                y = sweep((1+y[0],)+y[1:])

    def test_block(self):
        for x in words(range(4), 5):
            a = Register.encode(x)
            self.assertEqual(a.decode(), x)
            self.assertEqual(sum(a.positive)+sum(a.residual), sum(x))
            for k in range(1, 8):
                y, p = literal(x, k)
                b, q = a.step(k)
                self.assertEqual(b, Register.encode(y))
                self.assertEqual(len(b.positive), len(a.positive))
                self.assertEqual(p, q)
                self.assertEqual(sum(x)+k, sum(y)+p)

    def test_batch(self):
        for word in words((1, 2), 4):
            if not word:
                continue
            for x in words(range(3), 4):
                z, s = x, 0
                for times in range(4):
                    y, pulls, costs = batch(x, word, times)
                    self.assertEqual((y, pulls), (z, s))
                    self.assertLessEqual(len(costs), 2)
                    for width, mass, target, spent in costs:
                        self.assertLess(width, len(x))
                        self.assertLessEqual(spent, target)
                    for k in word:
                        z, p = literal(z, k)
                        s += p

    def test_binary_counts(self):
        n = 2**500
        a = Register((1, 2, 4), ())
        self.assertEqual(a.step(n), (Register((2, 4, n), ()), 1))
        self.assertEqual(pushes((4, 3), n), (5, 4, n-2))
        end, total, calls = batch(a.decode(), (1, 1, 2, 2), n)
        self.assertEqual(end, Register((1, 2, 2), ()).decode())
        self.assertEqual(total, 6*n+2)
        self.assertEqual(calls, [])
        z = (0, 0, 2, 0, 0)
        end, total, calls = batch(z, (2,), n)
        self.assertEqual(total, 2*n)
        self.assertEqual(len(calls), 2)
        self.assertLess(calls[-1][-1], 12)
        self.assertEqual(end, batch(z, (2,), 1+(n-1) % 60)[0])

    def test_zero_end(self):
        for w in words((1, 2, 3, 5), 7):
            x = decode_zero_end(w)
            self.assertEqual(x, Register(w, (0,)).decode())
        for w in words((1, 2), 9):
            x = decode_zero_end(w)
            self.assertLessEqual(x[-1], 1)
            y = (4, 0, 3, 1)
            decoded = Register(w, (0, 0)+y).decode()
            for _ in w:
                y = inverse_sweep(y)
            self.assertEqual(decoded, x+(0,)+y)

    def test_separator_at_each_gate(self):
        for w in words((1, 2), 8):
            left = (0,)+decode_zero_end(w)+(0,)
            for k in (1, 2):
                tail = (5, 0, 0, 3, 0)
                x = left+tail
                for letter in 'P'*k+'ZD':
                    head = {'P': x[0]+1, 'Z': x[0], 'D': 0}[letter]
                    x = sweep((head,)+x[1:])
                    tail = sweep(tail)
                    self.assertEqual(x[len(left)-1:], (0,)+tail)
                new = (w+(k,))[1:]
                self.assertEqual(x, (0,)+decode_zero_end(new)+(0,)+tail)

    def test_validation(self):
        with self.assertRaises(ValueError):
            batch((0,), (), 1)
        with self.assertRaises(ValueError):
            batch((), (1, 3))
        with self.assertRaises(ValueError):
            Register((), ()).step(0)
        with self.assertRaises(ValueError):
            decode_zero_end((1, 0, 2))


if __name__ == '__main__':
    unittest.main()
