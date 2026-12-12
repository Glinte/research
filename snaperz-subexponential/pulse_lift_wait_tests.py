import unittest
from itertools import product

from arithmetic_return_family import inverse_sweep
from pulse_lift_register import Register
from pulse_lift_wait import commands, driver, residual_block, witness
from snaperz import sweep


class WaitTests(unittest.TestCase):
    def test_driver(self):
        for r in range(1, 5):
            for word in product((1, 2, 4), repeat=r):
                x = driver(word)
                for t, letter in enumerate(''.join('P'*k+'ZD' for k in word)+'P'):
                    y = sweep(x)
                    self.assertEqual('ZDP'[min(2, y[-1])], letter)
                    # Always supply a positive pull from the simulated right.
                    x = y[:-1]+(y[-1]+{'P': -1, 'Z': 0, 'D': 1+t % 4}[letter],)

    def test_passage_of_an_increment(self):
        for n in range(1, 7):
            for x in product(range(4), repeat=n):
                w = Register.encode(x)
                if not w.positive:
                    continue
                z = inverse_sweep(x)
                y = sweep(sweep((z[0]+1,)+z[1:]))
                v = Register.encode(y)
                self.assertEqual(len(w.positive), len(v.positive))
                self.assertEqual(w.positive[:-1], v.positive[:-1])

    def test_induced_blocks(self):
        for m in range(2, 5):
            for tail in product(range(1, 4), repeat=m-1):
                for residue in ((), (0,), (0, 0), (0, 1, 0, 3)):
                    for h in range(3, 10):
                        w = (h,)+tail
                        x = Register(w, residue).decode()
                        if h >= 5:
                            y, hit = residual_block(x, 2)
                            self.assertEqual(hit, (0,)*4)
                            v = Register.encode(y)
                            self.assertEqual(v.positive[:-1], (h-4,)+tail[:-1])
                            self.assertEqual(len(v.positive), len(w))
                        for k in (3, 4, 8):
                            y, hit = residual_block(x, k)
                            self.assertEqual(hit, (h+1,)*(k-2)+(h, h-1, h-2, 0))
                            v = Register.encode(y)
                            self.assertEqual(v.positive[:-1], tail)
                            self.assertEqual(len(v.positive), len(w))

    def test_ordinary_wait(self):
        for r in range(1, 5):
            bits = list(product((0, 1), repeat=r))
            extra = 10 if r == 2 else 0
            for b in bits:
                columns = tuple(witness(bits[0], b, j, extra).right for j in range(3))
                for a in bits:
                    row = driver(commands(a), extra)
                    times = []
                    for j in range(3):
                        q = witness(a, b, j, extra)
                        self.assertEqual((q.left, q.right), (row, columns[j]))
                        self.assertEqual((len(row), sum(row)), (14*r+37, 33*r+64+extra))
                        x = q.left+q.right
                        self.assertEqual(len(x), 49*r+80+extra)
                        self.assertEqual(sum(x), len(x))
                        self.assertEqual(x[1:17], (0,)*16)
                        slack = 0
                        for c in x:
                            slack += c-1
                            self.assertGreaterEqual(slack, 0)
                        hits = q.observed()
                        self.assertEqual(hits, q.hits)
                        times.append(hits[0])
                    d = int(all(not (u*v) for u, v in zip(a, b)))
                    self.assertEqual(3*(times[1]-times[0])-(times[2]-times[0]), d)
                    self.assertEqual((times[1] % 2)-(times[0] % 2), d)

    def test_validation(self):
        with self.assertRaises(ValueError):
            witness((1,), ())
        with self.assertRaises(ValueError):
            witness((1,), (1,), 3)
        with self.assertRaises(ValueError):
            witness((1,), (1,), extra=-1)
        with self.assertRaises(ValueError):
            residual_block((4,), 1)


if __name__ == '__main__':
    unittest.main()
