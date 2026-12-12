import unittest
from itertools import accumulate, product

from height_queue import (
    code,
    insert,
    lift,
    powers,
    project,
    read,
    shift,
    singleton,
    triangular,
)
from queue_cycles import step
from reverse_erasure import dual
from snaperz import states


def heights(x):
    return tuple(s-i for i, s in enumerate(accumulate(x), 1))[::-1]


class HeightQueueTests(unittest.TestCase):
    def test_states(self):
        for m in range(1, 10):
            for x in states(m):
                self.assertEqual(heights(shift(x)), triangular(heights(x)))
                self.assertEqual(read(shift(x)), singleton(read(x)))
                z = x
                for _ in range(m-2):
                    z = shift(z)
                self.assertEqual(z, lift(read(x)))

    def test_streams(self):
        for t in range(1, 11):
            for b in product((0, 1), repeat=t):
                z = lift(b)
                self.assertEqual(shift(z), lift(singleton(b)))
                y = b
                for _ in range(t-1):
                    y = singleton(y)
                self.assertEqual(read(z), y)
                if t >= 2:
                    self.assertEqual(project(z), shift(lift(b[:-1])))

    def test_word_identity(self):
        for n in range(8):
            for b in product((0, 1), repeat=6):
                q = (1,)*n
                c = ()
                for a in b:
                    r, q = step(q, a)
                    c += (r,)
                z = code(b)
                for _ in q:
                    z = insert(z)
                self.assertEqual(z, dual(q)+code(c))

    def test_sharp(self):
        for m in range(3, 39):
            x = (m,)+(0,)*(m-1)
            y = (m-1,)+(0,)*(m-3)+(1, 0)
            self.assertEqual(read(x), (0,)*(m-1))
            self.assertEqual(read(x), read(y))
            for _ in range(m-3):
                x, y = shift(x), shift(y)
            self.assertEqual((x[:3], y[:3]), ((3, 0, 0), (2, 1, 0)))
            self.assertEqual(shift(x), shift(y))

    def test_powers(self):
        for t in (0, 1, 7, 18, 30, 65):
            b = tuple((j*j+1) % 13 < 5 for j in range(t))
            for n in (0, 1, 12, 47, 300, 10**80+101):
                seen = {}
                path = []
                z = b
                while z not in seen:
                    seen[z] = len(path)
                    path.append(z)
                    z = singleton(z)
                k = seen[z]
                j = n if n < k else k+(n-k) % (len(path)-k)
                self.assertEqual(powers(b, n), path[j])
