import unittest
from itertools import product
from random import Random

from divider_order import lap as direct
from divider_order import pulses
from divider_pairs import (
    _potential,
    compress,
    expand,
    fully_paired,
    jump,
    lap,
    physical,
    strip,
    visits,
)
from frontier_divider import advance, retreat, state
from snaperz import sweep


def forward(z, q):
    return tuple((b-(j == 0 or z[j-1] == q-1)) % q for j, b in enumerate(z))


class PairTests(unittest.TestCase):
    def test_domain(self):
        for q, size in [(2, 8), (3, 6), (4, 6), (5, 5)]:
            for n in range(1, size+1):
                count = 0
                for z in product(range(q), repeat=n):
                    w = compress(z, q)
                    if w is None:
                        continue
                    self.assertEqual(w.state(), z)
                    a = compress(forward(z, q), q)
                    self.assertEqual(a.labels, w.labels)
                    self.assertEqual(a.phase, (w.phase+1) % q)
                    y = w.digits
                    self.assertEqual(a.digits, forward(y, q) if w.phase == q-1 else y)
                    while y:
                        w = compress(y, q)
                        if w is None:
                            break
                        y = w.digits
                    count += not y
                c, p = fully_paired(n, q)
                self.assertEqual(count, c*p)

    def test_counts(self):
        rng = Random(944)
        for _ in range(150):
            n = rng.randrange(8)
            z = tuple(rng.randrange(4) for _ in range(n))
            for _ in range(2):
                labels = (0,)+tuple(rng.randrange(3) for _ in range(len(z)-1))
                if z and rng.randrange(2):
                    labels += rng.randrange(4),
                z = expand(z, labels, rng.randrange(4))
            chain, core = strip(z)
            p, word = list(pulses(core))[-1]
            m, result = list(pulses(z))[-1]
            self.assertEqual(lap(z), direct(z))
            old = None
            for t in range(-173, 357):
                val, b = _potential(chain, p, word, t)
                self.assertEqual(b, result >> (t % m) & 1)
                if old:
                    self.assertEqual(old[0]+old[1], val)
                old = val, b

    def test_times(self):
        rng = Random(561)
        for n in (0, 1, 3, 8, 11, 45, 193):
            z = tuple(rng.randrange(4) for _ in range(min(n, 6)))
            while len(z) < n:
                labels = (0,)+tuple(rng.randrange(3) for _ in range(len(z)-1))+(3,)
                z = expand(z, labels, rng.randrange(4))
            a = lap(z)
            self.assertEqual(state(z), physical(z, 0))
            for t in (-219, 0, rng.getrandbits(400)):
                y = jump(z, t)
                self.assertEqual(advance(y), jump(z, t-1))
                self.assertEqual(retreat(y), jump(z, t+1))
                self.assertEqual(sweep(physical(z, t)), physical(z, t+1))
                self.assertEqual(visits(z, t, t+1), physical(z, t)[-1])
                self.assertEqual(visits(z, t, t+a.period*2**100), a.visits*2**100)

    def test_domain_errors(self):
        self.assertIsNone(compress((2, 1, 3, 1)))
        for args in [((0,), ()), ((2,), (1,)), ((0, 1), (0, 3)), ((), (3,))]:
            with self.assertRaises(ValueError):
                expand(*args)


if __name__ == '__main__':
    unittest.main()
