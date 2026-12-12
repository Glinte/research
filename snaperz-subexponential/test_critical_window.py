from collections import Counter
from itertools import accumulate
from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from critical_shift import WORDS, encode
from critical_window import (
    certificate, geometry, inverse_wait, minimum_width, witness,
)
from snaperz import states, sweep


class WindowTests(unittest.TestCase):
    def test_deadlines(self):
        counts = certificate()
        self.assertEqual(counts, Counter(dict(enumerate(
            [56, 20, 8, 8, 8, 8, 7, 5, 4, 4, 4, 2]))))
        self.assertEqual(sum(counts.values()), 134)
        self.assertIsNone(inverse_wait((1, 2, 1, 0)))
        rng = Random(134)
        for groups in (1, 2, 10):
            data = encode(tuple(rng.randrange(2) for _ in range(groups*11)))
            for head in ((), (17,)+(0,)*16):
                x = head+data
                for i, h in enumerate(accumulate(a-1 for a in x), 1):
                    if h == 0 and i > len(head):
                        y = x[:i]
                        for t in range(12):
                            if y[-1]:
                                break
                            y = inverse_sweep(y)
                        self.assertEqual(y[-1], 1)
                        self.assertEqual(inverse_wait(((0,)*12+x[:i])[-12:]), t)

    def test_local_event_timer(self):
        for size in range(7):
            for x in states(size):
                for k in range(1, 9):
                    y = x+(1,)*(k+1)
                    for _ in range(k):
                        y = inverse_sweep(y)
                        self.assertEqual(y[-1], 0)

    def test_residual_translation(self):
        starts = list(accumulate((len(u) for u, v in WORDS), initial=0))

        def offset(t):
            q, j = divmod(-4*t, 11)
            return starts[j]+57*q+21*t

        self.assertEqual(list(map(offset, range(11))), [0, 1, 2, 2, 3, 3, 3, 3, 3, 3, 3])

    def test_windows(self):
        rng = Random(57)
        for k, event, section in ((209, False, 16), (210, True, 17),
                                  (417, False, 32), (512, True, 18)):
            groups = geometry(k)[1]
            n = minimum_width(k, event, section)+2
            data = [(0,)*(11*groups), (1,)*(11*groups)]
            data.append(tuple(rng.randrange(2) for _ in range(11*groups)))
            examples = [witness(k, bits, n, event, section) for bits in data]
            self.assertEqual(len({x[c:] for x, y, c in examples}), 1)
            self.assertEqual(len({y[:c] for x, y, c in examples}), 1)
            self.assertEqual(len({x[:c] for x, y, c in examples}), 3)
            self.assertEqual(len({y[c:] for x, y, c in examples}), 3)
            for x, y, c in examples:
                self.assertEqual(len(x), n)
                self.assertEqual(x[:section+1], (section+1,)+(0,)*section)
                self.assertEqual(sum(x[:c]), c)
                for _ in range(k):
                    if event:
                        self.assertEqual(y[-1], 0)
                    y = sweep(y)
                self.assertEqual(y, x)
                if event:
                    self.assertEqual(x[-1], 1)

    def test_guards(self):
        for k in (208, 0, 209.0):
            with self.assertRaises(ValueError):
                geometry(k)
        for kw in (dict(section=15), dict(n=9), dict(n=587, event=True)):
            with self.assertRaises(ValueError):
                witness(209, (0,)*11, **kw)
        with self.assertRaises(ValueError):
            witness(209, (1,)*10)
