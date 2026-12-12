import json
from pathlib import Path
import unittest

from arithmetic_return_family import inverse_sweep
from prime_slices import prime, unpack
from snaperz import states
from tail_clock import (
    actions, append_inverse, collapse, evaluate, inverse_cut,
    long_family, remaining, run,
)


def advance(z, t):
    for _ in range(t):
        z = inverse_sweep(z)
    return z


class TailClockTests(unittest.TestCase):
    def test_inverse_cut(self):
        for n in range(2, 10):
            for y in states(n):
                if y[-1]:
                    continue
                x, v = unpack(y)
                u, w, penalty = inverse_cut(x, v)
                self.assertEqual(inverse_sweep(y), u+prime(w))
                self.assertEqual(remaining(w), remaining(v)-1+penalty)

    def test_queue(self):
        for n in range(9):
            for b in states(n):
                z = list(actions(b))
                self.assertEqual(len(z), 2*n)
                self.assertEqual(sum(z), n)
                h = 0
                for d in z:
                    h += 1-2*d
                    self.assertGreaterEqual(h, 0)
                for k in (1, 3):
                    v = (k,)+b+(0,)*(k-1)
                    for d in z+[True]*k:
                        w = inverse_sweep(v)
                        self.assertEqual(d, w[0] == 1)
                        v = w[int(d):]
                    self.assertEqual(v, ())

    def test_all_short(self):
        for n in range(2, 12):
            for l in range(2, n+1):
                for u in states(n-l):
                    y = u+(1,)*l
                    z = collapse(u, l)
                    self.assertEqual(z.state(), advance(y, l-1))
                    c = evaluate(u, l)
                    self.assertLessEqual(c.width, n-2)
                    x = y
                    for i in range(1, c.lower+1):
                        x = inverse_sweep(x)
                        if x[-1]:
                            self.assertEqual(i, c.lower)
                    if c.exact:
                        self.assertEqual(x[-1], 1)
                        self.assertEqual(c.endpoint(), x)
                    else:
                        self.assertGreaterEqual(c.lower, 3*l+2*len(z.gaps)-1)

    def test_affine_or_delay(self):
        for m in range(7):
            for u in states(m):
                f = long_family(u, 60)
                if f is None:
                    continue
                for l in (f.threshold, f.threshold+2*f.surplus+20):
                    result = evaluate(u, l)
                    self.assertEqual(result.exact, f.surplus == 0)
                    x = u+(1,)*l
                    t = 2*(m+l-1)+f.s-f.surplus
                    if l >= f.s+f.surplus+2:
                        z = advance(x, t)
                        expected = f.cross
                        for _ in range(l-f.s-f.surplus-1):
                            expected = append_inverse(expected)
                        self.assertEqual(expected+(1,)+(0,)*f.surplus, z)
                    self.assertEqual(f.lower(l), result.lower)
                    if not f.surplus:
                        self.assertEqual(t, f.lower(l))
                    for _ in range(f.lower(l)-1):
                        x = inverse_sweep(x)
                        self.assertFalse(x[-1])

    def test_physical_examples(self):
        data = Path(__file__).with_name('results')/'scalar-fibre-audit.json'
        saved = json.loads(data.read_bytes())['normalized_canonical_exceptions']['records']
        results = []
        for record in saved:
            y = tuple(record['target'])
            l = run(y)
            c = evaluate(y[:-l], l)
            self.assertFalse(c.exact)
            results.append((c.base, c.lower))
        self.assertEqual(sorted(results), [(16, 28), (42, 66), (42, 66)])
        for k in range(1, 6):
            self.assertEqual(evaluate((2, 0)*k, 2**500).base, 4*k+2**501-1)
        self.assertEqual(evaluate((5, 1, 0, 0, 0, 0), 2**500).lower, 2**501+20)
        f = long_family((2, 0, 3, 0, 0), 7)
        self.assertEqual((f.s, f.surplus), (7, 3))
        self.assertIsNone(long_family((2, 0, 3, 0, 0), 6))
        self.assertIsNone(long_family((1, 2, 1, 0), 200))
