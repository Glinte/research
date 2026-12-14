import unittest

from arithmetic_return_family import inverse_sweep
from eroding_prefix import ErasureClassifier
from frontier_retention import triangle, untriangle
from frontier_rotation import carry
from local_score_obstruction import sector
from mass_kernel_carrier import language
from prime_slices import unpack
from reverse_erasure import reverse_step
from snaperz import reference_count, states
from terminal_release import (
    birth, frame, full_source, gap, packed, record, release, source, unframe,
)


def literal(x):
    first = len(unpack(x)[1])
    k = 0
    while True:
        y = inverse_sweep(x)
        k += 1
        size = len(unpack(y)[1])
        if size < first:
            return y, k
        if not size:
            raise AssertionError("no nontrivial last prime")
        x, first = y, size


def head_run(x):
    return next((i for i, a in enumerate(x) if not a), len(x))


def doubled(x):
    return tuple(d for a in x for d in (2*a, 0))


class ReleaseTest(unittest.TestCase):
    def test_frame(self):
        for n in range(2, 9):
            for v in states(n):
                a, b, t = frame(v)
                self.assertEqual(unframe(a, b, t), v)
                self.assertEqual(b, head_run(v[1:]))
                self.assertEqual(untriangle(v), (a,) + carry(b, t))
                y = inverse_sweep(v)
                if not b:
                    self.assertEqual(untriangle(y[1:]), (a-1,) + t)
                else:
                    self.assertEqual(frame(y), (a+1, b-1, t))
                    for q in range(1, 5):
                        self.assertEqual(frame((1,)*q + y),
                                         (1, b+q-1, (0,)*(q-1) + (a,) + t))

    def test_first_decrease(self):
        for n in range(2, 10):
            for x in states(n):
                u, v = unpack(x)
                if v:
                    r = release(u, v)
                elif x[-2] == 1:
                    r = birth(x[:-2])
                    self.assertEqual(r.ticks, len(r.inner)+2)
                    z = x[:-2]
                    d = 0
                    for bit in record(r.inner):
                        self.assertGreaterEqual(d, 0)
                        self.assertEqual(bit, int(bool(z and z[-1])))
                        z = reverse_step(z)
                        d += 2*bit-1
                    self.assertEqual(d, -1)
                    if sector(x) == 0:
                        t = untriangle(r.inner)
                        self.assertEqual(t, doubled(tuple(a//2 for a in t[::2])))
                else:
                    continue
                self.assertEqual((r.state, r.ticks), literal(x))
                self.assertEqual((r.left, r.inner), unpack(r.state))

    def test_sources(self):
        erasure = ErasureClassifier()
        for paired, counts in ((False, [1, 1, 2, 5, 13, 34, 88, 220]),
                               (True, [1, 1, 2, 4, 10, 23])):
            for i, count in enumerate(counts):
                total = 0
                for y in states(i):
                    v = triangle(doubled(y)) if paired else y
                    x = source(v, paired=paired)
                    b = record(v)[::2] if paired else record(v)
                    self.assertEqual(x is not None, b[::-1] in language(2*i+1, paired))
                    if x is None:
                        continue
                    total += 1
                    self.assertEqual(x[-2:], (1, 1))
                    self.assertEqual(birth(x[:-2]).inner, v)
                    self.assertLessEqual(len(x), 2*len(v)+3+int(paired))
                    self.assertEqual(erasure.classify(x)[0], 0)
                    if paired:
                        self.assertEqual(sector(x), 0)
                self.assertEqual(total, count)
        self.assertIsNone(source((1,), paired=True))
        self.assertIsNone(source((1, 1), paired=True))
        self.assertIsNone(source((1, 3, 0, 0)))

    def test_gap(self):
        for n in range(1, 11):
            for u in states(n-1):
                x = u + (1,)
                y = inverse_sweep(x)
                t = 1
                while not y[-1]:
                    y = inverse_sweep(y)
                    t += 1
                self.assertEqual(gap(x), (y, t))
                if u and u[-1]:
                    self.assertLessEqual(birth(u[:-1]).lower_bound, t)
        for n in range(1, 22):
            self.assertEqual(packed(n), reference_count(n))

    def test_exponential_family(self):
        for paired in (False, True):
            for m in range(1, 17):
                inner = set()
                n = (1+int(paired))*m + 2
                size = 1 << ((m-1)//2)
                for i in range(size):
                    x = full_source(m, i, paired=paired)
                    if paired:
                        self.assertEqual(sector(x), 0)
                    r = birth(x[:-2])
                    self.assertEqual((len(x), r.left, r.ticks), (n, (1,), n))
                    inner.add(r.inner)
                self.assertEqual(len(inner), size)

    def test_errors(self):
        for f, args in ((birth, ((2,),)), (release, ((), ())),
                        (gap, ((2, 0),)), (packed, (0,)),
                        (frame, ((1,),)), (unframe, (1, 0, ())),
                        (record, ((0,),)), (full_source, (0, 0)),
                        (full_source, (5, 4))):
            with self.assertRaises(ValueError):
                f(*args)
