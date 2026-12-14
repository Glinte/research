"""Cross-check a clamped tape against physical erasure and a position sweep."""

from unittest import TestCase

from paired_clamp import erasure_bound, period_bound
from paired_layers import masks, step
from pulse_lift_basins import clamp
from snaperz import sweep


def physical(n):
    x = (n,)+(0,)*(n-1)
    t = 0
    while x:
        x = sweep(x)
        if x[-1]:
            x = x[:-1]
        t += 1
    return t


def diagonal(m, s, steps):
    """Use a long tail, without any resets. Sample the threshold-two diagonal."""
    b = m+s
    last = 2*m+2*steps+2
    tail = 2*last+2
    w = (1 << m)-1 | (((1 << tail)-1) << b)
    schedule = masks(b+tail)
    paths = []
    for r in range(last):
        sites = [i for i in range(b+last) if w >> i & 1]
        paths.append([site-j for j, site in enumerate(sites[:m+3])])
        w = step(w, schedule[(m-1+r) % 2])

    def sample(t, j):
        cap = min(s, 2*j)
        for i in range(cap):
            if paths[m-1+j-i+2*t][j] <= i:
                return i
        return cap

    return [tuple(sample(t, j) for j in range(m+3)) for t in range(steps+1)]


class ErasureBoundTest(TestCase):
    def test_all_proper_cuts(self):
        for m in range(1, 21):
            self.assertEqual(erasure_bound(m, m), 2)
            for s in range(1, 2*m+1):
                k = (s+1)//2
                value = 2*(m-k)+physical(2*k)
                self.assertEqual(period_bound(m, m+s), value)
                self.assertEqual(erasure_bound(m, m+s), value)

    def test_diagonal_and_coalescence(self):
        for m in range(1, 12):
            for s in range(1, 2*m+1):
                k = (s+1)//2
                path = diagonal(m, s, k+4)
                c = max(1, s-1)
                expected = tuple(min(j, c) for j in range(m))
                self.assertEqual(path[0], expected+((s if s > m else c),)*3)
                for x, y in zip(path, path[1:]):
                    self.assertEqual(y, clamp(x, (2,)*(m+2)))
                ref = (*range(k), 2*k)
                for _ in range(k):
                    ref = clamp(ref, (2,)*k)
                self.assertEqual(path[k], ref+(ref[-1],)*(m+2-k))

    def test_large_padding_and_final_jump(self):
        self.assertEqual(erasure_bound(10**30, 10**30+33), 2*10**30+2322)
        self.assertEqual(erasure_bound(25, 75), 2372)
        with self.assertRaises(ValueError):
            erasure_bound(25, 76)
