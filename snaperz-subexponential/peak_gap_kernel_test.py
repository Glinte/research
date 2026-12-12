"""Run with python -m unittest peak_gap_kernel_test."""

from unittest import TestCase

from crossing_duality import retiming_word
from peak_gap_kernel import (EXPONENTS, KernelLap, decode, diagonal,
                             kernel_lap, reflect, tail_reflect, ternary_portal)
from peak_gap_portal import portal
from peak_gap_portal_test import orbit
from snaperz import sweep


class KernelTest(TestCase):
    def test_polygon(self):
        for h in range(5, 21):
            for i in range(h - 2):
                for j in range(i + 2, h - (i == 0)):
                    edge = i, j
                    x = decode(h, edge)
                    self.assertEqual(diagonal(x), edge)
                    self.assertEqual(diagonal(sweep(x)),
                                     tuple(sorted((v-1) % h for v in edge)))
                    self.assertEqual(diagonal(retiming_word(x)), reflect(h, 0, edge))
                    w = x[1:]
                    for d in range(5):
                        self.assertEqual(diagonal(x[:1] + retiming_word(w)),
                                         tail_reflect(h, d, edge))
                        w = sweep(w)

    def test_ternary(self):
        for h in range(5, 30):
            for q in range(h):
                for d in range(2*h):
                    root, target = (h-3, h-1), (1, h-1)
                    x = root
                    while True:
                        x = tail_reflect(h, d, reflect(h, q, x))
                        if x in (target, root):
                            break
                    self.assertEqual(x == target, ternary_portal(h, d, q))

    def test_kernels(self):
        for k in EXPONENTS:
            for s in (2, 3):
                for b in (*range(1, 60), 86, 144, 213, 429, 430, 434, 435, 436):
                    w, m = k+s, k+s+b-1
                    target = portal(w, m)
                    period = returns = 0
                    present = False
                    for x in orbit(w, m):
                        period += 1
                        returns += x[0] > k and not any(x[1:k+1])
                        present |= x == target
                    self.assertEqual(kernel_lap(k, s, b),
                                     KernelLap(period, present, returns))
                self.assertLessEqual(kernel_lap(k, s, 10**200).returns, 4)
        self.assertEqual(kernel_lap(16, 3, 429), KernelLap(4059, False, 6))
        self.assertEqual(kernel_lap(8, 3, 9), KernelLap(171, False, 5))
