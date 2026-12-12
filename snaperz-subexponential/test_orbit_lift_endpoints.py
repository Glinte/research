from itertools import product
from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from controlled_peak import positions
from crossing_duality import retiming_word
from defect_front import front
from facilitated_sweep import layers, scheduled
from orbit_lift_endpoints import (
    certificate, certified_foreign, endpoint, idle_source, local_deadlines,
    suffix, unretime,
)
from resume_layers import retime
from snaperz import states, sweep


class ReflectionEndpoints(unittest.TestCase):
    def test_local_certificate(self):
        self.assertEqual(certificate(), (765, 8))
        rng = Random(31)
        for k in (8, 29, 100):
            for tail in ((), (0,), (1,)):
                bits = [rng.randrange(2) for _ in range(k)]
                self.assertNotIn(None, local_deadlines(idle_source(bits, tail)))

    def test_independent_retiming(self):
        for r in range(2, 10, 2):
            u, v = layers(r)
            for x in states(r):
                z = retime(x)
                self.assertEqual(retime(sweep(x)), scheduled(scheduled(z, u), v))
                y = x
                for _ in range(r//2):
                    y = sweep(y)
                self.assertEqual(unretime(z), y)
                self.assertEqual(scheduled(z, v) == z, sweep(retiming_word(y)) == y)

    def test_suffix_and_endpoint(self):
        for k in range(5):
            answers = set()
            for bits in product(range(2), repeat=k):
                for tail in ((), (0,), (1,)):
                    z = suffix(bits, tail)
                    self.assertIsNone(front(z))
                    self.assertEqual(z[0] % 2, 0)
                    self.assertEqual(z[-1], 0)
                    self.assertEqual(sweep(retiming_word(z)), z)
                    r = len(z)
                    n = max(2*r+2, 18+r)
                    h = n-r
                    x = endpoint(n, bits, tail)
                    self.assertNotIn(x, answers)
                    answers.add(x)
                    self.assertIsNone(front(x))
                    self.assertEqual(x[:h], (h,)+(0,)*(h-1))
                    # The erasure criterion is exact. Check all rank contacts
                    # directly on the full word in the known time window.
                    y = x
                    for _ in range(r//2):
                        y = inverse_sweep(y)
                    self.assertEqual(y[-1], tail == (0,))
                    untouched = set(range(n))
                    for _ in range(h+r//2):
                        for i, site in enumerate(positions(y)):
                            if site == i:
                                untouched.discard(i)
                        y = sweep(y)
                    self.assertFalse(untouched)

    def test_canonical_laps(self):
        for n in range(26, 43, 2):
            root = (n,)+(0,)*(n-1)
            phase, x = {}, root
            while x not in phase:
                phase[x] = len(phase)
                x = sweep(x)
            p = len(phase)
            epsilon = sum(z[-1] for z in phase) % 2
            matches = []
            for k in range((n-18)//16+1):
                for bits in product(range(2), repeat=k):
                    if n >= max(28+8*k, 22+16*k):
                        self.assertNotIn(certified_foreign(n, bits, epsilon), phase)
                    for tail in ((), (0,), (1,)):
                        r = 8*(k+1)+2*len(tail)
                        if n < max(18+r, 2*r+2):
                            continue
                        x = endpoint(n, bits, tail)
                        if x in phase:
                            matches.append(x)
                            self.assertEqual(2*phase[x], p+r)
                            self.assertEqual(epsilon, tail == (0,))
            self.assertLessEqual(len(matches), 1)

    def test_guards(self):
        with self.assertRaises(ValueError):
            endpoint(31, ())
        with self.assertRaises(ValueError):
            endpoint(32, (1,))
        with self.assertRaises(ValueError):
            idle_source((2,))
        with self.assertRaises(ValueError):
            idle_source((), (0, 0))
        with self.assertRaises(ValueError):
            certified_foreign(100, (0,), 2)
        with self.assertRaises(ValueError):
            unretime((1,))
