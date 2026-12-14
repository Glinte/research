"""Finite word checks for activation-martingale.md."""

from collections import Counter
from fractions import Fraction
from math import inf
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from peak_gap_moments import ring_activation


def words(cost):
    """Compositions of the cost into positive integers, minus one per part."""
    if not cost:
        yield ()
    for j in range(cost):
        for tail in words(cost-1-j):
            yield (j,)+tail


def first_times(x):
    times = [inf]*len(x)
    row = x
    h = 0
    while True:
        for i, a in enumerate(row):
            if a and times[i] == inf:
                times[i] = h
        if inf not in times:
            break
        row = inverse_sweep(row)
        if row == x:
            break
        h += 1
    return tuple(times)


def cost(x):
    return sum(x)+len(x)


def degree(x):
    return 1+sum(x)-len(x)


class ActivationMartingaleTest(TestCase):
    cap = 13

    @classmethod
    def setUpClass(cls):
        cls.times = {x: first_times(x) for k in range(1, cls.cap+1)
                     for x in words(k)}

    def test_extensions(self):
        previous = set()
        for h in range(6):
            current = {x for x, t in self.times.items()
                       if max(t[:-1], default=0) <= h < t[-1]}
            if h:
                activated = {x for x in previous if self.times[x][-1] == h}
                choices = previous-activated
                for u in activated:
                    self.assertGreaterEqual(degree(u), 1)
                    for v in current:
                        if cost(u)+cost(v) > self.cap:
                            continue
                        self.assertNotIn(u+v, choices)
                        self.assertEqual(degree(u+v), degree(u)-1+degree(v))
                        choices.add(u+v)
                self.assertEqual(choices, current)
            previous = current

    def test_gap_multiplier(self):
        for d in range(100):
            self.assertEqual(sum(Fraction(d-l+2, 2**(l+1))
                                 for l in range(1, d+1)), Fraction(d, 2))

    def test_cost_series(self):
        # Use t^(width+mass) in place of the critical probability.
        # B counts all covered rings, weighted by s^excess / width.
        # The stopping series is s+(t-s+s*t^2/(1-st))*exp(B).
        for s in (1, 2, 3):
            b = Counter()
            stop = Counter()
            for x, times in self.times.items():
                if times[-1] == inf and inf not in times[:-1]:
                    stop[cost(x)] += s**degree(x)
                if degree(x) >= 1 and ring_activation(x):
                    b[cost(x)] += Fraction(s**(degree(x)-1), len(x))
            e = [Fraction(1)]
            for k in range(1, self.cap+1):
                e.append(sum(j*b[j]*e[k-j] for j in range(1, k+1))/k)
                value = e[k-1]-s*e[k]+sum(
                    s**(j-1)*e[k-j] for j in range(2, k+1))
                self.assertEqual(stop[k], value)
