from itertools import combinations
from math import gcd
from random import Random
import unittest

from frontier_contacts import Contact, guard, passage, sparse
from frontier_rotation import _visits, decode, step
from snaperz import sweep


def literal(w, limit):
    y = w
    visits = elapsed = 0
    for t in range(1, limit+1):
        visits += _visits(y)
        elapsed += y[0]+2
        y = step(y)
        if y == w:
            break
    return y, t, elapsed, visits


def patterns(m):
    for i in range(2, m+1):
        for low in (1, 2):
            yield Contact(i, low, "front")
            if i < m:
                yield Contact(i, low, "right")


class FrontierContactTests(unittest.TestCase):
    def test_many_separated_zeros(self):
        for r in range(4, 17):
            for holes in combinations(range(2, r), 3):
                if min(b-a for a, b in zip(holes, holes[1:])) < 3:
                    continue
                x = tuple(0 if i in holes else 1 if i-1 in holes else i+3
                          for i in range(r))
                solved = sparse(x)
                self.assertIsNotNone(solved)
                self.assertEqual(literal(x, r), (x, solved.section_returns,
                                                  solved.period, solved.terminal_ones))
        self.assertIsNone(sparse((7, 7, 0, 7, 0, 7)))

    def test_events(self):
        rng = Random(23)
        for m in range(2, 15):
            for pattern in patterns(m):
                u = tuple(rng.randrange(20, 200) for _ in range(m))
                x = pattern.code(u)
                v, clock = pattern.event(u)
                length, _ = pattern.spacing(m)
                y, t, actual, _ = literal(x, length)
                self.assertEqual((y, t, actual), (pattern.code(v), length, clock))

    def test_passages(self):
        for m in range(2, 9):
            u = tuple(guard(m)+j+5 for j in range(m))
            for pattern in patterns(m):
                answer = passage(pattern, u)
                length, s = pattern.spacing(m)
                self.assertLessEqual(answer.simulated_returns, length*m//gcd(m, s))
                self.assertEqual(answer.closed, gcd(m, s) == 1 or s == m)
                x = pattern.code(u)
                self.assertEqual(literal(x, answer.returns),
                                 (pattern.code(answer.labels), answer.returns,
                                  answer.elapsed, answer.terminal_ones))

    def test_physical(self):
        u = (72, 81, 69, 74)
        for pattern in patterns(len(u)):
            answer = passage(pattern, u)
            x = (1,) + decode(pattern.code(u))
            y = x
            visits = 0
            for _ in range(answer.elapsed):
                visits += int(y[-1] == 1)
                y = sweep(y)
            self.assertEqual(visits, answer.terminal_ones)
            self.assertEqual(y, (1,) + decode(pattern.code(answer.labels)))

    def test_huge_drifts_and_guard(self):
        u = (10**200,)*8
        seen = set()
        for pattern in patterns(len(u)):
            answer = passage(pattern, u)
            seen.add(answer.closed)
            if not answer.closed:
                self.assertLess(min(answer.labels), guard(len(u)))
                self.assertGreater(answer.returns, 10**198)
                self.assertGreater(answer.elapsed, 10**398)
                self.assertLessEqual(answer.simulated_returns, 72)
        self.assertEqual(seen, {False, True})
        with self.assertRaises(ValueError):
            passage(Contact(2, 1, "right"), (10, 10))

    def test_irreducible_long_passages(self):
        for m in range(4, 17, 2):
            for a in (guard(m), 10**120):
                q = (a-guard(m))//4 + 1
                u = (a,)*m
                answer = passage(Contact(2, 2, "front"), u)
                self.assertFalse(answer.closed)
                self.assertEqual(answer.elapsed, q*(m*a+2*m+8))
                self.assertEqual(answer.returns, q*(3*m//2))
                self.assertEqual(answer.terminal_ones, m*q)
                self.assertEqual(answer.labels, (a-4*q, a+4*q)*(m//2))
