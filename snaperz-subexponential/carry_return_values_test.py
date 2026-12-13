"""Opening gates, the colex order and the composition formula."""

from math import lcm
import unittest

from carry_return_values import count, gate, literal, occupancies, openings, sums, tick
from snaperz import states
from sortable_sweep import permutation, swap


def inverse_gates(x):
    x = list(x)
    for j in range(1, len(x)):
        if x[j-1] and x[j]:
            x[j-1] += 1
            x[j] -= 1
        elif x[j-1]:
            x[j] = x[j-1]-1
            x[j-1] = 1
    return tuple(x)


class ValueTests(unittest.TestCase):
    def test_gates(self):
        for n in range(1, 10):
            words = sorted((openings(x) for x in states(n)),
                           key=lambda u: u[::-1], reverse=True)
            for j, word in enumerate(words):
                row = occupancies(word)
                self.assertEqual(openings(row), word)
                self.assertEqual(tick(word, 1), words[(j+1) % len(words)])
                self.assertEqual(tick(word, n), openings(inverse_gates(row)))
                p = permutation(row)
                y = list(word)
                for b in range(1, n):
                    for a in range(b):
                        u, v = p.index(a), p.index(b)
                        if abs(u-v) == 1:
                            p = swap(p, min(u, v))
                    gate(y, b)
                    self.assertEqual(permutation(occupancies(y)), p)

    def test_counter(self):
        for n in range(1, 12):
            for m in range(1, n+1):
                self.assertEqual(count(n, m), literal(n, m))

    def test_sums(self):
        def compositions(n):
            if not n:
                yield ()
            for a in range(1, n+1):
                for w in compositions(n-a):
                    yield (a,)+w

        for m in range(1, 15):
            periods = [j*j+1 for j in range(1, m+1)]
            expected = [0]*(m+1)
            for alpha in compositions(m):
                expected[len(alpha)] += lcm(*(periods[j-1] for j in alpha))
            for cap in range(1, m+1):
                self.assertEqual(sums(periods, cap), expected[:cap+1])


if __name__ == "__main__":
    unittest.main()
