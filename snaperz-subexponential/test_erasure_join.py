from unittest import TestCase

from erasure_intervals import split
from erasure_join import changes, correction, join
from erasure_polynomials import levels
from snaperz import states


class JoinTest(TestCase):
    def test_inverse(self):
        for k in range(9):
            terms = {}
            for n in range(9):
                for x in states(n):
                    c = correction(x, k)
                    if c:
                        self.assertLessEqual(n, k)
                        terms[x] = c
                    # Multiply by the covered series in the word algebra.
                    self.assertEqual(sum(terms.get(x[:i], 0) for i in range(n+1)
                                         if sum(x[:i]) == i and not split(x[i:], k)[0]),
                                     int(n == 0))

    def test_changes(self):
        active = {(): 1}
        events = list(changes(8))
        for k in range(1, 9):
            for t, x, c in events:
                if t == k:
                    active[x] = active.get(x, 0) + c
            for n in range(9):
                for x in states(n):
                    self.assertEqual(active.get(x, 0), correction(x, k))

    def test_both_ends(self):
        direct = [layer[(0,)*h] for h, layer in enumerate(levels(11))]
        for h in range(12):
            self.assertEqual(join(h, min(8, 11-h)), direct[h:h+9])
