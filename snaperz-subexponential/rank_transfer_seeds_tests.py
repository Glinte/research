"""Audit the endpoint packing and mass loss in rank-transfer-seeds.md."""

from unittest import TestCase

from local_history import inverse, messages
from snaperz import states, sweep


def cycles(width):
    seen = set()
    for x in states(width):
        if x in seen:
            continue
        rows = []
        while x not in seen:
            rows.append(x)
            seen.add(x)
            x = inverse(x)
        assert x == rows[0]
        yield rows


def opening(word, t, size):
    p = len(word)
    return word[(t-1) % p] != 1 and all(word[(t+j) % p] == 1
                                       for j in range(size))


class SeedTests(TestCase):
    def test_key_factors(self):
        for n in range(2, 9):
            for rows in cycles(n):
                for word in list(zip(*map(messages, rows)))[:-1]:
                    p = len(rows)
                    for size in range(1, min(p, 9)):
                        for t in range(p):
                            if not opening(word, t, size):
                                continue
                            for radius in {1, size}:
                                want = tuple(word[(t-radius+j) % p]
                                             for j in range(radius))
                                text = tuple(word[(t-radius-size+1+j) % p]
                                             for j in range(4*size-1))
                                for r in range(size):
                                    j = size-1-r
                                    factor = text[j:j+3*size]
                                    offsets = [u for u in range(radius, radius+size)
                                               if opening(factor, u, size)]
                                    self.assertEqual(offsets, [radius+r])
                                    self.assertEqual(factor[r:r+radius], want)

    def test_mass_loss(self):
        deficient = 0
        for n in range(2, 10):
            for rows in cycles(n):
                p = len(rows)
                for t, x in enumerate(rows):
                    prev = rows[t-1]
                    for i in range(1, n):
                        if x[i-1] or not x[i] or not prev[i-1]:
                            continue
                        for b in range(1, i):
                            if prev[b-1] or not prev[b] or x[b-1]:
                                continue
                            size = 0
                            while True:
                                y = rows[(t+size) % p]
                                if y[b-1] or y[i-1]:
                                    break
                                self.assertTrue(y[b] and y[i])
                                size += 1
                            q = sum(x[b:i])
                            self.assertGreater(sweep(x[b:i])[-1], 0)
                            self.assertLessEqual(size, 4**q)
                            deficient += q < i-b and size >= 2
        # The intervening row can genuinely have fewer units than sites.
        self.assertGreater(deficient, 0)
