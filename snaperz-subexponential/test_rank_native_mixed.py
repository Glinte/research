"""Finite mixed certificates and actual packed windows."""

from itertools import accumulate
from unittest import TestCase

from rank_native_mixed import GENERAL, NATIVE, caps, certificate, graph
from test_rank_block_mass import lap


def check_trace(rows, rule, mask):
    """Check all short unmarked paths, including oversized piles and stays."""
    g = graph(rule, mask)
    bounds = caps(rule, mask)
    n = len(rows[0])
    p = len(rows)
    checked = 0
    for j in range(4, n+1):
        collision = [j-1-t for t in range(3) if mask >> t & 1]
        release = [i for i in range(j-3, j+1) if i not in collision]
        mass = [list(accumulate(row, initial=0)) for row in rows]
        current = [[x-y for x, y in zip(mass[t], mass[(t+1) % p], strict=True)]
                   for t in range(p)]
        for t in range(p):
            prev = None
            lengths = [0 for _ in collision]
            large = False
            misses = 0
            for u in range(t, t+2*n+1):
                f = current[u % p]
                if any(f[i] >= rule.cap for i in release):
                    break
                lengths = [1+a if f[i] == -1 else 0
                           for i, a in zip(collision, lengths, strict=True)]
                if max(lengths) >= rule.cap:
                    break
                row = rows[u % p]
                x = row[j-4:j]
                large |= any(a > b for a, b in zip(x, bounds, strict=True))
                if large:
                    misses += f[j] != -1
                    assert misses <= 9
                else:
                    q = (j+u) % 2 if rule.native else 0
                    v = ((q, x, int(j < n and row[j] > 0)), tuple(lengths))
                    assert v in g
                    if prev is not None:
                        assert v in g[prev]
                    prev = v
                checked += 1
    return checked


class MixedTests(TestCase):
    def test_graph(self):
        for rule, heights in [(GENERAL, [2, 2, 2, 2, 1, 2, 1]),
                              (NATIVE, [3, 3, 2, 5, 3, 2, 3])]:
            self.assertEqual([certificate(rule, m)[2] for m in range(1, 8)], heights)

    def test_packed(self):
        for rule in (GENERAL, NATIVE):
            for n in range(4, 15, 2 if rule.native else 1):
                rows = lap(n)
                for mask in range(1, 8):
                    self.assertGreater(check_trace(rows, rule, mask), 0)

    def test_reflection(self):
        for n in range(2, 19):
            mass = [list(accumulate(row, initial=0)) for row in lap(n)]
            p = len(mass)
            for i in range(1, n):
                f = [mass[t][i]-mass[(t+1) % p][i] for t in range(p)]
                for t in range(p):
                    if f[t] != -1 or f[t-1] == -1:
                        continue
                    length = 1
                    while f[(t+length) % p] == -1:
                        length += 1
                    self.assertEqual(f[(mass[t][i]-n-t) % p], length)
