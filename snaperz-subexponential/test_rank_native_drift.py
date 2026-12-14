"""Cross-check the potential and its extension to large piles."""

from unittest import TestCase

from rank_native_drift import GENERAL, NATIVE, arcs, potential
from snaperz import sweep


def lap(root):
    y = root
    result = []
    while True:
        y = sweep(y)
        result.append(y)
        if y == root:
            return result[::-1]


def verify(rows, rule, d, small):
    n = len(rows[0])
    p = len(rows)
    k = rule.lag
    for j in range(4, n+1):
        mass = [sum(x[:j]) for x in rows]
        errors = sum(mass[t] != mass[(t+k) % p] for t in range(p))
        excess = [sum(max(0, v-rule.cap) for v in x[j-4:j]) for x in rows]
        assert errors <= rule.charge()*sum(excess)
        nodes = [((j+t) % 2 if rule.native else 0, x[j-4:j], int(j < n and x[j] > 0))
                 for t, x in enumerate(rows)]
        for t, u in enumerate(nodes):
            v = nodes[(t+k) % p]
            change = mass[t] - mass[(t+k) % p]
            penalty = sum(rule.slope*max(rows[(t+i) % p][j-1]-rule.cap, 0)
                          for i in range(k))
            if any(excess[(t+i) % p] for i in range(k+1)):
                penalty += 1 + rule.height + rule.slope*k*(rule.cap-1)
            else:
                assert (u, v, change) in small
            assert rule.slope*change + int(change != 0) <= d.get(v, 0) - d.get(u, 0) + penalty


class DriftTests(TestCase):
    def test_graph(self):
        for rule, size, count in [(NATIVE, 168, 866), (GENERAL, 162, 2295)]:
            d = potential(rule)
            self.assertEqual(len(d), size)
            self.assertEqual(len(set(arcs(rule))), count)
            self.assertEqual((min(d.values()), max(d.values())), (0, rule.height))

    def test_packed(self):
        for rule in (GENERAL, NATIVE):
            d = potential(rule)
            small = set(arcs(rule))
            for n in range(4, 19, 2 if rule.native else 1):
                verify(lap((n,) + (0,)*(n-1)), rule, d, small)

    def test_higher_caps(self):
        # Raising the cap by one can require a different lag.
        for rule, root, j in [(GENERAL, (1, 2, 1, 0, 1, 1, 1), 5),
                              (NATIVE, (2, 0, 2, 1, 1, 0), 4)]:
            rows = lap(root)
            self.assertEqual(max(map(max, rows)), rule.cap+1)
            self.assertTrue(any(sum(x[:j]) != sum(rows[(t+rule.lag) % len(rows)][:j])
                                for t, x in enumerate(rows)))
            verify(rows, rule, potential(rule), set(arcs(rule)))
