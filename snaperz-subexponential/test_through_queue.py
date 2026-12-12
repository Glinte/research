from itertools import accumulate, product
import unittest

from controlled_peak import positions
from critical_shift import DRIVE, encode
from defect_front import front
from queue_cycles import step
from snaperz import states
from through_queue import audit, counts, graph, native_edge, necklaces, words


def literal(w, x):
    y = x
    top = 0
    contacts = set()
    for a in w:
        for i, d in enumerate(accumulate(u-1 for u in y)):
            if not d:
                contacts.add(i)
            top = max(top, d)
        b, y = step(y, a)
        if b != a:
            return None
    if y != x:
        return None
    assert len(contacts) == len(x)
    assert top < len(w)
    return top


class ThroughQueueTests(unittest.TestCase):
    def test_small(self):
        domain = {n: list(states(n)) for n in range(1, 7)}
        for p in range(1, 7):
            for w in product((0, 1), repeat=p):
                if not any(w):
                    continue
                actual = {x: h for row in domain.values() for x in row
                          if (h := literal(w, x)) is not None}
                for cap, sector in ((None, None), (1, None), (2, None),
                                    (None, 0), (None, 1)):
                    g, z, _ = graph(w, cap=cap, sector=sector)
                    total = counts(g, z, 6)
                    for n in domain:
                        expected = {x for x, h in actual.items()
                                    if len(x) == n and (cap is None or h <= cap)
                                    and (sector is None or (front(x) is None
                                         and 1-x[0] % 2 == sector))}
                        self.assertEqual(total[n], len(expected))
                        self.assertEqual(set(words(g, z, n)), expected)

    def test_native_edges(self):
        for n in range(2, 11, 2):
            for x in states(n):
                d = [j-v for j, v in enumerate(positions(x))]+[0]
                for sector in (0, 1):
                    ok = all(native_edge(j % 2, a, b, sector)
                             for j, (a, b) in enumerate(zip(d, d[1:])))
                    self.assertEqual(ok, front(x) is None and 1-x[0] % 2 == sector)

    def test_minimum(self):
        for p in range(2, 12):
            expected = {w for w in product(range(2), repeat=p) if 0 < 2*sum(w) <= p
                        and min(w[i:]+w[:i] for i in range(p)) == w}
            self.assertEqual(set(necklaces(p)), expected)
            result = audit(p)
            if p < 11:
                self.assertEqual(result[-1], [])
            else:
                self.assertEqual(result[-1], [('00000001011', 1168, 110, 126)])

    def test_first_branching_drives(self):
        g, z, _ = graph(DRIVE)
        self.assertEqual(counts(g, z, 114)[114], 2048**2)
        self.assertEqual(set(words(g, z, 57)),
                         {encode(bits) for bits in product(range(2), repeat=11)})
        g, z, _ = graph((0,)*13+(1,)*2, cap=3)
        self.assertEqual(len(g), 198)
        self.assertEqual(counts(g, z, 19)[19], 3)
        for x in words(g, z, 19):
            self.assertEqual(literal((0,)*13+(1,)*2, x), 3)
        g, z, _ = graph((0,)*10+(1,)*4, sector=1)
        self.assertEqual(counts(g, z, 48)[48], 128)
        for x in words(g, z, 48):
            self.assertIsNone(front(x))
            self.assertIsNotNone(literal((0,)*10+(1,)*4, x))

    def test_invalid(self):
        for w in ((), (0,), (2, 1)):
            with self.assertRaises(ValueError):
                graph(w)
