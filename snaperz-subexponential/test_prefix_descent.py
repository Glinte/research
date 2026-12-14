from math import comb
import unittest

from prefix_descent import ballot, certificates, verify
from prefix_stacks import projected
from wall_ports import Ports


def extensions(table, root, k, allowance):
    """Expand the numerator of the lower bound for small examples."""
    if not k:
        yield root
        return
    g = table.birth(root)[1]
    for a in range(allowance-2*(k-1)+1):
        yield from extensions(table, root+(g+a,), k-1, allowance-a)


class PrefixDescentTest(unittest.TestCase):
    def test_certificates(self):
        rows = list(certificates())
        self.assertEqual([x.height for x in rows], list(range(17, 64)))
        self.assertEqual(max(x.largest_step_surplus for x in rows), 7)
        for x in rows:
            k = x.height-16
            self.assertEqual(x.surplus, 2*k)
            self.assertEqual(x.labels(2*k), comb(3*k+3, k+1)//(2*k+3))

    def test_reached(self):
        table = Ports()
        for h, cut, word in ((5, 4, "QD"), (6, 4, "Q0QDD"), (9, 8, "QD"),
                             (17, 16, "QD"), (18, 16, "Q01QDD")):
            bound = verify(h, word, cut, table)
            for d in range(bound.surplus, bound.surplus+2):
                counts = projected(h+1, d, table)
                reached = set(counts.addresses())
                names = set(extensions(table, (0,)*(cut-1), h-cut, d))
                self.assertEqual(len(names), bound.labels(d))
                self.assertLessEqual(names, reached)

    def test_ballot(self):
        table = Ports()
        for k in range(5):
            for d in range(2*k, 2*k+6):
                a = ballot(d+2, k)
                self.assertEqual(a, sum(1 for _ in extensions(table, (0,), k, d)))
                self.assertLessEqual(comb(d, k), a)
                self.assertLessEqual(a, comb(d+k, k))

    def test_invalid(self):
        for h, word, cut in ((5, "D", 4), (5, "Q", 4), (5, "QD?", 4),
                             (5, "QDD", 4), (3, "", 3), (2, "", 3),
                             (21, "QD0", 16)):
            with self.assertRaises(ValueError):
                verify(h, word, cut)
        # A birth-mass W with a zero endpoint is allowed only at the top.
        self.assertEqual(verify(6, "Q0QDD", 4).cut, 4)
        with self.assertRaisesRegex(ValueError, "zero-length"):
            verify(18, "Q01QD0")
