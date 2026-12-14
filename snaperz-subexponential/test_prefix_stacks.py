from collections import Counter
import unittest

from peak_gap_code import decode
from prefix_stacks import band, below, projected
from prefix_thresholds import component
from wall_stacks import Stacks


def label(address):
    return decode(tuple(bit for a in address for bit in (1,)+(0,)*a))


def internal(g, extra, fixed, p):
    """Literal connected component under the low Q and positive-digit W edges."""
    v = {(0, p)}
    todo = list(v)
    while todo:
        i, u = todo.pop()
        targets = []
        if u < g:
            targets.append(g-1-u)
        if u:
            targets += [g+r-u for r in range(1, extra+1) if u < g+r]
        for x in targets:
            w = (0 if fixed else 1-i, x)
            if w not in v:
                v.add(w)
                todo.append(w)
    return v


class PrefixStacksTest(unittest.TestCase):
    def test_internal(self):
        for g in range(11):
            for fixed in (False, True):
                class Lower:
                    def turn(self, i):
                        return i if fixed else 1-i

                    def birth(self, i):
                        return 2, g

                for extra in range(1, 7):
                    for u in range(extra+g):
                        pieces = band(Lower(), extra+2, 0, u)
                        self.assertEqual({(i, v) for i, r in pieces for v in r},
                                         internal(g, extra, fixed, u))

    def test_components(self):
        for m in range(3, 12):
            for d in range(2, 15-m):
                a, b = component(m, d), projected(m, d)
                self.assertEqual(a.rows, b.rows)
                self.assertEqual(a.positive, b.positive)
                self.assertEqual(a.completions(), b.completions())
                self.assertEqual(a.labels, set(map(label, b.addresses())))
                sizes = Counter(sum(v)-len(v) for v in a.labels)
                self.assertEqual(b.runs, tuple(sum(sizes[i] for i in range(s+1))
                                               for s in range(d+1)))
                self.assertEqual(b, projected(m, d, Stacks()))

    def test_wide(self):
        d = 100
        x = projected(18, d)
        self.assertEqual(len(x.bands), 1)
        self.assertEqual(x.runs, tuple(range(436, 437+d)))
        self.assertEqual(x.rows[0], 935)
        self.assertEqual(below(range(1, 2**100, 2), 2**98), 2**97)

    def test_invalid(self):
        for args in [(2, 4), (5, 1), (12, -1), (3.0, 4)]:
            with self.assertRaises(ValueError):
                projected(*args)
        with self.assertRaises(ValueError):
            band(Stacks(), 4, (), 2)
