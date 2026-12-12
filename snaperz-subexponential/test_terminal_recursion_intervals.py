import unittest

from arithmetic_return_family import CANONICAL_FAMILIES, Family
from peak_gap_terminal import count as original
from terminal_recursion_heads import Heads
from terminal_recursion_intervals import Arcs, IntervalReservoir
from test_terminal_recursion_family import direct_big
from test_terminal_recursion_translation import raw


def literal(oracle, state, margins, anchor, cap, target, backward):
    """Single-head steps with both margins tested directly after every step."""
    elapsed = visits = 0
    while True:
        t, _ = margins[state]
        if backward:
            other = oracle.retreat(*state)
            group = other
        else:
            other = oracle.advance(*state)
            group = state
        if target is not None and oracle.peak(*group) >= target:
            break
        a = oracle.cost(*group)
        u, margin = margins[other]
        end = anchor+u-t+(-a if backward else a)
        if not margin <= end <= cap:
            break
        elapsed += a
        visits += oracle.visits(*group)
        state, anchor = other, end
    return (state, anchor, elapsed, visits) if elapsed else None


class IntervalTests(unittest.TestCase):
    def test_longest_arc(self):
        ordinary, oracle, labels = Arcs(8), Heads(), [()]
        for m in range(3, 9):
            margins = {}
            for i in labels:
                for b in (0, 1):
                    z = i+(b,)
                    clocks = [len(raw(z[:j], oracle)) for j in range(len(z)+1)]
                    margins[i, b] = clocks[-1], max(clocks)
            for start, (_, margin) in margins.items():
                cycle, j = ordinary.cycle(*start)
                for a, b in ((0, 0), (1, 2), (12, 27), (54, 41)):
                    s = margin+a
                    cap = s+b
                    for target in (None, 0, m-2, m-1, m):
                        for reverse in (False, True):
                            expected = literal(oracle, start, margins, s, cap,
                                               target, reverse)
                            self.assertEqual(cycle.jump(j, s, cap, target, reverse),
                                             expected)
            labels = [i+(k,) for i in labels for k in range(oracle.stays(i)+2)]

    def test_packed(self):
        ordinary = Arcs(9)
        weighted = IntervalReservoir(CANONICAL_FAMILIES[16], ordinary)
        for n in range(2, 33):
            c = original(n)
            self.assertEqual(ordinary.count(n), (c.period, c.visits))
            if n > 16:
                self.assertEqual(weighted.packed(n-16), (c.period, c.visits))

    def test_family(self):
        ordinary = Arcs(9)
        for d, q in ((0, 0), (0, 127), (127, 0), (7, 33), (17, 119),
                     (2**1000+9, 3**1000+17)):
            family = Family(d, q)
            oracle = IntervalReservoir(family, ordinary)
            for m in range(1, 10):
                self.assertEqual(oracle.packed(m), direct_big(m, family))

    def test_large_stays_override_limits(self):
        ordinary = Arcs(3, 3, overflow=True)
        family = Family(2**1000+9, 3**1000+17)
        oracle = IntervalReservoir(family, ordinary)
        for m in range(1, 10):
            self.assertEqual(oracle.packed(m), direct_big(m, family))
        self.assertTrue(any(len(i)+3 > 3 for i, _ in ordinary.cycles))

    def test_validation(self):
        for limit in (2, 4.0):
            with self.assertRaises(ValueError):
                Arcs(limit)
        with self.assertRaises(ValueError):
            IntervalReservoir(Family(0, 0), Heads())


if __name__ == "__main__":
    unittest.main()
