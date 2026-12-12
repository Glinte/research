import unittest

from peak_gap_code import row
from peak_gap_terminal import count as original
from snaperz import sweep
from terminal_recursion_growth import tree
from terminal_recursion_heads import Heads
from terminal_recursion_translation import Suffixes, Translated


def raw(label, oracle):
    """Expand a leaf name into bits of the original stopped code."""
    bits = (1,)
    p = ()
    for k in label:
        if k == 0:
            bits += (0,)
        elif k == 1:
            bits += (1,)+(0,)*(oracle.unmatch(p)[1]-1)
        else:
            bits = bits[:1-k]+(1,)
        p += (k,)
    return bits


class TranslationTests(unittest.TestCase):
    def test_coordinates(self):
        suffixes = Suffixes(8)
        oracle = Heads()
        p = oracle.packed_leaf(17)
        old = row(raw(p, oracle), 17)
        trajectory = [old]
        for _ in range(oracle.stays(p)):
            trajectory.append(sweep(trajectory[-1]))
        self.assertEqual(len(trajectory), 436)

        full, labels = tree(2), [()]
        for m in range(2, 9):
            c = full.growth()
            clocks = []
            for z in labels:
                bits = raw(z, oracle)
                clocks.append(len(bits))
                for anchor in (suffixes.margins[m], len(trajectory)-1):
                    label = p+(anchor+1,)+z
                    self.assertEqual(raw(label, oracle), raw(p, oracle)[:-anchor]+bits)
                    expected = trajectory[anchor-len(bits)][:16]+row(bits, m)
                    self.assertEqual(row(raw(label, oracle), 16+m), expected)
                    self.assertEqual(oracle.height(label), 16+oracle.height(z))
                    self.assertEqual(oracle.stays(label), oracle.stays(z))
                    if anchor < len(trajectory)-1:
                        self.assertEqual(oracle.run(label), oracle.run(z))
            self.assertEqual(suffixes.margins[m], max(clocks))
            labels = [z+(k,) for z, g in zip(labels, c.stays) for k in range(g+2)]
            full = c.grow()

    def test_translation(self):
        oracle = Heads()
        p = oracle.packed_leaf(17)
        for m in range(3, 10):
            fast = Translated(Suffixes(m))
            z = oracle.packed_leaf(m-1)
            for head in (0, 1):
                for backward in (False, True):
                    anchor = 435 if backward else fast.suffixes.margins[m]
                    i = p+(anchor+1,)+z
                    end, elapsed, visits = fast.skip(i, head, 17+m, backward)
                    a, v = 0, 0
                    state = i, head
                    while a < elapsed:
                        if backward:
                            state = oracle.retreat(*state)
                        a += oracle.cost(*state)
                        v += oracle.visits(*state)
                        if not backward:
                            state = oracle.advance(*state)
                    self.assertEqual((end, elapsed, visits), (state, a, v))

    def test_packed(self):
        fast = Translated(Suffixes(9))
        for n in range(2, 31):
            c = original(n)
            self.assertEqual(fast.count(n), (c.period, c.visits))

    def test_validation(self):
        for m in (1, 2, 4.0):
            with self.assertRaises(ValueError):
                Suffixes(m)


if __name__ == "__main__":
    unittest.main()
