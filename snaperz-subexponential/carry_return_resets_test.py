import unittest

from carry_return_resets import (
    ambiguous, graph, predecessors, saturated, transfer, viable,
)
from height_rows import branch


def lift(a, start):
    """Literal open update of a single column."""
    b = [start]
    for s, x in enumerate(a[:-1]):
        if a[s+1] == x-1:
            b.append(min(b[-1], x))
        else:
            b.append(x+(b[-1] != x+1))
    return b


class TestResets(unittest.TestCase):
    def test_saturated(self):
        for gap in range(2, 17, 2):
            words = set(saturated(gap))
            self.assertEqual(len(words), 1 << (gap//2-1))
            for a in words:
                self.assertEqual((len(a), a[0], a[-1]), (gap+1, 1, 1))
                self.assertTrue(all(v % 2 != i % 2 for i, v in enumerate(a)))
                self.assertTrue(all(not x or y == x-1 for x, y in zip(a, a[1:])))

    def test_transfer(self):
        for gap in range(2, 19, 2):
            for a in graph(gap)[1]:
                for bit in (0, 1):
                    b = lift(a, bit)
                    c = lift(b, 1)
                    expected = bytes(c) if c[-1] == 1 and b[-1] <= 1 else None
                    self.assertEqual(transfer(a, bit), expected)

    def test_small_gaps(self):
        for gap in range(2, 29, 2):
            expected = {(1, 0, 3, 2, 1, 0, 1)} if gap == 6 else set()
            self.assertEqual(viable(gap), expected)

    def test_reverse_rows(self):
        columns = list(branch(80))
        for marker in (2, 6, 16):
            for phase in range(16):
                x = [w[phase % len(w)] for w in columns[marker:marker+22]]
                y = [w[(phase+1) % len(w)] for w in columns[marker:marker+22]]
                self.assertIn(tuple(x[:-1]), predecessors(y, phase % 2))

    def test_ambiguity_certificate(self):
        words = list(ambiguous())
        self.assertEqual(len(words), 12)
        for z, a, b in words:
            self.assertEqual(z[:6], (0, 0, 1, 0, 1, 1))
            self.assertEqual((a, b), ({0}, {0}))


if __name__ == "__main__":
    unittest.main()
