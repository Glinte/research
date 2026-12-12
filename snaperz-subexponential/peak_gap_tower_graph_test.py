"""Independent checks for the finite compatible graph and its witnesses."""

from collections import Counter
import os
from subprocess import check_call
from tempfile import TemporaryDirectory
import unittest

from peak_gap_tower_graph import analyze, generate, reachable, verify_eleven
from snaperz import states, sweep
from two_cut import contacts, join, right_step


COUNTS = (
    (1, 1, 1, 0, 1, 0, 2, 2),
    (2, 3, 5, 2, 3, 0, 5, 5),
    (3, 3, 7, 3, 3, 0, 5, 6),
    (4, 4, 12, 4, 4, 0, 9, 26),
    (5, 14, 44, 20, 14, 0, 17, 48),
    (6, 16, 59, 26, 16, 0, 17, 78),
    (7, 28, 108, 42, 28, 0, 22, 128),
    (8, 63, 277, 103, 63, 0, 27, 525),
    (9, 86, 410, 136, 86, 0, 36, 700),
    (10, 245, 1243, 375, 245, 0, 57, 1760),
    (11, 932, 4976, 1480, 934, 4, None, 9760),
)
P27 = ((10, 2028, 16),)
R27 = (11, 58628, 8)
P180 = ((11, 585, 33), (10, 4516, 34), (11, 2229, 22),
        (9, 100, 131), (10, 2643, 126))
R180 = (8, 671, 19)
CHOICES = ((11, 10309, 64), (11, 17387, 59))


def direct(w, y):
    """Literal product and contacts, with no compression of runs."""
    start = y
    seen, out, mask = set(), [], 0
    while y not in seen:
        seen.add(y)
        for b in w:
            y = right_step(y, int(b))
            if y is None:
                return None
            mask |= contacts(y)
            out.append(str(y[-1]))
    if y != start or mask != (1 << (len(y)+1))-1:
        return None
    z = "".join(out)
    d = (z+z).find(z, 1)
    z = z[:d]
    v = min(z[i:]+z[:i] for i in range(d))
    return len(seen), (z+z).find(v), v


class GraphTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with TemporaryDirectory() as d:
            command = os.path.join(d, "graph")
            source = os.path.join(os.path.dirname(__file__), "peak_gap_tower_graph.cpp")
            check_call(["g++", "-std=c++17", "-O3", source, "-o", command])
            cls.graph = generate(command, 11)
        cls.space = {k: list(states(k+1)) for k in range(1, 12)}

    def replay(self, labels, p):
        x = (1,)
        for k, rank, shift in labels:
            x = join(x, self.space[k][rank])
            for _ in range(shift):
                x = sweep(x)
        y, mask = x, 0
        for i in range(p):
            x = sweep(x)
            mask |= contacts(x)
            self.assertEqual(x == y, i+1 == p)
        self.assertEqual(mask, (1 << (len(x)+1))-1)
        return x

    def test_graph(self):
        for k, expected in enumerate(COUNTS, 1):
            report = analyze(self.graph, k)
            self.assertEqual(report.counts(), expected)
            self.replay([e.label() for e in report.period_path], report.period)
            if report.width is not None:
                period = 1
                for e in report.width_path:
                    period = e.period(period)
                x = self.replay([e.label() for e in report.width_path], period)
                self.assertEqual(len(x), report.width)
        verify_eleven(self.graph)
        self.assertEqual({e.label() for e in report.recurrent}, {R27, R180, *CHOICES})

    def test_loops(self):
        self.assertEqual(len(self.replay(P27 + (R27,)*5, 27)), 66)
        for a in CHOICES:
            for b in CHOICES:
                self.assertEqual(len(self.replay(P180 + (R180, a, R180, b), 180)), 90)

    def test_active(self):
        # Check every reported edge against independent state enumeration.
        for w, row in self.graph.items():
            for e in row:
                self.assertEqual(direct(w, self.space[e.k][e.rank]),
                                 (e.q, e.shift, e.output))

    def test_exhaustive(self):
        # Each accepted q-cycle accounts for q of the starting states.
        for w, row in reachable(self.graph, 6).items():
            counts = Counter()
            for k in range(1, 7):
                for y in self.space[k]:
                    z = direct(w, y)
                    if z:
                        q, _, v = z
                        counts[k, q, v] += 1
            for e in row:
                counts[e.k, e.q, e.output] -= e.q
            self.assertFalse(any(counts.values()))


if __name__ == "__main__":
    unittest.main()
