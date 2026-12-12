import unittest
from itertools import product

from cut_time_cover import Block, EMPTY, summarize, Word
from cut_time_depth import LABEL, balanced_cycles, code, graphs, image, steps


def possible(graph, labels):
    """Does some positive power label a closed path?"""
    starts = set(graph)
    for _ in range(len(graph)):
        for a in labels:
            starts = {v for u in starts for b, v in graph[u] if b == a}
    return bool(starts)


class DepthTests(unittest.TestCase):
    def test_graph_certificate(self):
        sizes = []
        for g in graphs():
            sizes.append((len(g), sum(map(len, g.values()))))
        self.assertEqual(sizes, [(1, 10), (5, 34), (8, 38), (10, 24), (10, 18),
                                 (12, 20), (14, 21), (18, 25), (18, 24)])
        self.assertEqual(balanced_cycles(g), {"A", "B", "BF", "C", "G"})

    def test_boundary_cap(self):
        self.assertEqual(set(steps((3, 2, 0), "E")),
                         {((2, 2, 1), ""), ((3, 2, 1), "")})
        for i, g in enumerate(graphs(3)):
            # Every transducer input state in the upper product can
            # reach only one of the symbol classes recorded by the code.
            self.assertTrue(all(a in LABEL or not a
                                for row in image(g).values() for a, _ in row))

    def test_short_lifts(self):
        automata = list(graphs(3))
        checked = 0
        for letters in product(LABEL, repeat=3):
            word = EMPTY
            b = 10
            for a in letters:
                d, half, e = LABEL[a]
                word = word.then(Word.run(Block(b+d, d, half, e)))
                b += d-e
            if b != 10:
                continue
            current = [word]
            for graph in automata[1:]:
                following = [y for w in current for _, y in summarize(w).covers()]
                for w in following:
                    self.assertTrue(possible(graph, tuple(map(code, w))))
                    checked += 1
                current = following
        self.assertGreater(checked, 50)


if __name__ == "__main__":
    unittest.main()
