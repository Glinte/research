"""Direct checks of time paths in the native column graphs."""

from itertools import accumulate
from unittest import TestCase

from rank_native_columns import certificate, extend, open_pair, project
from ring_dynamics import ring_inverse


def heights(digits, duration):
    start = int(digits[0])
    x = tuple(1+int(b)-int(a) for a, b in zip(digits, digits[1:]+digits[:1], strict=True))
    for _ in range(duration):
        yield tuple(accumulate((u-1 for u in x), initial=start))[:-1]
        start += (x[-1] > 0) - x[-1] * (x[0] == 0)
        x = ring_inverse(x)


def admits(graph, sequence):
    current = set(range(len(graph)))
    for value in sequence:
        current = {v for u in current if graph[u][0] == value for v in graph[u][1]}
        if not current:
            return False
    return True


class NativeColumns(TestCase):
    def test_graph(self):
        cost, totals = certificate()
        self.assertEqual(cost, 214)
        self.assertEqual(totals, {"graphs": 218, "vertices": 50601, 10: 6, 12: 22})

    def test_paths(self):
        # A critical ring with nonconstant height and temporal period ten.
        rows = list(heights("0111010321"*2, 100))
        self.assertEqual(rows[10:], rows[:-10])
        self.assertNotEqual(rows[2:], rows[:-2])
        for offset in range(2):
            graph = open_pair()
            for j in range(1, 20):
                sequence = [((j+t+offset) % 2, h[(j-1+offset) % 20],
                             h[(j+offset) % 20], h[(16+offset) % 20] if j > 16 else None)
                            for t, h in enumerate(rows)]
                self.assertTrue(admits(graph, sequence))
                if j == 19:
                    break
                labels, edges, parts = extend(graph, remember=j == 16)
                for component in parts:
                    if len(component) == 1:
                        continue
                    candidate = project(component, labels, edges)
                    target = [((j+t+offset+1) % 2, h[(j+offset) % 20],
                               h[(j+offset+1) % 20]) for t, h in enumerate(rows)]
                    trial = [(*z, h[(16+offset) % 20] if j >= 16 else None)
                             for z, h in zip(target, rows, strict=True)]
                    if admits(candidate, trial):
                        graph = candidate
                        break
                else:
                    self.fail(f"missing projected path after cut {j}")

    def test_extension(self):
        # Independent update of the old middle height using the two occupancies.
        graph = open_pair()
        labels, edges, _ = extend(graph)
        for u, row in edges.items():
            i, c = u
            q, a, b, _ = graph[i][0]
            x, y = 1+b-a, 1+c-b
            self.assertTrue(q or (not x and not y % 2) or (x % 2 and y % 2))
            expected = b + (x > 0) - x*(y == 0)
            for v in row:
                self.assertEqual(labels[v][1], expected)
