"""Completions of stopped paths, with literal graph distances in both senses."""

from collections import Counter, defaultdict, deque
import unittest

from controlled_peak import positions
from mass_prefix import partial_sweep, project, successors
from peak_gap_fibre import shortest, stopped_path
from peak_gap_graph import reflect
from snaperz import states, sweep


def distances(start, edges):
    result = {start: 0}
    queue = deque([start])
    while queue:
        x = queue.popleft()
        for y in edges[x]:
            if y not in result:
                result[y] = result[x]+1
                queue.append(y)
    return result


class TestFibre(unittest.TestCase):
    def test_graph(self):
        for m in range(1, 9):
            root = (m,) + (0,)*(m-1)
            forward = {x: successors(x) for x in states(m)}
            reverse = defaultdict(list)
            for x, ys in forward.items():
                for y in ys:
                    reverse[y].append(x)
            for outward, edges in ((True, forward), (False, reverse)):
                dist = distances(root, edges)
                for x in forward:
                    answer = shortest(x, outward=outward)
                    if x not in dist:
                        self.assertIsNone(answer)
                        continue
                    d, z = answer
                    self.assertEqual(d, dist[x])
                    positions(z)
                    self.assertEqual(project(z, m), root if outward else x)
                    for _ in range(d):
                        z = sweep(z)
                    self.assertEqual(project(z, m), x if outward else root)

    def test_count(self):
        for n in range(1, 9):
            for m in range(1, n+1):
                counts = Counter()
                for z in states(n):
                    x = y = project(z, m)
                    for t in range(9):
                        if project(z, m) != y:
                            break
                        counts[x, t] += 1
                        z, y = sweep(z), partial_sweep(y)
                for x in states(m):
                    for t in range(9):
                        path = stopped_path(x, t)
                        self.assertEqual(counts[x, t], path.count(n-m))
                        self.assertEqual(path.count(path.extra), 1)

    def test_witness(self):
        for m in range(1, 8):
            for x in states(m):
                path = stopped_path(x, 12)
                z = path.witness()
                w = path.reverse_witness()
                positions(z)
                positions(w)
                ys = [x]
                for _ in range(path.ticks):
                    ys.append(partial_sweep(ys[-1]))
                for y, back in zip(ys, reversed(ys)):
                    self.assertEqual(project(z, m), y)
                    self.assertEqual(project(w, m), reflect(back))
                    z, w = sweep(z), sweep(w)


if __name__ == "__main__":
    unittest.main()
