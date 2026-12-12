import shutil
import subprocess
import tempfile
import unittest
from collections import Counter, deque
from functools import cache
from pathlib import Path

from local_score_obstruction import sector
from native_arch import decode, graphs, read_graphs
from snaperz import states, sweep


@cache
def table():
    return graphs()


def covering_paths(g):
    """One entrance and one exit per vertex, then one witness per edge."""
    start = {0: []}
    todo = [0]
    for i in todo:
        for j, k in g.rows[i]:
            if j not in start:
                start[j] = start[i]+[(j, k)]
                todo.append(j)
    pred = [[] for _ in g.words]
    for i, row in enumerate(g.rows):
        for j, k in row:
            pred[j].append((i, k))
    end = {i: [] for i, w in enumerate(g.words) if i and "J" not in w}
    queue = deque(end)
    while queue:
        j = queue.popleft()
        for i, k in pred[j]:
            if i not in end:
                end[i] = [(j, k)]+end[j]
                queue.append(i)
    for i, row in enumerate(g.rows):
        for j, k in row:
            yield g.word_path(start[i]+[(j, k)]+end[j])


def brute(width):
    counts = Counter()
    seen = set()
    for x in states(width):
        if sector(x) is None or x in seen:
            continue
        orbit = []
        while x not in seen:
            orbit.append(x)
            seen.add(x)
            x = sweep(x)
        if all(min(sum(y[:k]) for y in orbit) == k for k in range(1, width)):
            counts[len(orbit)] += len(orbit)
    return counts


class NativeTests(unittest.TestCase):
    def test_direct(self):
        for m in range(1, 6):
            expected = brute(2*m)
            for p, g in table().items():
                want = sum(n for d, n in expected.items() if not p % d)
                self.assertEqual(g.even_counts(m)[m], want, (2*m, p))

    def test_sweep_every_edge(self):
        for g in table().values():
            # Two witnesses may use the same path.
            done = set()
            for words in covering_paths(g):
                if words in done:
                    continue
                done.add(words)
                orbit = list(decode(words))
                self.assertEqual(len(orbit), g.p)
                self.assertEqual(list(map(sweep, orbit)), orbit[1:]+orbit[:1])
                self.assertEqual(sector(orbit[0]), 0)

    def test_threshold(self):
        self.assertEqual(set(table()), set(range(2, 65, 2)))
        for p, g in table().items():
            if p < 64:
                self.assertEqual(g.cycles, ())
            else:
                self.assertEqual(sorted((len(s), k) for s, k in g.cycles),
                                 [(12, 12), (46, 49)])
        self.assertEqual(table()[34].even_counts(20)[-2:], [34, 0])
        self.assertEqual(table()[56].even_counts(29)[-2:], [112, 0])

    @unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
    def test_short_regeneration(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(__file__).with_name("native_arch.cpp")
            exe = Path(tmp)/"native-arch"
            subprocess.run(["g++", "-std=c++17", "-O3", src, "-o", exe], check=True)
            periods = [p for p in table() if p not in (56, 64)]
            output = subprocess.check_output([exe, *map(str, periods)], text=True)
            self.assertEqual(list(read_graphs(output.splitlines())),
                             [table()[p] for p in periods])
            for bad in ["0", "7", "66", "2x"]:
                with self.assertRaises(subprocess.CalledProcessError):
                    subprocess.run([exe, bad], check=True, capture_output=True)

    def test_return_choices(self):
        g = table()[64]
        component = max((s for s, _ in g.cycles), key=len)
        target = {121, 123}
        self.assertTrue(target <= component)
        self.assertEqual(g.rows[121], g.rows[123])

        def follow(i, length):
            if i in target and length:
                yield length
                return
            self.assertLess(length, len(component))
            for j, _ in g.rows[i]:
                if j in component:
                    yield from follow(j, length+1)

        self.assertEqual(sorted(follow(121, 0)), [16, 22, 22])
        layer = {0}
        for _ in range(23):
            layer = {j for i in layer for j, _ in g.rows[i]}
        self.assertIn(123, layer)
        layer = target
        for _ in range(2):
            layer = {j for i in layer for j, _ in g.rows[i]}
            self.assertTrue(any("J" not in g.words[j] for j in layer))
