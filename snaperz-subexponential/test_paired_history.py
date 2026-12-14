"""Cross-check binary paths against ordinary particles and the interval optima."""

import pathlib
import shutil
import subprocess
import tempfile
import unittest

from paired_arch import observe
from paired_layers import masks, step
from pruned_forest import positions
from test_local_history_measure import peak


def paths(n):
    m = n//2
    word = (1 << m)-1
    rows = []
    while True:
        phase = (m-1+len(rows)) % 2
        sites = [i for i in range(3*m) if word >> i & 1]
        rows.append(tuple(i+(i-phase) % 2 for i in sites))
        word = step(word, masks(m)[phase])
        if len(rows) % 2 == 0 and word == (1 << m)-1:
            return tuple(zip(*rows))


def optimum(group, radius, past):
    """Minimum pieces via dynamic programming with individual source tests."""
    p = len(group[0])
    rows = list(zip(*group))
    keys = [[tuple(h[(t-past+i) % p] for i in range(2*radius+1))
             for t in range(p)] for h in group]
    cost = [0]+[p]*p
    for start in range(p):
        for source in keys:
            images = {}
            for end in range(start, p):
                if images.setdefault(source[end], rows[end]) != rows[end]:
                    break
                cost[end+1] = min(cost[end+1], cost[start]+1)
    return cost[-1]


class PathTests(unittest.TestCase):
    def test_positions_and_turns(self):
        for n in range(2, 27, 2):
            h = paths(n)
            actual = positions(n)
            m = n//2
            p = len(h[0])
            self.assertEqual(p, len(actual[n])-1)
            self.assertEqual([t for t, x in enumerate(h[-1]) if x == m-1], [0])
            for j, path in enumerate(h):
                for t, x in enumerate(path):
                    y = path[(t+1) % p]
                    self.assertEqual(abs(y-x), 1)
                    collision = j+1 < m and h[j+1][t] == x
                    straight = j > 0 and x-h[j-1][t] == 2 and not collision
                    self.assertEqual(y != path[t-1], straight)
                    self.assertEqual(actual[2*j+1][(t+m-j) % p], min(x, y)-j)
                    self.assertEqual(actual[2*j+2][(t+m-j-1) % p], x-j-collision)


@unittest.skipUnless(shutil.which("g++"), "requires a C++17 compiler")
class MeasurementTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.scanner = pathlib.Path(tmp.name)/"paired-history"
        source = pathlib.Path(__file__).with_name("paired_history.cpp")
        subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", cls.scanner], check=True)

    def test_measurements(self):
        for n in range(2, 19, 2):
            h = paths(n)
            p = len(h[0])
            actual = positions(n)
            for radius in (0, 1, 3, 10, p+1):
                if p > 100 and radius not in (0, 3):
                    continue
                lines = [f"period {p}"]
                for j, path in enumerate(h):
                    v = tuple(b > a for a, b in zip(path, path[1:]+path[:1]))
                    d, k = peak(v)
                    e, l = peak(tuple(actual[2*j+2][:-1]))
                    lines.append(f"rank {j} {d} {k} {e} {l}")
                for size in (2, 3):
                    for j in range(len(h)-size+1):
                        group = h[j:j+size]
                        l = optimum(group, radius, radius)
                        c = optimum(group, radius, 2*radius)
                        lines.append(f"group {size} {j} {l} {c}")
                output = subprocess.check_output(
                    [self.scanner, str(n), str(radius), str(p)], text=True)
                self.assertEqual(output.splitlines(), lines)

    def test_reject_partial(self):
        for args in [(7, 0, 10), (8, -1, 9), (8, 2, 29)]:
            proc = subprocess.run([self.scanner, *map(str, args)], capture_output=True)
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(proc.stdout)

    def test_arches(self):
        for n in range(2, 19, 2):
            h = paths(n)
            p = len(h[0])
            expected = [f"period {p}"]
            for j in range(len(h)):
                a = observe(h, j)
                binary = tuple(2*(r//3)+(r%3 != 0) for r in a.rises)
                plain = tuple(r//3 for r in a.rises)
                records = a.rises, a.durations, a.displacements, binary, plain
                fields = [item for record in records for item in peak(record)]
                expected.append(" ".join(map(str, ["arches", j, len(plain), *fields])))
            output = subprocess.check_output(
                [self.scanner, str(n), "--arches", str(p)], text=True)
            self.assertEqual(output.splitlines(), expected)
