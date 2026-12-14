from pathlib import Path
import shutil
import subprocess
import tempfile
from unittest import TestCase
from unittest import skipUnless

from erasure_intervals import split
from erasure_join import changes, correction, join, propagate
from erasure_polynomials import levels
from snaperz import states


class JoinTest(TestCase):
    def test_inverse(self):
        for k in range(9):
            terms = {}
            for n in range(9):
                for x in states(n):
                    c = correction(x, k)
                    if c:
                        self.assertLessEqual(n, k)
                        terms[x] = c
                    # Multiply by the covered series in the word algebra.
                    self.assertEqual(sum(terms.get(x[:i], 0) for i in range(n+1)
                                         if sum(x[:i]) == i and not split(x[i:], k)[0]),
                                     int(n == 0))

    def test_changes(self):
        active = {(): 1}
        events = list(changes(8))
        for k in range(1, 9):
            for t, x, c in events:
                if t == k:
                    active[x] = active.get(x, 0) + c
            for n in range(9):
                for x in states(n):
                    self.assertEqual(active.get(x, 0), correction(x, k))

    def test_propagation(self):
        self.assertEqual(sorted(propagate(11)), sorted(changes(11)))

    def test_both_ends(self):
        direct = [layer[(0,)*h] for h, layer in enumerate(levels(11))]
        for h in range(12):
            self.assertEqual(join(h, min(8, 11-h)), direct[h:h+9])

    def test_bound(self):
        source = Path(__file__).with_name("results") / "erasure-join.csv"
        data = [tuple(map(int, row.split(","))) for row in source.read_text().splitlines()]
        self.assertEqual(len(data), 41)
        for h, row in enumerate(data):
            self.assertEqual((row[:2], len(row)), ((h, 1), h+2))
            self.assertTrue(all(c <= 0 for c in row[2:]))
        for h, layer in enumerate(levels(16)):
            self.assertEqual(data[h][1:], layer[(0,)*h])
        h, *coefficients = data[-1]

        def scaled(b):
            return sum(c*1000000**i*b**(h-i) for i, c in enumerate(coefficients))

        self.assertLess(scaled(2622027), 0)
        self.assertGreater(scaled(2622028), 0)

    @skipUnless(shutil.which("g++"), "needs a C++17 compiler")
    def test_scanner(self):
        source = Path(__file__).with_name("erasure_join.cpp")
        with tempfile.TemporaryDirectory() as directory:
            binary = Path(directory) / "join"
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", binary],
                           check=True)
            direct = [layer[(0,)*h] for h, layer in enumerate(levels(16))]
            for h, k in [(0, 0), (0, 12), (5, 11), (8, 8), (12, 4), (16, 0)]:
                data = subprocess.check_output([binary, str(h), str(k)], text=True)
                self.assertEqual([tuple(map(int, row.split(","))) for row in data.splitlines()],
                                 [(i,)+q for i, q in enumerate(direct[:h+k+1])])
            for args in [[], ["-1", "3"], ["32", "1"], ["2", "14"], ["1", "7x"]]:
                result = subprocess.run([binary, *args], capture_output=True)
                self.assertEqual(result.returncode, 2)
