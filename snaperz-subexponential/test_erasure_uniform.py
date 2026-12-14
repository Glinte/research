from fractions import Fraction
from itertools import product
from pathlib import Path
import shutil
import subprocess
import tempfile
from unittest import TestCase, skipUnless

from erasure_uniform import Uniform, children, descendants, prefix_count, record
from mass_kernel_carrier import undo
from snaperz import states


class UniformTest(TestCase):
    def test_records(self):
        for r in range(6):
            for x in states(r):
                for m in range(1, 5):
                    for h in range(6):
                        total = 0
                        for j in range(h+1):
                            total += sum(sum(bits) == m-1 and undo(x, (1,)+bits) is not None
                                         for bits in product(range(2), repeat=m+j-1))
                        self.assertEqual(prefix_count(record(x, h), m), total)
                        self.assertLessEqual(total, descendants(x, m))

    def test_uniform_bounds(self):
        for h in range(1, 8):
            model = Uniform(h)
            for m in range(6):
                f = model.iterate(m)
                lower = dict(zip(model.words, f))
                for w in model.words:
                    self.assertLessEqual(prefix_count(w, m), lower[w])
                for n in range(5):
                    for x in states(n):
                        self.assertLessEqual(lower[record(x, h)], descendants(x, m))

    def test_minima(self):
        model = Uniform(12)
        witnesses = [(), (), (), (3, 0, 0), (1, 3, 0, 0), (1, 3, 0, 0)]
        for m, (goal, x) in enumerate(zip((1, 1, 2, 3, 9, 16), witnesses)):
            self.assertEqual(min(model.iterate(m)), goal)
            self.assertEqual(descendants(x, m), goal)
        self.assertEqual(descendants((), 3), 5)
        self.assertEqual(len(list(children((1,)))), 2)
        self.assertGreater(model.bound(50), Fraction(232, 100))

    def test_unrestricted_extensions(self):
        # The rightmost choice of the unknown bit may depend on the branch.
        for h in range(1, 7):
            model = Uniform(h)
            f = model.iterate(4)
            total = model.accumulate(f)
            lookup = dict(zip(model.words, total))
            for w, v, a in zip(model.words, f, total):
                if w[0]:
                    self.assertEqual(v, a)
                else:
                    self.assertEqual(a, v+min(lookup[w[1:]+(b,)] for b in (0, 1)
                                              if w[1:]+(b,) in lookup))
        with self.assertRaises(ValueError):
            Uniform(0)
        with self.assertRaises(ValueError):
            prefix_count((), -1)

    @skipUnless(shutil.which("g++"), "needs a C++17 compiler")
    def test_integer_certificate(self):
        source = Path(__file__).with_name("erasure_uniform.cpp")
        with tempfile.TemporaryDirectory() as directory:
            binary = Path(directory) / "uniform"
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", binary],
                           check=True)
            for h in (1, 2, 5, 10, 12, 17):
                model = Uniform(h)
                for steps in (0, 15, 99):
                    f = [1]*len(model.words)
                    for _ in range(steps):
                        f = model.apply(f)
                        if max(f) >= 1 << 53:
                            f = [max(1, x >> 10) for x in f]
                    expected = min(Fraction(a, b) for a, b in zip(model.apply(f), f))
                    text = subprocess.check_output([binary, str(h), str(steps)], text=True)
                    count, ratio, lo, hi = text.split()
                    self.assertEqual((int(count), Fraction(ratio), int(lo), int(hi)),
                                     (len(f), expected, min(f), max(f)))
            for args in [[], ["0", "1"], ["32", "1"], ["1", "-1"], ["2x", "1"]]:
                result = subprocess.run([binary, *args], capture_output=True)
                self.assertEqual(result.returncode, 1)
        with self.assertRaises(ValueError):
            descendants((), -1)
