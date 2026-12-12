import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from overflow_clock import dual, forward
from tail_clock import append_inverse, long_family


class WindowTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which('g++'), 'C++17 compiler required')
    def test_small(self):
        with tempfile.TemporaryDirectory() as td:
            src = Path(__file__).with_name('overflow_window.cpp')
            exe = os.path.join(td, 'window')
            subprocess.run(['g++', '-std=c++17', '-O2', src, '-o', exe], check=True)
            for i, u in enumerate([(3, 0, 0), (2, 0, 3, 0, 0), (2, 1, 0)]):
                f = long_family(u, 20)
                y = dual(append_inverse(f.cross))
                first = f.s+f.surplus+2
                for cap in [0, 11, 500]:
                    out = subprocess.check_output(
                        [exe, str(i), '50', str(cap)], text=True)
                    r = 0
                    for row in out.splitlines()[1:]:
                        lo, hi, t, w, offset, finished = map(int, row.split())
                        self.assertEqual(lo, first+r)
                        for length in range(lo, hi+1):
                            v = forward(y+(1,)*r, cap)
                            self.assertEqual((v.finished, v.steps, len(v.state)),
                                             (bool(finished), t, w))
                            self.assertEqual(offset, 2*f.m+f.s+v.weight-2-length)
                            r += 1
                    self.assertEqual(r, 51)
