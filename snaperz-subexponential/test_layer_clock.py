import csv
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from paired_layers import masks, step
from parity_layers import flips, pack
from snaperz import reference_count


def run(exe, n, *cap):
    return json.loads(subprocess.check_output([exe, str(n), *map(str, cap)]))


def prefix(n, limit):
    if n % 2:
        word = pack([0]*(n-1)+[n])
        mask = (1 << (2*n-1))-1
        for i in range(limit):
            word ^= flips(word, i % 2, mask)
        return format(word, f'0{2*n}b')[::-1]
    m = n//2
    word = (1 << m)-1
    schedule = masks(m)
    for i in range(limit):
        word = step(word, schedule[(m-1+i) % 2])
    return format(word, f'0{3*m-2}b')[::-1]


@unittest.skipUnless(shutil.which('g++'), 'C++17 compiler required')
class LayerClockTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        td = tempfile.TemporaryDirectory()
        cls.addClassCleanup(td.cleanup)
        cls.root = Path(td.name)
        cls.src = Path(__file__).with_name('layer_clock.cpp')
        cls.exe = cls.root/'layers'
        cls.portable = cls.root/'portable'
        cls.compile(cls.src, cls.exe)
        cls.compile(cls.src, cls.portable, '-DLAYER_CLOCK_PORTABLE')

    @staticmethod
    def compile(src, dest, *extra):
        subprocess.run(['g++', '-std=c++17', '-O3', *extra, src, '-o', dest],
                       check=True)

    def test_complete(self):
        for n in range(1, 28):
            d = reference_count(n)
            r = run(self.exe, n)
            self.assertTrue(r['done'])
            self.assertEqual(d, {k: r[k] for k in d})
            self.assertEqual(r['rows'], r['period']//(2-n%2))
            self.assertEqual(r, run(self.exe, n, r['rows']))
            s = run(self.exe, n, r['rows']-1)
            self.assertFalse(s['done'])
            self.assertEqual(s['row'], prefix(n, r['rows']-1))

    def test_saved(self):
        with (self.src.parent/'data'/'pulses-12gt.csv').open() as f:
            pulses = {int(r['length']): int(r['pulses']) for r in csv.DictReader(f)}
        for n in [*range(28, 51), 66, 69, 72]:
            r = run(self.exe, n, pulses[n]+n)
            self.assertEqual(r['pulses'], pulses[n])
            self.assertIn(r['epsilon'], (0, 1))
            self.assertEqual(r['pulses']+n-1, r['period']*(1+r['epsilon']))

    def test_across_limb_boundaries(self):
        for n in [31, 33, 63, 65, 84, 86, 88, 125, 127, 129,
                  168, 170, 172, 253, 255, 257, 342, 1024, 1025]:
            for cap in [0, 1, 2, n, 2017]:
                y = prefix(n, cap)
                for exe in [self.exe, self.portable]:
                    r = run(exe, n, cap)
                    self.assertEqual(r, dict(n=n, rows=cap, done=False, row=y))

    def test_counter_and_splits(self):
        src = self.root/'test.cpp'
        src.write_text('''
#define main layer_cli
#include "layer_clock.cpp"
#undef main
int main() {
    Count a;
    a.add(Count::base);
    a.add(Count::base-1);
    a.add(1);
    std::cout << a.read(4,4294967295U) << '\\n';
    a.digits = {999999999,999999999,999999999,999999999};
    a.add(1);
    std::cout << a.read() << ' ' << a.read(2,1) << '\\n';
    for (U n : {35,42}) {
        Row<U> row(n,1);
        bool done=false;
        U t=0;
        while (!done)
            t += (n%2 ? row.batch<false,true>(17,done)
                      : row.batch<true,true>(17,done));
        std::cout << t << '\\n';
    }
}
''')
        exe = self.root/'test'
        self.compile(src, exe, '-I'+str(self.src.parent))
        values = list(map(int, subprocess.check_output([exe]).split()))
        self.assertEqual(values, [8*10**9-2**32+1, 10**36, 2*10**36-1,
                                  201661, 92722])

    def test_validation(self):
        for args in [[], ['0'], ['1a'], ['-1'], ['3', '-5'], ['4294967296']]:
            r = subprocess.run([self.exe, *args], capture_output=True)
            self.assertEqual(r.returncode, 2)
