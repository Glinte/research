"""Check the sparse indicator maximum against literal binary factor sets."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from carry_return_colors import blank, sweep as colored_sweep
from carry_return_relay import MODES, Tile, relay
from snaperz import reference_count
from test_carry_return_parity import trace as parity_trace
from test_carry_return_patterns import trace
from test_carry_return_relay import plans
from test_carry_return_ties import trace as ties_trace
from test_local_history_measure import peak


def expected(n, b, site=None):
    p = reference_count(n)['period']
    frames, _ = trace(n, b, p)
    groups = {}
    for t, frame in enumerate(frames):
        for j, pat in frame:
            if site is None or j == site:
                code = sum(int(c) << i for i, c in enumerate(pat))
                groups.setdefault((j, code), []).append(t)
    d, k, winner = 0, 1, None
    for key in sorted(groups, key=lambda x: (x[0], -len(groups[x]), x[1])):
        text = [0]*p
        for i in groups[key]:
            text[i] = 1
        a, b0 = peak(tuple(text))
        if a*k > d*b0:
            d, k, winner = a, b0, key
    j, code = winner
    pat = f'{code:0{b}b}'[::-1]
    return f'{n} {b} {p} {len(groups)} {d} {k} {j} {pat} {len(groups[winner])}\n'


@unittest.skipUnless(shutil.which('g++'), 'C++17 compiler required')
class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.binary = Path(tmp.name)/'patterns'
        subprocess.run(['g++', '-std=c++17', '-O2',
                        Path(__file__).with_name('carry_return_pattern_measure.cpp'),
                        '-o', cls.binary], check=True)

    def test_literal(self):
        for n in range(2, 13):
            for b in sorted({3, max(3, n), 2*n}):
                out = subprocess.check_output([self.binary, str(n), str(b)], text=True)
                self.assertEqual(out, expected(n, b))
        for b in (3, 5, 11):
            out = subprocess.check_output([self.binary, '16', str(b), '466', '10'], text=True)
            self.assertEqual(out, expected(16, b, 10))

    def test_boundaries(self):
        for args in ('8 2', '8 17', '8 5 29', '8 5 30 12', '33 65',
                     '--layout 8 2', '--layout 8 17', '--layout 8 16 29',
                     '--colors 5 3 2', '--colors 5 4 01 1', '--colors 19 33 0'):
            proc = subprocess.run([self.binary, *args.split()], capture_output=True)
            self.assertNotEqual(proc.returncode, 0)
        out = subprocess.check_output([self.binary, '32', '64', '6590'], text=True)
        self.assertEqual(out.split()[2:7], ['6590', '6590', '2', '1', '0'])

    def test_parity(self):
        for n in range(2, 17):
            ticks = reference_count(n)['period']
            frames, _ = parity_trace(n, ticks)
            answer = [n, ticks]
            for kind in ('prefix', 'auxiliary'):
                d, k, winner = 0, 1, None
                for i in range(2*n-2):
                    key = i+1 if kind == 'prefix' else ~i
                    a, b = peak(tuple(key in frame for frame in frames))
                    if a*k > d*b:
                        d, k = a, b
                        winner = i+1 if kind == 'prefix' else i
                answer.extend((d, k, winner))
            out = subprocess.check_output([self.binary, '--parity', str(n)], text=True)
            self.assertEqual(list(map(int, out.split())), answer)

    def test_layout(self):
        for n in range(2, 6):
            ticks = reference_count(n)['period']
            options = list(plans(2*n))
            scores = {}
            for tiles in options:
                sizes = tuple(t.width for t in tiles for _ in range(t.size))
                tape = (1,)*n+(0,)*n
                frames = []
                for _ in range(ticks):
                    ordinary, tape = colored_sweep(tape, sizes, blank)
                    frames.append(relay(n, tiles, ordinary))
                keys = set.union(*frames)
                burden = Counter()
                for key in keys:
                    owner = next(t for t in tiles if t.j <= key[0] < t.j+t.size)
                    burden[owner] += 1
                score = max(burden.values())
                for key in keys:
                    d, k = peak(tuple(key in frame for frame in frames))
                    score = max(score, (d+k-1)//k)
                scores[tiles] = score
            for limit in sorted({3, n+1, 2*n}):
                output = subprocess.check_output(
                    [self.binary, '--layout', str(n), str(limit)], text=True)
                width, cap, length, bound, measured, *path = output.split()
                self.assertEqual(list(map(int, (width, cap, length))), [n, limit, ticks])
                self.assertGreater(int(measured), 0)
                chosen, j = [], 0
                for token in path:
                    tile = Tile(j, 3, token) if token in MODES else Tile(j, int(token))
                    self.assertLessEqual(tile.width, limit)
                    chosen.append(tile)
                    j += tile.size
                self.assertEqual(scores[tuple(chosen)], int(bound))
                self.assertEqual(int(bound), min(value for plan, value in scores.items()
                                                  if max(t.width for t in plan) <= limit))

    def test_long_layout_keys(self):
        # Every width > 32 at n=17 contains one of the two width-33 keys.
        n = 17
        tape = (1,)*n+(0,)*n
        keys = set()
        for _ in range(reference_count(n)['period']):
            frame, tape = colored_sweep(tape, 33, blank)
            keys.update(frame)
        def score(limit):
            output = subprocess.check_output(
                [self.binary, '--layout', '17', str(limit)], text=True)
            return int(output.split()[3])

        small, full = score(32), score(34)
        self.assertGreater(min(Counter(key[0] for key in keys).values()), small)
        self.assertEqual(full, small)

    def test_colors(self):
        for n in range(2, 11):
            ticks = reference_count(n)['period']
            for b in sorted({3, n+1, 2*n}):
                for palette in ('0', '01', '1010'):
                    def color(z, stack):
                        return int(palette[z % len(palette)])

                    tape = (1,)*n+(0,)*n
                    frames = []
                    for _ in range(ticks):
                        frame, tape = colored_sweep(tape, b, color)
                        frames.append(frame)
                    keys = set.union(*frames)
                    best = max(Fraction(*peak(tuple(k in f for f in frames))) for k in keys)
                    output = subprocess.check_output(
                        [self.binary, '--colors', str(n), str(b), palette], text=True)
                    width, size, p, count, d, k, j, word, label, ones = output.split()
                    self.assertEqual(list(map(int, (width, size, p, count))),
                                     [n, b, ticks, len(keys)])
                    winner = (int(j), tuple(map(int, word)),
                              () if label == '-' else tuple(map(int, label)))
                    self.assertIn(winner, keys)
                    data = tuple(winner in frame for frame in frames)
                    self.assertEqual(sum(data), int(ones))
                    self.assertEqual(peak(data), (int(d), int(k)))
                    self.assertEqual(Fraction(int(d), int(k)), best)

    def test_ties(self):
        for n in range(2, 17):
            ticks = reference_count(n)['period']
            frames, _ = ties_trace(n, ticks)
            answer = [n, ticks]
            for kind in ('A', 'R'):
                d, k, winner = 0, 1, 0
                for i in range(n-1-(kind == 'R')):
                    a, b = peak(tuple(frame.get((kind, i), 0) for frame in frames))
                    if a*k > d*b:
                        d, k, winner = a, b, i
                answer.extend((d, k, winner))
            out = subprocess.check_output([self.binary, '--ties', str(n)], text=True)
            self.assertEqual(list(map(int, out.split())), answer)

    def test_dense_and_sparse(self):
        # Compare with ordinary suffix arrays on every short binary word,
        # including words with a suffix terminating at an internal trie node.
        binary = self.binary.with_name('sparse')
        subprocess.run(['g++', '-std=c++17', '-O2', '-I', Path(__file__).parent,
                        '-x', 'c++', '-', '-o', binary], input=r'''
            #include "carry_return_sparse.h"
            using namespace snaperz::complexity;
            int main() {
                for (int n = 0; n <= 14; ++n) {
                    for (int mask = 0; mask < (1 << n); ++mask) {
                        List bits(n+1), ones;
                        for (int i = 0; i < n; ++i) {
                            bits[i] = 1+((mask >> i)&1);
                            if (bits[i] == 2) ones.push_back(i);
                        }
                        auto a = peak(bits, 0), b = sparse_peak(ones, n, 0);
                        if (a.d != b.d || a.k != b.k) return 1;
                    }
                }
                int n = std::numeric_limits<int>::max()-2;
                auto c = sparse_peak({0, n/2, n-1}, n, 0);
                return c.d != 2 || c.k != 1;
            }
        ''', text=True, check=True)
        subprocess.run([binary], check=True)
