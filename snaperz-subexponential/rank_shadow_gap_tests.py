"""Check the two return alternatives on actual laps, including misaligned clocks."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from crossing_duality import retiming_word
from rank_shadow_gap import Match, Totals, closed_tail, lookup, six
from snaperz import states, sweep


def lap(n):
    rows = [(n,)+(0,)*(n-1)]
    while (y := sweep(rows[-1])) != rows[0]:
        rows.append(y)
    return rows, Totals(len(rows), sum(x[-1] for x in rows))


class TestTransfer(unittest.TestCase):
    def test_tail(self):
        for k in range(1, 7):
            for v in states(k):
                dual = retiming_word(v)
                y = v
                values = []
                for g in range(1, 50):
                    values.append(y[-1])
                    self.assertEqual(closed_tail(v, g),
                                     (y == dual, sum(values[1:g-k]) if g > k else 0))
                    y = sweep(y)
        g = 14*(1 << 60)+4
        self.assertEqual(closed_tail((5,1,0,0,0,0), g), (True, 3*(1 << 60)))

    def test_transfers(self):
        laps = [None, None]+[lap(n) for n in range(2, 22)]
        cases = set()
        for n in range(3, len(laps)):
            big, larger = laps[n]
            for m in range(2, n):
                k = n-m
                small, shorter = laps[m]
                starts = {u: s for s, u in enumerate(small) if 2*s < len(small) and u[-1]}
                for r in range(n-1, (len(big)+k+1)//2):
                    s = starts.get(big[r][:m])
                    if s is None:
                        continue
                    sample = Match.read(m, n, s, r)
                    g = next(i for i in range(1, len(small)+1) if small[(s+i)%len(small)][-1])
                    for i in range(g):
                        self.assertEqual(big[r+i][:m], small[s+i])
                    self.assertNotEqual(big[(r+g)%len(big)][:m], small[(s+g)%len(small)])
                    actual = sample.transfer(shorter)
                    self.assertEqual(actual, sample.from_gap(g, small[(s+g)%len(small)]))
                    mirror = len(small) == 2*s+g
                    self.assertEqual(mirror, shorter.visits == 2*sample.small_hits)
                    if not mirror:
                        self.assertGreaterEqual(len(small), 2*(s+g))
                    if actual:
                        self.assertEqual(actual, larger)
                        self.assertEqual(len(big), 2*r-k+g)
                    else:
                        self.assertGreaterEqual(len(big), 2*(r+g)-k)
                    cases.add((mirror, bool(actual), r-s != k))
        self.assertIn((True, True, True), cases)
        self.assertIn((True, True, False), cases)
        self.assertIn((True, False, False), cases)
        self.assertIn((False, False, True), cases)

    def test_six(self):
        w = (5,1,0,0,0,0)
        orbit = [w]
        while len(orbit) < 14:
            orbit.append(sweep(orbit[-1]))
        self.assertEqual(len(set(orbit)), 14)
        self.assertEqual(sweep(orbit[-1]), w)
        self.assertEqual(retiming_word(w), orbit[3])
        self.assertEqual([i for i, x in enumerate(orbit) if x[-1]], [4, 6, 8])
        for m in (114, 146, 242):
            sample = six(m)
            for z in range(1, 16):
                p = 2*sample.s+14*z+4
                self.assertEqual(sample.transfer(Totals(p, 788)), Totals(p+6, 698+3*z))
                self.assertIsNone(sample.transfer(Totals(p, 789)))
                self.assertIsNone(sample.transfer(Totals(p+2, 788)))

    @unittest.skipUnless(shutil.which('g++'), 'C++17 compiler required')
    def test_certificates(self):
        root = Path(__file__).parent
        with tempfile.TemporaryDirectory() as tmp:
            for src in ['rank-shadow-gap.cpp', 'event_clock.cpp']:
                exe = str(Path(tmp)/'verify')
                subprocess.run(['g++', '-O3', '-std=c++17', str(root/src), '-o', exe], check=True)
                if src == 'rank-shadow-gap.cpp':
                    self.assertIn('verified 478', subprocess.check_output([exe], text=True))
                else:
                    self.assertEqual(lookup(114, exe, 100000)['gap'], 98218)
                    self.assertEqual(lookup(242, exe, 300000)['gap'], 296924)
                    self.assertEqual(lookup(146, exe, 200000)['gap_at_least'], 200002)


if __name__ == '__main__':
    unittest.main()
