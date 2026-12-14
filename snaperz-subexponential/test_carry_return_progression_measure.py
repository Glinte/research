"""Check arithmetic-progression reuse against literal pairs of occurrences."""

from collections import Counter
from fractions import Fraction
from math import ceil, gcd
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import unittest

from snaperz import reference_count
from test_carry_return_parity import trace as parity_trace
from test_carry_return_ties import trace as ties_trace


def expected(word, k, q):
    n = len(word)
    groups = {}
    for s in range(1, q+1):
        for x in range(n-(k-1)*s):
            groups.setdefault(tuple(word[x:x+k*s:s]), []).append((x, s))
    cover = [set() for _ in range(8)]
    sources = [set() for _ in range(q+1)]
    for group in groups.values():
        for x, s in group:
            pts = range(x, x+k*s, s)
            for y, t in group:
                if x == y and s == t:
                    continue
                past = y+(k-1)*t < x
                separate = past or x+(k-1)*s < y
                compatible = separate or (x-y) % gcd(s, t)
                one = separate or (s == t and (x-y) % s)
                plain = separate and s == t == 1
                prior_plain = past and s == t == 1
                prior_one = past or (s == t and y%s < x%s)
                prior = past or any(s%d == t%d == 0 and y%d < x%d
                                    for d in range(2, min(s, t)+1))
                for marked, valid in zip(cover, (True, compatible, one, past, plain,
                                                 prior_plain, prior_one, prior)):
                    if valid:
                        marked.update(pts)
                if s == t and (y%s < x%s or (y%s == x%s and y+k*s <= x)):
                    sources[s].add(x)
    best = stride = 0
    for s in range(1, q+1):
        occupied = set()
        for x in sorted(sources[s]):
            pts = range(x, x+k*s, s)
            if occupied.isdisjoint(pts):
                occupied.update(pts)
        if s == 1 or len(occupied) > best:
            best, stride = len(occupied), s
    counts = [n-len(c) for c in cover]
    return [n, k, q, *counts[:5], stride, best], [n, k, q, *counts[5:]]


def block_plan(word, k, q, width):
    known = set()
    copied = changed = extra = 0

    def trial(begin, end, s):
        words = set(known)
        count = 0
        for a in range(s):
            lane = [word[i] for i in range(begin, end) if i%s == a]
            next_free = 0
            latest = {}
            for x in range(len(lane)-k+1):
                key = tuple(lane[x:x+k])
                if x >= next_free and (key in words or latest.get(key, x+k) <= x):
                    count += 1
                    next_free = x+k
                latest.setdefault(key, x+k)
            words.update(latest)
        return count, words

    for begin in range(0, len(word), width):
        end = min(begin+width, len(word))
        plans = [trial(begin, end, s) for s in range(1, q+1)]
        def score(s):
            return (k-1)*plans[s-1][0]-(s if s > 1 else 0)
        s = max(range(1, q+1), key=score)
        count, known = plans[s-1]
        copied += k*count
        if s > 1:
            changed += 1
            extra += s
    return [len(word), k, q, width, copied, changed, extra]


def lower_bounds(word, tests, q):
    """Enumerate pairs, outer divisors, bands and every last cut."""
    n = len(word)
    scale = 1 << 20
    weights = [[[scale//n]*n for _ in range(q+1)] for _ in range(2)]
    for k in tests:
        covered = [[set() for _ in range(q+1)] for _ in range(2)]
        pairs = {}
        for s in range(1, q+1):
            for x in range(n-(k-1)*s):
                pairs.setdefault(word[x:x+k*s:s], []).append((x, s))
        for group in pairs.values():
            for x, s in group:
                pts = range(x, x+k*s, s)
                for y, t in group:
                    past = y+(k-1)*t < x
                    if s == t == 1 and past:
                        for c in covered:
                            c[1].update(pts)
                    if s > 1 and (past or (s == t and y%s < x%s)):
                        covered[0][s].update(pts)
                    for r in range(2, s+1):
                        if s%r:
                            continue
                        earlier = any(s%d == t%d == 0 and y%d < x%d
                                      for d in range(r, min(s, t)+1, r))
                        if past or earlier:
                            covered[1][r].update(pts)
        for config in range(2):
            for r in range(1, q+1):
                for i in range(n):
                    if i not in covered[config][r]:
                        dst = weights[config][r]
                        dst[i] = max(dst[i], scale//(k-1))

    def solve(config):
        w = weights[config]
        best = [0]
        for j in range(1, n+1):
            cost = best[j-1]+2*w[1][j-1]
            for i in range(j):
                for r in range(2, q+1):
                    m = max(2, q//r) if config else 2
                    count = max(sum(w[r][i:j]), r*scale)
                    price = 2*scale+count+Fraction(count-r*scale, m-1)
                    cost = min(cost, best[i]+price)
            best.append(cost)
        return max(0, ceil(Fraction(best[n], scale))-2)

    ordinary = max(0, 2*ceil(Fraction(sum(weights[0][1]), scale))-2)
    return [n, q, len(tests), ordinary, solve(0), solve(1)]


def exceptional(word, roots, q):
    sizes = {a*(1 << k) for k in range(len(word).bit_length()) for a in (5, 7)}
    result = []
    scale = 1 << 24
    for root in roots:
        if root > len(word):
            continue
        for mode in ('g', 'Z'):
            if mode == 'Z' and root not in sizes:
                continue
            lengths = {1: root}
            for d in range(2, q+1):
                k = max(n for n in range(1, root+1) if (n-1)*d < root)
                if mode == 'Z':
                    candidates = [m for m in sizes if all((m-1)*(d//b) < v
                                  for b, v in lengths.items() if not d%b)]
                    if not candidates:
                        break
                    k = max(candidates)
                lengths[d] = k
            if len(lengths) != q:
                continue
            starts = range(len(word)-root+1)
            freq = []
            for d, k in lengths.items():
                samples = [word[x:x+k*d:d] for x in starts]
                count = Counter(samples)
                freq.append([count[u] for u in samples])
            maximum = [max(row) for row in zip(*freq)]
            fields = len(word), q, root, mode, maximum.count(1), sum(scale//a for a in maximum)
            result.append(' '.join(map(str, (*fields, scale*sum(lengths.values())))))
    return result


@unittest.skipUnless(shutil.which('g++'), 'C++17 compiler required')
class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.binary = Path(tmp.name)/'progressions'
        subprocess.run(['g++', '-std=c++17', '-O2',
                        Path(__file__).with_name('carry_return_progression_measure.cpp'),
                        '-o', cls.binary], check=True)

    def verify(self, word, k, q, *args):
        if not args:
            args = ('--word', ''.join(map(str, word)))
        for flags, ref in zip(([], ['--prior']), expected(word, k, q)):
            out = subprocess.check_output([self.binary, *flags, *map(str, (*args, k, q))],
                                          text=True)
            self.assertEqual(list(map(int, out.split())), ref, (args, word, k, q))

    def test_literal(self):
        rng = random.Random(384)
        for _ in range(90):
            a = rng.choice((2, 3, 7))
            word = [rng.randrange(a) for _ in range(rng.randrange(1, 46))]
            self.verify(word, rng.randrange(2, 8), rng.randrange(1, 9))
        for word, k, q in [('0'*55, 3, 9), ('01234567'*10, 2, 64),
                           ('010'*75, 64, 5), ('001'*75, 65, 5),
                           ('003'*75, 65, 5), ('01234'*19, 110, 64)]:
            self.verify(word, k, q)

    def test_circuits(self):
        for n in range(3, 13):
            p = reference_count(n)['period']
            rows, _ = ties_trace(n, p)
            for mode, i in [('A', n-2), ('R', (n-3)//2)]:
                self.verify([r.get((mode, i), 0) for r in rows], 4, 5, mode, n, i)
            rows, _ = parity_trace(n, p)
            for mode, i in [('V', n), ('P', n-1)]:
                key = i if mode == 'V' else ~i
                self.verify([int(key in r) for r in rows], 3, 4, mode, n, i)

    def test_blocks(self):
        rng = random.Random(3912)
        left = [rng.randrange(10) for _ in range(24)]
        right = [rng.randrange(10) for _ in range(24)]
        paired = [x for pair in zip(left, right) for x in pair]
        inputs = [(left+right+paired, 6, 8, 48), ('123'*80, 65, 5, 135),
                  ('0'*96, 7, 64, 15), (left, 22, 3, 5)]
        self.assertEqual(block_plan(*inputs[0])[-2:], [1, 2])
        for _ in range(50):
            inputs.append(([rng.randrange(2) for _ in range(120)],
                           rng.randrange(2, 8), rng.randrange(1, 10), rng.randrange(10, 55)))
        for text, k, q, width in inputs:
            args = ['--blocks', str(width), '--word', ''.join(map(str, text)), str(k), str(q)]
            out = subprocess.check_output([self.binary, *args], text=True)
            self.assertEqual(list(map(int, out.split())), block_plan(text, k, q, width), args)

    def test_lower(self):
        rng = random.Random(138)
        cases = [('00'*9, 8), ('00111'*5, 16), ('01', 1), ('0', 2)]
        for _ in range(20):
            word = ''.join(str(rng.randrange(2)) for _ in range(rng.randrange(3, 30)))
            cases.append((word, rng.randrange(1, 10)))
        tests = (2, 4, 5, 7, 10, 15, 20)
        for word, q in cases:
            args = ['--lower', '--word', word, ','.join(map(str, tests)), str(q)]
            out = subprocess.check_output([self.binary, *args], text=True)
            self.assertEqual(list(map(int, out.split())), lower_bounds(word, tests, q), args)

    def test_exceptional(self):
        rng = random.Random(3175)
        roots = [1, 2, 5, 7, 10, 14, 17, 20, 28, 40, 56, 80, 120]
        patterns = ['0', '01'*31, '00317'*33]
        patterns.extend(''.join(str(rng.randrange(3)) for _ in range(122)) for _ in range(4))
        for word in patterns:
            for q in (1, 2, 4, 7, 16, 64):
                args = ['--exceptional', '--word', word, ','.join(map(str, roots)), str(q)]
                out = subprocess.check_output([self.binary, *args], text=True)
                self.assertEqual(out.splitlines(), exceptional(word, roots, q))

    def test_invalid(self):
        for args in ('A 4 3 2 3', 'R 4 2 2 3', 'P 4 6 2 3', 'V 4 7 2 3',
                     'V 4 1 1 3', 'P 4 1 2 65', 'A 4 1 2 2 1',
                     '--word xyz 2 1', '--word 000 2 0', '--lower --word 101 2,3 17',
                     '--lower --word 000 3,2 1', '--lower --word 010 2, 4'):
            p = subprocess.run([self.binary, *args.split()], capture_output=True)
            self.assertNotEqual(p.returncode, 0)


if __name__ == '__main__':
    unittest.main()
