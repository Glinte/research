"""Cross-check profile visits against unretimed occupancy sweeps."""

from random import Random
import unittest

from carry_return_profiles import (
    ProfileHistories, Record, TreeWalks, Verify, branches, child, parent, profiles, recorded,
)
from local_history_words import Words
from rank_history import D, F, J, U
from snaperz import reference_count, states, sweep


def particles(x):
    return tuple(i for i, a in enumerate(x) for _ in range(a))


def label(row, i, samples):
    depths = tuple(j-p for j, p in enumerate(row))
    return (depths[i],) + tuple(min(depths[i:j+1]) for j in sorted(samples) if i < j)


class WalkTests(unittest.TestCase):
    def test_nodes(self):
        for n in range(1, 9):
            for x in states(n):
                p = particles(x)
                for samples in ((), range(n), range(1, n, 2)):
                    q, data = recorded(p, samples)
                    self.assertEqual(q, particles(sweep(x)))
                    before, after = profiles(p, samples), profiles(q, samples)
                    for i, node in enumerate(before):
                        self.assertEqual(node, label(p, i, samples))
                        c = data[i, node]
                        expected = node
                        if c.move == U:
                            expected = child(node, c.branch)
                        if c.move == D:
                            expected = parent(node)
                        self.assertEqual(after[i], expected)

    def test_prefixes(self):
        rng = Random(23)
        words = Words()
        walks = TreeWalks(words)
        for _ in range(25):
            origin = node = rng.choice([(0, 0), (1, 0), (2, 1), (2, 2)])
            offers, used = {}, {}
            path = [(origin, {})]
            for _ in range(35):
                options = [Record(F, 0, 0), Record(J, 0, 0)]
                if node[0] < 4:
                    options += [Record(U, 0, 0, branch=b) for b in branches(node)]
                if node[0]:
                    options += [Record(D, 0, 0)] * 2
                c = rng.choice(options)
                offers[node] = words.join(offers.get(node, 0), words.letter(c))
                used[node] = used.get(node, 0)+1
                if c.move == U:
                    node = child(node, c.branch)
                elif c.move == D:
                    node = parent(node)
                path.append((node, used.copy()))
            for t, expected in enumerate(path):
                self.assertEqual(walks.read(offers, t, origin), expected)
            self.assertIsNone(walks.read(offers, len(path), origin))

    def test_long_branches(self):
        w = Words()
        start = (0, 0)
        left, right = child(start, 0), child(start, 1)
        down = w.letter(Record(D, 0, 0))
        pair = w.build([Record(U, 0, 0, branch=b) for b in (0, 1)])
        for _ in range(75):
            down, pair = w.join(down, down), w.join(pair, pair)
        laps = 1 << 75
        offers = {start: pair, left: down, right: down}
        self.assertEqual(TreeWalks(w).read(offers, 4*laps-1, start),
                         (right, {start: 2*laps, left: laps, right: laps-1}))


def trace(n, samples):
    x = (n,) + (0,)*(n-1)
    records, seen, path = {}, {}, [particles(x)]
    while True:
        t = len(path)-1
        x = sweep(x)
        p, q = path[-1], particles(x)
        for i, j in enumerate(p):
            node = label(p, i, samples)
            key = i, node
            move = q[i]-j
            if not move and i and q[i-1] == j:
                move = J
            right = min(2, p[i+1]-j) if i+1 < n else 0
            after = min(2, q[i+1]-q[i]) if i+1 < n else 0
            # A selected rank is counted if every intervening depth
            # strictly exceeds this rank's current depth.
            k = sum(all(a-p[a] > i-j for a in range(i+1, r+1)) for r in samples if r > i)
            word = records.setdefault(key, [])
            clock = 0
            if word and word[-1].move == U and word[-1].right == 2:
                clock = t-seen[key]
            word.append(Record(move, right, after, clock, k))
            seen[key] = t
        path.append(q)
        if not q[-1]:
            return path, records


class VerifyTests(unittest.TestCase):
    def test_prefixes(self):
        for n in range(1, 13):
            for samples in ((), range(0, n, 2), range(n)):
                path, data = trace(n, samples)
                w = Words()
                check = Verify(w, samples)
                offers = {key: w.build(seq) for key, seq in data.items()}
                for t in {0, 1, len(path)//2, len(path)-2, len(path)-1}:
                    result = check.prefix(n, offers, t, exclude_return=False)
                    self.assertEqual(result.positions, path[t])
                self.assertIsNone(check.prefix(n, offers, len(path)-1))

    def test_tampering(self):
        n = 9
        samples = {2, 5, 6, 8}
        path, data = trace(n, samples)
        w = Words()
        check = Verify(w, samples)
        offers = {key: w.build(seq) for key, seq in data.items()}
        rng = Random(23)
        legal_alternatives = 0
        for key, seq in data.items():
            i, node = key
            j = rng.randrange(len(seq))
            c = seq[j]
            cases = [c._replace(right=(c.right+1) % 3),
                     c._replace(move=F if c.move != F else U),
                     c._replace(after=(c.after+1) % 3),
                     c._replace(delay=c.delay+1)]
            for k, item in enumerate(seq):
                if item.right or i+1 == n:
                    continue
                choices = [b for b in branches(node)
                           if b != item.branch and (b or i+1 not in samples)]
                if choices:
                    legal_alternatives += 1
                    alt = item._replace(branch=choices[0])
                    bad = {**offers, key: w.build(seq[:k]+[alt]+seq[k+1:])}
                    self.assertIsNone(check.prefix(n, bad, len(path)-1, False))
                    break
            for alt in cases:
                bad = {**offers, key: w.build(seq[:j]+[alt]+seq[j+1:])}
                self.assertIsNone(check.prefix(n, bad, len(path)-1, False))
        self.assertGreater(legal_alternatives, 8)

    def test_repeated_lap(self):
        n, samples = 7, (2, 4, 6)
        path, data = trace(n, samples)
        w = Words()
        check = Verify(w, samples)
        offers = {key: w.build(seq) for key, seq in data.items()}
        for _ in range(32):
            offers = {key: w.join(x, x) for key, x in offers.items()}
        p = len(path)-1
        answer = check.prefix(n, offers, p*(1 << 32)-3, False)
        self.assertEqual(answer.positions, path[-4])


class CountTests(unittest.TestCase):
    def test_discovery(self):
        counter = ProfileHistories()
        copied = 0
        for n in range(1, 13):
            for samples in ((), range(0, n, 2), range(n)):
                self.assertEqual(counter.packed(n, samples), reference_count(n))
                copied += counter.work.copied
                path, records = trace(n, samples)
                w = counter.words
                for key, seq in records.items():
                    if key[1] == label(path[-2], key[0], samples):
                        seq = seq[:-1]
                    x = counter.histories[key].data if key in counter.histories else 0
                    self.assertTrue(w.equal(x, w.build(seq)), (n, samples, key))
        self.assertGreater(copied, 0)

    def test_invalid(self):
        counter = ProfileHistories()
        for n, subset in ((0, ()), (2, {2}), (5, {-1}), (3, {0.5})):
            with self.assertRaises(ValueError):
                counter.packed(n, subset)

    def test_all_samples(self):
        counter = ProfileHistories()
        self.assertEqual(counter.packed(15), reference_count(15))
        self.assertGreater(counter.work.longest, 1)
