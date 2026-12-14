"""Cross-check active profile clocks against independent ordinary sweeps."""

from collections import Counter
from random import Random
import unittest

from carry_return_stars import (
    CENTER, FALL, HOLD, RESUME, RISE, SAME, ActiveProfiles, Chunks, Event, Part, TimedWalks,
    Verify, star,
)
from local_history_words import Words
from rank_history import D, F, J, U
from snaperz import reference_count, sweep
from test_carry_return_profiles import label, particles


def block(events):
    result = []
    for v in sorted(events):
        kind, seq = events[v]
        counts = tuple(sorted(Counter(seq).items()))
        result.append((v, Part(kind, seq[0], seq[-1], counts)))
    return tuple(result)


def trace(n, samples, laps=1):
    x = (n,) + (0,)*(n-1)
    records, seen, path = {}, {}, [particles(x)]
    recent = [-1]*n
    active = [{} for _ in range(n)]
    while True:
        t = len(path)-1
        x = sweep(x)
        p, q = path[-1], particles(x)
        motions = [F]
        for i in range(1, n):
            m = q[i]-p[i]
            if not m:
                m = J if q[i-1] == p[i] else F
            motions.append(m)
        for i in reversed(range(1, n)):
            m = motions[i]
            if m == F:
                continue
            node = label(p, i, samples)
            key = i, node
            r = min(2, p[i+1]-p[i]) if i+1 < n else 0
            s = min(2, q[i+1]-q[i]) if i+1 < n else 0
            b = sum(all(a-p[a] > i-p[i] for a in range(i+1, j+1))
                    for j in samples if j > i)
            word = records.setdefault(key, [])
            clock = 0
            if word and word[-1].move == U and word[-1].right == 2:
                clock = recent[i]-seen[key]+1
            first = i > 1 and (motions[i-1] != F or seen.get(key, -1) < recent[i-1])
            c = Event(m, r, s, clock, b, t-recent[i]-1, first, block(active[i]))
            word.append(c)
            active[i] = {}
            seen[key] = recent[i] = t
        for i in range(2, n):
            if motions[i] == F:
                continue
            node = label(p, i, samples)
            c = records[i, node][-1]
            v = CENTER if c.move == U else node.count(node[0])-1
            kind = RESUME if c.idle else {D: FALL, U: RISE}.get(motions[i-1], SAME)
            target = c.branch if c.move == U else CENTER if c.move == D else HOLD
            active[i-1].setdefault(v, (kind, []))[1].append(target)
        path.append(q)
        if not q[-1]:
            laps -= 1
            if not laps:
                return path, records


class Tools(unittest.TestCase):
    def test_chunks(self):
        rng = Random(778)
        w = Words()
        groups = Chunks(w)
        for _ in range(35):
            letters, seq = [], []
            for _ in range(rng.randrange(1, 16)):
                kind = rng.randrange(4)
                children = [rng.randrange(6) for _ in range(rng.randrange(1, 9))]
                seq.append(block({CENTER: (kind, children)})[0][1])
                for i, t in enumerate(children):
                    part = Part(kind if not i else SAME, t, t, ((t, 1),))
                    letters.append((not i, part))
            self.assertTrue(w.equal(groups.read(w.build(letters)), w.build(seq)))

    def test_star(self):
        pieces = block({CENTER: (SAME, [0, 0, 1]), 0: (SAME, [HOLD, CENTER, CENTER]),
                        1: (FALL, [CENTER, HOLD])})
        self.assertTrue(star(pieces, 1, FALL, 1, 8))
        self.assertFalse(star(pieces, 1, FALL, 1, 9))
        # A balanced closed loop at a different vertex cannot be left unused.
        bad = block({CENTER: (RISE, [0]), 0: (SAME, [CENTER]), 1: (SAME, [HOLD])})
        self.assertFalse(star(bad, CENTER, RISE, CENTER, 3))

    def test_active_prefix(self):
        samples = (1, 3, 5, 7)
        path, data = trace(8, samples)
        w = Words()
        walks = TimedWalks(w)
        for i in range(1, 8):
            stacks = {v: w.build(seq) for (j, v), seq in data.items() if i == j}
            for t, p in enumerate(path):
                start = label(path[0], i, samples)
                end, counts, rest = walks.through(stacks, t, start)
                self.assertEqual(end, label(p, i, samples))
                self.assertEqual(walks.duration(stacks, counts)+rest, t)


class VerifyTests(unittest.TestCase):
    def test_prefixes(self):
        for n in range(2, 12):
            for samples in ((), range(n), range(0, n, 2)):
                path, data = trace(n, samples)
                w = Words()
                check = Verify(w, samples)
                offers = {key: w.build(seq) for key, seq in data.items()}
                for t in (0, 1, len(path)//2, len(path)-2, len(path)-1):
                    result = check.prefix(n, offers, t, exclude_return=False)
                    self.assertEqual(result.positions, path[t])
                self.assertIsNone(check.prefix(n, offers, len(path)-1))

    def test_every_event(self):
        for n in range(2, 6):
            path, data = trace(n, range(n))
            w = Words()
            check = Verify(w, range(n))
            offers = {key: w.build(seq) for key, seq in data.items()}
            for key, seq in data.items():
                for j, c in enumerate(seq):
                    altered = [c._replace(right=(c.right+1) % 3), c._replace(after=(c.after+1) % 3),
                               c._replace(idle=c.idle+1), c._replace(delay=c.delay+1),
                               c._replace(first=not c.first), c._replace(branch=c.branch+1)]
                    if c.block:
                        altered.append(c._replace(block=()))
                    altered.extend(c._replace(move=m) for m in (U, D, J) if m != c.move)
                    for alt in altered:
                        bad = {**offers, key: w.build(seq[:j]+[alt]+seq[j+1:])}
                        self.assertIsNone(check.prefix(n, bad, len(path)-1, False),
                                          (n, key, c, alt))

    def test_groups_and_delays(self):
        n = 11
        path, data = trace(n, range(n))
        w = Words()
        check = Verify(w, range(n))
        offers = {key: w.build(seq) for key, seq in data.items()}
        cases = {}
        for key, seq in data.items():
            for j, c in enumerate(seq):
                if c.delay:
                    cases["timer"] = key, j, c._replace(delay=c.delay+1)
                if c.idle and c.block:
                    cases["idle"] = key, j, c._replace(idle=c.idle-1)
                if c.block and len(c.block) > 1:
                    cases["flow"] = key, j, c._replace(block=c.block[:1])
                if key[0] > 1 and not c.first:
                    cases["group"] = key, j, c._replace(first=True)
        self.assertEqual(set(cases), {"timer", "idle", "flow", "group"})
        for key, j, alt in cases.values():
            seq = data[key]
            bad = {**offers, key: w.build(seq[:j]+[alt]+seq[j+1:])}
            self.assertIsNone(check.prefix(n, bad, len(path)-1, False))

    def test_long_grammar(self):
        n, samples = 4, range(4)
        path, data = trace(n, samples)
        w = Words()
        check = Verify(w, samples)
        # The second lap starts with the groups pending at the root.
        _, both = trace(n, samples, laps=2)
        repeated = {key: w.build(both[key][len(seq):]) for key, seq in data.items()}
        for _ in range(22):
            repeated = {key: w.join(x, x) for key, x in repeated.items()}
        offers = {key: w.join(w.build(seq), repeated[key]) for key, seq in data.items()}
        p = len(path)-1
        result = check.prefix(n, offers, p*((1 << 22)+1)-2, False)
        self.assertEqual(result.positions, path[-3])


class CountTests(unittest.TestCase):
    def test_discovery(self):
        table = ActiveProfiles()
        copies = 0
        for n in range(1, 13):
            for samples in ((), range(0, n, 2), range(n)):
                self.assertEqual(table.packed(n, samples), reference_count(n))
                copies += table.work.copied
                path, data = trace(n, samples)
                w = table.words
                for key, seq in data.items():
                    i, v = key
                    if v == label(path[-2], i, samples):
                        seq = seq[:-1]
                    x = table.histories[key].data if key in table.histories else 0
                    self.assertTrue(w.equal(x, w.build(seq)), (n, samples, key))
        self.assertGreater(copies, 0)

    def test_conflict(self):
        table = ActiveProfiles()
        self.assertEqual(table.packed(13), reference_count(13))
        self.assertGreater(table.work.longest, 1)
        self.assertGreater(table.work.conflicts, 0)
