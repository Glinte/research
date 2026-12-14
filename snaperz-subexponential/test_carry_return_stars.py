"""Cross-check active profile clocks against independent ordinary sweeps."""

from collections import Counter
from random import Random
import unittest

from carry_return_stars import (
    CENTER, FALL, HOLD, RESUME, RISE, SAME, Chunks, Event, Part, TimedWalks, star,
)
from local_history_words import Words
from rank_history import D, F, J, U
from snaperz import sweep
from test_carry_return_profiles import label, particles


def block(events):
    result = []
    for v in sorted(events):
        kind, seq = events[v]
        counts = tuple(sorted(Counter(seq).items()))
        result.append((v, Part(kind, seq[0], seq[-1], counts)))
    return tuple(result)


def trace(n, samples):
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
