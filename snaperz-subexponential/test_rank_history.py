"""Independent checks for position-indexed particle history counters."""

import unittest
from itertools import product
from math import lcm
from random import Random

import snaperz
from rank_history import (BLANK, D, F, FAR, J, NESTED, OUTER, RULE, U, VISIT, RankHistories,
                          Verify, Visit, Walks, Words, moduli, sweep)


def direct(stacks, ticks, j=0):
    counts = [0]*len(stacks)
    for _ in range(ticks):
        if counts[j] == len(stacks[j]):
            return None
        m = stacks[j][counts[j]]
        counts[j] += 1
        if m in (U, D):
            j += m
            if not 0 <= j < len(stacks):
                return None
    return j, counts


class WalkTests(unittest.TestCase):
    def setUp(self):
        self.words = Words()
        self.walks = Walks(self.words)

    def check(self, stacks, origin=0):
        offers = [self.words.build(Visit(m, 0, 0) for m in stack) for stack in stacks]
        for t in range(sum(map(len, stacks))+2):
            answer = direct(stacks, t, origin)
            self.assertEqual(self.walks.read(offers, t, origin), answer, (stacks, t))
            if answer is None:
                break
            j, counts = answer
            self.assertEqual(self.walks.exits(offers, j, counts[j], origin), counts)

    def test_short(self):
        for moves in product((U, D, F), repeat=6):
            self.check([moves[:2], moves[2:4], moves[4:]])

    def test_broken_and_complete(self):
        rng = Random(87)
        for _ in range(120):
            n = rng.randrange(2, 9)
            stacks = [[] for _ in range(n)]
            j = origin = rng.randrange(n)
            for _ in range(70):
                m = rng.choice([F, J] + [U]*(j > 0) + [D]*(j < n-1))
                stacks[j].append(m)
                if m in (U, D):
                    j += m
            self.check(stacks, origin)
            stacks[rng.randrange(n)].clear()
            self.check(stacks, origin)

    def test_large(self):
        w = self.words
        offers = [w.build(Visit(m, 0, 0) for m in row)
                  for row in ((F, D), (D, U), (F, F, U))]
        for _ in range(90):
            offers = [w.join(x, x) for x in offers]
        laps = 1 << 90
        self.assertEqual(self.walks.read(offers, 7*laps-1),
                         (1, [2*laps, 2*laps-1, 3*laps]))
        self.assertEqual(self.walks.read(offers, 7*laps),
                         (0, [2*laps, 2*laps, 3*laps]))
        self.assertIsNone(self.walks.read(offers, 7*laps+1))


def particles(row):
    return tuple(j for j, b in enumerate(row) for _ in range(b))


def trace(n, steps, gaps="both"):
    """Derive all stored fields directly from consecutive occupancy rows."""
    row = (n,) + (0,)*(n-1)
    path = [particles(row)]
    last, records = {}, {}
    pending = [set() for _ in row]
    for t in range(steps):
        row = snaperz.sweep(row)
        p, q = path[-1], particles(row)
        for i, j in enumerate(p):
            m = q[i]-j
            if not m and i and q[i-1] == j:
                m = J
            r = min(FAR, p[i+1]-j) if i+1 < n else 0
            after = min(FAR, q[i+1]-q[i]) if i+1 < n else 0
            if gaps in ("before", "arcs", "blanks") or gaps == "close" and not (m == D and r == FAR):
                after = 0
            stack = records.setdefault((i, j), [])
            delay = 0
            if gaps in ("arcs", "blanks"):
                # Track each open excursion through its first return.
                for h in pending[i]:
                    letter = m if gaps == "arcs" else VISIT if j == h-1 else BLANK
                    records[i, h, "arc"].append(letter)
                pending[i].discard(q[i])
                if m == U and r:
                    pending[i].add(j)
                    records.setdefault((i, j, "arc"), []).append(OUTER if r == 1 else NESTED)
            elif stack and stack[-1].move == U and stack[-1].right >= (1 if gaps == "before" else FAR):
                delay = t-last[i, j]
            last[i, j] = t
            stack.append(Visit(m, r, after, delay))
        path.append(q)
    return path, records


class VerifyTests(unittest.TestCase):
    def setUp(self):
        self.w = Words()
        self.verify = Verify(self.w)

    def test_sweep(self):
        for n in range(1, 10):
            for x in snaperz.states(n):
                p = particles(x)
                q, visits = sweep(p)
                self.assertEqual(q, particles(snaperz.sweep(x)))
                for i in range(n-1):
                    self.assertEqual(RULE[visits[i, p[i]][:3]], visits[i+1, p[i+1]].move)

    def test_prefix(self):
        for n in range(2, 17):
            period = snaperz.reference_count(n)["period"]
            steps = min(90, period+2)
            path, records = trace(n, steps)
            offers = {key: self.w.build(stack) for key, stack in records.items()}
            for t, target in enumerate(path):
                frame = self.verify.prefix(n, offers, t)
                if t >= period:
                    self.assertIsNone(frame)
                    frame = self.verify.prefix(n, offers, t, False)
                self.assertEqual(frame.positions, target)
                self.assertEqual(sum(frame.counts.values()), n*t)

    def test_corrupted(self):
        rng = Random(541)
        changes = 0
        for n, steps in ((5, 12), (8, 24), (11, 51), (16, 110)):
            path, records = trace(n, steps)
            offers = {key: self.w.build(stack) for key, stack in records.items()}
            self.assertEqual(self.verify.prefix(n, offers, steps).positions, path[-1])
            # A change in *any* consumed letter must be rejected even
            # if it alters which stacks the walk would try next.
            for _ in range(110):
                key = rng.choice(list(records))
                stack = records[key]
                k = rng.randrange(len(stack))
                a = stack[k]
                b = Visit(*rng.choice(list(RULE)), a.delay)
                if b == a:
                    continue
                changes += 1
                bad = self.w.build([*stack[:k], b, *stack[k+1:]])
                self.assertIsNone(self.verify.prefix(n, {**offers, key: bad}, steps),
                                  (n, key, k, a, b))
            for key, x in offers.items():
                short = self.w.slice(x, 0, self.w.size[x]-1)
                self.assertIsNone(self.verify.prefix(n, {**offers, key: short}, steps))
        self.assertGreater(changes, 300)

    def test_times(self):
        n, steps = 16, 302
        _, records = trace(n, steps)
        offers = {key: self.w.build(stack) for key, stack in records.items()}
        self.assertIsNotNone(self.verify.prefix(n, offers, steps))
        mutations = 0
        for key, stack in records.items():
            for k, a in enumerate(stack):
                if a.delay:
                    wrong = a._replace(delay=a.delay+1)
                    bad = self.w.build([*stack[:k], wrong, *stack[k+1:]])
                    self.assertIsNone(self.verify.prefix(n, {**offers, key: bad}, steps))
                    mutations += 1
                    break
        self.assertGreater(mutations, 5)

    def test_closing_bit(self):
        self.check_reduced("close")

    def test_before_only(self):
        self.check_reduced("before")

    def test_arcs(self):
        self.check_reduced("arcs")

    def test_blanks(self):
        self.check_reduced("blanks")

    def test_blanks_from_clocks(self):
        for n in range(2, 24):
            steps = snaperz.reference_count(n)["period"]
            _, clocks = trace(n, steps, "close")
            _, words = trace(n, steps, "blanks")
            expected = {key: value for key, value in words.items() if len(key) == 3}
            actual = {}
            for (i, j), stack in clocks.items():
                contents = []
                for c in stack:
                    if c.right != FAR:
                        continue
                    contents.extend([BLANK]*(c.delay-1))
                    contents.append(VISIT)
                    if c.move == D:
                        opener = NESTED if c.after else OUTER
                        actual.setdefault((i, j+1, "arc"), []).extend([opener, *contents])
                        contents = []
                self.assertFalse(contents)
            self.assertEqual(expected, actual)

    def check_reduced(self, mode):
        n, steps = 16, 286
        path, records = trace(n, steps, mode)
        checker = Verify(self.w, gaps=mode)
        offers = {key: self.w.build(stack) for key, stack in records.items()}
        for t in range(steps+1):
            frame = checker.prefix(n, offers, t)
            self.assertEqual(frame.positions, path[t])
        # Cover the last letter at each position, including an
        # unpaired departure or a stay with a final arrival.
        mutations = 0
        for key, stack in records.items():
            a = stack[-1]
            if len(key) == 3:
                changes = [NESTED if a == OUTER else OUTER, U if a == D else D]
                if mode == "blanks":
                    changes.append(VISIT if a == BLANK else BLANK)
                short = self.w.build(stack[:-1])
                self.assertIsNone(checker.prefix(n, {**offers, key: short}, steps))
            else:
                changes = [a._replace(right=(a.right+1) % 3),
                           a._replace(after=0 if a.after else FAR)]
                if a.move in (F, J):
                    changes.append(a._replace(move=F if a.move == J else J))
            for b in changes:
                bad = self.w.build([*stack[:-1], b])
                self.assertIsNone(checker.prefix(n, {**offers, key: bad}, steps),
                                  (mode, key, a, b))
                mutations += 1
        self.assertGreater(mutations, 150)

    def test_long_grammar(self):
        self.check_long("both")
        self.check_long("arcs")

    def check_long(self, mode):
        n = 8
        period = snaperz.reference_count(n)["period"]
        path, records = trace(n, period, mode)
        checker = Verify(self.w, gaps=mode)
        offers = {key: self.w.build(stack) for key, stack in records.items()}
        power = 41 if mode == "arcs" else 72
        for _ in range(power):
            offers = {k: self.w.join(x, x) for k, x in offers.items()}
        huge = period << power
        for skip in (0, 1, 7):
            frame = checker.prefix(n, offers, huge-skip, False)
            self.assertEqual(frame.positions, path[-1-skip])
        self.assertIsNone(checker.prefix(n, offers, huge))

    def test_short_residue_clocks(self):
        self.check_residues("both")
        self.check_residues("before")

    def check_residues(self, gaps):
        n, steps = 16, 286
        path, records = trace(n, steps, gaps)
        checker = Verify(self.w, (5, 7, 11), gaps)
        offers = {}
        sample = None
        for key, stack in records.items():
            for c in stack:
                for k, x in checker.encode({key: c}).items():
                    a = offers.get(k, 0)
                    if len(k) == 3 and c.delay >= 11:
                        sample = k, self.w.size[a], x
                    offers[k] = self.w.join(a, self.w.letter(x))
        self.assertIsNotNone(sample)
        for t in (1, 12, 49, 85, 180, steps-2, steps-1, steps):
            frame = checker.prefix(n, offers, t)
            self.assertEqual(frame.positions, path[t])
        key, index, visit = sample
        changed = visit._replace(delay=11+(visit.delay+1) % 11)
        x = offers[key]
        w = self.w
        bad = w.join(w.join(w.slice(x, 0, index), w.letter(changed)),
                     w.slice(x, index+1, w.size[x]))
        for wrong in (bad, w.slice(x, 0, w.size[x]-1)):
            self.assertIsNone(checker.prefix(n, {**offers, key: wrong}, steps))
        # A span too short to identify a duration uniquely is rejected.
        self.assertIsNone(Verify(w, (5, 7), gaps).prefix(n, offers, steps))


class CountTests(unittest.TestCase):
    def test_discovery(self):
        table = RankHistories()
        for n in range(1, 17):
            expected = snaperz.reference_count(n)
            self.assertEqual(table.packed(n), expected)
            t = expected["period"]-1
            self.assertEqual(table.work.copied+table.work.literals, t)
            _, truth = trace(n, t)
            self.assertEqual(table.histories.keys(), truth.keys())
            for key, entries in truth.items():
                self.assertTrue(table.words.equal(table.histories[key].data,
                                                   table.words.build(entries)))
        self.assertGreater(table.work.longest, 1)
        self.assertGreater(table.work.conflicts, 0)

    def test_invalid(self):
        for n in (-1, 0, True, 2.5):
            with self.assertRaises(ValueError):
                RankHistories().packed(n)
        with self.assertRaises(ValueError):
            RankHistories().packed(2, gaps="invalid")

    def test_closing_bit(self):
        self.check_reduced("close")

    def test_before_only(self):
        self.check_reduced("before")

    def test_arcs(self):
        self.check_reduced("arcs")

    def test_blanks(self):
        self.check_reduced("blanks")

    def check_reduced(self, mode):
        for n in (1, 5, 11, 14, 16):
            expected = snaperz.reference_count(n)
            table = RankHistories()
            self.assertEqual(table.packed(n, gaps=mode), expected)
            _, truth = trace(n, expected["period"]-1, mode)
            for key, entries in truth.items():
                self.assertTrue(table.words.equal(table.histories[key].data,
                                                   table.words.build(entries)))
        self.assertEqual(table.packed(14, modular=True, gaps=mode), snaperz.reference_count(14))

    def test_modular(self):
        for n in range(1, 90):
            divisors = moduli(n)
            self.assertLessEqual(max(divisors), 4*n)
            self.assertEqual(lcm(*divisors), lcm(*range(1, 4*n+1)))
            self.assertGreater(lcm(*divisors), 2*4**n)
        table = RankHistories()
        for n in (1, 3, 10, 11, 14):
            self.assertEqual(table.packed(n, modular=True), snaperz.reference_count(n))
        self.assertGreater(table.work.copied, 0)


if __name__ == "__main__":
    unittest.main()
