"""Independent checks for discharge events and their moving frontiers."""

import unittest

from arithmetic_return_family import inverse_sweep
from carry_return_gaps import (
    DROP, PAIR, WALK, Discharges, Drop, Groups, Run, Tail, Verify, Walks, lifetime, start, step,
)
from local_history_words import Words
from snaperz import reference_count, states


def events(path):
    """Derive fields from the literal support diagram."""
    data = {}
    n = len(path[0])
    for t, row in enumerate(path[:-1]):
        occupied = [i for i, x in enumerate(row) if x]
        for j, i in enumerate(occupied):
            left = int(i > 0 and row[i-1] > 0)
            k = occupied[j+1] if j+1 < len(occupied) else n+1
            if k == i+1:
                data.setdefault((i, PAIR), []).append(left)
                continue
            before, gains = t, 0
            while before and i+1 < n and path[before-1][i] and path[before-1][i+1]:
                before -= 1
                gains += i == 0 or not path[before][i-1]
            e = Drop(row[i], left, k, gains, t-before)
            data.setdefault((i, DROP), []).append(e)
            rightmost = max(r for r in range(min(n, k)) if path[t+1][r])
            data.setdefault((k, WALK), []).append(rightmost-i)
    return data


def trace(n, laps=1):
    path = [(n,) + (0,)*(n-1)]
    while laps:
        path.append(inverse_sweep(path[-1]))
        laps -= path[-1] == path[0]
    return path, events(path)


class Gaps(unittest.TestCase):
    def test_frontiers(self):
        for n in range(1, 9):
            for x in states(n):
                y = inverse_sweep(x)
                _, records = step(tuple(map(Tail, x)))
                self.assertEqual(records, {key: seq[0] for key, seq in events([x, y]).items()})
                for k in range(2, n):
                    old = not x[k-1] and x[k]
                    new = not y[k-1] and y[k]
                    if old:
                        self.assertEqual(bool(new), not y[k-1])
                    if new and not old:
                        self.assertGreater(x[k-1], 1)
                        self.assertTrue(x[k-2])
                        self.assertTrue(y[k-2])

    def test_walks(self):
        for n in range(1, 17):
            path, data = trace(n)
            state = start(n)
            actual = {}
            for row in path[1:]:
                state, records = step(state)
                self.assertEqual(tuple(c.x for c in state), tuple(row))
                for key, c in records.items():
                    actual.setdefault(key, []).append(c)
            self.assertEqual(actual, data)
            w = Words()
            walks = Walks(w)
            for k in range(2, n):
                x = w.build(data.get((k, WALK), []))
                _, tag = walks.scan(x, k-2, False, k-2)
                lives = Groups(w).word(w.build(lifetime(w.at(tag, j)) for j in range(w.size[tag])))
                lengths = []
                run = 0
                for row in path:
                    if row[k] and not row[k-1]:
                        run += 1
                    elif run:
                        lengths.append(Run(0, run, 0, 1))
                        run = 0
                self.assertTrue(w.equal(lives, w.build(lengths)))


def variants(n, key, c):
    if key[1] == WALK:
        return [v for v in (-1, 0, 1) if v != c]
    if key[1] == PAIR:
        return [1-c]
    return [c._replace(x=c.x+1), c._replace(x=c.x-1), c._replace(left=1-c.left),
            c._replace(span=c.span+1), c._replace(gains=c.gains+1),
            c._replace(color=n+1 if c.color < n else key[0]+2)]


class VerifyTests(unittest.TestCase):
    def test_prefixes(self):
        for n in range(1, 14):
            path, data = trace(n)
            w = Words()
            check = Verify(w)
            offers = {key: w.build(seq) for key, seq in data.items()}
            state, counts = start(n), {}
            for t, p in enumerate(path):
                frame = check.prefix(n, offers, t)
                self.assertEqual(frame.tails, state)
                self.assertEqual(frame.counts, counts)
                self.assertEqual(tuple(c.x for c in state), p)
                state, items = step(state)
                for key in items:
                    counts[key] = counts.get(key, 0)+1
            self.assertIsNone(check.prefix(n, offers, len(path)))

    def test_corruption(self):
        for n in range(2, 9):
            path, data = trace(n)
            w = Words()
            check = Verify(w)
            offers = {key: w.build(seq) for key, seq in data.items()}
            for key, seq in data.items():
                for j, c in enumerate(seq):
                    for other in variants(n, key, c):
                        if other != c:
                            bad = {**offers, key: w.build(seq[:j]+[other]+seq[j+1:])}
                            frame = check.prefix(n, bad, len(path)-1)
                            self.assertIsNone(frame, (n, key, j, c, other))
                    short = {**offers, key: w.build(seq[:j])}
                    self.assertIsNone(check.prefix(n, short, len(path)-1))

    def test_powers(self):
        n = 7
        path, data = trace(n)
        w = Words()
        check = Verify(w)
        # After the first lap the head reaches the root with a pending 11.
        _, both = trace(n, laps=2)
        repeat = {key: w.build(both[key][len(seq):]) for key, seq in data.items()}
        for _ in range(40):
            repeat = {key: w.join(x, x) for key, x in repeat.items()}
        offers = {key: w.join(w.build(seq), repeat[key]) for key, seq in data.items()}
        ticks = (len(path)-1)*((1 << 40)+1)-3
        self.assertIsNone(check.prefix(n, offers, ticks))
        frame = check.prefix(n, offers, ticks, exclude_return=False)
        self.assertEqual(tuple(s.x for s in frame.tails), path[-4])


class Discovery(unittest.TestCase):
    def test_counts(self):
        table = Discharges()
        longest = conflicts = 0
        for n in range(1, 16):
            self.assertEqual(table.packed(n), reference_count(n))
            longest = max(longest, table.work.longest)
            conflicts += table.work.conflicts
            _, data = trace(n)
            w = table.words
            self.assertEqual(data.keys(), table.histories.keys())
            for key, seq in data.items():
                self.assertTrue(w.equal(w.build(seq), table.histories[key].data), (n, key))
        self.assertGreater(longest, 1)
        self.assertGreater(conflicts, 0)
