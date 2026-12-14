"""Cross-check rounded-gap predictors against literal controlled swaps."""

import random
import unittest

from local_history_words import Words
from paired_arch import walks
from paired_gap import Gaps, Record, Verify, frame, initial
from snaperz import reference_count


def trace(m, contacts):
    h = walks(2*m)
    p = len(h[0])
    rows = []
    for t in range(p):
        s = (t+1) % p
        gap = [[-1]+[(y[k]-x[k])//2 for x, y in zip(h, h[1:])] for k in (t-1,t,s)]
        a, b, c = gap
        blocked = [0]*m
        tied = [int(g == 0) for g in b[1:]]+[0]
        row = {}
        for j, path in enumerate(h):
            blocked[j] = int(b[j] == 1 and tied[j])
            free = (path[t-1]+path[s])//2-path[t]+blocked[j]
            row['gap', j] = Record(a[j], b[j], c[j], free)
        for j in range(1, m):
            if contacts:
                for k in (j-1, j):
                    if tied[k]:
                        row['U' if blocked[k] else 'V', j] = 1
            elif j in (1, 3, 7):
                assert not tied[j] or blocked[j]
            elif j < m-1 and (b[j] == 1) != bool(tied[j]):
                row['R', j] = 1
        rows.append(row)
    return rows


def encode(w, rows):
    return {key: w.build(row.get(key, 0) for row in rows)
            for key in set().union(*(row.keys() for row in rows))}


class Tests(unittest.TestCase):
    def test_literal(self):
        for m in range(1, 14):
            for contacts in (False, True):
                state = initial(m)
                for row in trace(m, contacts):
                    actual, state = frame(state, contacts)
                    self.assertEqual(actual, row)
                self.assertEqual(state, initial(m))

    def test_counters(self):
        for n in range(2, 15, 2):
            for contacts in (False, True):
                table = Gaps()
                self.assertEqual(table.packed(n, contacts), reference_count(n))
                rows = trace(n//2, contacts)
                for key, history in table.histories.items():
                    for t in range(table.words.size[history.data]):
                        self.assertEqual(table.words.at(history.data, t), rows[t % len(rows)].get(key, 0))
        for bad in (0, 3, 5.0):
            with self.assertRaises(ValueError):
                Gaps().packed(bad)

    def test_independent_offsets(self):
        rng = random.Random(1903)
        m = 7
        for contacts in (False, True):
            rows = trace(m, contacts)
            w = Words()
            verify = Verify(w, m, contacts)
            keys = sorted(encode(w, rows))
            for _ in range(80):
                # Before the discrepancy, an entire prefix of the copy is correct.
                stop = rng.randrange(1, 20)
                offsets = {key: rng.randrange(len(rows)) if rng.randrange(3) == 0 else 0
                           for key in keys}
                target = rows[:stop]
                for t in range(stop, 32):
                    proposed = {}
                    for key in keys:
                        value = rows[(t+offsets[key]) % len(rows)].get(key, 0)
                        if value:
                            proposed[key] = value
                    target.append(proposed)
                expected = next((t for t, v in enumerate(target) if rows[t] != v), 32)
                offers = encode(w, target)
                self.assertEqual(verify.agree(rows[0], offers, 32), expected)
                state = initial(m)
                for t in range(expected):
                    _, state = frame(state, contacts)
                    self.assertEqual(verify.after(offers, t), state)

    def test_long_copy(self):
        m = 4
        for contacts in (False, True):
            rows = trace(m, contacts)
            w = Words()
            offers = encode(w, rows)
            for _ in range(24):
                offers = {key: w.join(x, x) for key, x in offers.items()}
            ticks = len(rows) << 24
            verify = Verify(w, m, contacts)
            self.assertEqual(verify.agree(rows[0], offers, ticks), ticks)
            aux = next(key for key in offers if key[0] != 'gap')
            old = offers[aux]
            offers[aux] = w.join(w.slice(old, 0, ticks-1), w.letter(1-w.at(old, ticks-1)))
            self.assertEqual(verify.agree(rows[0], offers, ticks), ticks-1)


if __name__ == '__main__':
    unittest.main()
