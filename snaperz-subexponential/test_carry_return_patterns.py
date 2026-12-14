"""Check Fredkin window indicators directly against ordinary sweeps."""

import unittest

from carry_return_patterns import Patterns, Verify, sweep
from local_history_words import Words
from snaperz import reference_count, sweep as ordinary


def trace(n, b, ticks):
    row = (n,)+(0,)*(n-1)
    observed, path = [], []
    for _ in range(ticks):
        tape = tuple(bit for a in row for bit in (1,)*a+(0,))
        path.append(tape)
        observed.append(sweep(tape, b)[0])
        row = ordinary(row)
    return observed, path


def encode(w, frames):
    return {key: w.build(int(key in f) for f in frames) for key in set.union(*frames)}


class Tests(unittest.TestCase):
    def test_sweeps(self):
        for n in range(2, 8):
            for b in range(3, 2*n+1):
                ticks = reference_count(n)['period']
                frames, path = trace(n, b, ticks+1)
                w = Words()
                verify = Verify(w, n, b)
                offers = encode(w, frames[:-1])
                self.assertEqual(verify.agree(frames[0], offers, ticks), ticks)
                for t in range(ticks):
                    self.assertEqual(verify.after(offers, t), path[t+1])

    def test_first_error(self):
        for n, b in ((4, 3), (4, 5), (4, 8)):
            ticks = 7
            frames, _ = trace(n, b, ticks)
            w = Words()
            verify = Verify(w, n, b)
            offers = encode(w, frames)
            for key, x in offers.items():
                for t in range(ticks):
                    bad = w.build(w.at(x, i) ^ (i == t) for i in range(ticks))
                    self.assertEqual(verify.agree(frames[0], {**offers, key: bad}, ticks), t)
                absent = offers.copy()
                del absent[key]
                first = next(t for t, f in enumerate(frames) if key in f)
                self.assertEqual(verify.agree(frames[0], absent, ticks), first)

    def test_counter(self):
        for n in range(1, 9):
            for b in {3, max(3, n), max(3, 2*n)}:
                table = Patterns()
                self.assertEqual(table.packed(n, b), reference_count(n))
                if n == 1:
                    continue
                count = table.work.copied+table.work.literals
                frames, _ = trace(n, b, count)
                expected = encode(table.words, frames)
                self.assertEqual(table.histories.keys(), expected.keys())
                for key, h in table.histories.items():
                    self.assertTrue(table.words.equal(h.data, expected[key]))

    def test_long_grammar(self):
        for b in (3, 4, 6):
            w = Words()
            frames, _ = trace(3, b, 5)
            offers = encode(w, frames)
            for _ in range(22):
                offers = {key: w.join(x, x) for key, x in offers.items()}
            ticks = 5 << 22
            verify = Verify(w, 3, b)
            self.assertEqual(verify.agree(frames[0], offers, ticks), ticks)
            key = next(iter(offers))
            x = offers[key]
            offers[key] = w.join(w.slice(x, 0, ticks-1), w.letter(1-w.at(x, ticks-1)))
            self.assertEqual(verify.agree(frames[0], offers, ticks), ticks-1)
