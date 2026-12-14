"""Read both kinds of gaps from adjacent ordinary Catalan rows."""

import unittest

from carry_return_ties import Ties, Verify, frame
from local_history_words import Words
from snaperz import reference_count, states, sweep


def particles(row):
    return tuple(i for i, a in enumerate(row) for _ in range(a))


def gaps(row):
    x = particles(row)
    return tuple(b-a for a, b in zip(x, x[1:]))


def literal(row):
    x, y = particles(row), particles(sweep(row))
    values = {}
    for i in range(len(x)-1):
        c = x[i+1]-y[i]
        if i:
            values['C', i] = c
        values['A', i] = y[i+1]-y[i]
        if i+2 < len(x):
            values['R', i] = int((c == 0) != (x[i+1] == x[i+2]))
    return {k: v for k, v in values.items() if v}


def trace(n, ticks):
    row = (n,)+(0,)*(n-1)
    frames, path = [], []
    for _ in range(ticks):
        frames.append(literal(row))
        row = sweep(row)
        path.append(gaps(row))
    return frames, path


def encode(w, frames):
    keys = set().union(*(row.keys() for row in frames))
    return {key: w.build(row.get(key, 0) for row in frames) for key in keys}


class Tests(unittest.TestCase):
    def test_all_rows(self):
        for n in range(2, 9):
            for row in states(n):
                self.assertEqual(frame(gaps(row)), (literal(row), gaps(sweep(row))))

    def test_first_error(self):
        n, ticks = 6, 14
        frames, path = trace(n, ticks)
        w = Words()
        verify = Verify(w, n)
        offers = encode(w, frames)
        self.assertEqual(verify.agree(frames[0], offers, ticks), ticks)
        for t, post in enumerate(path):
            self.assertEqual(verify.after(offers, t), post)
        for key in offers:
            for t in range(ticks):
                bad = w.build(row.get(key, 0) ^ (j == t) for j, row in enumerate(frames))
                self.assertEqual(verify.agree(frames[0], {**offers, key: bad}, ticks), t)

    def test_counter(self):
        for n in range(1, 13):
            table = Ties()
            self.assertEqual(table.packed(n), reference_count(n))
            if n == 1:
                continue
            ticks = table.work.copied+table.work.literals
            frames, _ = trace(n, ticks)
            expected = encode(table.words, frames)
            self.assertEqual(table.histories.keys(), expected.keys())
            for key, h in table.histories.items():
                self.assertTrue(table.words.equal(h.data, expected[key]))

    def test_reversal(self):
        for n in range(2, 19):
            p = reference_count(n)['period']
            frames, path = trace(n, p)
            for t, row in enumerate(frames):
                for i in range(1, n-1):
                    self.assertEqual(row.get(('C', i), 0), path[(n-3-i-t) % p][i])

    def test_long_grammar(self):
        w = Words()
        frames, _ = trace(4, 6)
        offers = encode(w, frames)
        for _ in range(20):
            offers = {key: w.join(x, x) for key, x in offers.items()}
        ticks = 6 << 20
        verify = Verify(w, 4)
        self.assertEqual(verify.agree(frames[0], offers, ticks), ticks)
        for key in (('A', 1), ('C', 1), ('R', 1)):
            x = offers[key]
            late = w.join(w.slice(x, 0, ticks-1), w.letter(w.at(x, ticks-1)^1))
            self.assertEqual(verify.agree(frames[0], {**offers, key: late}, ticks), ticks-1)
