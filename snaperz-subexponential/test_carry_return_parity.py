"""Verify prefix-parity histories using the ordinary occupancy map."""

from itertools import accumulate
from operator import xor
import unittest

from carry_return_parity import Parity, Verify, frame
from local_history_words import Words
from snaperz import reference_count, states, sweep
from test_carry_return_patterns import encode


def parity(row):
    return tuple(accumulate((bit for a in row for bit in (1,)*a+(0,)), xor))


def literal(row):
    u = parity(row)
    successor = sweep(row)
    v = parity(successor)
    keys = {i for i in range(1, len(u)-1) if v[i]}
    tape = tuple(bit for a in successor for bit in (1,)*a+(0,))
    keys.update(~i for i in range(len(u)-2) if tape[i] ^ u[i+2])
    return keys, v


def trace(n, ticks):
    row = (n,)+(0,)*(n-1)
    frames, path = [], []
    for _ in range(ticks):
        keys, post = literal(row)
        frames.append(keys)
        path.append(post)
        row = sweep(row)
    return frames, path


class Tests(unittest.TestCase):
    def test_all_rows(self):
        for n in range(2, 9):
            for row in states(n):
                self.assertEqual(frame(parity(row)), literal(row))

    def test_first_error(self):
        for n in (3, 5):
            ticks = 11
            frames, path = trace(n, ticks)
            w = Words()
            verify = Verify(w, n)
            offers = encode(w, frames)
            self.assertEqual(verify.agree(frames[0], offers, ticks), ticks)
            for t, post in enumerate(path):
                self.assertEqual(verify.after(offers, t), post)
            for i in range(2*n-2):
                for key in (i+1, ~i):
                    for t in range(ticks):
                        bad = w.build(int(key in f) ^ (j == t) for j, f in enumerate(frames))
                        self.assertEqual(verify.agree(frames[0], {**offers, key: bad}, ticks), t)

    def test_counter(self):
        for n in range(1, 13):
            table = Parity()
            self.assertEqual(table.packed(n), reference_count(n))
            if n == 1:
                continue
            ticks = table.work.copied+table.work.literals
            frames, _ = trace(n, ticks)
            expected = encode(table.words, frames)
            self.assertEqual(table.histories.keys(), expected.keys())
            for key, h in table.histories.items():
                self.assertTrue(table.words.equal(h.data, expected[key]))

    def test_long_grammar(self):
        w = Words()
        frames, _ = trace(3, 5)
        offers = encode(w, frames)
        for _ in range(20):
            offers = {key: w.join(x, x) for key, x in offers.items()}
        ticks = 5 << 20
        verify = Verify(w, 3)
        self.assertEqual(verify.agree(frames[0], offers, ticks), ticks)
        for key in (1, ~1):
            x = offers[key]
            late = w.join(w.slice(x, 0, ticks-1), w.letter(1-w.at(x, ticks-1)))
            self.assertEqual(verify.agree(frames[0], {**offers, key: late}, ticks), ticks-1)
