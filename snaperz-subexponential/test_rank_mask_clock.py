"""Check the packed counter on single collision bits in both directions."""

import unittest
from itertools import product

from idle_history import Tail
from local_history_words import Words
from rank_mask_clock import MaskClock, Verify, masks
from snaperz import reference_count, sweep
from test_support_product import repeat


def lap(n):
    root = (n,)+(0,)*(n-1)
    rows = [root]
    x = sweep(root)
    while x != root:
        rows.append(x)
        x = sweep(x)
    inverse = rows[:1]+rows[:0:-1]+[root]
    p = len(rows)
    streams = {(j, k): [] for j in range(n) for k in range(2)}
    parity = [0]
    for t, row in enumerate(inverse[:-1]):
        parity.append(parity[-1] ^ row[-1])
        for k, values in enumerate((masks(row), masks(rows[(t+n) % p]))):
            for j, b in enumerate(values):
                streams[j, k].append(b)
    return inverse, streams, parity


class ClockTests(unittest.TestCase):
    def test_all_short_proposals(self):
        for n, ticks in ((2, 2), (3, 3), (4, 2)):
            _, streams, _ = lap(n)
            w = Words()
            verify = Verify(w, n)
            keys = [key for key in streams if key[0]]
            target = tuple(w.build(streams[key][:ticks]) for key in keys)
            data = {(0, k): verify.zeros(ticks) for k in range(2)}
            words = [w.build(bits) for bits in product((0, 1), repeat=ticks)]
            for candidate in product(words, repeat=len(keys)):
                data.update(zip(keys, candidate))
                self.assertEqual(verify.prefix(data, ticks) is not None,
                                 candidate == target, (n, ticks, candidate))

    def test_prefixes(self):
        for n in range(1, 13):
            rows, streams, parity = lap(n)
            w = Words()
            data = {k: w.build(bits) for k, bits in streams.items()}
            verify = Verify(w, n)
            for t, row in enumerate(rows):
                frame = verify.prefix(data, t)
                self.assertIsNotNone(frame, (n, t))
                self.assertEqual(frame.tails, tuple(map(Tail, row)))
                self.assertEqual(frame.parity, parity[t])
                self.assertEqual(frame.counts, dict.fromkeys(data, t))
            self.assertIsNone(verify.prefix(data, len(rows)))

    def test_corruption(self):
        n = 8
        rows, streams, _ = lap(n)
        w = Words()
        data = {k: w.build(bits) for k, bits in streams.items()}
        verify = Verify(w, n)
        for key, bits in streams.items():
            for i in range(len(bits)):
                altered = bits.copy()
                altered[i] ^= 1
                bad = {**data, key: w.build(altered)}
                # Also catch a bad prediction seen only in the unused tail.
                self.assertIsNone(verify.prefix(bad, i+1, start=i), (key, i))
                self.assertIsNone(verify.prefix(bad, len(rows)-1), (key, i))

    def test_compressed_repetitions(self):
        n = 6
        rows, streams, parity = lap(n)
        w = Words()
        data = {k: repeat(w, w.build(bits), 1 << 40) for k, bits in streams.items()}
        p = len(rows)-1
        verify = Verify(w, n)
        verify.scale = 2*verify.modulus*p
        t = (p << 40)-3
        self.assertIsNone(verify.prefix(data, t))
        frame = verify.prefix(data, t, unique=False)
        self.assertEqual(frame.tails, tuple(map(Tail, rows[-4])))
        self.assertEqual(frame.parity, parity[-1] ^ parity[-4])
        key = (n-1, 1)
        changed = w.join(w.slice(data[key], 0, t-1), w.letter(1-w.at(data[key], t-1)))
        self.assertIsNone(verify.prefix({**data, key: changed}, t, unique=False))

    def test_discovery(self):
        for n in [*range(1, 16), 19]:
            c = MaskClock()
            self.assertEqual(c.packed(n), reference_count(n))
        self.assertGreater(c.work.longest, 19)
