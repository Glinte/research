"""Check prefix mass discovery, local queries, and independent phases."""

import unittest
from pathlib import Path
from runpy import run_path

from idle_history import Tail
from local_history_words import Words
from rank_disjoint import Disjoint
from rank_mass_cuts import Cut, MassCuts, Verify, step
from snaperz import reference_count, sweep
from test_support_product import repeat


def lap(n):
    rows = [(Tail(n),)+(Tail(0),)*(n-1)]
    symbols = {(i, 0): [] for i in range(n)}
    parity = [0]
    while True:
        old = rows[-1]
        new, letters = step(old)
        assert sweep(tuple(t.x for t in new)) == tuple(t.x for t in old)
        rows.append(new)
        parity.append(parity[-1] ^ old[-1].x)
        for k, v in letters.items():
            symbols[k].append(v)
        if new == rows[0]:
            return rows, symbols, parity


class MassTests(unittest.TestCase):
    def test_prefixes(self):
        for n in range(1, 15):
            rows, symbols, parity = lap(n)
            w = Words()
            data = {k: w.build(v) for k, v in symbols.items()}
            verify = Verify(w, n)
            verify.scan = Disjoint(w, 8)
            for t, state in enumerate(rows):
                got = verify.prefix(data, t)
                self.assertIsNotNone(got, (n, t))
                self.assertEqual(got.tails, state)
                self.assertEqual(got.parity, parity[t])
                self.assertEqual(got.counts, dict.fromkeys(data, t))
            self.assertIsNone(verify.prefix(data, len(rows)))

    def test_corruption(self):
        n = 8
        rows, symbols, _ = lap(n)
        w = Words()
        data = {k: w.build(v) for k, v in symbols.items()}
        verify = Verify(w, n)
        verify.scan = Disjoint(w, 4)
        self.assertIsNotNone(verify.prefix(data, len(rows)-1))
        for key, v in symbols.items():
            for i, orig in enumerate(v):
                for j, field in enumerate(orig):
                    bad = v.copy()
                    bad[i] = Cut(*(orig[:j]+(field ^ 1,)+orig[j+1:]))
                    self.assertIsNone(verify.prefix({**data, key: w.build(bad)}, len(rows)-1))

    def test_long_prefix(self):
        n = 8
        rows, symbols, parity = lap(n)
        w = Words()
        data = {k: repeat(w, w.build(v), 1 << 42) for k, v in symbols.items()}
        verify = Verify(w, n)
        verify.scan = Disjoint(w, len(rows)-1)
        ticks = ((len(rows)-1) << 42)-3
        self.assertIsNone(verify.prefix(data, ticks))
        got = verify.prefix(data, ticks, unique=False)
        self.assertIsNotNone(got)
        self.assertEqual(got.tails, rows[-4])
        self.assertEqual(got.parity, parity[-4] ^ parity[-1])

    def test_coherent_cut_substitutions(self):
        # A cyclic shift starting at the same mass and support passes the
        # one-cut checks. Its neighbors still have to reject different motion.
        n = 10
        rows, symbols, parity = lap(n)
        p = len(rows)-1
        w = Words()
        data = {k: w.build(v) for k, v in symbols.items()}
        verify = Verify(w, n)
        verify.scan = Disjoint(w, 8)
        trials = 0
        for key, v in symbols.items():
            if key[0] < 2:
                continue
            for t in range(1, p):
                if v[t][:2] != v[0][:2] or v[t:]+v[:t] == v:
                    continue
                y = w.build(v[t:]+v[:t])
                self.assertEqual(verify.summary(y, key[0]), verify.summary(data[key], key[0]))
                self.assertIsNone(verify.prefix({**data, key: y}, p))
                trials += 1
        self.assertGreater(trials, 0)
        for t in range(1, p):
            part = verify.segment(data, p, t, rows[t], parity[t])
            self.assertEqual((part.tails, part.parity), (rows[p], parity[p]))

    def test_drifting(self):
        # The central site of the eleven-column open strip. Add 10 to
        # all heights to work in absolute prefix masses. Its right cut
        # has index 11. Both endpoints of every piece match cyclically.
        center = run_path(str(Path(__file__).with_name('rank-column-left-check.py')))['center']
        w = Words()

        def tape(a, double, left):
            c = center(a, double)
            if left:
                p, s = [d+10 for d in c.prefix], c.support()
            else:
                p, s = [d+11 for d in c.outgoing()], c.right
            return w.build(Cut(*t) for t in zip(p, s, p[1:]+p[:1], s[1:]+s[:1]))

        p = (1 << 64)+1
        q = p+2
        l0, l1 = (tape(a, 0, True) for a in (9, 5))
        r0, r1, r2 = (tape(a, b, False) for a, b in ((9, 0), (9, 1), (5, 1)))
        self.assertTrue(w.equal(r0, tape(5, 0, False)))
        left = repeat(w, w.join(l1, repeat(w, l0, p-1)), q)
        body = repeat(w, r0, q-1)
        tail = repeat(w, w.join(r1, body), p-1)
        right = w.join(w.join(r2, body), tail)
        wrong = w.join(w.join(r1, body), tail)
        verify = Verify(w, 32)
        verify.scan = Disjoint(w, 94)
        self.assertEqual(w.size[left], 94*p*q)
        self.assertTrue(verify.compatible(left, right))
        self.assertEqual(verify.scan.splits, 0)
        self.assertFalse(verify.compatible(left, wrong))

    def test_discovery(self):
        for n in range(1, 17):
            self.assertEqual(MassCuts().packed(n), reference_count(n))
        counter = MassCuts()
        self.assertEqual(counter.packed(19), reference_count(19))
        self.assertGreater(counter.work.longest, 19)
        self.assertGreater(counter.verify.scan.splits, 0)
