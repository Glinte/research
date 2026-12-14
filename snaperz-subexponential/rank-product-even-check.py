"""Verify separate active clocks, perturbations and the five-tape counter."""

import unittest
from pathlib import Path
from runpy import run_path

from idle_history import Event, _Wrong
from local_history_words import Words
from snaperz import reference_count, sweep
from test_support_product import repeat

code = run_path(str(Path(__file__).with_name('rank-product-even.py')))
Active, Five, Verify, TransferTest = (code[k] for k in ('Active', 'Five', 'Verify', 'TransferTest'))


def trace(n, steps):
    tails = tuple(Active(n if not i else 0) for i in range(n))
    letters, snapshots, sizes, parity = {}, [tails], [{}], [0]
    for _ in range(steps):
        old = tuple(s.x for s in tails)
        tails, emitted = Five.advance(tails)
        assert sweep(tuple(s.x for s in tails)) == old
        parity.append(parity[-1] ^ old[-1])
        for key, letter in emitted.items():
            letters.setdefault(key, []).append(letter)
        snapshots.append(tails)
        sizes.append({k: len(v) for k, v in letters.items()})
    return letters, snapshots, sizes, parity


class Checks(unittest.TestCase):
    def test_prefixes(self):
        for n in range(2, 15, 2):
            letters, snapshots, sizes, parity = trace(n, max(100, reference_count(n)['period']))
            w = Words()
            data = {k: w.build(v) for k, v in letters.items()}
            verify = Verify(w, n)
            for t, state in enumerate(snapshots):
                for future in (True, False):
                    offers = data if future else {
                        k: w.slice(v, 0, sizes[t].get(k, 0)) for k, v in data.items()}
                    got = verify.prefix(offers, t, unique=False)
                    self.assertIsNotNone(got, (n, t, future))
                    self.assertEqual(got.tails, state)
                    self.assertEqual({k: v for k, v in got.counts.items() if v}, sizes[t])
                    self.assertEqual(got.parity, parity[t])

    def test_corruption(self):
        n = 8
        duration = reference_count(n)['period']
        letters, *_ = trace(n, duration)
        w = Words()
        data = {k: w.build(v) for k, v in letters.items()}
        verify = Verify(w, n)
        self.assertIsNotNone(verify.prefix(data, duration))
        self.assertEqual({k[1] for k in letters}, set(range(5)))
        for key, tape in letters.items():
            for i, orig in enumerate(tape):
                for j, value in enumerate(orig):
                    changed = orig[:j]+(value ^ 1,)+orig[j+1:]
                    bad = tape.copy()
                    bad[i] = Event(*changed) if key[1] == 0 else changed
                    actual = verify.prefix({**data, key: w.build(bad)}, duration)
                    self.assertIsNone(actual, (key, i, orig, changed))

    def test_long_prefix(self):
        n = 8
        p = reference_count(n)['period']
        letters, snapshots, sizes, _ = trace(n, 2*p)
        w = Words()
        start = {k: w.build(v[:sizes[p].get(k, 0)]) for k, v in letters.items()}
        data = {k: w.build(v[sizes[p].get(k, 0):]) for k, v in letters.items()}
        verify = Verify(w, n)
        verify.scale = 32
        for _ in range(30):
            data = {k: w.join(v, v) for k, v in data.items()}
        data = {k: w.join(start[k], v) for k, v in data.items()}
        t = p*((1 << 30)+1)-3
        self.assertIsNone(verify.prefix(data, t))
        got = verify.prefix(data, t, unique=False)
        self.assertIsNotNone(got)
        self.assertEqual(got.tails, snapshots[-4])

    def test_drifting(self):
        # All active time and mass groups of the central 94-tick piece.
        w = Words()
        p = (1 << 64)+1
        q = p+2

        def widths(fixed):
            z = w.build([3, *fixed])
            y = w.build([7, *fixed])
            return repeat(w, w.join(z, repeat(w, y, p-1)), q)

        def labels(fixed, wrong=False):
            ordinary = w.build([(0, 12, 12), *fixed])
            tail = repeat(w, ordinary, q-1)
            normal = w.build([(1, 9, 2), *fixed])
            common = normal if wrong else w.build([(1, 7, 4), *fixed])
            return w.join(w.join(common, tail), repeat(w, w.join(normal, tail), p-1))

        verify = TransferTest(w)
        values = widths((1, 1, 9)), widths((9, 1, 1))
        t = [(1, 1, 4), (1, 1, 0), (1, 13, 0)]
        m = [(1, 13, 0), (1, 1, 0), (1, 1, 4)]
        self.assertTrue(verify.certify(values, (labels(t), labels(m)), 4))
        self.assertEqual((verify.progressions, verify.splits, verify.joined), (1, 0, 0))
        with self.assertRaises(_Wrong):
            verify.certify(values, (labels(t, True), labels(m, True)), 4)

    def test_unequal_clocks(self):
        w = Words()
        count = 1 << 21
        widths = tuple(repeat(w, w.letter(3), n*count) for n in (2, 3))
        labels = tuple(repeat(w, w.build([(0, 4, 4)]*(n-1)+[(1, 5, 2)]), count)
                       for n in (2, 3))
        verify = TransferTest(w)
        self.assertTrue(verify.certify(widths, labels, 1024))
        self.assertEqual(verify.joined, 1)
        self.assertEqual(verify.progressions, 0)

    def test_discovery(self):
        for n in range(2, 15, 2):
            counter = Five()
            self.assertEqual(counter.packed(n), reference_count(n))
        self.assertGreater(counter.work.copied, 0)
        with self.assertRaises(ValueError):
            Five().packed(9)

    def test_refine(self):
        n = 14
        p = reference_count(n)['period']
        letters, *_ = trace(n, p)

        class Conservative(Verify):
            def prefix(self, data, ticks, *, unique=True):
                if self.scale < 4:
                    return None
                return super().prefix(data, ticks, unique=unique)

        class Trial(Five):
            verifier = Conservative

            def horizon(self, words, data, time, base):
                if self.verify.scale < 4:
                    # Offer a genuinely correct asynchronous extension for
                    # a whole wait horizon, but reject all such proposals.
                    data.update({k: words.build(v) for k, v in letters.items()})
                    return p
                return super().horizon(words, data, time, base)

        counter = Trial()
        self.assertEqual(counter.packed(n), reference_count(n))
        self.assertGreaterEqual(counter.verify.scale, 4)


if __name__ == '__main__':
    unittest.main()
