"""Checks of the separate first and last discharge verifier at even widths."""

from pathlib import Path
from runpy import run_path
import unittest

from idle_history import Event
from local_history_words import Words
from snaperz import reference_count, sweep

code = run_path(str(Path(__file__).with_name('rank-single-reflect-even.py')))
Progress, emit = code['Progress'], code['emit']
SplitVerify, SplitEdges = code['SplitVerify'], code['SplitEdges']


def trace(n, steps):
    tails = tuple(Progress(n if not i else 0) for i in range(n))
    letters, snapshots, sizes, parity = {}, [tails], [{}], [0]
    for _ in range(steps):
        old = tuple(s.x for s in tails)
        tails, emitted = emit(tails)
        assert sweep(tuple(s.x for s in tails)) == old
        parity.append(parity[-1] ^ old[-1])
        for key, letter in emitted.items():
            letters.setdefault(key, []).append(letter)
        snapshots.append(tails)
        sizes.append({k: len(v) for k, v in letters.items()})
    return letters, snapshots, sizes, parity


class SplitChecks(unittest.TestCase):
    def test_prefixes(self):
        for n in range(2, 15, 2):
            letters, snapshots, sizes, parity = trace(n, max(100, reference_count(n)['period']))
            w = Words()
            data = {k: w.build(v) for k, v in letters.items()}
            verify = SplitVerify(w, n)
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
        verify = SplitVerify(w, n)
        self.assertIsNotNone(verify.prefix(data, duration))
        self.assertEqual({k[1] for k in letters}, set(range(7)))
        for key, tape in letters.items():
            for i, orig in enumerate(tape):
                record = (orig,) if key[1] == 6 else orig
                for j, value in enumerate(record):
                    changed = record[:j]+(value ^ 1,)+record[j+1:]
                    bad = tape.copy()
                    if key[1] == 0:
                        changed = Event(*changed)
                    elif key[1] == 6:
                        changed = changed[0]
                    bad[i] = changed
                    actual = verify.prefix({**data, key: w.build(bad)}, duration)
                    self.assertIsNone(actual, (key, i, orig, changed))

    def test_long_prefix(self):
        n = 8
        p = reference_count(n)['period']
        letters, snapshots, sizes, _ = trace(n, 2*p)
        w = Words()
        start = {k: w.build(v[:sizes[p].get(k, 0)]) for k, v in letters.items()}
        data = {k: w.build(v[sizes[p].get(k, 0):]) for k, v in letters.items()}
        verify = SplitVerify(w, n)
        for _ in range(30):
            data = {k: w.join(v, v) for k, v in data.items()}
        data = {k: w.join(start[k], v) for k, v in data.items()}
        t = p*((1 << 30)+1)-3
        self.assertIsNone(verify.prefix(data, t))
        got = verify.prefix(data, t, unique=False)
        self.assertEqual(got.tails, snapshots[-4])

    def test_discovery(self):
        for n in range(2, 15, 2):
            counter = SplitEdges()
            self.assertEqual(counter.packed(n), reference_count(n))
        self.assertGreater(counter.work.copied, 0)
        with self.assertRaises(ValueError):
            SplitEdges().packed(9)


if __name__ == '__main__':
    unittest.main()
