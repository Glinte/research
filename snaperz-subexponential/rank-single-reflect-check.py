"""Prefix, corruption, and compression checks for rank-single-reflect.py."""

import unittest
from pathlib import Path
from runpy import run_path

from idle_history import Event
from local_history_words import Words
from snaperz import reference_count, sweep

code = run_path(str(Path(__file__).with_name('rank-single-reflect.py')))
Progress, emit = code['Progress'], code['emit']
PositiveVerify, PositiveEdges = code['PositiveVerify'], code['PositiveEdges']


def trace(n, steps):
    tails = tuple(Progress(n if not i else 0, 0, 0, 0) for i in range(n))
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


def variants(kind, orig):
    if kind == 0:
        e, pos = orig
        yield e, 1-pos
        for i, bit in enumerate(e):
            yield Event(*e[:i], 1-bit, *e[i+1:]), pos
    elif kind == 6:
        yield orig+1
    else:
        for i, value in enumerate(orig):
            yield orig[:i]+(value ^ 1,)+orig[i+1:]


class PositiveChecks(unittest.TestCase):
    def test_prefixes(self):
        for n in range(1, 13):
            letters, snapshots, sizes, parity = trace(n, 100)
            w = Words()
            data = {k: w.build(v) for k, v in letters.items()}
            verify = PositiveVerify(w, n)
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
        n = 9
        duration = reference_count(n)['period']
        letters, *_ = trace(n, duration)
        w = Words()
        data = {k: w.build(v) for k, v in letters.items()}
        verify = PositiveVerify(w, n)
        self.assertIsNotNone(verify.prefix(data, duration))
        self.assertEqual({k[1] for k in letters}, set(range(7)))
        for key, tape in letters.items():
            for i, orig in enumerate(tape):
                for changed in variants(key[1], orig):
                    bad = tape.copy()
                    bad[i] = changed
                    actual = verify.prefix({**data, key: w.build(bad)}, duration)
                    self.assertIsNone(actual, (key, i, orig, changed))

    def test_positive_timing_flags(self):
        for n in range(2, 22):
            p = reference_count(n)['period']
            letters, snapshots, *_ = trace(n, p)
            for j in range(1, n-1):
                c = [int(bool(row[j].x and row[j+1].x)) for row in snapshots[:-1]]
                timing = []
                length = 0
                for i, value in enumerate(c):
                    if value:
                        length += 1
                    elif length:
                        timing.append((1-c[(i+1) % p], length))
                        length = 0
                self.assertEqual(timing, letters.get((j, 2), []))
                gain = [v for i, v in enumerate(c)
                        if not (snapshots[i][j-1].x and snapshots[i][j].x)]
                runs = []
                length = 0
                for bit in gain+[0]:
                    if bit:
                        length += 1
                    elif length:
                        runs.append(length)
                        length = 0
                self.assertEqual(runs, [x[3] for x in letters.get((j, 1), [])])

    def test_long_prefix(self):
        n = 9
        p = reference_count(n)['period']
        # At the head the first discharge has no observed past.
        letters, snapshots, sizes, _ = trace(n, 2*p)
        w = Words()
        start = {k: w.build(v[:sizes[p].get(k, 0)]) for k, v in letters.items()}
        data = {k: w.build(v[sizes[p].get(k, 0):]) for k, v in letters.items()}
        verify = PositiveVerify(w, n)
        for _ in range(60):
            data = {k: w.join(v, v) for k, v in data.items()}
        data = {k: w.join(start[k], v) for k, v in data.items()}
        t = p*((1 << 60)+1)
        self.assertIsNone(verify.prefix(data, t))
        for cut in (0, 1, 3, 5):
            got = verify.prefix(data, t-cut, unique=False)
            self.assertEqual(got.tails, snapshots[2*p-cut])
        key = 1, 6
        tape = data[key]
        old = w.at(tape, w.size[tape]-1)
        data[key] = w.join(w.slice(tape, 0, w.size[tape]-1), w.letter(old+1))
        self.assertIsNone(verify.prefix(data, t, unique=False))

    def test_discovery(self):
        for n in range(1, 15):
            counter = PositiveEdges()
            self.assertEqual(counter.packed(n), reference_count(n))
        self.assertGreater(counter.work.copied, 0)


if __name__ == '__main__':
    unittest.main()
