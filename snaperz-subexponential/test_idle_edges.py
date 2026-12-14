import unittest

from idle_edges import Edges, EdgesVerify, advance
from idle_history import Event, Tail
from local_history_words import Words
from snaperz import reference_count, sweep


def trace(n, steps):
    tails = (Tail(n),)+(Tail(0),)*(n-1)
    rows, letters, lengths, parity = [tails], {}, [{}], [0]
    for _ in range(steps):
        old = tuple(s.x for s in tails)
        tails, emitted = advance(tails)
        assert sweep(tuple(s.x for s in tails)) == old
        parity.append(parity[-1] ^ old[-1])
        for key, letter in emitted.items():
            letters.setdefault(key, []).append(letter)
        rows.append(tails)
        lengths.append({key: len(v) for key, v in letters.items()})
    return rows, letters, lengths, parity


class EdgesTests(unittest.TestCase):
    def test_prefixes(self):
        for n in range(1, 13):
            rows, letters, lengths, parity = trace(n, 80)
            w = Words()
            data = {k: w.build(v) for k, v in letters.items()}
            verify = EdgesVerify(w, n)
            for time, tails in enumerate(rows):
                for future in (True, False):
                    offered = data if future else {
                        k: w.slice(v, 0, lengths[time].get(k, 0)) for k, v in data.items()}
                    got = verify.prefix(offered, time, unique=False)
                    self.assertIsNotNone(got, (n, time, future))
                    self.assertEqual(got.tails, tails)
                    self.assertEqual(got.parity, parity[time])
                    self.assertEqual({k: v for k, v in got.counts.items() if v}, lengths[time])

    def test_reflection(self):
        for n in range(1, 21):
            _, letters, _, _ = trace(n, reference_count(n)['period'])
            for i in range(n):
                for j in (2, 3):
                    expect = letters.get((i, j), [])[::-1]
                    if not i and j == 2 and n > 1:
                        expect.insert(0, (0, n-1))
                    self.assertEqual(expect, letters.get((i, j+2), []), (n, i, j))

    def test_corruption(self):
        n = 7
        horizon = reference_count(n)['period']
        _, letters, _, _ = trace(n, horizon)
        w = Words()
        data = {k: w.build(v) for k, v in letters.items()}
        verify = EdgesVerify(w, n)
        self.assertIsNotNone(verify.prefix(data, horizon))
        for key, values in letters.items():
            for i, orig in enumerate(values):
                for j, old in enumerate(orig):
                    changed = list(orig)
                    changed[j] = old ^ 1
                    text = values.copy()
                    text[i] = tuple(changed) if key[1] else Event(*changed)
                    self.assertIsNone(verify.prefix({**data, key: w.build(text)}, horizon),
                                      (key, i, j))

    def test_misplaced_event(self):
        # Swap 00 and 01 across a transfer. The two projections agree
        # separately at both adjacent edges. The right bit must persist
        # throughout every run with empty center.
        _, letters, _, _ = trace(3, 5)
        w = Words()
        verify = EdgesVerify(w, 3)
        data = {k: w.build(v) for k, v in letters.items()}
        self.assertIsNotNone(verify.prefix(data, 5))
        v = letters[1, 0]
        self.assertEqual([x.right for x in v[:3]], [0, 0, 1])
        v[0], v[2] = v[2], v[0]
        data[1, 0] = w.build(v)
        self.assertIsNone(verify.prefix(data, 5))

    def test_huge_prefix(self):
        n = 7
        p = reference_count(n)['period']
        rows, letters, lengths, parity = trace(n, 2*p)
        w = Words()
        start = {k: w.build(v[:lengths[p].get(k, 0)]) for k, v in letters.items()}
        data = {k: w.build(v[lengths[p].get(k, 0):]) for k, v in letters.items()}
        for _ in range(70):
            data = {k: w.join(v, v) for k, v in data.items()}
        data = {k: w.join(start[k], v) for k, v in data.items()}
        verify = EdgesVerify(w, n)
        time = p*((1 << 70)+1)-3
        self.assertIsNone(verify.prefix(data, time))
        got = verify.prefix(data, time, unique=False)
        self.assertEqual(got.tails, rows[-4])
        self.assertEqual(got.parity, parity[p-3])

    def test_counter(self):
        for n in range(1, 14):
            c = Edges()
            self.assertEqual(c.packed(n), reference_count(n))
        self.assertGreater(c.work.copied, 0)
