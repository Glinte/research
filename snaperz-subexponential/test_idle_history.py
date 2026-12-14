import unittest

from idle_history import Event, Idle, Tail, Timing, Verify, Words, reflected_timing, step
from snaperz import reference_count, sweep


def trace(n, steps):
    tails = (Tail(n),)+(Tail(0),)*(n-1)
    rows, letters, lengths, parity = [tails], {}, [{}], [0]
    for _ in range(steps):
        parity.append(parity[-1] ^ tails[-1].x)
        old = tuple(s.x for s in tails)
        tails, emitted = step(tails)
        assert sweep(tuple(s.x for s in tails)) == old
        for key, letter in emitted.items():
            letters.setdefault(key, []).append(letter)
        rows.append(tails)
        lengths.append({key: len(v) for key, v in letters.items()})
    return rows, letters, lengths, parity


class IdleTests(unittest.TestCase):
    def test_reflection(self):
        for n in range(1, 21):
            _, tapes, _, _ = trace(n, reference_count(n)['period'])
            for i in range(n):
                self.assertEqual(reflected_timing(tapes[i, 0], i, n), tapes[i, 1])

    def test_prefixes(self):
        for n in range(2, 13):
            rows, letters, lengths, parity = trace(n, 90)
            w = Words()
            data = {k: w.build(v) for k, v in letters.items()}
            verify = Verify(w, n)
            for time, tails in enumerate(rows):
                for future in (True, False):
                    offered = data if future else {
                        k: w.slice(v, 0, lengths[time].get(k, 0)) for k, v in data.items()}
                    got = verify.prefix(offered, time, unique=False)
                    self.assertIsNotNone(got)
                    self.assertEqual(got.tails, tails)
                    self.assertEqual(got.parity, parity[time])
                    self.assertEqual({k: v for k, v in got.counts.items() if v}, lengths[time])

    def test_corruption(self):
        n = 8
        horizon = reference_count(n)['period']
        _, letters, _, _ = trace(n, horizon)
        w = Words()
        data = {k: w.build(v) for k, v in letters.items()}
        verify = Verify(w, n)
        self.assertIsNotNone(verify.prefix(data, horizon))
        for key, values in letters.items():
            for i, orig in enumerate(values):
                for j, old in enumerate(orig):
                    changed = list(orig)
                    changed[j] = old ^ 1
                    text = values.copy()
                    text[i] = (Timing if key[1] else Event)(*changed)
                    self.assertIsNone(verify.prefix({**data, key: w.build(text)}, horizon),
                                      (key, i, j))
        # Change only the distribution of hidden time between two drops.
        n = 12
        _, letters, _, _ = trace(n, 60)
        data = {k: w.build(v) for k, v in letters.items()}
        verify = Verify(w, n)
        for key, values in letters.items():
            if not key[1]:
                continue
            times = [i for i, z in enumerate(values) if z.left and z.duration > 1]
            if len(times) >= 2:
                for i, delta in zip(times[:2], (1, -1)):
                    z = values[i]
                    values[i] = z._replace(duration=z.duration+delta)
                bad = {**data, key: w.build(values)}
                self.assertIsNone(verify.prefix(bad, 60, unique=False))
                break
        else:
            self.fail('expected at least two drops')

    def test_huge_prefix(self):
        n = 7
        p = reference_count(n)['period']
        rows, letters, lengths, parity = trace(n, 2*p)
        w = Words()
        # The first head discharge has no preceding observations. All
        # later laps start with the gains from the preceding lap.
        start = {k: w.build(v[:lengths[p][k]]) for k, v in letters.items()}
        data = {k: w.build(v[lengths[p][k]:]) for k, v in letters.items()}
        for _ in range(70):
            data = {k: w.join(v, v) for k, v in data.items()}
        data = {k: w.join(start[k], v) for k, v in data.items()}
        verify = Verify(w, n)
        time = p*((1 << 70)+1)-3
        self.assertIsNone(verify.prefix(data, time))
        got = verify.prefix(data, time, unique=False)
        self.assertEqual(got.tails, rows[-4])
        self.assertEqual(got.parity, parity[p-3])

    def test_counter(self):
        for n in range(1, 14):
            c = Idle()
            self.assertEqual(c.packed(n), reference_count(n))
        self.assertGreater(c.work.copied, 0)
