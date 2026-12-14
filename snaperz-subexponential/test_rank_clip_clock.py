"""Independent checks for arbitrary-start collision clocks on clipped queries."""

from itertools import product
from unittest import TestCase

from local_history import Predictor, inverse
from local_history_words import Words
from rank_clip_clock import ClockPowers, StripVerify, _dual, _positions
from rank_cover import contacts
from rank_mask_clock import masks
from rank_strip_queries import Arc, StripCounter
from snaperz import reference_count, states, sweep
from test_rank_strip_queries import Audited, full_lap, literal


def input_tapes(w, row, ticks):
    n = len(row)
    hist = {(i, j): Predictor(w) for i in range(n) for j in range(2)}
    x = _dual(row)
    for _ in range(n):
        row = sweep(row)
    for _ in range(ticks):
        for i, (a, b) in enumerate(zip(masks(x), masks(row), strict=True)):
            hist[i, 0].put(a)
            hist[i, 1].put(b)
        x = inverse(x)
        row = sweep(row)
    return hist


class ClipTests(TestCase):
    def test_all_short_tapes(self):
        for n, length in ((2, 3), (3, 2)):
            for y in states(n):
                w = Words()
                v = StripVerify(w, y, n)
                hist = input_tapes(w, y, length)
                data = {k: h.data for k, h in hist.items()}
                keys = [k for k in hist if k[0]]
                target = tuple(data[k] for k in keys)
                candidates = [w.build(z) for z in product((0, 1), repeat=length)]
                for roots in product(candidates, repeat=len(keys)):
                    data.update(zip(keys, roots, strict=True))
                    self.assertEqual(v.segment(data, length) is not None, roots == target)

    def test_retiming_and_clips(self):
        for n in range(2, 6):
            w = Words()
            for y in states(n):
                x = _dual(y)
                self.assertEqual(_dual(x), y)
                hist = input_tapes(w, y, 14)
                data = {k: h.data for k, h in hist.items()}
                v = StripVerify(w, y, n)
                z = y
                for t in range(14):
                    self.assertEqual(_positions(x)[-1], _positions(z)[-1])
                    self.assertEqual(v.read_row(hist, t), x)
                    self.assertEqual(tuple(a.x for a in v.segment(data, t)), x)
                    x, z = inverse(x), sweep(z)
                    self.assertEqual(_dual(x), z)
                start = _positions(y)
                for height in range(start[-1]+1, n):
                    v = StripVerify(w, y, height)
                    s, row = literal(start, 13, height)[0]
                    self.assertIsNotNone(v.segment(data, s))
                    if row[-1] >= height:
                        self.assertIsNone(v.segment(data, s+1, start=s))

    def test_all_small_advances(self):
        power = ClockPowers()
        for n in range(1, 7):
            for y in states(n):
                start = _positions(y)
                for height in range(start[-1]+1, n+1):
                    self.assertEqual(power.advance(start, 44, height),
                                     literal(start, 44, height)[0])

    def test_large_deadline_and_actual_copy(self):
        power = ClockPowers()
        start = (0, 0, 1, 1)
        ticks = 3 * 2**91 + 2
        self.assertEqual(power.advance(start, ticks, 4), Arc(ticks, (0, 0, 0, 2)))
        self.assertEqual(power.cycles, 1)
        start = (0,) * 19
        self.assertEqual(power.advance(start, 900, 19), literal(start, 900, 19)[0])
        self.assertGreater(power.work.longest, 19)

    def test_packed(self):
        for n in range(1, 16):
            table = StripCounter(ClockPowers())
            self.assertEqual(table.packed(n), reference_count(n))
            for t, row in enumerate(full_lap(n)):
                self.assertEqual(table.read(t), row)
        self.assertEqual(StripCounter(ClockPowers()).packed(21), reference_count(21))

    def test_shift_inside_a_gap(self):
        # Ranks 17..22 leave three exterior ranks on the right.
        n, a, r, u, s = 25, 16, 6, 508, 419
        rows = full_lap(n)
        seen = 0
        for i in range(493, u+s):
            self.assertGreater(rows[i][a]-rows[i][a-1], 1)
            seen |= contacts(rows[i])
            self.assertEqual(seen % (1 << a) == (1 << a)-2, i >= u)
        start = rows[u][a]
        x = tuple(p-start for p in rows[u][a:a+r])
        backend = Audited()
        StripCounter(backend).packed(n)
        self.assertEqual(backend.calls_seen[x, s, 5].ticks, s)
        y = tuple(x.count(i) for i in range(r))
        z = _dual(y)
        phase = n-a-r
        compared = 0
        for t in range(s):
            self.assertEqual(_positions(y), tuple(p-start for p in rows[u+t][a:a+r]))
            if n <= t < s-n:
                reverse = rows[(phase-u-t) % (len(rows)-1)]
                self.assertEqual(_positions(z), tuple(p-start for p in reverse[a:a+r]))
                self.assertEqual(masks(z)[1:4], tuple(
                    int(i in reverse and i-1 in reverse) for i in range(start+1, start+4)
                ))
                compared += 1
            z, y = inverse(z), sweep(y)
        self.assertEqual(compared, 369)
