"""Check skipped controls, the implicit windows, and adaptive tile selection."""

from random import Random
import unittest

from carry_return_colors import sweep
from carry_return_relay import MODES, Relay, RelayVerify, Tile, layout, relay
from local_history_words import Words
from snaperz import reference_count, states
from test_carry_return_colors import bits, paint
from test_carry_return_patterns import encode


def plans(length, start=0, previous=None):
    for width in range(3, length-start+1):
        if previous is not None and abs(previous-width) > 1:
            continue
        modes = ('',)+MODES if width == 3 and start+5 <= length else ('',)
        for mode in modes:
            tile = Tile(start, width, mode)
            nxt = start+tile.size
            if nxt-1+width == length:
                yield (tile,)
            else:
                for rest in plans(length, nxt, width):
                    yield (tile,)+rest


class RelayTests(unittest.TestCase):
    def test_exact_projection(self):
        for n in range(3, 7):
            verify = RelayVerify(Words(), n, 3, paint)
            for row in states(n):
                base, _ = sweep(bits(row), 3, paint)
                for j in range(2*n-4):
                    for mode in MODES:
                        frame = relay(n, [Tile(j, 3, mode)], base)
                        projection = list(verify.virtual(dict.fromkeys(frame, 1)))
                        self.assertCountEqual(projection, [(k, 1) for k in base])

    def test_layout(self):
        rng = Random(21)
        for length in (4, 6, 8, 10):
            candidates = list(plans(length))
            options = set().union(*candidates)
            for p in (0, 0.3, 0.7, 0.9, 1):
                for _ in range(12):
                    bad = {t for t in options if rng.random() < p}
                    result = layout(length, bad)
                    valid = [plan for plan in candidates if not bad.intersection(plan)]
                    if valid:
                        self.assertIn(result, valid)
                    else:
                        self.assertIsNone(result)

    def test_mixed_plans(self):
        rng = Random(1240)
        for n in range(3, 7):
            for plan in rng.sample(list(plans(2*n)), 12):
                counter = Relay()
                self.assertEqual(counter.packed(n, color=paint, tiles=plan), reference_count(n))
                self.assertEqual(counter.tiles, plan)

    def test_flag_errors(self):
        table = Relay()
        tiles = (Tile(0), Tile(1, 3, 'both'), Tile(4, 3, 'both'), Tile(7, 4), Tile(8, 4))
        table.packed(6, paint, tiles)
        frames = []
        tape = (1,)*6+(0,)*6
        for _ in range(29):
            record, tape = table.frame(tape)
            frames.append(record)
        w, verify = table.words, table.verify
        data = encode(w, frames)
        self.assertEqual(verify.agree(frames[0], data, 29), 29)
        self.assertTrue(any(len(k) == 4 for k in data))
        for t, frame in enumerate(frames):
            for key in frame:
                if len(key) == 4:
                    changed = dict(data)
                    x = data[key]
                    changed[key] = w.build(w.at(x, j) ^ (j == t) for j in range(29))
                    self.assertEqual(verify.agree(frames[0], changed, 29), t)

    def test_automatic(self):
        for n in range(1, 8):
            run = Relay(initial_budget=1)
            self.assertEqual(run.packed(n, paint), reference_count(n))
            if n > 1:
                self.assertGreater(run.doublings, 0)
                self.assertLessEqual(run.attempts, (run.doublings+1)*(4*n*n+8*n))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            Relay(0)
        for tiles in [(Tile(0, 4, 'both'),), (Tile(1),), (Tile(0, 3, 'none'),)]:
            with self.assertRaises(ValueError):
                Relay().packed(3, tiles=tiles)


if __name__ == '__main__':
    unittest.main()
