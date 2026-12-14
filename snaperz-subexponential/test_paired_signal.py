"""Checks for independently copied columns of the even paired tape."""

import random
import unittest

from paired_layers import masks, paired_count, step
from paired_signal import Paired, records
from snaperz import reference_count


def frames(m, length):
    x = (1 << m)-1
    schedule = masks(m)
    for t in range(length):
        phase = (m-1+t)%2
        y = step(x, schedule[phase])
        yield x, y, records(m, x, y, phase)
        x = y


class PairedSignalTest(unittest.TestCase):
    def test_packed(self):
        counter = Paired()
        for n in range(2, 15, 2):
            value = counter.packed(n)
            self.assertEqual(value, reference_count(n))
            self.assertEqual(counter.work.literals+counter.work.copied, value['period']-1)
            for i, (_, tape, _) in enumerate(frames(n//2, value['period']-1)):
                self.assertEqual(counter.tape(i), tape)
        self.assertGreater(counter.work.copied, 0)
        self.assertGreater(counter.work.conflicts, 0)

    def test_alignment(self):
        m = 7
        table = Paired()
        p = table.packed(2*m)['period']
        source = [f for _, _, f in frames(m, p-1)]
        rng = random.Random(12)
        for _ in range(100):
            start = rng.randrange(p//2)
            frame = source[start]
            starts = {key: start for key in frame}
            key = rng.choice(list(frame))
            options = [j for j in range(len(source)) if source[j][key] == frame[key]]
            other = starts[key] = rng.choice(options)
            cap = len(source)-max(start, other)
            expected = next((j for j in range(cap)
                             if source[start+j][key] != source[other+j][key]), cap)
            self.assertEqual(table.agree(starts, cap, frame), expected)

    def test_long_copy(self):
        # Explicitly include a closing tick, for this verifier test only.
        table = Paired()
        p = table.packed(6)['period']
        rows = list(frames(3, p))
        for key, h in table.histories.items():
            h.put(rows[-1][2][key])
            for level in range(32):
                h.copy(0, p << level)
        starts = {key: (j%3)*p for j, key in enumerate(table.histories)}
        length = (p << 31)+5
        self.assertEqual(table.agree(starts, length, rows[0][2]), length)
        self.assertEqual(table.tape(length-1), rows[4][1])

    def test_residuals(self):
        for m in range(1, 13):
            p = paired_count(2*m)['period']
            previous = {}
            control_history = {}
            for _, _, frame in frames(m, p):
                for i in range(-1, 3*m):
                    x, y, xx, yy, occupied, q = frame['E', i]
                    if x is None:
                        continue
                    c, qq = frame['F', i]
                    self.assertEqual(q, qq)
                    self.assertEqual((xx, yy), (y, x) if c else (x, y))
                    self.assertEqual(occupied, x | y)
                    self.assertIn(c+q, (0, 1))
                    self.assertEqual(c+q, c ^ int(x != y))
                    self.assertEqual(x+y, xx+yy)
                    self.assertEqual(x-yy, xx-y)
                    self.assertEqual(x+2*xx-(yy+2*y), 3*(x-yy))
                    if i >= 1:
                        if not c and i in control_history:
                            enabled, right, old_x = control_history[i]
                            self.assertEqual(x, right if enabled else old_x)
                        control_history[i] = c, frame['E', i-2][3], x
                    if x != xx:
                        previous.pop(i, None)
                    else:
                        if i in previous:
                            a, b, control = previous[i]
                            self.assertEqual(a < b, x < y)
                            if x and a:
                                self.assertEqual(c, control)
                        previous[i] = (x, y, c)


if __name__ == "__main__":
    unittest.main()
