import json
from pathlib import Path
import unittest

from clock_lift_pressure import (
    DEPTH, OVERFLOW, WINDOW, checkpoint_counts, overflow_pressure, pressure, short_pressure,
)
from queue_cycles import cycles


class ClockLiftPressureTests(unittest.TestCase):
    def test_checkpoints(self):
        path = Path(__file__).with_name("results") / "queue-windows.json"
        events = json.loads(path.read_text())["events"]
        windows = {e["path"]: e for e in events
                   if e.get("event") == "merged" and e["d"] == 64}
        counts = {}
        for branch, t, tile, ones in checkpoint_counts():
            e = windows[branch]
            self.assertEqual((t, tile), (e["t"], tuple(e["word"])))
            counts[branch] = (ones, t-ones-63)
        self.assertEqual(counts, {"0": (1276, 244978), "10": (814, 141506),
                                  "11": (1716, 335212)})

    def test_phase_count_difference(self):
        for t in (1, 5, 15, 303, 304, 500):
            for words, queues in cycles((1,), t):
                ones = sum(words[0])
                for word, q in zip(words, queues):
                    self.assertEqual(sum(word), ones)
                    ones += 1-len(q)
                self.assertEqual(sum(words[0]), ones)

    def test_bounds(self):
        self.assertEqual(pressure(WINDOW), (DEPTH, 141506))
        for r in range(500):
            n = WINDOW + (1 << r)
            horizon, zeros = pressure(n)
            self.assertLess(horizon, n//16)
            self.assertGreaterEqual(zeros, 141506)
            self.assertGreater(1 << (4*(zeros-141366)), (n-WINDOW+1)**35)
            short, same_count = short_pressure(n)
            self.assertLessEqual(short, horizon)
            self.assertEqual(zeros, same_count)
            self.assertLessEqual(zeros, short)
        for q in (0, 1, 50000, 1 << 100):
            for r in range(66):
                n = OVERFLOW+66*q+r
                w = WINDOW+64*q+min(r, 63)
                self.assertLessEqual(2*pressure(w)[0], n-w)
                self.assertGreater(2*pressure(w+1)[0], n-(w+1))
                self.assertEqual(overflow_pressure(n), pressure(w)[1])

    def test_exact_thresholds(self):
        for c in range(600):
            j = (c+14)//34
            d = 64 << j
            n = WINDOW+d*(2*c+j+7)
            self.assertEqual(short_pressure(n-1)[1], 141506+c)
            t, zeros = short_pressure(n)
            self.assertEqual(zeros, 141507+c)
            self.assertGreater(t-DEPTH, 2*c+d-194630)
            self.assertLessEqual(t, pressure(n)[0])

    def test_validation(self):
        for f, start in ((pressure, WINDOW), (overflow_pressure, OVERFLOW)):
            for a in (None, start-1, float(start)):
                with self.assertRaises(ValueError):
                    f(a)


if __name__ == "__main__":
    unittest.main()
