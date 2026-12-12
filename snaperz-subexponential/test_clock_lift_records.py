import json
from pathlib import Path
import unittest

from clock_lift_records import capacity, minimum_toll, positive_bound, record_bound
from eroding_prefix import ErasureClassifier
from local_score_obstruction import sector
from queue_cycles import step
from snaperz import states


class ClockLiftRecordsTests(unittest.TestCase):
    def test_capacity_on_paired_drives(self):
        def visit(q, start, depth, arrivals, toll):
            self.assertLessEqual(arrivals, capacity(toll, len(q)))
            head = q[0] if q else 0
            self.assertEqual(2*depth, start + 2*arrivals + toll - head)
            if not q or depth >= 9:
                return
            self.assertEqual(sector(q), 1)
            for bit in (0, 1):
                a, y = step(q, bit)
                b, z = step(y, bit)
                self.assertEqual(a, b)
                reset = z[0] if z and not bit and head == 2 else 0
                visit(z, start, depth+1, arrivals+2*bit, toll+reset)

        for n in (2, 4, 6, 8):
            for x in states(n):
                if sector(x) == 1:
                    visit(x, x[0], 0, 0, 0)

    def test_positive_marginals(self):
        c = ErasureClassifier()
        for n in range(2, 13, 2):
            for x in states(n):
                if x[-1] != 1 or sector(x) != 0:
                    continue
                core, t = c.classify(x)
                if core:
                    continue
                if t > c.classify(x[:-1])[1]:
                    self.assertGreaterEqual(t, positive_bound(n))
                    self.assertEqual((t-2*n+1) % 2, 0)

    def test_records(self):
        c = ErasureClassifier()
        previous = 1
        records = []
        for n in range(2, 64):
            core, t = c.classify((1,)*n)
            self.assertFalse(core)
            if t > previous:
                records.append(n)
                self.assertGreaterEqual(t, record_bound(n))
            previous = t
        self.assertEqual(records, [2, 4, 8, 16, 32])
        self.assertEqual((record_bound(2), record_bound(4)), (3, 9))

    def test_window(self):
        window = Path(__file__).with_name("results") / "erasure-window.json"
        data = json.loads(window.read_text())
        n = data["start"]+data["period"]
        left = data["inside"]
        head = data["state"][left]
        self.assertEqual((data["left"], head, left, n), (4100, 16, 4100, 5440))
        self.assertEqual(record_bound(n), data["steps"]+head+2*left+minimum_toll(left))
        self.assertEqual(record_bound(1 << 500), (1 << 501)+243653+996)

    def test_validation(self):
        for fn, a in ((capacity, -2), (capacity, 1), (minimum_toll, False),
                      (positive_bound, 0), (positive_bound, 3), (record_bound, 5378)):
            with self.assertRaises(ValueError):
                fn(a)


if __name__ == "__main__":
    unittest.main()
