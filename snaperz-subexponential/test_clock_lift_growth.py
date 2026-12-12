import unittest

from clock_lift_doublings import prime, shallow_prefix
from clock_lift_growth import record_growth, uniform_growth
from clock_lift_records import record_bound
from erasure_bulk import bulks
from queue_cycles import step


class ClockLiftGrowthTests(unittest.TestCase):
    def test_integer_bounds(self):
        for r in range(600):
            m = 1 << r
            for n in (5376+m, 5377+m):
                h = uniform_growth(n)
                self.assertEqual(h % 2, 1)
                self.assertGreaterEqual(h, n+244978)
                self.assertGreater(1 << (4*(h-n-244838)), (n-5376)**35)
            if r >= 6:
                n = 5376+m
                h = record_growth(n)
                self.assertEqual(h % 2, 1)
                self.assertGreaterEqual(h, record_bound(n))
                self.assertGreater(1 << (2*(h-2*n-243636)), m*n**4)

    def test_no_reset_between_shallow_heads(self):
        def visit(q, l, drive):
            if drive and shallow_prefix(q):
                self.assertEqual(l, 1)
                self.assertGreater(len(q), 2)
                b = len(drive)//2
                self.assertEqual(drive, (1,)*b+(0,)*b)
            if len(drive) < 10:
                for bit in (0, 1):
                    if not bit and q[0] == 2:
                        continue
                    _, y = step(q, bit)
                    _, z = step(y, bit)
                    visit(z, l, drive+(bit,))

        for l in range(1, 10):
            visit(prime(l), l, ())

    def test_visible_bulk(self):
        # Observe a fixed surviving label in the actual small bulk.
        i = 1 << 20
        old = None
        doubled = []
        last_reset = 0
        for t, row in enumerate(bulks(500)):
            def endpoint_width(n):
                cap, tile, count, suffix = row.endpoint(n)
                return len(cap)+len(tile)*count+len(suffix)

            left, right = endpoint_width(i-1), endpoint_width(i)
            self.assertLess(left, right)
            self.assertLessEqual(right-left, row.period)
            h = row.tile[(left-len(row.cap)) % row.period]
            arrivals = i-1-left
            toll = h-1-2*arrivals+t
            self.assertGreaterEqual(toll, last_reset)
            last_reset = toll
            if old and row.period != old[0]:
                if t > 1:
                    self.assertEqual(old[1], 2)
                    doubled.append(t-1)
                    self.assertGreaterEqual(old[2], len(doubled)-2)
            old = row.period, h, toll
        self.assertEqual(doubled, [1, 5, 15, 451])

    def test_validation(self):
        for n in (None, 0, 5376):
            with self.assertRaises(ValueError):
                uniform_growth(n)
        with self.assertRaises(ValueError):
            record_growth(5378)


if __name__ == "__main__":
    unittest.main()
