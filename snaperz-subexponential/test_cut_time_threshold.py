import unittest

from cut_time_pair_path import count
from cut_time_threshold import (
    ThresholdTable, advance, column, decode, inverse_sweep, position,
    reflect, retreat, sweep,
)
from test_cut_time_releases import native


def post_falls(m):
    return [x for x in native(m) if x[position(x)] >= 2]


def direct(y):
    arc = [y]
    while position(sweep(arc[-1])) <= position(y):
        arc.append(sweep(arc[-1]))
    other = reflect(arc[-1])
    half = (len(arc)+1)//2
    return other, half, arc[half-1] if other == y else None


class ThresholdTests(unittest.TestCase):
    def test_columns(self):
        for m in range(4, 13, 2):
            cols = {}
            for x in post_falls(m-2):
                h, z = advance(x)
                self.assertEqual(retreat(z), x)
                for r in range(position(x), h+2):
                    y = column(x, r)
                    self.assertEqual(position(y), r)
                    self.assertEqual(decode(y), x)
                    self.assertNotIn(y, cols)
                    cols[y] = x
            for y in post_falls(m):
                self.assertEqual(cols.get(y), decode(y))
                self.assertEqual(position(sweep(y)) < position(y),
                                 y in cols and position(cols[y]) < position(y))
                cols.pop(y, None)
            self.assertFalse(cols)

    def test_arcs(self):
        for m in range(2, 13, 2):
            table = ThresholdTable()
            for y in post_falls(m):
                out = table.arc(y)
                self.assertEqual((out.other, out.half, out.center), direct(y))
                self.assertEqual(table.arc(out.other).other, y)

    def test_packed(self):
        table = ThresholdTable()
        for n in range(4, 31, 2):
            out = table.count(n)
            target = count(n, n-2)
            for k in ("period", "visits", "pulses"):
                self.assertEqual(out[k], target[k])
            center = (n,)+(0,)*(n-1)
            for _ in range(out["period"]//2):
                center = inverse_sweep(center)
            self.assertEqual(out["center"], center)
            self.assertEqual(center[-1], out["epsilon"])


if __name__ == "__main__":
    unittest.main()
