import unittest

from cut_time_register import RegisterTable, reflect, section, sweep
from cut_time_threshold import ThresholdTable, position
from mass_prefix import project
from test_cut_time_releases import native


def direct(u):
    y = section(u)
    visits = 0
    rows = []
    while True:
        rows.append(y)
        visits += y[-1]
        y = sweep(y)
        if y[position(y)-2] < 3:
            continue
        v = project(y, len(u))
        if section(v) == y:
            return v, rows, visits


class RegisterTests(unittest.TestCase):
    def test_native_section(self):
        table = RegisterTable()
        for k in range(2, 13, 2):
            for u in native(k):
                v, rows, visits = direct(u)
                self.assertEqual(table.first_return(u), (v, len(rows), visits))
                edge = table.match(reflect(u))
                self.assertEqual(edge.other, v)
                back = table.match(v)
                self.assertEqual(back.other, reflect(u))
                self.assertEqual((edge.weight, edge.visits), (back.weight, back.visits))
                self.assertEqual(edge.center is not None, v == reflect(u))
                if edge.center is not None:
                    self.assertEqual(edge.center, rows[len(rows)//2-2])

    def test_packed(self):
        a = RegisterTable()
        b = ThresholdTable()
        for n in range(6, 37, 2):
            out = a.count(n)
            self.assertGreater(out.pop("contacts"), 0)
            self.assertEqual(out, b.count(n))


if __name__ == "__main__":
    unittest.main()
