import unittest

from arithmetic_return_family import inverse_sweep
from peak_gap_code import encode
from peak_gap_terminal import count as original
from snaperz import states, sweep
from terminal_recursion_dyck import count, tree


def active(x):
    return max(i for i, a in enumerate(x) if a)


def native(x):
    first = 0 if x[0] % 2 else 1
    return all((a == 0 and b % 2 == 0) or (a % 2 == b % 2 == 1)
               for a, b in zip(x[first::2], x[first+1::2]+(0,)))


def code(x):
    bits = encode(x[:active(x)])
    if bits is None:
        return None
    symbols = []
    i = 0
    while i < len(bits):
        symbols.append(bits[i])
        if bits[i]:
            i += 1
        else:
            if bits[i:i+2] != (0, 0):
                raise AssertionError("unpaired native zero")
            i += 2
    return tuple(symbols)


class DyckTests(unittest.TestCase):
    def test_orders(self):
        for r in range(2, 11, 2):
            rows = {x: code(x) for x in states(r) if native(x)}
            basin = {x: v for x, v in rows.items() if v is not None}
            leaves = sorted((x for x in basin if x[active(x)] == 1), key=basin.get)
            self.assertEqual(len(basin), 2*len(leaves))
            index = {x: i for i, x in enumerate(leaves)}
            t = tree(r)
            c = t.growth()
            self.assertEqual(len(leaves), len(t.runs))
            for i, x in enumerate(leaves):
                self.assertEqual(c.heights[i], active(x))
                y = sweep(x)
                s = 0
                while y not in index:
                    s += 1
                    y = sweep(y)
                self.assertEqual((t.runs[i], t.successor[i]), (s, index[y]))
                y = inverse_sweep(x)
                h = 1
                while active(y) < active(x):
                    h += 1
                    y = inverse_sweep(y)
                self.assertEqual(active(y), active(x))
                self.assertEqual(2*c.half[i], h)

    def test_packed(self):
        for n in range(2, 21, 2):
            c = original(n)
            self.assertEqual(count(n), (c.period, c.visits))

    def test_validation(self):
        for n in (0, 1, 3, 4.0):
            with self.assertRaises(ValueError):
                tree(n)
            with self.assertRaises(ValueError):
                count(n)


if __name__ == "__main__":
    unittest.main()
