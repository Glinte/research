import unittest
from itertools import accumulate, combinations

from facilitated_sweep import dyck, turn
from necklace_rotations import black, depth, packed, rotate, row_step, scan, white
from snaperz import reference_count, states, sweep


def edges(n):
    for ones in combinations(range(2 * n - 2), n - 1):
        w = "".join("1" if i in ones else "0" for i in range(2 * n - 2))
        yield w, tuple(map(len, w.split("0")))


def advance(header, w):
    s = header + w
    for i in range(1, len(s) + 1):
        v = s[i:] + s[:i]
        if v.startswith(header):
            return v[2:]
    raise AssertionError("an occurrence was lost")


def contour_rotation(w):
    # 1 U 0 V -> U 1 V 0, with the displayed pair matched.
    h = 0
    for i, bit in enumerate(w):
        h += 1 if bit == "1" else -1
        if h == 0:
            return w[1:i] + "1" + w[i + 1:] + "0"
    raise AssertionError("no matched pair")


class NecklaceTests(unittest.TestCase):
    def test_all_edges(self):
        for n in range(1, 10):
            for w, b in edges(n):
                self.assertEqual(depth(b), -min(accumulate(
                    (1 if v == "1" else -1 for v in w), initial=0)))
                for header, f in (("00", white), ("01", black)):
                    self.assertEqual(f(b), tuple(map(len, advance(header, w).split("0"))))
                tape = turn("001" + w)
                while not tape.startswith("001"):
                    tape = turn(tape)
                self.assertEqual(rotate(b), tuple(map(len, tape[3:].split("0"))))

    def test_one_round(self):
        for n in range(1, 11):
            for x in states(n):
                y = sweep(x)
                count = 1 + sum(a == 0 and b > 0 for a, b in zip(y, y[1:]))
                self.assertEqual(row_step(x), (y, count))

    def test_separate_induction(self):
        for n in range(1, 10):
            for x in states(n):
                w = dyck(x)
                self.assertEqual(scan(w, 0), contour_rotation(w))
                for h in range(n):
                    y, steps = row_step(x, h)
                    self.assertEqual(dyck(y), scan(w, h))
                    if h == 0:
                        self.assertEqual(steps, 1)
                    if n >= 4 and h == n - 3:
                        a = (n - 1, 1) + (0,) * (n - 2)
                        b = (n - 1, 0, 1) + (0,) * (n - 3)
                        ordinary = sweep(x)
                        self.assertEqual(y, {a: b, b: a}.get(ordinary, ordinary))

    def test_connected(self):
        for n in range(1, 10):
            pending = [(n - 1,) + (0,) * (n - 1)]
            reached = set(pending)
            while pending:
                b = pending.pop()
                for other in (black(b), white(b)):
                    if other not in reached:
                        reached.add(other)
                        pending.append(other)
            self.assertEqual(reached, {b for _, b in edges(n)})

    def test_counts(self):
        for n in range(1, 27):
            self.assertEqual(packed(n), reference_count(n))
        with self.assertRaises(ValueError):
            packed(0)

    def test_ceiling(self):
        with self.assertRaises(ValueError):
            rotate((0, 0, 2), 0)
        with self.assertRaises(ValueError):
            rotate((0,), -1)
        with self.assertRaises(ValueError):
            scan("10", -1)
