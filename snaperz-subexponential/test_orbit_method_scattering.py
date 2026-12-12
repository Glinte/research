import unittest
from itertools import product

from facilitated_sweep import toggle
from orbit_method_scattering import driven_packet, gap_packet, inverse_scatter, scatter
from snaperz import states, sweep


def literal(left, top):
    mass = len(left) + len(top)
    h = max(left, default=-1) + mass + 2
    w = max(top, default=-1) + h + 2
    columns = [int(j in top) for j in range(w)]
    right = []
    for i in range(h):
        horizontal = int(i in left)
        for j in range(w):
            pair = [horizontal, columns[j]]
            toggle(pair, 0)
            columns[j], horizontal = pair
        if horizontal:
            assert horizontal == 1
            right.append(i)
    assert max(columns) <= 1
    return tuple(right), tuple(j for j, b in enumerate(columns) if b)


def words(n):
    for bits in product(range(2), repeat=n):
        yield tuple(i for i, b in enumerate(bits) if b)


class ScatteringTest(unittest.TestCase):
    def test_scatter(self):
        for left, top in product(words(5), repeat=2):
            s = scatter(left, top)
            self.assertEqual((s.right, s.bottom), literal(left, top))
            self.assertEqual(inverse_scatter(s.right, s.bottom), (left, top))
            self.assertEqual(len(left) + len(top), len(s.right) + len(s.bottom))
            self.assertLessEqual(s.rows, len(left) * (len(left) + len(top) + 1))

    def test_sparse(self):
        t = 10**500
        s = scatter((0, t), (0, t))
        self.assertEqual(inverse_scatter(s.right, s.bottom), ((0, t), (0, t)))
        self.assertLessEqual(s.rows, 10)

    def test_erasure(self):
        for n in range(8):
            for x in states(n):
                y, deleted = x, []
                for t in range(13):
                    right, columns = driven_packet(x, t)
                    self.assertEqual(right, tuple(deleted))
                    packet = gap_packet(y)
                    self.assertEqual(columns, ((t, t + 1),)
                                     + tuple((j + t, b) for j, b in packet[1:]))
                    y = sweep(y)
                    if y and y[-1]:
                        deleted.append(t)
                        y = y[:-1]

    def test_errors(self):
        for bad in ((-1,), (1, 1), (2, 1), (True,), (1.0,)):
            with self.assertRaises(ValueError):
                scatter(bad, ())
        with self.assertRaises(ValueError):
            gap_packet((0, 2))
        with self.assertRaises(ValueError):
            driven_packet((), -1)


if __name__ == "__main__":
    unittest.main()
