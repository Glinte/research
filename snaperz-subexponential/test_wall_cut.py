import unittest

from peak_gap_code import descend, encode
from snaperz import sweep
from wall_cut import Cut, CutCount


def site(x, h):
    """Address data at an active pull, or None off the section."""
    if not x[h] or not descend(x[:h])[1]:
        return None
    bits = encode(x[:h])
    if not bits:
        return None
    gaps = []
    for bit in bits[:-1]:
        if bit:
            gaps.append(0)
        else:
            gaps[-1] += 1
    return tuple(gaps), x[h:]


def words(n, m):
    if n == 1:
        yield (m,)
    else:
        for i in range(m+1):
            for z in words(n-1, m-i):
                yield (i,)+z


class CutTest(unittest.TestCase):
    def test_return(self):
        c = Cut()
        for w in range(2, 8):
            for x in words(w, 7):
                for h in range(1, w):
                    a = site(x, h)
                    if a is None:
                        continue
                    d = visits = 0
                    y = x
                    while True:
                        y = sweep(y)
                        d += 1
                        visits += y[-1] > 0
                        if y[h] and descend(y[:h])[1]:
                            break
                    self.assertEqual(c.advance(*a), (site(y, h), d, visits))
                    for f in (c.empty, c.positive):
                        b, _, _ = f(*a)
                        self.assertEqual(f(*b)[0], a)

    def test_packed(self):
        c = Cut()
        for mass in range(2, 18):
            for w in range(2, mass+1):
                y = root = (mass,) + (0,)*(w-1)
                d = visits = 0
                counts = [0]*w
                while True:
                    for h in range(1, w):
                        counts[h] += bool(y[h]) and descend(y[:h])[1]
                    d += 1
                    visits += y[-1] > 0
                    y = sweep(y)
                    if y == root:
                        break
                for h in range(1, w):
                    self.assertEqual(c.count(mass, w, h), CutCount(d, visits, counts[h]))
        for h in (1, 7, 16, 20, 27, 28):
            self.assertEqual(c.count(29, 29, h).pulses(29), 11251)

    def test_validation(self):
        for args in ((2, 2, 0), (3, 5, 1), (6.0, 3, 1), (5, 3, 3)):
            with self.assertRaises(ValueError):
                Cut().count(*args)


if __name__ == "__main__":
    unittest.main()
