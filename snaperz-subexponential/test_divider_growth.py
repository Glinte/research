import unittest
from itertools import product

from divider_growth import SEED, SEED_GAPS, extend, options, period, profile, transfer
from divider_order import pulses


def trigger_gaps(p, word):
    times = [i for i in range(p) if word >> i & 1]
    if not times or any(t % 2 for t in times):
        return None
    out = []
    for i, t in enumerate(times):
        gap = (t-times[i-1]) % p or p
        assert gap % 6 == 4
        out.append((gap-4)//6)
    return tuple(out)


def rotate(x):
    return min(x[i:]+x[:i] for i, a in enumerate(x) if a == max(x))


def direct_pair(p, word):
    for a, b in product(range(4), repeat=2):
        i = j = 0
        out = 0
        for t in range(8*p):
            first = (a-i) % 4 == 3
            if (b-j) % 4 == 3:
                out |= 1 << t
            i += word >> (t % p) & 1
            j += first
            if (t+1) % p == 0 and i % 4 == j % 4 == 0:
                yield t+1, out
                break


class GrowthTests(unittest.TestCase):
    def test_seed(self):
        p, w = list(pulses(SEED))[-1]
        self.assertEqual(p, 128)
        self.assertEqual(rotate(trigger_gaps(p, w)), rotate(SEED_GAPS))
        self.assertEqual(len(options(SEED_GAPS)), 4)

    def test_children(self):
        p, w = list(pulses(SEED))[-1]
        first = set()
        second = set()
        for u, f in set(direct_pair(p, w)):
            y = trigger_gaps(u, f)
            if y is None:
                continue
            self.assertEqual(u, 4*p)
            first.add(rotate(y))
            for v, g in direct_pair(u, f):
                z = trigger_gaps(v, g)
                if z is not None and v == 8*p and len(z) % 2:
                    second.add(rotate(z))
        self.assertEqual(first, {rotate(transfer(SEED_GAPS, carry=c)) for c in range(2)})
        self.assertEqual(second, {rotate(extend(SEED_GAPS, c, r))
                                  for c, r in options(SEED_GAPS)})

    def test_profile(self):
        for gaps in product(range(4), repeat=7):
            if period(gaps) % 16:
                continue
            v = profile(gaps)
            self.assertEqual((sum(v[::2]) % 2, sum(v[1::2]) % 2), (0, 0))
            check = []
            for c in range(2):
                y = transfer(gaps, carry=c)
                self.assertEqual(period(y), 4*period(gaps))
                self.assertEqual(len(y), period(gaps)//4)
                for r in range(4):
                    if sum(y[r::4]) % 2:
                        check.append((c, r))
                        z = extend(gaps, c, r)
                        self.assertEqual(period(z), 8*period(gaps))
                        self.assertEqual(len(z) % 2, 1)
                        odd = sum(a % 2 for a in z)
                        self.assertEqual(odd % 4, 2)
                        self.assertLessEqual(odd, 6*sum(a % 2 for a in gaps)-2)
            self.assertEqual(options(gaps), check)

    def test_change_bound_is_sharp(self):
        first = extend(SEED_GAPS, 0, 0)
        second = extend(first, 0, 0)
        self.assertEqual([sum(a % 2 for a in x)
                          for x in (SEED_GAPS, first, second)], [2, 2, 10])

    def test_dead_end(self):
        x = SEED_GAPS
        for c, r in ((0, 0), (0, 0), (1, 0), (1, 2)):
            x = extend(x, c, r)
        self.assertEqual(len(x), 30593)
        self.assertFalse(options(x))


if __name__ == "__main__":
    unittest.main()
