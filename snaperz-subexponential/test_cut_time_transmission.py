import unittest
from itertools import product

from arithmetic_return_family import inverse_sweep
from cut_time_peaks import power
from cut_time_transmission import (
    Arc, LONG, SHORT, encode, native_extension, reflect, transmit,
)
from snaperz import states, sweep


def physical_arc(y):
    d, x = 1, inverse_sweep(y)
    while not x[-1]:
        x = inverse_sweep(x)
        d += 1
    return Arc(y, reflect(x), d)


class TransmissionTests(unittest.TestCase):
    def test_all_splits(self):
        cases = set()
        for n in range(2, 10):
            for m in range(1, n):
                for y in states(m):
                    if not y[-1]:
                        continue
                    lower = physical_arc(y)
                    for u in states(n - m):
                        z = inverse_sweep(y) + u
                        a = sweep(z)
                        if not a[-1]:
                            with self.assertRaises(ValueError):
                                transmit(lower, u)
                            continue
                        delta = lower.gap + len(u) - 2
                        p, q = z, u
                        for _ in range(delta):
                            self.assertEqual(p[-1], q[-1])
                            p, q = inverse_sweep(p), inverse_sweep(q)
                        self.assertEqual(p[-1], q[-1])
                        self.assertEqual(reflect(p),
                                         inverse_sweep(lower.fx) + reflect(q))
                        r = transmit(lower, u)
                        arc = physical_arc(a)
                        self.assertEqual(r.early, arc.gap < delta + 2)
                        if r.early:
                            self.assertEqual(r.distance, arc.gap)
                            cases.add("early")
                        else:
                            self.assertEqual(r.before, reflect(p))
                            self.assertEqual(r.distance, delta + 1)
                            if arc.gap == delta + 2:
                                self.assertEqual(r.arc, arc)
                                cases.add("equal")
                            else:
                                self.assertIsNone(r.arc)
                                cases.add("late")
        self.assertEqual(cases, {"early", "equal", "late"})

    def test_modular_rules(self):
        for u, period, residue, ending in [
            (SHORT, 3, 0, (1, 3, 0, 0, 1, 1, 1, 1)),
            (LONG, 21, 15, (1, 3, 0, 2, 0, 0, 1, 3, 0, 0, 1, 1, 1, 1)),
        ]:
            orbit = [power(u, 2 * t) for t in range(period)]
            self.assertEqual(power(u, 2 * period), u)
            self.assertEqual(len(set(orbit)), period)
            self.assertTrue(all(not x[-1] and not sweep(x)[-1] for x in orbit))
            self.assertEqual(power((1, 1) + u, 2), ending)
            h = residue + len(u) // 2 - 2
            self.assertEqual(power(reflect(u), 2 * h), u)
            for k in (16, 58):
                lower = physical_arc((1,) * k)
                arc = native_extension(lower, u)
                self.assertEqual(transmit(lower, sweep(u)).arc, arc)
                self.assertEqual(physical_arc(arc.y), arc)
                x = arc.y
                d = 0
                while len(x) > k:
                    if x[-1]:
                        x = x[:-1]
                    else:
                        x = inverse_sweep(x)
                        d += 1
                self.assertEqual(d, 2 if u == SHORT else 6)
                self.assertEqual(x, power(lower.y, -d))

    def test_exponential_family(self):
        lower = physical_arc((1,) * 58)
        words = set()
        for bits in product(range(2), repeat=3):
            arc = encode(lower, bits)
            other = lower
            for b in bits:
                if b:
                    other = native_extension(other, LONG)
                for _ in range(7 - 2 * b):
                    other = native_extension(other, SHORT)
            self.assertEqual(arc, other)
            self.assertEqual(arc.gap, lower.gap + 126)
            self.assertEqual(arc, physical_arc(arc.y))
            self.assertEqual(arc.y, arc.fx)
            words.add(arc.y)
        self.assertEqual(len(words), 8)


if __name__ == "__main__":
    unittest.main()
