import unittest

from binary_mass_retiming import retiming_word_fast
from cut_time_peaks import (
    Event, admissible, count, extend, gamma, grow, mate, power, reflect,
    rho, section,
)
from frontier_retention import triangle, untriangle
from reflection_bridge import contact_reflection_diagonal
from reverse_erasure import dual
from snaperz import reference_count, states, sweep
from tail_clock import collapse, long_family


def compositions(n, s):
    if not n:
        if not s:
            yield ()
        return
    for a in range(s + 1):
        for v in compositions(n - 1, s - a):
            yield (a,) + v


class PeaksTests(unittest.TestCase):
    def test_reflection_split(self):
        for n in range(9):
            for k in range(n + 1):
                for x in states(k):
                    for y in states(n - k):
                        z = power(retiming_word_fast(x + y), -k)
                        self.assertEqual(z, dual(x) + retiming_word_fast(y))

    def test_refresh(self):
        for b in range(2, 10):
            for s in range(max(1, b - 2)):
                for h in compositions(b - 2, s):
                    q = h + (0, 0)
                    if not admissible(q):
                        continue
                    self.assertTrue(admissible(rho(q)))
                    self.assertEqual(rho(rho(q)), q)
                    w = gamma(q)
                    for d in range(b - 1 - s):
                        self.assertEqual(w[0], b - s - d)
                        self.assertEqual(w[1:d + 1], tuple(1 + a for a in h[:d]))
                        self.assertEqual(w[d + 1:], (0,) + triangle(h[d:]))
                        q1 = untriangle(sweep(w[1:])) + (0, 0)
                        self.assertTrue(admissible(q1))
                        self.assertEqual(rho(q1), (d,) + rho(q))
                        w = sweep(w)

    def test_section(self):
        for n in range(1, 10):
            for x in states(n):
                e = section(x)
                if e is None:
                    continue
                self.assertEqual(e.physical(), x)
                if e.q:
                    self.assertTrue(admissible(e.q))
                    self.assertEqual(grow(e.z, e.q), e)
                r = reflect(e)
                self.assertEqual(reflect(r), e)
                self.assertEqual(
                    r.physical(),
                    power(contact_reflection_diagonal(x), sum(e.q)),
                )
                self.assertEqual(section(r.physical()), r)
                m, delta = mate(e)
                reverse, back = mate(m)
                self.assertEqual(reverse, e)
                self.assertEqual(back, delta + sum(e.q) - sum(m.q))
                self.assertGreater(delta, 0)
                y = x
                for _ in range(delta - 1):
                    y = sweep(y)
                    self.assertIsNone(section(y))
                self.assertEqual(section(sweep(y)), reflect(m))

    def test_long_tails(self):
        for m in range(8):
            for u in states(m):
                f = long_family(u, 18)
                if f is None:
                    continue
                z = collapse(u, f.threshold)
                self.assertEqual(extend((), z.gaps), u)
                q = z.gaps + (0,) * f.threshold
                p = rho(q)
                v = extend((), p)
                self.assertEqual(v is None, bool(f.surplus))
                if v is not None:
                    e = Event((), q)
                    self.assertEqual(mate(e)[1], len(q) - 1)
                    self.assertEqual(v, dual(f.cross) + (1,) * 2)
                    y = u + (1,) * f.threshold
                    self.assertEqual(
                        contact_reflection_diagonal(power(y, -f.lower(f.threshold))),
                        v,
                    )

    def test_count(self):
        for n in range(1, 26):
            actual = count(n)
            actual.pop("edges")
            self.assertEqual(actual, reference_count(n))


if __name__ == "__main__":
    unittest.main()
