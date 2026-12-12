import unittest
from itertools import product

from orbit_method_cut import Counter, Span
from snaperz import reference_count, sweep


def orbit(x):
    states = [x]
    hit = None
    while True:
        y = sweep(states[-1])
        if y[-1] and hit is None:
            hit = Span(y, len(states), True)
        if y == x:
            return states, hit
        states.append(y)


class CutTest(unittest.TestCase):
    def test_all_mass_shells(self):
        for middle in (False, True):
            counter = Counter(middle=middle, leaf=0)
            for n in range(1, 6):
                for x in product(range(4), repeat=n):
                    states, hit = orbit(x)
                    period = len(states)
                    for t in (0, 1, period//2, period, 10**55 + 9):
                        y = states[t % period]
                        expected = hit if hit and hit.ticks <= t else Span(y, t)
                        self.assertEqual(counter.first(x, t), expected)
                        self.assertEqual(counter.power(x, t), y)
                    self.assertEqual(counter.first(x), hit)

    def test_root_counters(self):
        for n in range(1, 27):
            want = reference_count(n)
            for middle in (False, True):
                self.assertEqual(Counter(middle=middle).count(n), want)

    def test_binary_mass(self):
        m = 10**100 + 12
        counter = Counter()
        for w in (3, 10, 100):
            x = (m,) + (0,) * (w-1)
            self.assertEqual(counter.first(x), Span((m-w+1,) + (1,) * (w-1), w-1, True))
            self.assertEqual(counter.power(x, m-1), (1,) * (w-1) + (m-w+1,))

    def test_silent_prefix(self):
        counter = Counter(leaf=0)
        x = (1, 2, 1, 0)
        self.assertIsNone(counter.first(x))
        self.assertEqual(counter.first(x + (2, 0)), Span(sweep(x) + (1, 1), 1, True))
        self.assertIsNone(counter.first(x + x))

    def test_guards(self):
        with self.assertRaises(RuntimeError):
            Counter(max_requests=1).count(8)
        with self.assertRaises(ValueError):
            Counter().count(0)
        with self.assertRaises(ValueError):
            Counter().first(())
        with self.assertRaises(ValueError):
            Counter().power((2, 0), -1)
        with self.assertRaises(ValueError):
            Counter().power((2, 0), None)


if __name__ == "__main__":
    unittest.main()
