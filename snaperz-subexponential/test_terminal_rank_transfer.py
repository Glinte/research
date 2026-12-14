from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from snaperz import states, sweep
from terminal_barrier import observed
from terminal_rank_transfer import contacts, gaps, occupancy, positions, rank_slice, shifted
from test_terminal_atoms import vertices


def direct(x, horizon, inverse):
    times = [horizon+1]*(len(x)-1)
    for t in range(horizon+1):
        for i, d in enumerate(gaps(x)):
            if d <= 1:
                times[i] = min(times[i], t)
        x = inverse_sweep(x) if inverse else sweep(x)
    return tuple(times)


class ContactTest(TestCase):
    def test_times(self):
        for n in range(1, 10):
            for x in states(n):
                self.assertEqual(occupancy(gaps(x)), x)
                for inverse in (False, True):
                    self.assertEqual(contacts(x, 14, inverse), direct(x, 14, inverse))

    def test_shortening(self):
        both = 0
        for n in range(2, 11):
            for v in vertices(n):
                p = observed(v)
                for _ in range(4):
                    short, left, right = p.reduce()
                    a, b, y = rank_slice(p)
                    self.assertEqual((a, b), (len(left), sum(right or ())))
                    self.assertEqual(y, shifted(short.start))
                    x = positions(shifted(v))
                    self.assertEqual(positions(y), tuple(q-a for q in x[a:len(x)-b]))
                    both += a > 0 and b > 0
                    p = p.then(observed(p.end))
        self.assertGreater(both, 0)
