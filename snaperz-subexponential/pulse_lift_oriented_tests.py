import itertools
import unittest

import fuss_sweep
import pulse_lift
from pulse_lift_oriented import Leg, Order, three, three_return


def motifs(stop):
    for k in range(1, stop+1):
        for bits in itertools.product((0, 1), repeat=k):
            yield Order(bits)


def literal(order, x):
    """Observe ordinary parent and child substeps at their actual times."""
    y = x[-1]
    pending = not order.flag(y)
    steps = visits = 0
    while True:
        if not pending:
            x = order.sweep(x, wall=y)
            steps += 1
            if x[-1] == y and not order.flag(y):
                return Leg(x, steps, visits)
        pending = False
        y = order.move(y, x[-1], x[-1]+order.k)
        visits += y == order.k*len(x)
        if x[-1] == y and order.flag(y):
            return Leg(x, steps, visits)


class OrderTests(unittest.TestCase):
    def test_move(self):
        for o in motifs(5):
            for a in range(o.k+1):
                for b in range(a, a+o.k+1):
                    up = [i for i in range(a+1, b) if o.flag(i)]
                    down = [i for i in reversed(range(a+1, b)) if not o.flag(i)]
                    order = [a]+up+[b]+down
                    for i, value in enumerate(order):
                        self.assertEqual(o.move(order[i-1], a, b), value)
                        self.assertEqual(o.move(value, a, b, True), order[i-1])

    def test_corner_conjugacy(self):
        for o in motifs(3):
            for x in fuss_sweep.words(3, o.k):
                h = pulse_lift.History(x, o.k, o.s, -2*o.k, 1)
                a = h.sample(lambda i, j: -o.level(i))
                b = h.sample(lambda i, j: 1-o.level(i))
                self.assertEqual(o.sweep(a), b)
                self.assertEqual(o.sweep(b, True), a)

    def test_legs(self):
        for o in motifs(4):
            for m in range(1, 5):
                for x in fuss_sweep.words(m, o.k):
                    for reverse in (False, True):
                        up = o.up(x, reverse)
                        self.assertEqual(o.undo_up(up.endpoint, reverse),
                                         Leg(x, up.steps, up.terminals))
                    self.assertEqual(o.section(x), literal(o, x))

    def test_laps(self):
        for k, last in ((1, 18), (2, 12)):
            for m in range(2, last+1):
                w = x = (0,)*m
                t = v = 0
                while True:
                    x = fuss_sweep.sweep(x, k)
                    t += 1
                    v += x[-1] == k*(m-1)
                    if x == w:
                        break
                for motif in ((0,), (1,)) if k == 1 else ((0, 1), (1, 0)):
                    self.assertEqual(Order(motif).lap(m), (t, v))

    def test_three(self):
        for k in range(1, 10):
            for s in range(1, k+2):
                size = (3*k+2)*(k+1)//2
                g, p, v = three(k, s)
                h = pulse_lift.History((0, 0, 0), k, s, 0, p)
                rows = [h.row(i) for i in range(p)]
                self.assertEqual(len(set(rows)), p)
                self.assertEqual(sum(r[-1] == 2*k for r in rows), v)
                self.assertEqual(h.row(p), (0, 0, 0))
                seen = set()
                for r in range(g):
                    a = r
                    while True:
                        self.assertNotIn(a, seen)
                        seen.add(a)
                        b, steps = three_return(k, s, a)
                        h = pulse_lift.History((0, 0, a), k, s, 0, steps)
                        self.assertEqual(h.row(steps), (0, 0, b))
                        for j in range(1, steps):
                            _, x, y = h.row(j)
                            self.assertTrue(x > 0 or y > k)
                        a = b
                        if a == r:
                            break
                self.assertEqual(len(seen), k+1)
                self.assertEqual(sum(three(k, s, r)[1] for r in range(g)), size)

    def test_large(self):
        k = 10**120
        self.assertEqual(three(k, k//2+1), (k+1, 2*k+3, 0))
        self.assertEqual(three(k, 1), (1, (k+1)*(3*k+2)//2, k+1))


if __name__ == '__main__':
    unittest.main()
