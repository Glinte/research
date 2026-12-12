import unittest
from itertools import product

from arithmetic_return_family import inverse_sweep
from orbit_method_adjoint import Adjoint
from orbit_method_cut import Span
from snaperz import reference_count, sweep


def literal(x):
    y = x
    m, t = 0, 0
    rank = x[0]
    seen = set()
    while any(y[m+1:]):
        if (m, y) in seen:
            return None
        seen.add((m, y))
        pos = [i for i, count in enumerate(y) for _ in range(count)]
        rank += int(pos[rank] == pos[rank-1] + 1)
        if y[m] and not y[m+1]:
            m += 1
        y = inverse_sweep(y)
        t += 1
        if sum(y[:m+1]) != rank:
            raise AssertionError("gap and position updates disagree")
    return Span(y, t)


def forward(x):
    y = x[:max(i for i, a in enumerate(x) if a)]
    t = 0
    while y:
        y = sweep(y)
        t += 1
        if y[-1] == 1:
            y = y[:-1]
        elif y[-1]:
            y = y[:-1] + (y[-1]-1,)
    return t


class AdjointTest(unittest.TestCase):
    def test_inverse_cut(self):
        machine = Adjoint(middle=True)
        for width in range(1, 6):
            for x in product(range(4), repeat=width):
                if not x[0]:
                    continue
                trace = []
                step = machine.jump(x, trace)
                self.assertEqual(step, literal(x), x)
                if step:
                    self.assertLess(len(trace), width)
                    self.assertEqual(sum(r.absorbed + r.wait for r in trace), step.ticks)
                    self.assertEqual(sum(r.absorbed for r in trace), sum(x[1:]))

    def test_adjunction(self):
        for n in range(2, 15):
            machine = Adjoint()
            states = [(n,) + (0,) * (n - 1)]
            y = sweep(states[0])
            while y != states[0]:
                states.append(y)
                y = sweep(y)
            states.append(y)
            f = [j + forward(z) for j, z in enumerate(states)]
            self.assertEqual(f, sorted(f))
            for s, z in enumerate(states):
                step = machine.jump(z)
                h = s - step.ticks
                self.assertEqual(step.state, states[h])
                self.assertEqual(h, max(i for i, end in enumerate(f) if end <= s))
            d = 0
            j = 1
            while j < len(states)-1:
                d += 1
                j = f[j]
            machine.count(n)
            self.assertEqual(d, machine.work["jumps"])

    def test_complete_counter(self):
        for n in range(1, 28):
            want = reference_count(n)
            self.assertEqual(Adjoint(middle=True).count(n), want)

    def test_guards(self):
        counter = Adjoint()
        self.assertIsNone(counter.jump((1, 0, 1)))
        with self.assertRaises(ValueError):
            counter.jump((0, 1))
        with self.assertRaises(ValueError):
            counter.count(0)


if __name__ == "__main__":
    unittest.main()
