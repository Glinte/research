import unittest

from carry_return_basis import Node
from carry_return_halt import Layers, Visits, exact_visits, first_hit, packed, trial
from carry_return_union import Trial, default_tag
from carry_return_xor import discrepancy
from facilitated_sweep import gaps, idle_count, layers, scheduled
from snaperz import states, sweep
from test_carry_return_xor import add_path


class HaltTests(unittest.TestCase):
    def test_scanner(self):
        for n in range(1, 9):
            b = Layers(n)
            for x in states(n):
                z = gaps(x)
                for side, moves in enumerate(layers(n)):
                    start = (side,)+z
                    carried = (1-side,)+scheduled(z, moves)
                    self.assertEqual(b.forward(start), carried)
                    out = []
                    register = None
                    for i, a in enumerate(carried):
                        register, c = b.update(i, register, a, True)
                        if i:
                            out.append(c)
                    self.assertEqual(tuple(out)+(b.flush(register),), start)

    def test_first_odd(self):
        u, v = Node((), 0), Node(None, 0)
        add_path(u, v, (1, 0), 0)
        add_path(u, v, (1, 0), 0)
        add_path(u, v, (1, 1), 2**90)
        add_path(u, v, (0, 0), 11)
        first = first_hit(u, v, 2, (), lambda i, s, a: s if i else a, bool)
        self.assertEqual(first, (2**90, (1, 1)))

    def test_visit_scanner(self):
        for n in range(1, 8):
            b = Visits(n, 3)
            for x in states(n):
                for count in range(3):
                    word = x+(count,)
                    y = sweep(x)
                    other = y+((count+y[-1]) % 3,)
                    for reverse in (False, True):
                        out = []
                        carry = None
                        source = other[::-1] if reverse else word
                        for i, a in enumerate(source):
                            carry, c = b.update(i, carry, a, reverse)
                            if i:
                                out.append(c)
                        out.append(b.flush(carry))
                        self.assertEqual(tuple(out), word[::-1] if reverse else other)

    def test_exact(self):
        for n in range(1, 9):
            root = x = (n,)+(0,)*(n-1)
            p = v = 0
            while True:
                p += 1
                v += x[-1]
                x = sweep(x)
                if x == root:
                    break
            self.assertEqual(exact_visits(n), (p, v))

    def test_physical(self):
        for n in range(1, 13):
            r = packed(n)
            target = idle_count(n)
            self.assertEqual((r.period, r.epsilon, r.pulses),
                             tuple(target[k] for k in ("period", "epsilon", "pulses")))
            self.assertLessEqual(max(a for a, _ in r.trials), 2*r.trials[-1][0])
            self.assertEqual(Layers(n).forward(r.witness)[1:], r.witness[1:])
            ordinary = packed(n, ordinary=True)
            self.assertEqual((ordinary.period, ordinary.epsilon), (r.period, r.epsilon))

    def test_partial(self):
        system = Visits(13, 2)
        t = Trial(set(), default_tag)
        hit, split = trial(t, system)
        self.assertIsNone(split)
        self.assertEqual((hit[0], t.insertions), (128, 109))
        later = discrepancy(t.start, t.end, system.root, system)
        self.assertEqual(later.phase, 137)
        self.assertTrue(later.excess)


if __name__ == "__main__":
    unittest.main()
