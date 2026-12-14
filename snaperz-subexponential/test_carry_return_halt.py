import unittest

from carry_return_basis import Node
from carry_return_halt import Layers, first_hit, packed
from facilitated_sweep import gaps, idle_count, layers, scheduled
from snaperz import states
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

    def test_physical(self):
        for n in range(1, 13):
            r = packed(n)
            target = idle_count(n)
            self.assertEqual((r.period, r.epsilon, r.pulses),
                             tuple(target[k] for k in ("period", "epsilon", "pulses")))
            self.assertLessEqual(max(a for a, _ in r.trials), 2*r.trials[-1][0])
            self.assertEqual(Layers(n).forward(r.idle)[1:], r.idle[1:])


if __name__ == "__main__":
    unittest.main()
