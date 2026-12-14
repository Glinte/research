import itertools
import unittest

from carry_return_walls import assemble
from peak_gap_code import encode
from snaperz import states, sweep
from terminal_recursion_dyck import paired_orders, tree as native_tree
from terminal_recursion_growth import tree
from test_terminal_recursion_dyck import active, native
from test_terminal_recursion_growth import post_right


def wall_map(growth):
    return growth.match[-1:]+growth.match[:-1]


class AssemblyTests(unittest.TestCase):
    def test_synthetic(self):
        # Independent row permutations, with waits even at nontips.
        runs = (0, 0, 1, 2, 1, 0, 1, 1, 3)
        layer = ((0,), (1, 4, 5), (2, 3, 6, 7, 8))
        waits = tuple(range(len(runs)))
        for perm in itertools.product(*(itertools.permutations(z) for z in layer)):
            walls = [None]*len(runs)
            for x, y in zip(layer, perm):
                for i, j in zip(x, y):
                    walls[i] = j
            a = assemble(runs, walls, waits)
            h, _, match, d = paired_orders(runs, a.successor, waits)
            self.assertEqual(a.heights, h)
            self.assertEqual(a.walls, match[-1:]+match[:-1])
            self.assertEqual(a.duration, d)

    def test_ordinary(self):
        for r in range(2, 13):
            t = tree(r)
            c = t.growth()
            a = assemble(t.runs, wall_map(c), t.stays)
            self.assertEqual(a.successor, t.successor)
            self.assertEqual(a.duration, c.duration)
            for i in range(len(t.runs)):
                for side in (0, 1):
                    self.assertEqual(a.head(i, side), c.advance(i, side)[0])

    def test_native(self):
        for r in range(2, 17, 2):
            t = native_tree(r)
            c = t.growth()
            a = assemble(t.runs, wall_map(c))
            self.assertEqual(a.successor, t.successor)
            self.assertEqual(a.duration, tuple(2*d for d in c.half))
            for i in range(len(t.runs)):
                self.assertEqual(a.advance(i), c.advance(i))

    def test_expanded_rotation(self):
        for r in range(2, 15, 2):
            c = native_tree(r).growth()
            a = assemble(c.runs, wall_map(c))
            u = c.grow()
            b = assemble(u.runs, wall_map(u.growth()))
            last = {}
            k = 0
            for i, d in enumerate(c.half):
                k += d+2
                last[k-1] = i
            for j, i in last.items():
                k = b.tips[b.rotation[j]]
                while k not in last:
                    k = b.tips[b.rotation[k]]
                self.assertEqual(last[k], a.advance(a.rotation[i]))

    def test_physical(self):
        for r in range(2, 11):
            codes = {x: encode(x[:active(x)]) for x in states(r) if post_right(x)}
            for paired in (False, True) if r % 2 == 0 else (False,):
                leaves = sorted((x for x in codes if codes[x] is not None
                                 and (not paired or native(x))), key=codes.get)
                t = (native_tree if paired else tree)(r)
                a = assemble(t.runs, wall_map(t.growth()), None if paired else t.stays)
                self.assertEqual(len(leaves), len(a.runs))
                for i, row in enumerate(leaves):
                    width = active(row)+1
                    x = row[:width]
                    ticks = a.wall_duration(i, native=paired)
                    for j in range(1, ticks+1):
                        before = x
                        x = sweep(x)
                        self.assertEqual(before[-1] == 0 < x[-1], j == ticks)
                    self.assertEqual(x, leaves[a.walls[i]][:width])

    def test_invalid(self):
        for runs, walls in (((), ()), ((1, 1), (0, 1)), ((0,), (0,)),
                            ((0, 2), (1, 0)), ((0, 2), (0, 0))):
            with self.assertRaises(ValueError):
                assemble(runs, walls)


if __name__ == "__main__":
    unittest.main()
