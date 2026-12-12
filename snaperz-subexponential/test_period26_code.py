import itertools
import unittest

from period26_code import BLOCKS, HEAD, HEIGHT, TABLES, Program, positions
from snaperz import sweep


def erase(x):
    y = sweep(x)
    return y[:-1] if y and y[-1] == 1 else y


class CodeTests(unittest.TestCase):
    def test_six_certificates(self):
        for op in ["", *BLOCKS]:
            word, weight, new = BLOCKS.get(op, ("", 0, 52))
            left = len(HEAD) if word else 0
            start = tuple(map(int, HEAD + word))
            x = start
            rows = TABLES[op]
            self.assertEqual(len(rows), 26)
            for i, col in enumerate(zip(*rows), 1):
                self.assertEqual(min(i-r for r in col), 1)
            for t in range(26):
                if t:
                    self.assertNotEqual(x, start)
                particles = positions(x)
                self.assertEqual(particles[:len(HEAD)], TABLES[""][t])
                self.assertEqual(particles[left:], tuple(left+r for r in rows[t]))
                self.assertEqual(len(x)-particles[-1], 1+((t+weight) % 26 == 22))
                self.assertEqual(x[-1], int((t+weight) % 26 != 22))
                duration = weight + new - ((t+weight-21) % 26)
                z = x
                for _ in range(duration):
                    self.assertGreater(len(z), left)
                    z = erase(z)
                self.assertEqual(len(z), left)
                x = sweep(x)
            self.assertEqual(x, start)
        self.assertEqual(HEIGHT, 9)

    def test_phases_and_seams(self):
        for a, b in itertools.product(BLOCKS, repeat=2):
            q = Program.literal(a+b)
            x = q.state()
            for t in range(26):
                self.assertEqual(q.state(t), x)
                self.assertEqual(q.terminal(t, 1), x[-1])
                x = sweep(x)
            self.assertEqual(x, q.state())
        q = Program.literal("c"*5)
        self.assertEqual(q.state(), tuple(map(int, HEAD+BLOCKS["c"][0]*5)))

    def test_erasure(self):
        for msg in ("", "b", "c0", "baba", "1a0cb"):
            q = Program.literal(msg)
            for t in (-33, 0, 5, 21, 22):
                x = q.state(t)
                h = q.lifetime(t)
                for k in range(h+1):
                    self.assertEqual(q.remaining(t, k), len(x))
                    if k % 11 == 0:
                        self.assertEqual(x, q.state(t+k)[:len(x)])
                    x = erase(x)
                self.assertFalse(x)
                self.assertEqual(q.remaining(t, h+400), 0)

    def test_independent_bits(self):
        for k in range(8):
            words = ("".join(w) for w in itertools.product("01", repeat=k))
            codes = [Program.literal(w) for w in words]
            self.assertEqual(len({q.state() for q in codes}), 2**k)
            for q in codes:
                self.assertEqual(q.width, 16+47*k)
                self.assertEqual(q.terminal(-101, 2601), 2500+q.state(-101)[-1])

    def test_random_access(self):
        q = Program.literal("bc01ac1")
        for t in [0, -1000, 10**120]:
            x = q.state(t)
            self.assertEqual(positions(x), tuple(q.position(i, t)
                                                 for i in range(1, q.width+1)))
            self.assertEqual(x, tuple(q.entry(i, t) for i in range(q.width)))

    def test_large_program(self):
        ops = ["0", "1", (0, 1)]
        for _ in range(2048):
            i = len(ops)-1
            ops.append((i, i))
        q = Program(ops)
        self.assertEqual(q.width, 16+94*2**2048)
        self.assertEqual(q.weight, 333*2**2048)
        t = 10**3000
        self.assertEqual(q.terminal(t, 26**800), 25*26**799)
        self.assertEqual(q.entry(q.width-1, t), q.terminal(t, 1))
        half = 333*2**2047 + 17 - ((t+q.weight-21) % 26)
        self.assertEqual(q.remaining(t, half), 16+94*2**2047)
        self.assertEqual(q.remaining(t, half-1), 17+94*2**2047)
        self.assertEqual(q.remaining(t, q.lifetime(t)-1), 1)

    def test_invalid(self):
        for ops in [[(0, 1)], ["bad"], ["c", (0, -1)]]:
            with self.assertRaises(ValueError):
                Program(ops)
        with self.assertRaises(IndexError):
            Program().position(0)


if __name__ == "__main__":
    unittest.main()
