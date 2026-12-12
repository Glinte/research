import itertools
import unittest

from local_score_obstruction import sector
from period64_code import BLOCKS, ENDINGS, EXITS, HEAD, TABLES, Program, table
from snaperz import sweep


def removal(rows, t):
    """Price a group of ranks by the strict contact rule."""
    cost = 0
    for j in reversed(range(len(rows[0]))):
        cost += next(d for d in range(1, 65) if rows[(t+cost+d) % 64][j] == j)
    return cost


def move(left, x, right):
    if left < right and x <= left+1:
        return 2*left+1-x
    return x


class Code64Tests(unittest.TestCase):
    def test_tables(self):
        for op in BLOCKS:
            self.assertEqual(table(op)[0], TABLES[""])
        self.assertEqual(table(exit_width=4)[0], TABLES[""])
        self.assertEqual(len(set(TABLES[""])), 64)
        self.assertEqual(len({rows[0][:32] for op, rows in TABLES.items() if op}), 3)
        for rows in (*TABLES.values(), *ENDINGS.values()):
            self.assertEqual(len(rows), 64)
            for i, col in enumerate(zip(*rows, strict=True), 1):
                self.assertEqual(min(i-r for r in col), 1)
                self.assertLessEqual(max(i-r for r in col), 16)
        for t in range(64):
            self.assertEqual(removal(TABLES[""], t), 231-((t-48) % 64))
            for op, (word, w, r) in BLOCKS.items():
                self.assertEqual(len(TABLES[op][0]), len(word))
                self.assertEqual(removal(TABLES[op], t), w+r-((t+w-48) % 64))
            for m, c in EXITS.items():
                d = removal(ENDINGS[m], t)
                self.assertEqual(d, c+((t+d-48) % 64)-((t+c-48) % 64))

    def test_all_joins(self):
        for op, left in TABLES.items():
            n = len(left[0])
            w = BLOCKS[op][1] if op else 0
            for right in [TABLES[c] for c in BLOCKS] + list(ENDINGS.values()):
                for t in range(64):
                    a, b = left[t], left[(t+1) % 64]
                    c, d = right[(t+w) % 64], right[(t+w+1) % 64]
                    self.assertLessEqual(a[-1], n+c[0])
                    self.assertEqual(move(b[-2], a[-1], n+c[0]), b[-1])
                    self.assertEqual(move(b[-1]-n, c[0], c[1]), d[0])

    def test_physical(self):
        for msg in ("", *BLOCKS, "1a0", "011", "aaa10"):
            for m in EXITS:
                p = Program.literal(msg, exit_width=m)
                y = x = p.state()
                for t in range(64):
                    self.assertEqual(sector(y), t % 2)
                    self.assertEqual(y, p.state(t))
                    self.assertEqual(y[-1], p.terminal(t, 1))
                    self.assertEqual(p.terminal(t, 64), 24 if m == 2 else 16)
                    self.assertLessEqual(max(y), 16)
                    self.assertEqual(p.entry(p.width-8, t), y[-8])
                    y = sweep(y)
                self.assertEqual(x, y)

    def test_erasure(self):
        for msg in ("", "0a1", "1010"):
            for m in EXITS:
                p = Program.literal(msg, exit_width=m)
                for t in (-1, 0, 19, 40):
                    x = p.state(t)
                    for d in range(p.lifetime(t)):
                        if d % 11 == 0:
                            self.assertEqual(p.remaining(t, d), len(x))
                            self.assertEqual(x, p.state(t+d)[:len(x)])
                        x = sweep(x)
                        if x[-1]:
                            self.assertEqual(x[-1], 1)
                            x = x[:-1]
                    self.assertEqual(x, ())
                    self.assertEqual(p.remaining(t, d+1), 0)

    def test_messages(self):
        for k in range(1, 8):
            words = [Program.literal(msg) for msg in itertools.product("01", repeat=k)]
            self.assertEqual(len({p.state() for p in words}), 2**k)
            self.assertEqual(len({p.lifetime() for p in words}), 1+k//2
                             + int((150*k-38) % 64 >= 32 and k % 2))

    def test_huge(self):
        ops = ["0", "1", (0, 1)]
        for _ in range(1024):
            i = len(ops)-1
            ops.append((i, i))
        p = Program(ops, exit_width=4)
        self.assertEqual(p.width, len(HEAD)+4+88*2**1024)
        self.assertEqual(p.weight, 332*2**1024)
        t = 10**1200
        self.assertEqual(p.terminal(t, 64**200), 16*64**199)
        self.assertEqual(p.terminal(t, 1), p.entry(p.width-1, t))
        half = 332*2**1023 + 16+13 - ((t+p.weight+16-48) % 64)
        self.assertEqual(p.remaining(t, half), 46+88*2**1023)
        self.assertEqual(p.remaining(t, half-1), 47+88*2**1023)
        self.assertEqual(p.remaining(t, p.lifetime(t)-1), 1)
