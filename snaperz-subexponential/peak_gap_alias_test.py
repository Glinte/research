"""Finite local certificates for peak-gap-alias.md."""

import unittest
from itertools import product

from cubic_boolean_invariants import second_color
from eroding_prefix import erase_step
from peak_gap_alias import (BRIDGES, DRIVER, LOOPS, OBSERVATION, SEEDS, SUFFIXES, TAILS,
                            aliases, synchronized)
from period26_code import Program
from snaperz import sweep
from template_synthesis import prefix_color
from two_cut import contacts, right_step


def orbit(x, period):
    """Ordinary states at times 0 through period-1."""
    rows = []
    for _ in range(period):
        rows.append(x)
        x = sweep(x)
    return rows, x


def erasure_profile(rows):
    """Use successive balanced-cut times on the supplied ordinary lap."""
    p = len(rows)
    masks = tuple(map(contacts, rows))
    times = (0,)*p
    for i in range(len(rows[0])):
        old, times = times, []
        for t in range(p):
            d = next(j for j in range(1, p+1) if masks[(t+j) % p] >> i & 1)
            times.append(d + old[(t+d) % p])
    return times


class AliasTest(unittest.TestCase):
    def replay(self, x, period):
        rows, after = orbit(x, period)
        self.assertEqual(after, x)
        self.assertNotIn(x, rows[1:])
        mask = 0
        for row in rows:
            self.assertEqual((prefix_color(row[:3]), second_color(row)), (0, 0))
            mask |= contacts(row)
        self.assertEqual(mask, (1 << (len(x)+1)) - 1)
        return rows

    def active(self, w, step, q, d):
        word, shift = step
        y = start = tuple(map(int, word))
        self.assertEqual(sum(y), len(y))
        self.assertEqual(y[0], 1)
        for i in range(len(y)):
            self.assertGreaterEqual(sum(y[:i+1]), i+1)
        mask, z = 0, ""
        for j in range(q):
            for bit in w:
                y = right_step(y, int(bit))
                self.assertIsNotNone(y)
                mask |= contacts(y)
                z += str(y[-1])
            self.assertEqual(y == start, j == q-1)
        self.assertEqual(mask, (1 << (len(start)+1)) - 1)
        self.assertEqual((z+z).find(z, 1), d)
        shift %= d
        return (z+z)[shift:shift+d]

    def test_local(self):
        for seed in SEEDS:
            rows = self.replay(tuple(map(int, seed)), 26)
            self.assertEqual("".join(str(x[-1]) for x in rows[1:]+rows[:1]), DRIVER)
        for step in BRIDGES:
            self.assertEqual(self.active("0"+"1"*25, step, 1, 26), DRIVER)
        for step in LOOPS.values():
            self.assertEqual(self.active(DRIVER, step, 1, 26), DRIVER)
        for tail, factors in zip(TAILS, ((1, 2), (2, 2, 1, 1))):
            w = DRIVER
            for i, (step, q) in enumerate(zip(tail, factors)):
                w = self.active(w, step, q, 26 if len(tail) == 2 and not i else 52)
            self.assertEqual(w, OBSERVATION)
        for k, q in ((4, 1), (8, 3)):
            self.active(OBSERVATION, SUFFIXES[k][0], q, q*52)

    def verify_pair(self, pair, n, extra=0, prefix=0, synchronized_time=None):
        a, b = pair
        self.assertEqual((len(a), len(b)), (n+extra, n+extra))
        period = 156 if extra == 8 else 52
        ar = self.replay(a, period)
        br = self.replay(b, 2*period)
        for x, y in zip(2*ar, br):
            self.assertEqual(x[:prefix], y[:prefix])
            self.assertEqual(x[-1-extra:], y[-1-extra:])
        word = "".join(str(x[-1]) for x in ar[1:]+ar[:1])
        self.assertEqual((word+word).find(word, 1), period)
        if not extra:
            self.assertEqual(word, OBSERVATION)
        if synchronized_time is not None:
            h = erasure_profile(ar)
            self.assertEqual(h*2, erasure_profile(br))
            if not extra:
                self.assertEqual(h, [synchronized_time-t for t in range(period)])
            for x in pair:
                for _ in range(h[0]-1):
                    x = erase_step(x)
                self.assertEqual(x, (1,))

    def test_pairs(self):
        for extra in SUFFIXES:
            self.verify_pair(aliases(extra=extra), 72, extra)
            self.verify_pair(aliases(extra=extra, aligned=True), 212, extra, 71)
            self.verify_pair(synchronized(extra=extra), 254, extra, 15, 1000)
        self.verify_pair(aliases("ab01c"), 72+24+46+47+47+99)
        self.verify_pair(aliases("0", aligned=True), 212+47, 0, 71+47)
        p = Program.literal("10")
        self.verify_pair(synchronized("10"), 254+94, 0, 15+94, 1000+p.weight)

    def test_binary(self):
        for make in (aliases, synchronized):
            for side in range(2):
                reached = set()
                for bits in product("01", repeat=3):
                    x = make("".join(bits))[side]
                    self.assertNotIn(x, reached)
                    reached.update(orbit(x, 52*(1+side))[0])

    def test_width(self):
        for start, k in ((321, 99), (254, 52)):
            possible = {0}
            for n in range(start+24):
                if n in possible:
                    possible.update(n+j for j in (24, 46, 47, k))
            self.assertTrue(set(range(start, start+24)) <= possible)
            self.assertNotIn(start-1, possible)


if __name__ == "__main__":
    unittest.main()
