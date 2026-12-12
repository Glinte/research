import unittest

from orbit_method_margin import (LONG, SECTION_START, SECTION_WORD, SHORT, START,
                                 SuffixCheck, blocks, certificate, count, row,
                                 section_pair, sharp_pair)
from snaperz import sweep


def code(x, limit):
    bits = []
    for _ in range(limit):
        if not x:
            break
        x = sweep(x)
        bits.append("D" if x[-1] else "Z")
        if x[-1]:
            x = x[:-1]
    if x:
        raise AssertionError("exceeded deletion time")
    return "".join(bits)


class MarginTest(unittest.TestCase):
    def test_certificate(self):
        closure = certificate()
        self.assertEqual(len(closure), 48)
        self.assertIn(row(START)[-14:], closure)
        check = SuffixCheck(14)
        for word in (SHORT, LONG):
            self.assertLessEqual(check.advance(closure, word), closure)
        self.assertIsNone(SuffixCheck(13).closure(row(START), [SHORT, LONG]))

    def test_witnesses(self):
        for m in range(2, 80):
            seen = set()
            for index in range(count(m)):
                word = blocks(m, index)
                x = row(word)
                self.assertEqual(len(x), m)
                self.assertEqual(sum(x), m)
                self.assertNotIn(x, seen)
                seen.add(x)
                events = code(x, 2*m-2)
                self.assertEqual(events, "".join("D"*a+"Z"*a for a in word[::-1])+"DD")
                self.assertEqual(len(events), 2*m-2)
                self.assertEqual(len(code(x+(1,), 2*m+3)), 2*m+3)

    def test_sharp_pairs(self):
        for n in range(1, 41):
            u, x = sharp_pair(n)
            self.assertEqual(len(x), n)
            self.assertEqual(x, u+(1,))
            t, h = len(code(u, 2*n+3)), len(code(x, 2*n+3))
            self.assertGreater(h, t)
            self.assertEqual(h+t-4*(n-1), int(n not in (2, 4)))

    def test_section(self):
        self.assertEqual(code(SECTION_START, 16), "D"*16)
        self.assertIn(row(SECTION_WORD, SECTION_START)[-14:], certificate())
        for n in (27, 28, 43, 52, 73):
            for index in {0, count(n-10)-1}:
                u, x = section_pair(n, index)
                self.assertEqual(len(x), n)
                t = 2*(n-1)-16
                self.assertEqual(len(code(u, t)), t)
                self.assertEqual(len(code(x, t+467)), t+467)
                for _ in range(t):
                    x = sweep(x)
                    if x[-1]:
                        x = x[:-1]
                self.assertEqual(x, (17,) + (0,)*16)

    def test_big_index(self):
        m = 2048
        self.assertGreater(count(m), 2**125)
        for index in (0, count(m)//2, count(m)-1):
            self.assertEqual(sum(blocks(m, index)), m-2)

    def test_guards(self):
        for w in (-1, 0, 1, 1.5, True):
            with self.assertRaises(ValueError):
                count(w)
            with self.assertRaises(ValueError):
                blocks(w)
        for w in (2, 3, 18, 50):
            with self.assertRaises(ValueError):
                blocks(w, count(w))
        with self.assertRaises(ValueError):
            row([2])


if __name__ == "__main__":
    unittest.main()
