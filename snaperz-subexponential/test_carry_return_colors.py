"""Colored suffixes checked by scanning for unmatched zeros from the left."""

import unittest

from carry_return_colors import Colors, Verify, blank, sweep
from local_history_words import Words
from snaperz import reference_count, states, sweep as ordinary
from test_carry_return_patterns import encode


def paint(z, stack):
    return (3*z + len(stack) + sum(stack)) % 2


def bits(row):
    return tuple(bit for a in row for bit in (1,)*a+(0,))


def expected(suffix, color):
    surplus, ranks = 0, []
    z = suffix.count(0)
    for x in suffix:
        z -= x == 0
        if not x and not surplus:
            ranks.append(z)
        else:
            surplus += 2*x-1
    stack = ()
    for z in reversed(ranks):
        stack += (color(z, stack),)
    return stack


class ColorTests(unittest.TestCase):
    def test_all_rows(self):
        for n in range(2, 7):
            for b in range(3, 2*n+1):
                frames = {}
                for row in states(n):
                    tape = bits(row)
                    frame, after = sweep(tape, b, paint)
                    frames[row] = frame
                    self.assertEqual(after, bits(ordinary(row)))
                    for j, _, stack in frame:
                        self.assertEqual(stack, expected(tape[j+b:], paint))
                order = list(frames)
                w = Words()
                verify = Verify(w, n, b, paint)
                # Pool all keys for an arity test, irrespective of orbit.
                data = encode(w, list(frames.values()))
                for equations, _ in verify.equations(data, len(order)):
                    self.assertLessEqual(max(map(len, equations.values()), default=0), 18)
                for row in order:
                    pair = [frames[row], frames[ordinary(row)]]
                    tables = encode(w, pair)
                    self.assertEqual(verify.agree(pair[0], tables, 2), 2)
                    self.assertEqual(verify.after(tables, 0), bits(ordinary(row)))

    def test_counter(self):
        for n in range(1, 9):
            for color in (blank, paint, lambda z, stack: z):
                for b in {3, n+1, 2*n}:
                    counter = Colors()
                    self.assertEqual(counter.packed(n, b, color), reference_count(n))

    def test_variable_width(self):
        for sizes in ((3, 4, 5, 6, 6), (7, 6, 5, 4, 4, 5), (5, 4, 3, 4, 5, 4, 4)):
            n = 5
            table = Colors()
            self.assertEqual(table.packed(n, sizes, paint), reference_count(n))
            tape = (1,)*n+(0,)*n
            frames = []
            for _ in range(25):
                frame, tape = sweep(tape, sizes, paint)
                frames.append(frame)
            w = Words()
            verify = Verify(w, n, sizes, paint)
            data = encode(w, frames)
            self.assertEqual(verify.agree(frames[0], data, 25), 25)
            for i, (key, x) in enumerate(data.items()):
                bad = i % 25
                changed = w.build(w.at(x, j) ^ (j == bad) for j in range(25))
                self.assertEqual(verify.agree(frames[0], {**data, key: changed}, 25), bad)

    def test_bad_widths(self):
        for sizes in ((), (3, 4), (3, 5, 6), (9, 6, 6), (2, 3, 4, 5)):
            with self.assertRaises(ValueError):
                Colors().packed(4, sizes)

    def test_errors(self):
        n = 6
        tape = (1,)*n+(0,)*n
        for b in (3, 5, 2*n-1):
            frames = []
            for _ in range(21):
                frame, tape = sweep(tape, b, paint)
                frames.append(frame)
            w = Words()
            verify = Verify(w, n, b, paint)
            data = encode(w, frames)
            self.assertEqual(verify.agree(frames[0], data, 21), 21)
            for i, (key, x) in enumerate(data.items()):
                bad = i % 21
                changed = w.build(w.at(x, j) ^ (j == bad) for j in range(21))
                self.assertEqual(verify.agree(frames[0], {**data, key: changed}, 21), bad)


if __name__ == '__main__':
    unittest.main()
