import unittest
from random import Random

from level_history import Frame
from local_history_words import Progression, Words
from rank_shifts import (
    BudgetExceeded, Piece, ShiftCheck, ShiftRanks, ShiftVerify, Shifts,
    _pack, _sample, _union,
)
from snaperz import reference_count
from test_rank_alignment import repeat
from test_rank_separation import encode, trace


def literal(pieces):
    digits = []
    for stop, pattern in pieces:
        digits.extend(pattern[i % len(pattern)] for i in range(len(digits), stop))
    return digits


def cost(bits, b):
    """Minimum pieces of period at most b by literal dynamic programming."""
    best = [0]+[len(bits)]*len(bits)
    for i in range(len(bits)):
        for end in range(i+1, len(bits)+1):
            if any(bits[i:end-p] == bits[i+p:end] for p in range(1, min(end-i, b)+1)):
                best[end] = min(best[end], best[i]+1)
    return best[-1]


def tree(w, rng, letters):
    if len(letters) <= 2:
        return w.build(letters)
    i = rng.randrange(1, len(letters))
    return w.join(tree(w, rng, letters[:i]), tree(w, rng, letters[i:]))


class ShiftTests(unittest.TestCase):
    def test_periodic_pieces(self):
        rng = Random(765)
        for _ in range(200):
            n = rng.randrange(2, 22)
            streams = []
            for _ in range(rng.randint(1, 4)):
                ends = sorted({n, rng.randrange(1, n), rng.randrange(1, n)})
                streams.append([Piece(t, bytes(rng.randrange(2)
                                               for _ in range(rng.randint(1, 4))))
                                for t in ends])
            bits = list(map(max, zip(*(literal(s) for s in streams))))
            b = rng.randint(1, 5)
            optimum = cost(bits, b)
            if optimum > b:
                with self.assertRaises(BudgetExceeded):
                    _union(streams, b)
            else:
                pieces = _union(streams, b)
                self.assertEqual(literal(pieces), bits)
                self.assertEqual(len(pieces), optimum)
                self.assertLessEqual(max(len(p.pattern) for p in pieces), b)

    def test_long_stride(self):
        count = 10**35
        p = Progression(-30, 21*count-30, 21)
        child = Shifts(Progression(-1, 21*count+5, 3),
                       [Piece(4, b'\1'), Piece(7*count+3, b'\1\0\0')])
        parts = _sample(p, child, 8, -1, 21*count-50)
        self.assertEqual(parts[0], Piece(1, b'\0'))
        self.assertEqual(parts[1], Piece(2, b'\1'))
        self.assertEqual(parts[2], Piece(count-1, b'\0\1\0'))
        self.assertEqual(parts[3], Piece(count+1, b'\0'))
        self.assertEqual(_pack(parts, 4)[-1].stop, count+1)

    def test_arbitrary_alignment(self):
        rng = Random(1337)
        for n in (1, 2, 5, 11, 25, 68, 105):
            for attempt in range(25):
                w = Words()
                s = ShiftCheck(w)
                period = 1+attempt % 6
                shared = [i % period for i in range(n)]
                if attempt % 2:
                    shared[rng.randrange(n)] = -1
                a = [rng.randrange(4) == 0 for _ in range(n)]
                b = [not bit and rng.randrange(3) == 0 for bit in a]
                x, y = (tree(w, rng, list(zip(shared, mask))) for mask in (a, b))
                self.assertTrue(s.certify(x, y, 2*n))
                if any(a):
                    b[rng.choice([i for i in range(n) if a[i]])] = True
                    z = tree(w, rng, list(zip(shared, b)))
                    self.assertFalse(s.certify(x, z, 2*n))
                    self.assertFalse(s.certify(x, z, 1))
                shared[-1] += 1
                self.assertFalse(s.certify(x, w.build(zip(shared, b)), n))

    def test_period_eighteen_orbit(self):
        # The silent prefix in rank-alignment-orbits.md has these marks.
        h = [10, 10, 10, 10, 9, 9]*3
        flags = "B...A." "AAA.A." "..B.A."
        w = Words()
        x, y = (repeat(w, w.build(((h[i], h[(i+1) % 18]), f == mark)
                                  for i, f in enumerate(flags)), 1 << 48)
                for mark in 'AB')
        checker = ShiftCheck(w)
        self.assertFalse(checker.certify(x, y, 2))
        self.assertTrue(checker.certify(x, y, 3))
        self.assertLess(checker.groups, 2000)
        # Put a true conflict just inside the right boundary.
        j = w.size[y]-18+6
        bad = w.join(w.join(w.slice(y, 0, j), w.letter(w.at(x, j))),
                     w.slice(y, j+1, w.size[y]))
        self.assertFalse(checker.certify(x, bad, 8))
        check = ShiftVerify(w)
        self.assertTrue(check.compatible([(x, y)], w.size[x]))
        self.assertEqual(check.scale, 4)
        self.assertFalse(check.compatible([(x, bad)], w.size[x]))

    def test_counter(self):
        for n in (*range(1, 14), 19):
            counter = ShiftRanks()
            self.assertEqual(counter.packed(n), reference_count(n))
        self.assertGreater(counter.verify.groups, 0)
        w = Words()
        verify = ShiftVerify(w)
        rows, events = trace(21)
        stream = encode(w, events)
        self.assertEqual(verify.prefix(events[0], stream, len(events)),
                         Frame(rows[-2], dict.fromkeys(stream, len(events))))
        self.assertGreater(verify.groups, 0)
