"""Verify the finite parts of the random support horizon argument."""

from fractions import Fraction
from itertools import product
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from mass_kernel_launch import paired_turn, paired_word
from ring_dynamics import ring_inverse
from snaperz import states


SUCCESSORS = dict(Z=("P", "ZUV"), U=("B", "B"), V=("B", "PR"),
                  B=("Z", "B"), P=("UV", "R"), R=("V", "R"))


def classify(x, i):
    l, k, j = x[i-1], x[i-2], x[i-3]
    if not l:
        if k <= 1:
            return "Z"
        return "U" if k == 2 and not j else "V"
    if l == 1:
        return "B" if k else "P"
    return "R"


def potentials(r):
    d = r*r+7*r+4
    g = (2*r*r-5*r-4)/d
    f = dict(U=0, V=-r**3/d, B=(g+1-r)/(1+r))
    f["Z"] = f["B"]+g+1
    f["P"] = f["Z"]+g+1-r
    f["R"] = f["V"]-g-1
    return g, f


def rows(width, mass):
    if width == 1:
        yield (mass,)
    else:
        for i in range(mass+1):
            for v in rows(width-1, mass-i):
                yield (i,)+v


def read_mark(masks, i):
    """Return original height and death time, or None for a surviving mark."""
    if not masks[0][i]:
        return 0, 0
    n = len(masks[0])
    value = 0
    for t, (a, b) in enumerate(zip(masks, masks[1:]), 1):
        if a[(i+1) % n]:
            value -= int(not a[i-1])
        else:
            value += 1
            i = (i+1) % n
        if not b[i]:
            return value, t
    return None


def masks_through(x, h):
    result = []
    for _ in range(h+1):
        result.append(tuple(map(bool, x)))
        x = ring_inverse(x)
    return result


class TypicalSupportTest(TestCase):
    def test_table(self):
        observed = {s: [set(), set()] for s in SUCCESSORS}
        for left in product(range(5), repeat=4):
            for stay in range(2):
                x = left+(2, stay)
                y = inverse_sweep(x)
                observed[classify(x, 4)][stay].add(classify(y, 5-stay))
        for s, moves in SUCCESSORS.items():
            self.assertEqual(observed[s], list(map(set, moves)))

    def test_drift(self):
        # Enough values for the polynomial identities after clearing denominators.
        for j in range(1, 21):
            r = Fraction(j, 3)
            g, f = potentials(r)
            for s, (move, stay) in SUCCESSORS.items():
                value = (-1+r*(s in "ZUV")+max(f[i] for i in move)
                         +r*max(f[i] for i in stay)-(1+r)*f[s])
                self.assertEqual(value, g)

    def test_fresh_tail(self):
        for n in range(2, 6):
            for m in range(7):
                actual = [set(), set()]
                for x in rows(n, m):
                    y = inverse_sweep((2,)+x)
                    if x[0]:
                        actual[1].add(y[1:])
                    else:
                        actual[0].add(y[2:])
                self.assertEqual(actual, [set(rows(n-1, m)), set(rows(n, m-1))])

    def test_paired_decision(self):
        for c in range(4):
            for m in range(13):
                pairs = set(rows(2, m))
                self.assertEqual({paired_turn(c, d, e) for d, e in pairs}, pairs)
        for letters in product(range(3), repeat=8):
            x = paired_word(letters)
            if not x[3]:
                continue
            left = bool(x[2])
            y = inverse_sweep(x)
            c, d, e = letters[2:5]
            self.assertEqual(y[3:5], paired_word(paired_turn(c, d, e)))
            if not e:
                self.assertEqual(y[4], x[3]-1)
                self.assertEqual(bool(y[3]), not left)
            else:
                self.assertGreater(y[4], 0)
                self.assertEqual(paired_turn(c, d, e), (d+1, e-1))
                self.assertLessEqual(inverse_sweep(y)[3]-x[3], 2*(1-left))

    def test_mark_decoder_and_ambiguity(self):
        for n in range(1, 9):
            for x in states(n):
                masks = masks_through(x+(0,), 2*n)
                for i, a in enumerate(x):
                    height, death = read_mark(masks, i)
                    self.assertEqual(height, a)
                    self.assertLessEqual(death, 2*(n-1-i)+1)
                for i, j in product(range(n), repeat=2):
                    if i < j and min(x[i], x[j]) >= 2:
                        y = list(x)
                        y[i] += 1
                        y[j] -= 1
                        h = min(x[i], x[j])-2
                        self.assertEqual(masks[:h+1], masks_through(tuple(y)+(0,), h))
        for n in range(1, 6):
            for m in range(1, 9):
                for x in rows(n, m):
                    masks = masks_through(x, 8)
                    for i, a in enumerate(x):
                        mark = read_mark(masks, i)
                        if mark is not None:
                            self.assertEqual(mark[0], a)
