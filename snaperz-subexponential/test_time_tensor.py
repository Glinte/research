import random
import unittest

from time_tensor import Digits, Learner, balanced, first, predict


def literal(s, word):
    return sum(word.value(t) << t for t in range(s.size))


def make(s, values):
    return s.xor(s.zero, *(s.cube(s.size-1, i) for i in range(s.size) if values >> i & 1))


def rank(vector, mask, size):
    cols = [b for b in range(size) if not b & mask]
    basis = {}
    for a in range(size):
        if a & ~mask:
            continue
        row = sum(((vector >> (a | b)) & 1) << j for j, b in enumerate(cols))
        while row:
            pos = row.bit_length()
            if pos not in basis:
                basis[pos] = row
                break
            row ^= basis[pos]
    return len(basis)


def addressed_copy(b):
    # f(x,y,j) = [x=y] x_j. Pair bits of x and y despite their separation.
    k = 1 << b
    tree = balanced(tuple((b+i, b+k+i) for i in range(k))), balanced(b)
    s = Digits(tree)
    equal, address = s.one, s.zero
    for i in range(k):
        x = s.cube(1 << (b+k+i), 1 << (b+k+i))
        y = s.cube(1 << (b+i), 1 << (b+i))
        equal = predict(s, s.mul(equal, s.xor(s.one, x, y)), s.size)
        address = s.xor(address, s.mul(x, s.cube(k-1, i)))
    return s, s.mul(equal, address)


class TimeTensorTests(unittest.TestCase):
    def test_digits(self):
        for tree in (0, (0, 1), ((2, 0), 1), balanced([3, 0, 4, 1, 2])):
            s = Digits(tree)
            for x in range(s.size+1):
                w = s.prefix(x)
                self.assertEqual(literal(s, w), (1 << x)-1)
                self.assertEqual(literal(s, s.delay(w)), ((1 << x)-1)*2 % (1 << s.size))
                self.assertEqual(w.parity(), x & 1)
        for t in ((1, 1), (0, 2), -1):
            with self.assertRaises(ValueError):
                Digits(t)

    def test_causality(self):
        for tree in ((1, (0, 2)), ((2, 0), 1), balanced(3)):
            s, seen = Digits(tree), {}
            for x in range(256):
                w = make(s, x)
                self.assertEqual(first(w), (x & -x).bit_length()-1 if x else None)
                for stop in range(9):
                    key = stop, x & ((1 << stop)-1)
                    value = literal(s, predict(s, w, stop))
                    self.assertEqual(value & ((1 << stop)-1), key[1])
                    self.assertEqual(value, seen.setdefault(key, value))

    def test_random(self):
        rng = random.Random(123)
        for _ in range(25):
            tree = balanced(rng.sample(range(6), 6))
            s = Digits(tree)
            x, y = (rng.getrandbits(s.size) for _ in range(2))
            w, v = make(s, x), make(s, y)
            self.assertEqual(literal(s, s.mul(w, v)), x & y)
            self.assertEqual(literal(s, s.xor(w, v)), x ^ y)
            stop = rng.randrange(s.size)
            self.assertEqual(literal(s, predict(s, w, stop)),
                             literal(s, predict(s, s.xor(w, s.mul(v, s.xor(s.one, s.prefix(stop)))), stop)))
            ranks = {}
            self.assertEqual(literal(s, predict(s, w, s.size, ranks=ranks)), x)
            masks = {}
            for t in s.nodes:
                masks[t] = 1 << t if type(t) is int else masks[t[0]] | masks[t[1]]
                self.assertEqual(ranks[t], rank(x, masks[t], s.size))
            learner = Learner(s)
            while (t := first(s.xor(w, learner.word))) is not None:
                learner.correct(t)
            self.assertEqual(literal(s, learner.word), x)
            self.assertLessEqual(learner.rank, max(ranks.values()))

    def test_long_interleaved(self):
        s, w = addressed_copy(4)
        self.assertEqual(s.size, 1 << 36)
        learner = Learner(s)
        while (t := first(s.xor(w, learner.word))) is not None:
            learner.correct(t)
            self.assertLess(learner.mistakes, 200)
        self.assertEqual(learner.rank, 16)
        with self.assertRaises(ValueError):
            learner.correct(0)


class PackedTensorTests(unittest.TestCase):
    def test_packed(self):
        from snaperz import catalan_number, reference_count
        from time_tensor import packed

        for n in range(1, 11):
            a = reference_count(n)
            self.assertEqual(packed(n), a)
            if n <= 8:
                k = catalan_number(n).bit_length()
                tree = balanced(tuple(range(0, k, 2))+tuple(range(1, k, 2)))
                self.assertEqual(packed(n, tree), a)
                self.assertEqual(packed(n, tree, binary=True), a)
        for n, tree in ((0, None), (6, balanced(5))):
            with self.assertRaises(ValueError):
                packed(n, tree)

    def test_local_rule(self):
        from snaperz import states, sweep
        from time_tensor import _inverse_site

        for n in range(2, 8):
            s = Digits(0)
            rows = [tuple(s.one if j == i else s.zero for i in range(n+1))
                    for j in range(n+1)]
            for x in states(n):
                y = (0,)+sweep(x)+(0,)
                for i, a in enumerate(x):
                    out = _inverse_site(s, *(rows[v] for v in y[i:i+3]))
                    self.assertEqual(out, rows[a])

    def test_shifted_digits(self):
        from snaperz import states, sweep
        from time_tensor import _bit_step

        s = Digits(0)
        for n in range(2, 8):
            high = 1 << (n-1).bit_length()
            offsets = (high-n,)+(high-1,)*(n-1)

            def code(i, a):
                return tuple(s.one if (a+offsets[i]) >> j & 1 else s.zero
                             for j in range(high.bit_length()))

            for x in states(n):
                old = [code(i, a) for i, a in enumerate(sweep(x))]
                for i, a in enumerate(x):
                    target = code(i, a)
                    for j in range(len(target)):
                        # Even a corrupted bit must be predicted correctly
                        # when the lower output bits are still true.
                        bad = list(target)
                        bad[j] = s.xor(s.one, bad[j])
                        out = tuple(_bit_step(s, old, bad, i, offsets))
                        self.assertEqual(out[:j+1], target[:j+1])
