from itertools import product
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from eroding_prefix import ErasureClassifier
from height_rows import branch, saturated
from local_score_obstruction import sector
from mass_kernel_carrier import (
    complete, language, schedule, shallow_stage, suffix, transfer, undo, witness,
)
from queue_cycles import drive, step
from ring_dynamics import ring_inverse
from ring_support import Support
from snaperz import states


def reverse_code(x, n):
    bits = []
    for _ in range(n):
        bit, x = step(x, 0)
        bits.append(bit)
    return tuple(reversed(bits)), x


class CarrierTest(TestCase):
    def test_width_and_language(self):
        rows = [()]
        erasure = ErasureClassifier()
        for n in range(10):
            if n:
                rows.extend(states(n))
            seen = set()
            for x in rows:
                word, residual = reverse_code(x, n)
                seen.add(word)
                self.assertEqual(undo(residual, word), x)
            self.assertEqual(seen, language(n))
            for word in product((0, 1), repeat=n):
                u = witness(word)
                self.assertEqual(u is not None, word in seen)
                if u is not None:
                    self.assertLessEqual(len(u), word.count(0))
                    x = undo(u, word)
                    self.assertEqual(erasure.classify(x)[0], 0)
                    self.assertEqual(reverse_code(x, n), (word, u))

    def test_longer_than_window(self):
        for x in states(7):
            word, _ = reverse_code(x, 24)
            u = witness(word)
            self.assertIsNotNone(u)
            self.assertEqual(reverse_code(undo(u, word), 24), (word, u))
        self.assertIsNone(witness((1,)*25+(1, 0, 0, 1, 0)))

    def test_growth(self):
        self.assertEqual(tuple(len(language(i)) for i in range(17)), (
            1, 2, 4, 8, 16, 31, 59, 110, 202, 365, 653, 1154, 2025,
            3521, 6084, 10431, 17782,
        ))
        self.assertLess(100**128*transfer(1, 1), 173**128)
        self.assertLess(transfer(173, 100), 240**128)
        self.assertEqual(tuple(len(language(i, True)) for i in range(17)), (
            1, 2, 4, 8, 15, 28, 51, 92, 166, 296, 525, 924, 1617,
            2814, 4871, 8389, 14380,
        ))
        self.assertLess(100**128*transfer(1, 1, paired=True), 173**128)
        self.assertLess(transfer(173, 100, paired=True), 241**128)

    def test_paired_witnesses(self):
        rows = [()]
        erasure = ErasureClassifier()
        for n in range(10):
            if 1 <= n <= 5:
                rows.extend(x for x in states(2*n) if sector(x) == 1)
            if n <= 5:
                seen = {reverse_code(row, 2*n)[0][::2] for row in rows}
                self.assertEqual(language(n, True), seen)
            for word in language(n, True):
                u = witness(word, True)
                self.assertIsNotNone(u)
                self.assertLessEqual(len(u), 2*word.count(0))
                doubled = tuple(b for b in word for _ in range(2))
                x = undo(u, doubled)
                self.assertIsNotNone(x)
                if x:
                    self.assertEqual(sector(x), 1)
                self.assertEqual(erasure.classify(x)[0], 0)
                self.assertEqual(reverse_code(x, 2*n), (doubled, u))

    def test_driven_outputs(self):
        for paired, limit in ((False, 5), (True, 4)):
            unit = 2 if paired else 1
            for k in range(limit+1):
                for x in states(unit*k):
                    if paired and x and sector(x) != 1:
                        continue
                    for bits in product((0, 1), repeat=limit+2):
                        if bits.count(0) > k:
                            continue
                        out = drive(x, tuple(b for b in bits for _ in range(unit)))
                        self.assertIn(out[::-unit], language(len(bits), paired))

    def test_last_reset(self):
        def prime(x):
            height = 0
            for i, v in enumerate(x):
                height += v-1
                if not height:
                    return x[:i+1]
            return ()

        def shallow(p):
            return p and p == (2,)+(1,)*(len(p)-2)+(0,)

        seen = set()

        def check(rows, word, k):
            x = rows[-1]
            if not x:
                return
            p = prime(x)
            if word and shallow(p):
                m = len(p)//2
                b = rows[k][0]//2
                seen.add((k > 0, b > 1, m > b))
                self.assertEqual(shallow_stage(word, m), (k, b))
                self.assertEqual(prime(rows[k]), (2*b,)+(0,)*(2*b-1))
                self.assertEqual(word[k:], (1,)*(m-b)+(0,)*(m-1))
                if b > 1:
                    self.assertGreater(k, 0)
                    self.assertEqual(prime(rows[k-1]), (2, 0))
                for i in range(len(word)):
                    excess = sum(1-2*v for v in word[i:])
                    self.assertGreaterEqual(excess, 0)
                    if not excess:
                        self.assertEqual(word[i:], (1,)*(m-1)+(0,)*(m-1))
            if len(word) < 8:
                for bit in (0, 1):
                    _, y = step(x, bit)
                    _, z = step(y, bit)
                    reset = x[0] == 2 and not bit
                    check(rows+[z], word+(bit,), len(rows) if reset else k)

        for n in range(2, 9, 2):
            for x in states(n):
                if sector(x) == 1 and shallow(prime(x)):
                    check([x], (), 0)
        self.assertEqual(len(seen), 5)
        self.assertIsNone(shallow_stage((1, 0, 1, 0), 2))
        self.assertIsNone(shallow_stage((1, 0, 0, 0), 2))

    def test_saturated_support(self):
        def tile(column):
            starts = [i for i, v in enumerate(column) if not v]
            ends = starts[1:]+[starts[0]+len(column)]
            return sum(((2,)+(1,)*(j-i-2)+(0,) for i, j in zip(starts, ends)), ())

        def interval(x, ticks):
            masks = []
            for _ in range(ticks):
                masks.append(tuple(int(v > 0) for v in x))
                x = ring_inverse(x)
            return x, Support.word(masks)

        for choices in (0, 1):
            levels = [(i, tile(y)) for i, y in enumerate(branch(650, choices))
                      if i and saturated(y)]
            self.assertEqual(len(levels), 5)
            for k, (t, x) in enumerate(levels[1:]):
                b, w = levels[k]
                d = t-b
                y, block = interval(x, d)
                self.assertEqual(block.advance(x), y)
                w *= len(x)//len(w)
                self.assertIn(y, [w[i:]+w[:i] for i in range(len(x))])
                for i, j in enumerate(block.destination):
                    if j >= 0:
                        self.assertEqual((x[i], x[i+1]), (2, 1))
                        self.assertEqual(j, (i+d//2) % len(x))
                        self.assertTrue(y[j] == 1 or y[j] == 2 and not y[(j+1) % len(y)])
                if not k:
                    self.assertEqual(x, (2, 1, 1, 0))
                    self.assertEqual(block.destination, (2, -1, -1, -1))
                else:
                    _, second = interval(y, b-levels[k-1][0])
                    self.assertEqual((block+second).destination, (-1,)*len(x))
                    self.assertEqual((block+second).source, x)

    def test_schedule(self):
        erasure = ErasureClassifier()
        for n in range(8):
            for row in states(n+1):
                tail = row[1:]
                word = schedule(tail)
                self.assertEqual(word.count(0), sum(tail))
                self.assertEqual(word.count(1), n)
                self.assertEqual(suffix(word), tail)
                x = complete(tail)
                self.assertEqual(x is not None, word in language(len(word)))
                if x is None:
                    continue
                self.assertLessEqual(len(x), len(row)+sum(tail))
                self.assertEqual(erasure.classify(x)[0], 0)
                u = x[:-len(row)]
                for i in range(len(word)+1):
                    v = undo(u, word[:i])
                    z = suffix(word[i:])
                    self.assertEqual(x, v+(1+len(z)-sum(z),)+z)
                    x = inverse_sweep(x)

    def test_single_pass_is_restrictive(self):
        erasure = ErasureClassifier()
        tail = (2, 0, 2, 0)
        self.assertEqual(erasure.classify(tail)[0], 0)
        self.assertIsNone(complete(tail))
        accepted = [sum(schedule(x) in language(2*n) for x in states(n))
                    for n in range(1, 9)]
        self.assertEqual(accepted, [1, 2, 5, 13, 34, 88, 226, 572])
        with self.assertRaises(ValueError):
            schedule((1, 2))
        with self.assertRaises(ValueError):
            suffix((1, 0))
