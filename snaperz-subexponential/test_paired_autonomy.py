"""Check the mixed differences in paired-autonomy.md as formal table coefficients."""

from collections import Counter
from itertools import product
from unittest import TestCase

from paired_layers import masks, step


def pack(cells):
    return sum(c << (2*i) for i, c in enumerate(cells))


def profile(w, phase, r, d):
    """Use phase+1, even when it is two, to keep the shifted bond indices."""
    padded = w << (2*r + 2 - phase)
    mask = (1 << (2*r)) - 1
    counts = Counter()
    i = -r-1
    while padded:
        if padded & mask:
            counts[i % d, padded & mask] += 1
        padded >>= 2
        i += 1
    return counts


def rectangle(r, d, phase, residue, words):
    """Place both diagonals in real tapes at the theorem's minimum width."""
    length = r + 2
    m = 8*r + 2*d + 12
    before, after = Counter(), Counter()
    for sign, (u, v) in zip((1, -1), ((words[0], words[3]), (words[1], words[2]))):
        assert max(u, v) < 1 << (2*length)
        head = m - u.bit_count() - v.bit_count()
        i = (head + 2*r + 2 - phase)//2
        i += (residue-i) % d
        j = i + length + r
        j += (residue-j) % d
        assert 2*(j+length) + phase - 1 <= 3*head
        tape = ((1 << head) - 1) | (u << (2*i + phase)) | (v << (2*j + phase))
        assert tape.bit_count() == m
        new = step(tape, masks(m)[phase])
        for table, w, p in ((before, tape, phase), (after, new, phase+1)):
            for label, amount in profile(w, p, r, d).items():
                table[label] += sign * amount
    return before, after


def extend(cells, target, r):
    """Choose remaining inputs for a prescribed output in bonds 0 through r-1."""
    for i in range(len(cells)-1, r+1):
        g, h = target >> (2*i) & 1, target >> (2*i-1) & 1
        cells.append(g + 2*h if cells[-1] else h + 2*g)
    return pack(cells)


def mixed(k, words):
    return Counter({(k, w): 1 if i in (0, 3) else -1
                    for i, w in enumerate(words) if w})


class PairedAutonomy(TestCase):
    def test_removing_a_bond(self):
        for r, d in ((2, 1), (3, 2), (4, 1)):
            for p, k in product(range(2), range(d)):
                self.check_endpoints(r, d, p, k)

    def check_endpoints(self, r, d, p, k):
        a_b = list(product(range(2), repeat=2))
        high = 1 << (2*r-1)
        for t in (high//2, high):
            for base in range(2*high):
                if base & (t | 1):
                    continue

                # Step 1. Toggle x'_0 with a control just before the window.
                targets = [base + a + t*b for a, b in a_b]
                words = [extend([1-a, 2], goal, r)
                         for (a, b), goal in zip(a_b, targets)]
                pre, post = rectangle(r, d, p, k-1, words)
                self.assertEqual(pre, Counter())
                self.assertEqual(post, mixed(k, targets))

                # Step 3. Fix x_0=1 while varying y_0 and a last bit.
                if base & 2:
                    continue
                inputs = [base + 1 + 2*a + t*b for a, b in a_b]
                words = [1 + (w << 2) for w in inputs]
                pre, post = rectangle(r, d, p, k-1, words)
                self.assertEqual(pre, mixed(k, inputs))
                if post != Counter():
                    self.assert_endpoint(post, (k-1) % d, 2, high, fixed=4)

        # Step 2. Two right bits with the intervening x'_1=1.
        for base in range(4, high, 8):
            targets = [base + 2*a + high*b for a, b in a_b]
            words = [extend([0, 0, 2+a], goal, r)
                     for (a, b), goal in zip(a_b, targets)]
            pre, post = rectangle(r, d, p, k-1, words)
            self.assertEqual(post, mixed(k, targets))
            self.assert_endpoint(pre, (k+1) % d, 1, high if words[1] >> (2*r+3) else high//2)

    def assert_endpoint(self, counts, residue, u, v, fixed=0):
        base = next(w for (_, w), c in counts.items() if c and not w & (u | v))
        self.assertEqual(base & fixed, fixed)
        self.assertEqual(counts, mixed(residue, (base, base+v, base+u, base+u+v)))

    def test_last_bond(self):
        for d in (1, 3):
            for p, k in product(range(2), range(d)):
                words = [pack((1, a+2, 2*b)) for a, b in product(range(2), repeat=2)]
                pre, post = rectangle(1, d, p, k-1, words)
                self.assertEqual(pre, Counter())
                self.assertEqual(post, mixed(k, (0, 2, 1, 3)))
                words = [pack((a, b)) for a, b in product(range(2), repeat=2)]
                pre, post = rectangle(1, d, p, k-1, words)
                self.assertEqual(pre, Counter())
                self.assertEqual(post, Counter({(k, 1): 1, ((k-1) % d, 2): -1}))
                pre, post = rectangle(1, d, p, k-1, (2, 4, 0, 0))
                self.assertEqual(pre, Counter({((k-1) % d, 2): 1, (k, 1): -1}))
                self.assertEqual(post, Counter({((k-1) % d, 1): 1, ((k-1) % d, 2): -1}))
