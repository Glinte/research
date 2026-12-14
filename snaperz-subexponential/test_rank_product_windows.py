"""Cross-check local schedule choices and copies across inconclusive intervals."""

import unittest
from random import Random
from unittest.mock import patch

from local_history_words import Words
from rank_product_windows import WindowProduct
from test_support_product import repeat


def view(w, keys, a, b, d, swap=False):
    return (
        w.build(zip(keys, a, strict=True)),
        w.build(zip(keys, zip(b, d, strict=True), strict=True)),
        swap,
    )


class ProductWindowTests(unittest.TestCase):
    def test_schedules(self):
        w = Words()
        rng = Random(838)
        for n in (0, 1, 64, 87, 190, 2017):
            a = [rng.randrange(-5, 6) for _ in range(n)]
            b = [rng.randrange(2) for _ in range(n)]
            d = [rng.randrange(-9, 10) for _ in range(n)]
            c = [x * y - z for x, y, z in zip(a, b, d, strict=True)]
            roots = tuple(map(w.build, (a, b, d, c)))
            check = WindowProduct(w, 1)
            first = view(w, b, a, b, d)
            second = view(w, a, a, b, c, True)
            self.assertTrue(check.certify(*roots, first, second))
            self.assertTrue(check.certify(*roots, second))
            if n:
                c[n // 2] += 1
                bad = w.build(c)
                self.assertFalse(check.certify(*roots[:3], bad, first))
                self.assertFalse(check.certify(*roots[:3], bad, second))
                self.assertFalse(
                    check.certify(*roots[:3], bad, view(w, a, a, b, c, True))
                )
                self.assertFalse(check.certify(*roots, (first[0], second[1], True)))

    def test_local_choice(self):
        w = Words()
        a = [i.bit_count() % 2 for i in range(512)]
        b = a[::-1]
        d = [2] * 512
        c = [x * y - 2 for x, y in zip(a, b, strict=True)]
        first = view(w, a[:256] + [4] * 256, a, b, d)
        second = view(w, [4] * 256 + b[256:], a, b, c, True)
        check = WindowProduct(w, 1)
        original = check._align

        def local(left, right, free):
            if 4 in [w.at(left, i)[0] for i in range(w.size[left])]:
                return None
            return original(left, right, free)

        with patch.object(check, "_align", side_effect=local):
            self.assertTrue(check.certify(*map(w.build, (a, b, d, c)), first, second))
        self.assertEqual((check.splits, check.aligned), (1, 2))

    def test_repeated_pair_changing_summands(self):
        w = Words()
        a = [i.bit_count() % 2 for i in range(128)]
        b = [1 - x for x in a]
        copies = 1 << 29
        x = repeat(w, w.build(a), copies)
        y = repeat(w, w.build(b), copies)
        d = repeat(w, w.build([0] * 128 + [1] * 128), copies // 2)
        c = repeat(w, w.build([0] * 128 + [-1] * 128), copies // 2)
        check = WindowProduct(w, 1)
        self.assertTrue(check.certify(x, y, d, c))
        self.assertGreater(check.copies, 0)
        self.assertLess(check.splits, 40)
        bad = w.join(w.slice(c, 0, w.size[c] - 1), w.letter(4))
        self.assertFalse(check.certify(x, y, d, bad))

    def test_exact_split_start(self):
        w = Words()
        a = [i.bit_count() % 2 for i in range(128)]
        x = w.build(a * 2)
        y = w.build([1 - i for i in a] * 2)
        z = repeat(w, w.letter(0), 256)
        check = WindowProduct(w, 1)
        self.assertTrue(check.certify(x, y, z, z))
        self.assertEqual((check.splits, check.copies), (2, 1))

    def test_odd_modulus(self):
        w = Words()
        a = [i.bit_count() % 2 for i in range(1024)]
        b = a[::-1]
        d = [0] * len(a)
        c = [x * y for x, y in zip(a, b, strict=True)]
        schedule = view(w, [0] * len(a), a, b, d)
        attempts = []

        def trial(w, x, y, free, scale):
            key = w.at(x, 0)[0]
            f = next(i for i in range(1, 4) if w.at(x, i)[0] == key)
            attempts.append(f)
            return True if f == 3 else None

        check = WindowProduct(w, 3)
        with patch("rank_product_windows.product", side_effect=trial):
            self.assertTrue(check.certify(*map(w.build, (a, b, d, c)), schedule))
        self.assertEqual(attempts, [1, 2, 3])

    def test_budget_and_overlap(self):
        w = Words()
        rng = Random(6322)
        raw = [rng.randrange(10) for _ in range(1024)]
        a = w.build(raw)
        b = w.build(raw[::-1])
        zero = repeat(w, w.letter(0), len(raw))
        c = w.build(x * y for x, y in zip(raw, reversed(raw), strict=True))
        check = WindowProduct(w, 1)
        self.assertIsNone(check.certify(a, b, zero, c))
        self.assertTrue(WindowProduct(w, 12).certify(a, b, zero, c))

        # In a period of 137 a 256-letter block can overlap its source.
        seed = [rng.randrange(2) for _ in range(137)]
        x = repeat(w, w.build(seed), 256)
        y = repeat(w, w.build([1 - i for i in seed]), 256)
        zeros = repeat(w, w.letter(0), w.size[x])
        seen = []
        check = WindowProduct(w, 2)
        earlier = check._earlier

        def track(words, pieces, ends, k):
            source = earlier(words, pieces, ends, k)
            if source is not None:
                seen.append((source, k, ends[-1]))
            return source

        with patch.object(check, "_earlier", side_effect=track):
            self.assertTrue(check.certify(x, y, zeros, zeros))
        self.assertTrue(any(s < u < s + k for s, k, u in seen))
