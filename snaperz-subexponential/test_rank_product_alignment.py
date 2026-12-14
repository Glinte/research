"""Independent checks for the product test on locally repeated schedules."""

import unittest
from random import Random
from unittest.mock import patch

from local_history_words import Words
from rank_alignment_four import consistent
from rank_product_alignment import (
    AlignedVerify,
    AlignedVisible,
    _certificate,
    product,
)
from rank_visible import FluxVerify
from snaperz import reference_count
from test_rank_visible import lap, setup
from test_support_product import repeat


def pulse_example(w, h):
    # There is one 1 and one 11 in each schedule block. The two
    # exceptional pulses occupy the middle of different zero runs.
    def make(letter, period, pos):
        one, zero = w.letter(letter(1, 0)), w.letter(letter(0, 0))
        first = w.join(one, repeat(w, zero, h - 1))
        second = w.join(w.join(one, one), repeat(w, zero, h - 2))
        plain = w.join(first, second)
        changed = w.join(w.slice(plain, 0, pos), w.letter(letter(0, 1)))
        changed = w.join(changed, w.slice(plain, pos + 1, 2 * h))
        head = w.join(repeat(w, plain, 256), changed)
        block = w.join(head, repeat(w, plain, period - 257))
        return w.slice(repeat(w, block, 8), 0, 4096 * h)

    return (
        make(lambda s, x: (s, 2 + x), 512, h // 2),
        make(lambda s, x: (s, (1 - x, 2 * (1 - x))), 510, h + h // 2),
        make(lambda s, x: x, 512, h // 2),
    )


class ProductAlignmentTests(unittest.TestCase):
    def test_domain(self):
        w = Words()
        self.assertTrue(product(w, 0, 0, 0, 1))
        with self.assertRaises(ValueError):
            product(w, 0, 0, 0, 0)
        left = w.letter((None, 3))
        right = w.letter((None, (2, 1)))
        self.assertTrue(product(w, left, right, w.letter(5), 1))
        self.assertFalse(product(w, left, right, 0, 1))
        self.assertFalse(product(w, w.letter((1, 3)), right, w.letter(5), 1))

    def test_signed_inputs(self):
        rng = Random(412)
        w = Words()
        for n in (1, 18, 83, 350, 1234):
            s = [rng.randrange(4) for _ in range(n)]
            a = [rng.randrange(-5, 6) if i % 2 else 4 for i in s]
            b = [rng.randrange(-5, 6) if not i % 2 else -3 for i in s]
            d = [rng.randrange(-9, 10) for _ in s]
            c = [x * y - z for x, y, z in zip(a, b, d, strict=True)]
            left = w.build(zip(s, a, strict=True))
            right = w.build(zip(s, zip(b, d, strict=True), strict=True))
            self.assertTrue(product(w, left, right, w.build(c), 1))
            for i in (0, n // 3, n // 2, n - 1):
                bad = c.copy()
                bad[i] += 1
                self.assertFalse(product(w, left, right, w.build(bad), 1))

    def test_corner_conflict(self):
        # Both endpoints of the rectangle can change inside the middle
        # of a constant schedule. The dependent row alone is insufficient.
        w = Words()
        n, u, k = 512, 200, 32
        basis = (((0, 0, 0), (0, 1, 0)), (0, 1))
        row = (0, 2, 0)
        pulse = w.build((0, int(i == u + 10)) for i in range(n))
        self.assertFalse(_certificate(w, pulse, pulse, u, k, row, basis, 1))
        self.assertTrue(
            _certificate(w, pulse, repeat(w, w.letter((0, 1)), n), u, k, row, basis, 1)
        )

    def test_compressed(self):
        w = Words()
        a, b, c = pulse_example(w, 1024)
        self.assertEqual(w.size[a], 1 << 22)
        with patch("rank_product_alignment.consistent", wraps=consistent) as compare:
            self.assertTrue(product(w, a, b, c, 1))
            self.assertGreater(compare.call_count, 0)
        bad = w.join(w.slice(c, 0, w.size[c] - 1), w.letter(1))
        self.assertFalse(product(w, a, b, bad, 2))

    def test_counter(self):
        # Force the new comparison even when an earlier method would pass.
        with (
            patch.object(FluxVerify, "last_check", return_value=None),
            patch("rank_flux_multi.conditional", return_value=None),
        ):
            for n in (2, 5, 8, 11):
                tails, tapes, counts, parity = lap(n, waits=True)
                _, verify, data = setup(n, tapes, AlignedVerify)
                verify.scale = 128
                for i, state in enumerate(tails):
                    frame = verify.prefix(data, i)
                    self.assertEqual(
                        (frame.tails, frame.counts, frame.parity),
                        (state, counts[i], parity[i]),
                    )
                self.assertEqual(AlignedVisible().packed(n), reference_count(n))

    def test_phase_refinement(self):
        w = Words()
        verify = AlignedVerify(w, 12)
        verify.scale = 16
        visible = w.build([(((3, 5), 1), 1)] * 4)
        long = w.build([(3, 5, 1)] * 4)
        inputs = (
            visible,
            long,
            w.build([2] * 4),
            w.build([(1, 1)] * 4),
            w.build([1] * 4),
        )

        def phased(w, a, b, c, scale):
            if w.at(a, 0)[0] == w.at(a, 1)[0]:
                return None
            self.assertEqual(w.at(a, 3)[0][0], 1)
            return product(w, a, b, c, scale)

        with patch("rank_product_alignment.product", side_effect=phased):
            self.assertTrue(verify.final_fallback(*inputs))
