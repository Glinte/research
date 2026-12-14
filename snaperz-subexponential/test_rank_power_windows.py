"""Compressed products after grouping by shared visible timing fields."""

from random import Random
from unittest import TestCase
from unittest.mock import patch

from local_history_words import Words
from rank_power_windows import PowerWindowProduct, PowerWindowVisible, episode_key
from rank_product_alignment import AlignedVerify
from snaperz import reference_count
from test_rank_power_words import clocks
from test_rank_product_windows import view
from test_support_product import repeat


def schedule(z, swap):
    m = 1 if swap else 3
    return ((m, z), int(swap)), None


class PowerWindowTests(TestCase):
    def test_packed(self):
        for n in range(1, 13):
            self.assertEqual(PowerWindowVisible().packed(n), reference_count(n))
        # Force the visible products through both annotated schedules.
        with patch.object(AlignedVerify, "gap_check", return_value=None), patch.object(
            AlignedVerify, "last_check", return_value=None
        ):
            self.assertEqual(PowerWindowVisible().packed(15), reference_count(15))

    def test_whole_power(self):
        w = Words()
        x, y = clocks(w, 2**10)
        n = 2**32
        a, b = w.slice(x, 0, n), w.slice(y, 0, n)
        z = repeat(w, w.letter(0), n)
        check = PowerWindowProduct(w, 3)
        self.assertTrue(check.certify(a, b, z, z))
        self.assertEqual((check.parsed, check.splits), (1, 0))
        bad = w.join(w.letter(1), w.slice(b, 1, n))
        self.assertFalse(check.certify(a, bad, z, z))

    def test_context_filter(self):
        rng = Random(765)
        w = Words()
        marks = [rng.randrange(2) for _ in range(512)]
        colors = [v for bit in marks for v in (0, 1 + bit)]
        a = [v for bit in marks for v in (bit, 0)]
        b = [v for bit in marks for v in (1-bit, 0)]
        d = [rng.randrange(-5, 6) for _ in colors]
        c = [-x for x in d]
        forward = view(w, [schedule(z, False) for z in colors], a, b, d)

        def second(keys):
            return view(w, [schedule(z, True) for z in keys], a, b, c, True)

        check = PowerWindowProduct(w, 1, depth=0, key=episode_key)
        with patch.object(check, "_align", return_value=None):
            roots = tuple(map(w.build, (a, b, d, c)))
            self.assertIsNone(check.arithmetic(*roots))
            self.assertTrue(check.certify(*roots, forward, second(colors)))
            self.assertEqual((check.filtered, check.splits), (1, 0))
            # The two annotations can each pass projection checks but
            # disagree on the order of common keys. Skip the filter.
            self.assertIsNone(check._fallback(roots, (forward, second(colors[::-1]))))
            c[672] += 1
            self.assertFalse(check.certify(*roots[:3], w.build(c), forward, second(colors)))

    def test_phase_filter(self):
        rng = Random(244)
        w = Words()
        a = [v for _ in range(256) for v in (rng.randrange(4), 0)]
        b = [v for _ in range(256) for v in (0, rng.randrange(3))]
        z = [0]*len(a)
        roots = tuple(map(w.build, (a, b, z, z)))
        views = [view(w, [schedule(1, flag)]*len(a), a, b, z, flag)
                 for flag in (False, True)]
        small = PowerWindowProduct(w, 1, depth=0, key=episode_key)
        big = PowerWindowProduct(w, 2, depth=0, key=episode_key)
        self.assertIsNone(small._fallback(roots, views))
        self.assertTrue(big._fallback(roots, views))
        self.assertEqual(big.filtered, 1)
