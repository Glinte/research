"""Check nested repetition targets against independently compressed summands."""

from operator import mul
from random import Random
from unittest import TestCase
from unittest.mock import patch

from local_history_words import Words
from rank_power_sum import _residual, power_sum
from rank_power_words import parse
from test_rank_power_words import clocks
from test_support_product import repeat


def noise(w, n):
    a, b = w.letter(1), w.letter(-1)
    while w.size[a] < n:
        a, b = w.join(a, b), w.join(b, a)
    return w.slice(a, 0, n), w.slice(b, 0, n)


class PowerSumTests(TestCase):
    def test_scattered_product(self):
        w = Words()
        x, y = clocks(w, 2**11)
        n = w.size[x]
        a, b = noise(w, n)
        self.assertIsNone(parse(w, w.slice(a, 0, 256), 1, 2))
        self.assertTrue(power_sum(w, [x, y], mul, [a, b], 2, 2))
        # One tick of overlap in one period.
        k = 2**11 + 1
        shifted = w.join(w.slice(y, k, n), w.slice(y, 0, k))
        self.assertFalse(power_sum(w, [x, shifted], mul, [a, b], 2, 3))

    def test_nonconstant_target(self):
        w = Words()
        n = 2**22
        x, y, target = (
            repeat(w, w.build(block), n//4)
            for block in ([0, 2, 2, 1], [1, 0, 1, 1], [0, 0, 2, 1])
        )
        a, b = noise(w, n)
        with patch("rank_power_sum._residual", wraps=_residual) as check:
            self.assertTrue(power_sum(w, (x, y), mul, (a, b, target), 1, 2))
            self.assertGreater(check.call_count, 0)
        j = n//2 + 789
        bad = w.join(w.slice(target, 0, j), w.join(w.letter(7), w.slice(target, j+1, n)))
        self.assertFalse(power_sum(w, (x, y), mul, (a, b, bad), 1, 2))

    def test_translated_windows(self):
        rng = Random(839)
        w = Words()
        raw = [[1, 0, 1, 2] * 19, [3, 0, 1] * 26]
        readings = [parse(w, w.build(x), 2, 2) for x in raw]
        for _ in range(60):
            k = rng.randrange(1, 32)
            shifts = [(rng.choice((-1, 1)), rng.randrange(77-k)) for _ in range(3)]
            shifts.append((-shifts[-1][0], shifts[-1][1]))
            expected = all(
                sum(c * raw[0][u+i] * raw[1][u+i] for c, u in shifts) == 0
                for i in range(k)
            )
            self.assertEqual(_residual(readings, mul, k, shifts), expected)
        # Equality is required on the clipped interval only.
        self.assertTrue(_residual(readings, mul, 1, [(1, 1), (-1, 4)]))
        self.assertFalse(_residual(readings, mul, 2, [(1, 1), (-1, 4)]))

    def test_limits(self):
        w = Words()
        x = w.build([2] * 111)
        y = w.build([-3] * 111)
        target = w.build([-6] * 111)
        self.assertTrue(power_sum(w, [0, 0], mul, [0], 0, 1))
        self.assertFalse(power_sum(w, [x, y], mul, [0], 0, 1))
        self.assertIsNone(power_sum(w, [x, y], mul, [target], 0, 1))
        self.assertTrue(power_sum(w, [x, y], mul, [target], 1, 1))
        self.assertFalse(power_sum(w, [x, y], mul, [x], 1, 1))
