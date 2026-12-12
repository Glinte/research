import unittest
from itertools import product

from arithmetic_return_family import inverse_sweep
from cut_time_current import (
    diagonal,
    observe,
    packet,
    recover,
    recover_one,
    unpack,
    update,
)
from pulse_lift import power
from snaperz import states, sweep


def block_swap(w):
    n = len(w)
    result = list(w)
    for i in range(n):
        if w[i] and not w[i - 1]:
            j = i
            while w[j % n]:
                j += 1
            r = j
            while not w[r % n]:
                r += 1
            if r - j >= 2:
                result[i], result[(r - 1) % n] = 0, 1
    return tuple(result)


def positions(x):
    return tuple(i for i, k in enumerate(x) for _ in range(k))


class CutCurrentTests(unittest.TestCase):
    def test_swaps(self):
        for n in range(1, 13):
            for w in product((0, 1), repeat=n):
                if not all(w):
                    self.assertEqual(update(w)[0], block_swap(w))

    def test_spatial_and_temporal_packets(self):
        for n in range(1, 10):
            for x in states(n):
                y = packet(inverse_sweep(x))
                w = packet(x)
                self.assertEqual(unpack(w), x)
                self.assertEqual(update(w)[0], y[1:] + y[:1])
                z = diagonal(x)
                self.assertEqual(diagonal(z, undo=True), x)
                self.assertEqual((1,) + observe(w, len(w) - 1), packet(z))

    def test_transfer(self):
        for n in range(1, 8):
            for x in states(n):
                z = positions(diagonal(x))
                self.assertEqual(
                    power(z, 1, 2, 1), positions(diagonal(inverse_sweep(x)))
                )
                self.assertEqual(power(z, 1, 2, -1), positions(diagonal(sweep(x))))

    def test_single(self):
        for m in range(1, 7):
            n = 2 * m + 1
            for w in product((0, 1), repeat=n):
                if sum(w) == m:
                    self.assertEqual(
                        recover_one(observe(w, max(n - 1, 2 * n - 6)), m), w
                    )

    def test_one_less_is_ambiguous(self):
        for a, b in (
            ("11001010010", "00110100011"),
            ("1111000010010", "0011110000011"),
        ):
            k = 2 * len(a) - 7
            left = observe(tuple(map(int, a)), k + 1)
            right = observe(tuple(map(int, b)), k + 1)
            self.assertEqual(left[:-1], right[:-1])
            self.assertNotEqual(left[-1], right[-1])
        for m in range(2, 15):
            rows = ((1,) * m, (1,) * (m - 2) + (2, 0))
            left, right = [
                observe(packet(diagonal(x, undo=True)), 2 * m - 3) for x in rows
            ]
            self.assertEqual(left[:-1], right[:-1])
            self.assertNotEqual(left[-1], right[-1])

    def test_unmarked(self):
        for n in range(1, 12):
            for w in product((0, 1), repeat=n):
                if 2 * sum(w) < n:
                    self.assertEqual(recover(observe(w, 2 * n - 1), n), w)
        with self.assertRaises(ValueError):
            recover((1, 1, 0), 2)
