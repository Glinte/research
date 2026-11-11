import unittest
from math import comb, lcm

from bounded_four_wave import (wave_period, wave_state, WaveProduct,
                               recognize_roots, consecutive_family, embed_permutation)
from bounded_three import shield_block
from snaperz import sweep


class BoundedFourWaveTests(unittest.TestCase):
    def test_every_phase_and_unique_four(self):
        for width in range(5, 152):
            state = list(shield_block(width-1))
            state[0] += 1
            state.append(0)
            root = state = tuple(state)
            period = wave_period(width)
            for t in range(period):
                self.assertEqual(wave_state(width, t), state, (width, t))
                self.assertEqual(state[-1], 0)
                self.assertLessEqual(max(state), 4)
                self.assertEqual(max(state) == 4, t == period-1)
                state = sweep(state)
                self.assertEqual(state == root, t == period-1)
            self.assertEqual(wave_state(width, -1), wave_state(width, period-1))

    def test_product_and_supplied_phases(self):
        form = WaveProduct(((5, 3), (6, -2), (7, 11)))
        self.assertEqual(form.period, 910)
        root = state = form.state_at(0)
        for t in range(form.period):
            self.assertEqual(form.state_at(t), state)
            state = sweep(state)
            self.assertEqual(state == root, t == form.period-1)
        duration = 10**1000+17
        result = form.advance(duration)
        self.assertEqual(result['endpoint'], form.state_at(duration % 910))
        self.assertEqual(result['terminal_visits'], 0)
        self.assertEqual(result['literal_sweeps'], 0)

    def test_root_parser_and_composition(self):
        form = consecutive_family(50)
        self.assertEqual(recognize_roots(form.state_at(0)), form)
        self.assertIsNone(recognize_roots((1,)))
        self.assertIsNone(recognize_roots(shield_block(20)))
        a, b = 10**70+13, 10**90+19
        shifted = WaveProduct(tuple((n, phase+a) for n, phase in form.blocks))
        self.assertEqual(shifted.state_at(b), form.state_at(a+b))
        self.assertGreater(form.period, form.width**10)

    def test_elementary_period_lower_bound(self):
        for m in range(1, 101):
            form = consecutive_family(m)
            self.assertEqual(form.width, m*(m+9)//2)
            r = (3*m+4)//2
            small_lcm = lcm(*range(1, r+1))
            while small_lcm % 3 == 0:
                small_lcm //= 3
            self.assertEqual((4*form.period) % small_lcm, 0)
            self.assertGreaterEqual(4*form.period*r*(r+1), 2**r)
        # Independent elementary ingredient used in the proof.
        for r in range(1, 61):
            small_lcm = lcm(*range(1, r+1))
            self.assertTrue(all(small_lcm % comb(r, j) == 0 for j in range(r+1)))

    def test_permutation_order_embedding(self):
        for length in range(1, 1001):
            form = embed_permutation((length,))
            reduced = length
            while reduced % 3 == 0:
                reduced //= 3
            self.assertEqual(form.period % reduced, 0)
            self.assertLessEqual(form.width, 4*length)
        for lengths in ((), (1, 3, 9, 27), (2, 4, 8, 16), tuple(range(1, 101))):
            order = lcm(*lengths)
            reduced = order
            while reduced % 3 == 0:
                reduced //= 3
            form = embed_permutation(lengths)
            self.assertEqual(form.period % reduced, 0)
            self.assertLessEqual(form.width, 4*sum(lengths))

    def test_validation_and_empty_product(self):
        for width in (4, -1, True, 5.0):
            with self.assertRaises(ValueError):
                wave_state(width)
        for state in ((0, 1), (2,), (True,), (-1, 3)):
            with self.assertRaises(ValueError):
                recognize_roots(state)
        for lengths in ((0,), (True,), (-1,)):
            with self.assertRaises(ValueError):
                embed_permutation(lengths)
        form = WaveProduct(())
        self.assertEqual(form.period, 1)
        self.assertEqual(form.state_at(-10**100), ())
        self.assertEqual(recognize_roots(()), form)
        with self.assertRaises(ValueError):
            form.advance(-1)


if __name__ == '__main__':
    unittest.main()
