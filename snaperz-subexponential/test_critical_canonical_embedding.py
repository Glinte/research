from math import lcm
import unittest

from arithmetic_return_family import inverse_sweep
from critical_canonical_embedding import (HEIGHT_TWO_BUFFERS, canonical_source, embed,
                                          inner_state, recover_ring_count)
from ring_dynamics import preimage_count, ring_inverse
from ring_parking import parking
from scalar_counter import streaming_count
from snaperz import states
from stopped_embedding import certify_buffers


class CriticalCanonicalEmbeddingTests(unittest.TestCase):
    def test_existing_buffer_phases(self):
        old = certify_buffers()
        self.assertEqual(HEIGHT_TWO_BUFFERS[4], old[4]['states'][0])
        self.assertEqual(HEIGHT_TWO_BUFFERS[11], old[11]['states'][1])
        for row in old.values():
            for x in row['states']:
                height = 0
                for a in x:
                    height += a - 1
                    self.assertLessEqual(height, 4)

    def test_all_input_commutation_and_fixed_heights(self):
        for n in range(1, 8):
            for x in states(n):
                for period, buffer in HEIGHT_TWO_BUFFERS.items():
                    for phase in range(period):
                        y = embed(x, period, phase)
                        expected = embed(inverse_sweep(x), period, phase - 1)
                        self.assertEqual(ring_inverse(y), expected)
                        self.assertEqual(inverse_sweep(y * 3)[len(y):2*len(y)], expected)
                        self.assertEqual(inner_state(y, period), x)
                        self.assertEqual(y[-1], x[-1])
                        self.assertEqual(sum(y), len(y))
                        h = parking(y)['odometer']
                        self.assertEqual((h[0], h[len(buffer)-1], h[len(buffer)]), (0, 2, 1))
                        self.assertEqual(preimage_count(y), 1)

    def test_low_initial_height_and_exact_contraction_ramp(self):
        for n in range(1, 101):
            for period in HEIGHT_TWO_BUFFERS:
                y = canonical_source(n, period)
                self.assertLessEqual(max(y), 3)
                self.assertEqual(max(parking(y)['odometer']), 2)
                for t in range(n):
                    expected = (t+1,) + (1,)*(n-t-1) + (0,)*t
                    self.assertEqual(inner_state(y, period), expected)
                    if t == n-1 and n >= 5:
                        self.assertEqual(max(parking(y)['odometer']), n)
                    y = ring_inverse(y)

    def test_primitive_period_and_natural_last_bit(self):
        for n in range(1, 19):
            reference = streaming_count(n)
            measured = {}
            for period in HEIGHT_TWO_BUFFERS:
                source = y = canonical_source(n, period)
                clock = visits = 0
                while True:
                    visits += y[-1] == 1
                    y = ring_inverse(y)
                    clock += 1
                    if y == source:
                        break
                    self.assertLess(clock, 100000)
                self.assertEqual(clock, lcm(period, reference['period']))
                measured[period] = (clock, visits % 2)
            decoded = recover_ring_count(n, measured[4][0], measured[11][0], measured[11][1])
            self.assertEqual(decoded, {key: reference[key] for key in decoded})

    def test_invalid_inputs_and_inconsistent_answers(self):
        for n in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                canonical_source(n)
        for x in ((), (1, 0), (0, 2), (True,)):
            with self.assertRaises(ValueError):
                embed(x)
        for period in (1, 4.0, True, 5):
            with self.assertRaises(ValueError):
                embed((1,), period)
        with self.assertRaises(ValueError):
            recover_ring_count(4, 5, 11, 0)
        with self.assertRaises(ValueError):
            inner_state((0, 1), 4)


if __name__ == '__main__':
    unittest.main()
