"""Cut combinatorics, independent physical replay, and exact cross matrices."""

from itertools import combinations, islice
import unittest

from arithmetic_return_family import inverse_sweep
from first_deletion_obstruction import literal_event
from inverse_silence_counting import easy_fibre_clock
from layout_independent_rank import (dyadic_parameters, event_witness,
                                     select_shift, source, verify, witness)
from physical_power_rank import is_catalan


def signatures(e, limit=None):
    choices = combinations(range(e), e//2)
    if limit is not None:
        choices = islice(choices, limit)
    for ones in choices:
        ones = set(ones)
        yield tuple(int(i in ones) for i in range(e))


class LayoutRankTests(unittest.TestCase):
    def test_every_small_balanced_cut_routes_enough_independent_sites(self):
        for m in range(1, 7):
            for mask in range(1 << (2*m)):
                if not 2*m <= 3*mask.bit_count() <= 4*m:
                    continue
                route = select_shift(m, mask)
                h, sites, side = route['shift'], route['sites'], route['source_side']
                self.assertGreater(9*len(sites), m)
                for i in sites:
                    self.assertTrue(0 <= i < m <= i+h < 2*m)
                    self.assertEqual((mask >> i) & 1, side)
                    self.assertNotEqual((mask >> (i+h)) & 1, side)
                left = sum((mask >> i) & 1 for i in range(m))
                right = sum((mask >> i) & 1 for i in range(m, 2*m))
                pairs = sum(((mask >> i) & 1) != ((mask >> j) & 1)
                            for i in range(m) for j in range(m, 2*m))
                self.assertEqual(pairs, left*(m-right)+(m-left)*right)
                self.assertGreaterEqual(9*pairs, 4*m*m)

    def test_independent_replay_and_literal_cross_relations(self):
        for m, mask in ((3, 7), (4, 0b01010101), (5, 0b1011010010)):
            route = select_shift(m, mask)
            records = [witness(m, mask, bits, padding=3) for bits in signatures(len(route['sites']))]
            for row in records:
                verify(row)
            n, a = records[0]['width'], records[0]['window_start']
            # Include unrelated cells on both sides of the cut too.
            cut = {i for i in range(n) if i % 3 == 0 and not a <= i < a+2*m}
            cut.update(a+i for i in range(2*m) if mask >> i & 1)
            for i, row in enumerate(records):
                for j, column in enumerate(records):
                    x = tuple(row['source'][v] if v in cut else column['source'][v] for v in range(n))
                    y = tuple(row['target'][v] if v in cut else column['target'][v] for v in range(n))
                    self.assertTrue(is_catalan(x) and is_catalan(y))
                    for _ in range(row['power']):
                        x = inverse_sweep(x)
                    self.assertEqual(x == y, i == j)

    def test_first_event_extension_and_scalar_separation(self):
        record = witness(3, 7, next(signatures(3)))
        event = event_witness(record)
        delay, endpoint = literal_event(event['input'], event['delay'])
        self.assertEqual((delay, endpoint), (event['delay'], event['output']))
        self.assertEqual(easy_fibre_clock(endpoint)[0], 2*delay)
        self.assertEqual(event['input'][1:17], (0,)*16)

    def test_larger_single_witness_and_dyadic_arithmetic(self):
        record = witness(20, (1 << 20)-1, power=128)
        verify(record)
        for event in (False, True):
            for width in (128, 256, 1000, 10000, 10**30):
                p = dyadic_parameters(width, event)
                self.assertEqual(p['power'] & (p['power']-1), 0)
                self.assertGreaterEqual(p['power'], 5*p['corridor']+1)
                self.assertLessEqual(p['minimum_width'], width)

    def test_validation(self):
        for args in ((0, 0), (3, 0), (3, 63), (3, 64), (3.0, 7)):
            with self.assertRaises(ValueError):
                select_shift(*args)
        for args in ((3, 7, (1, 1, 1)), (3, 7, None, 15), (3, 7, None, None, -1)):
            with self.assertRaises(ValueError):
                source(*args)
        with self.assertRaises(ValueError):
            dyadic_parameters(50)


if __name__ == '__main__':
    unittest.main()
