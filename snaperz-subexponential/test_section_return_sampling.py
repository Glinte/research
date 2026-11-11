from collections import Counter
from fractions import Fraction
from itertools import combinations
import random
import unittest

from arithmetic_return_family import inverse_sweep
from snaperz import catalan_number, states, sweep
from section_return_sampling import (censor_bound, clock_bound, rotate_bridge, sample_return,
                                     sample_source, section_return, uniform_below)


class SectionSamplingTests(unittest.TestCase):
    def test_cycle_lemma_exact_preimage_counts(self):
        for m in range(8):
            counts = Counter()
            for positions in combinations(range(2 * m + 1), m):
                bridge = [0] * (2 * m + 1)
                for i in positions:
                    bridge[i] = 1
                counts[rotate_bridge(bridge)] += 1
            self.assertEqual(set(counts), set(states(m)))
            self.assertEqual(set(counts.values()), {2 * m + 1})

    def test_sampler_domains_and_work(self):
        rng = random.Random(781)
        for n in range(1, 65):
            for trailing in sorted({1, min(3, n), n}):
                work = Counter()
                source = sample_source(n, rng, min_ones=trailing, work=work)
                self.assertEqual(len(source), sum(source))
                self.assertTrue(all(sum(source[:i]) >= i for i in range(1, n + 1)))
                self.assertEqual(source[-trailing:], (1,) * trailing)
                self.assertEqual(work['bridge_bits'], 2 * (n - trailing) + 1)
                self.assertEqual(work['decode_bits'], 2 * (n - trailing))
                self.assertEqual(work['samples'], 1)

    def test_all_small_first_returns_and_reverse_edges(self):
        for n in range(1, 9):
            for prefix in states(n - 1):
                source = prefix + (1,)
                for direction, operation in (('forward', sweep), ('inverse', inverse_sweep)):
                    result = section_return(source, direction=direction)
                    x = source
                    for t in range(1, result['clock'] + 1):
                        x = operation(x)
                        self.assertEqual(x[-1], int(t == result['clock']))
                    self.assertEqual(x, result['endpoint'])
                    reverse = section_return(x, direction='inverse' if direction == 'forward' else 'forward')
                    self.assertEqual(reverse['endpoint'], source)
                    self.assertEqual(reverse['clock'], result['clock'])
                    self.assertEqual(result['terminal_visits'], 1)

    def test_cycle_partition_and_stratum_bounds(self):
        for n in range(1, 9):
            seen, active = set(), 0
            for source in states(n):
                if source in seen:
                    continue
                x, cycle = source, []
                while x not in seen:
                    seen.add(x)
                    cycle.append(x)
                    x = sweep(x)
                if any(x[-1] for x in cycle):
                    active += len(cycle)
            clocks = {p + (1,): section_return(p + (1,))['clock'] for p in states(n - 1)}
            self.assertEqual(sum(clocks.values()), active)
            for trailing in range(1, n + 1):
                selected = [clock for x, clock in clocks.items() if x[-trailing:] == (1,) * trailing]
                self.assertEqual(len(selected), catalan_number(n - trailing))
                self.assertLessEqual(Fraction(sum(selected), len(selected)), clock_bound(n, trailing))
                self.assertEqual(clock_bound(n, trailing), Fraction(catalan_number(n), catalan_number(n - trailing)))
                if trailing >= 2:
                    self.assertTrue(all(clock >= 2 * trailing - 2 for clock in selected))

    def test_canonical_scope_and_censoring(self):
        source = (1,) * 16
        first = section_return(source, direction='forward', sweep_cap=None)
        second = section_return(first['endpoint'], direction='forward')
        self.assertEqual((first['clock'], second['clock']), (436, 30))
        self.assertEqual(second['endpoint'], source)
        self.assertGreater(Fraction(first['clock'] + second['clock'], 2), clock_bound(16))
        failed = section_return(source, direction='forward', sweep_cap=435)
        self.assertEqual(failed['status'], 'censored')
        self.assertNotIn('clock', failed)
        self.assertNotIn('endpoint', failed)
        self.assertEqual(failed['clock_lower_bound'], 436)
        self.assertEqual(failed['partial_terminal_visits'], 0)
        self.assertEqual(section_return(source, sweep_cap=0)['clock_lower_bound'], 1)
        self.assertEqual(censor_bound(16, 1, 99), Fraction(62, 1700))

    def test_random_bit_rejection_and_complete_sample(self):
        class Bits:
            def __init__(self):
                self.values = iter((7, 4))

            def getrandbits(self, bits):
                assert bits == 3
                return next(self.values)
        work = Counter()
        self.assertEqual(uniform_below(Bits(), 5, work), 4)
        self.assertEqual(work, Counter(random_draws=2, random_bits=6, rejected_random_draws=1))
        result = sample_return(1, random.Random(0), work=work)
        self.assertEqual((result['source'], result['endpoint'], result['clock']), ((1,), (1,), 1))
        self.assertEqual(work['return_gates'], 0)

    def test_invalid_inputs(self):
        for bridge in ((), (0, 1), (1,), (True, 0, 0), (0, 0, 0)):
            with self.assertRaises(ValueError):
                rotate_bridge(bridge)
        for n, trailing in ((0, 1), (3, 0), (3, 4), (True, 1)):
            with self.assertRaises(ValueError):
                sample_source(n, random.Random(0), min_ones=trailing)
        for source in ((), (2, 0), (0, 1), (2, 1), (True,), (-1, 1)):
            with self.assertRaises(ValueError):
                section_return(source)
        with self.assertRaises(ValueError):
            section_return((1,), direction='sideways')
        with self.assertRaises(ValueError):
            section_return((1,), sweep_cap=-1)


if __name__ == '__main__':
    unittest.main()
