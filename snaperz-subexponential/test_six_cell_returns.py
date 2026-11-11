from collections import Counter
from itertools import product
import unittest

from four_cell_dynamics import section_prefix, section_return
from six_cell_returns import (corridor_exit, count_orbit, enter_section,
                              first_return, in_section, smaller_piece)
from six_return_certificate import certificate, verify_certificate
from snaperz import sweep
from test_family_reversal import compositions


def literal_passage(z):
    initial = current = (1,) + z
    clock = visits = returns = 0
    while True:
        visits += current[-1] == 1
        current = sweep(current)
        clock += 1
        if clock > 100000:
            raise AssertionError('reference passage cap')
        if current[0] == 1:
            returns += 1
            if in_section(current[1:]) or current == initial:
                return dict(kind='section' if in_section(current[1:]) else 'short',
                            tail=current[1:], elapsed=clock,
                            terminal_visits=visits, head_one_returns=returns)


class SixCellReturnTests(unittest.TestCase):
    def test_symbolic_partition_and_corridor(self):
        cases = certificate()
        self.assertEqual(verify_certificate(cases)['cases'], 741)
        with self.assertRaises(AssertionError):
            verify_certificate(cases[:-1])
        with self.assertRaises(AssertionError):
            verify_certificate(cases + cases[:1])

    def test_first_passages_on_complete_tail_mass_shells(self):
        for mass in list(range(14)) + [18, 24, 30]:
            for z in compositions(5, mass):
                if smaller_piece(z):
                    self.assertEqual(enter_section(z)['elapsed'], 0)
                    continue
                work = Counter()
                actual = first_return(z, work) if in_section(z) else enter_section(z, work)
                self.assertEqual(actual, literal_passage(z))
                self.assertLessEqual(work['section_returns'], 13)
                self.assertLessEqual(work['corridor_jumps'], 1)

    def test_corridor_grid_and_binary_semigroup(self):
        for a, b, c in product(range(10, 38), (8, 9, 17), (6, 7, 13)):
            z = (1, a, 3, b, c)
            self.assertEqual(corridor_exit(z), literal_passage(z))
        big = 2**1000
        for residue in range(4):
            z = (1, big + residue, 3, big + 8, 2 * big + 6)
            actual = corridor_exit(z)
            y, clock, visits = z, 0, 0
            for _ in range(6):
                visits += section_prefix(y, y[0] + 1, Counter())
                y, elapsed = section_return(y, Counter())
                clock += elapsed
            rest = corridor_exit(y)
            self.assertEqual(actual['tail'], rest['tail'])
            self.assertEqual(actual['elapsed'], clock + rest['elapsed'])
            self.assertEqual(actual['terminal_visits'], visits + rest['terminal_visits'])
            self.assertEqual(actual['head_one_returns'], 6 + rest['head_one_returns'])

    def test_every_certificate_box_with_binary_parameters(self):
        big = 2**1000
        for box, _, _ in certificate():
            z = tuple(low if high is not None else (i + 1) * big + low
                      for i, (low, high) in enumerate(box))
            work = Counter()
            result = enter_section(z, work)
            self.assertEqual(sum(result['tail']), sum(z))
            self.assertLessEqual(work['section_returns'], 12)
            self.assertLessEqual(work['corridor_jumps'], 1)
            if result['kind'] == 'section':
                self.assertTrue(in_section(result['tail']))
            if result['kind'] == 'short':
                self.assertEqual(result['tail'], z)

    def test_exact_counter_complete_small_orbits_and_cap(self):
        for mass in range(13):
            unseen = set(compositions(6, mass))
            while unseen:
                x = current = min(unseen)
                period = visits = 0
                while period == 0 or current != x:
                    unseen.remove(current)
                    visits += current[-1] == 1
                    period += 1
                    current = sweep(current)
                result = count_orbit(x)
                self.assertEqual((result['period'], result['terminal_visits']), (period, visits))
        with self.assertRaises(RuntimeError):
            count_orbit((8, 0, 0, 0, 0, 0), max_returns=1)
        for z in ((1, 10, 3, 8, 6), (0, 1, 1, 1, 1)):
            with self.assertRaises(ValueError):
                first_return(z)


if __name__ == '__main__':
    unittest.main()
