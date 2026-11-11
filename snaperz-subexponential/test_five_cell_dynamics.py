from collections import Counter
from itertools import product
import unittest

from five_cell_certificate import (INITIAL, certificate, transition,
                                   verify_certificate)
from five_cell_dynamics import FiveCellOrbit, advance, maximum_period, orbit_shift
from four_cell_dynamics import FourCellOrbit, section_return
from snaperz import sweep
from test_family_reversal import compositions


class FiveCellDynamicsTests(unittest.TestCase):
    def test_symbolic_certificate_and_rejection(self):
        cases = certificate()
        summary = verify_certificate(cases)
        self.assertEqual(summary['cases'], 73)
        self.assertEqual(summary['maximum_short_clock_excess'], 9)
        with self.assertRaises(AssertionError):
            verify_certificate(cases[:-1])
        wrong = list(cases)
        box, _, _ = next(case for case in cases if case[1] == 'short')
        wrong[wrong.index(next(case for case in cases if case[0] == box))] = box, 'short', 1
        with self.assertRaises(AssertionError):
            verify_certificate(wrong)

    def test_saturated_formula_against_independent_section_helper(self):
        for x in product(range(7), repeat=4):
            box = tuple((a, a) for a in x)
            outputs = list(transition(box, INITIAL))
            self.assertEqual(len(outputs), 1)
            _, expressions = outputs[0]
            actual = tuple(offset + (x[index] if index >= 0 else 0)
                           for index, offset in expressions)
            self.assertEqual(actual, section_return(x, Counter())[0])

    def test_complete_small_shells_periods_addresses_and_observations(self):
        for mass in range(15):
            unseen = set(compositions(5, mass))
            keys, longest = set(), 0
            while unseen:
                start = current = min(unseen)
                orbit = FiveCellOrbit(start)
                self.assertNotIn(orbit.key, keys)
                keys.add(orbit.key)
                actual = []
                while not actual or current != start:
                    actual.append(current)
                    unseen.remove(current)
                    current = sweep(current)
                self.assertEqual(orbit.period, len(actual))
                longest = max(longest, len(actual))
                visits = 0
                for time, x in enumerate(actual):
                    located = FiveCellOrbit(x)
                    self.assertEqual((located.key, located.phase),
                                     (orbit.key, (orbit.phase + time) % orbit.period))
                    self.assertEqual(orbit.state_at(orbit.phase + time), x)
                    self.assertEqual(orbit.terminal_visits(orbit.phase, time), visits)
                    visits += x[-1] == 1
                self.assertEqual(orbit.terminal_visits(orbit.phase, 3 * orbit.period), 3 * visits)
                self.assertEqual(advance(start, orbit.period)['endpoint'], start)
            self.assertEqual(longest, maximum_period(mass))

    def test_every_unbounded_symbolic_box_at_large_mass(self):
        big, duration = 2**400, 2**2000 + 1729
        for number, (box, _, _) in enumerate(certificate()):
            z = tuple(low if high is not None else big * (i + 1) + low
                      for i, (low, high) in enumerate(box))
            x = (1,) + z
            work = Counter()
            orbit = FiveCellOrbit(x, work)
            self.assertLessEqual(work['section_returns'], 6)
            self.assertLessEqual(work['stored_section_states'], 6)
            self.assertEqual(orbit.state_at(orbit.phase), x)
            endpoint = orbit.state_at(orbit.phase + duration)
            self.assertEqual(sweep(endpoint), orbit.state_at(orbit.phase + duration + 1))
            self.assertEqual(sweep(orbit.state_at(orbit.phase - 1)), x)
            self.assertEqual(orbit_shift(x, endpoint), duration % orbit.period)
            replay, visits = endpoint, 0
            for _ in range(80):
                visits += replay[-1] == 1
                replay = sweep(replay)
            self.assertEqual(replay, orbit.state_at(orbit.phase + duration + 80))
            self.assertEqual(visits, orbit.terminal_visits(orbit.phase + duration, 80))

    def test_lower_widths_and_input_validation(self):
        for width in range(5):
            for mass in range(7):
                for x in compositions(width, mass):
                    small, large = FourCellOrbit(x), FiveCellOrbit(x)
                    self.assertEqual(small.period, large.period)
                    self.assertEqual(small.state_at(small.phase + 137),
                                     large.state_at(large.phase + 137))
                    self.assertEqual(small.terminal_visits(small.phase, 137),
                                     large.terminal_visits(large.phase, 137))
        self.assertIsNone(orbit_shift((1, 1, 0, 2, 0), (1, 1, 0, 1, 1)))
        for x in ((1,) * 6, (1, -1), (True,), (1.0,)):
            with self.assertRaises(ValueError):
                FiveCellOrbit(x)
        for duration in (-1, True, 1.5):
            with self.assertRaises(ValueError):
                advance((5, 0, 0, 0, 0), duration)


if __name__ == '__main__':
    unittest.main()
