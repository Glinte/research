import unittest

from arithmetic_return_family import CANONICAL_FAMILIES
from return_terminal_clock import (ShieldPowers, WorkLimit, charge_sweep, count,
    decode_with_potential, family_step, first_terminal, ledger)
from scalar_counter import _advance
from snaperz import states


def literal_segment(initial, duration):
    current, visits = list(initial), 0
    for _ in range(duration):
        visits += current[-1]
        _advance(current)
    return tuple(current), visits


def literal_cycle(width):
    current = [width]+[0]*(width-1)
    period = visits = 0
    while True:
        visits += current[-1]
        _advance(current)
        period += 1
        if current[0] == width:
            return period, visits


class ReturnTerminalTests(unittest.TestCase):
    def test_each_small_excursion_has_the_correct_integer_cocycle(self):
        powers = ShieldPowers(0)
        corrected = 0
        for removed in CANONICAL_FAMILIES:
            for width in range(2, 6):
                for state in states(width):
                    target, duration, natural = family_step(state, removed, powers, ledger())
                    physical, before = decode_with_potential(state, removed, ledger())
                    expected, after = decode_with_potential(target, removed, ledger())
                    endpoint, visits = literal_segment(physical, duration)
                    self.assertEqual(endpoint, expected)
                    self.assertEqual(visits, natural+before-after)
                    corrected += before != after
        self.assertEqual(corrected, 165)

    def test_complete_cycles_telescope_for_every_certified_removal(self):
        for removed in CANONICAL_FAMILIES:
            for width in range(removed+2, removed+6):
                expected_period, expected_visits = literal_cycle(width)
                result = count(width, removed, catalogue_width=0)
                self.assertEqual(result['period'], expected_period)
                self.assertEqual(result['terminal_visits'], expected_visits)
                self.assertEqual(result['epsilon'], expected_visits % 2)
                self.assertEqual(result['pulses'],
                                 (1+expected_visits % 2)*expected_period-width+1)
                self.assertEqual(result['midpoint_replay_sweeps'], 0)
                self.assertEqual(result['work']['inverse_sweeps'], 0)

    def test_power_lookup_wraps_and_shields_preserve_general_suffixes(self):
        powers = ShieldPowers(6)
        for width in range(1, 6):
            for state in states(width):
                for duration in (0, 1, 3, 17):
                    self.assertEqual(powers.power(state, duration, ledger()),
                                     literal_segment(state, duration))
        shield = (2, 2, 0, 0)
        for suffix in ((1,), (0, 3), (4, 0, 1), (1, 2, 1, 0)):
            state, work = shield+suffix, ledger()
            self.assertEqual(powers.power(state, 43, work), literal_segment(state, 43))
            self.assertGreater(work['catalogue_lookups'], 0)
        work = ledger()
        self.assertEqual(powers.power(shield+(4, 0, 1), 43, work),
                         literal_segment(shield+(4, 0, 1), 43))
        self.assertEqual(work['shield_splits'], 1)

    def test_first_positive_time_includes_an_endpoint_event(self):
        # The root reaches all ones before its first return, at time n-1.
        for removed in CANONICAL_FAMILIES:
            width = removed+2
            for catalogue in (0, 6):
                result = first_terminal((width,)+(0,)*(width-1), removed,
                                        catalogue_width=catalogue)
                self.assertEqual(result['first_event'], width-1)
                self.assertEqual(result['endpoint'], (1,)*width)
        # An event can also precede the first zero-prefix section.
        result = first_terminal((2, 1, 1, 0), removed=2, catalogue_width=0)
        self.assertFalse(result['section_entered'])
        self.assertEqual(result['first_event'], 1)

    def test_one_cell_exception_is_rejected_and_a_smaller_removal_works(self):
        self.assertEqual(literal_cycle(17), (467, 436))
        with self.assertRaises(ValueError):
            count(17, removed=16)
        with self.assertRaises(ValueError):
            family_step((1,), 16, ShieldPowers(0), ledger())
        result = count(17, removed=8, catalogue_width=0)
        self.assertEqual((result['period'], result['terminal_visits']), (467, 436))

    def test_caps_are_checked_before_charging_and_invalid_domains_fail(self):
        work = ledger()
        work['sweep_budget'] = 1
        charge_sweep(work, 10)
        with self.assertRaises(WorkLimit):
            charge_sweep(work, 10, inverse=True)
        self.assertEqual((work['literal_sweeps'], work['inverse_sweeps']), (1, 0))
        with self.assertRaises(WorkLimit):
            count(18, catalogue_width=8, max_sweeps=2054)
        with self.assertRaises(WorkLimit):
            count(18, catalogue_width=0, max_sweeps=1)
        for removed, state in ((2.0, (2, 0)), (2, (0, 2)), (7, (2, 0))):
            with self.assertRaises(ValueError):
                family_step(state, removed, ShieldPowers(0), ledger())
        for catalogue in (-1, 9, True):
            with self.assertRaises(ValueError):
                ShieldPowers(catalogue)


if __name__ == '__main__':
    unittest.main()
