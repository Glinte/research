import unittest

from snaperz import states, sweep
from wave_suffix_return import (PacketState, LiteralTailPowers,
                                PowerBudgetExceeded, round_trip)


def literal(state, duration):
    visits = 0
    for _ in range(duration):
        visits += state[-1] if state else 0
        state = sweep(state)
    return state, visits


class WaveSuffixReturnTests(unittest.TestCase):
    def test_all_small_deficit_suffixes(self):
        for k in range(4, 11):
            for m in range(1, 8):
                for balanced in states(m):
                    z = (balanced[0]-1,)+balanced[1:]
                    initial = PacketState(k, 1, z)
                    powers = LiteralTailPowers()
                    result = round_trip(k, z, powers)
                    expected, visits = literal(initial.materialize(), 3*k-5)
                    self.assertEqual(result['endpoint'].materialize(), expected, (k, z))
                    self.assertEqual(result['terminal_visits'], visits)
                    self.assertEqual(result['terminal_parity'], visits % 2)
                    self.assertEqual(result['elapsed'], 3*k-5)
                    self.assertEqual(powers.work['queries'], 2)
                    self.assertEqual(result['query_widths'], (m, m-1))
                    self.assertEqual(result['source_sweeps'], 0)

    def test_tail_power_integer_counts_and_empty_word(self):
        for state in ((), (0,), (3,), (0, 3), (2, 0, 1), (1, 2, 0, 0)):
            for duration in range(31):
                result = LiteralTailPowers().power(state, duration)
                self.assertEqual(result, literal(state, duration))
        self.assertEqual(LiteralTailPowers().power((3,), 10**100), ((3,), 3*10**100))

    def test_compact_astronomical_background(self):
        k = 10**100+7
        powers = LiteralTailPowers()
        # This deficit suffix is fixed, with its final singleton always one.
        result = round_trip(k, (1, 0, 1), powers)
        self.assertEqual(result['endpoint'], PacketState(k, 2, (0, 0, 1)))
        self.assertEqual(result['elapsed'], 3*k-5)
        self.assertEqual(result['terminal_visits'], 3*k-5)
        self.assertEqual(powers.work['sweeps'], 2)
        self.assertEqual(powers.work['gates'], 3)

    def test_returned_packet_can_use_entire_suffix_mass(self):
        # Invert the short pre-collision suffix power to arrange a large head.
        for m in range(2, 9):
            k = 4
            target = (m-1,)+(0,)*(m-1)
            z = target
            while sweep(z) != target:
                z = sweep(z)
            result = round_trip(k, z)
            self.assertEqual(result['endpoint'].packet, m)
            self.assertEqual(result['endpoint'].tail, (0,)*m)

    def test_budget_is_cumulative_and_reports_no_result(self):
        powers = LiteralTailPowers(max_sweeps=1)
        with self.assertRaises(PowerBudgetExceeded):
            round_trip(100, (1, 0, 1), powers)
        self.assertEqual(powers.work['sweeps'], 1)
        self.assertEqual(powers.work['queries'], 2)
        with self.assertRaises(PowerBudgetExceeded):
            LiteralTailPowers(0).power((0,), 1)
        self.assertEqual(LiteralTailPowers(0).power((), 100), ((), 0))

    def test_validation(self):
        for k, packet, tail in ((3, 1, (0,)), (4, 0, ()), (4, 1, ()),
                                (4, 1, (1,)), (4, 1, (0, 0, 2)),
                                (4, 1, (True, 0))):
            with self.assertRaises(ValueError):
                PacketState(k, packet, tail)
        with self.assertRaises(ValueError):
            LiteralTailPowers(-1)
        with self.assertRaises(ValueError):
            LiteralTailPowers().power((0,), -1)


if __name__ == '__main__':
    unittest.main()
