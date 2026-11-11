from collections import Counter
from math import comb
import unittest

from arithmetic_return_family import exchange
from binary_exchange_inverse import inverse_exchange
from four_cell_exchange import ExchangeOrbit, advance, orbit_shift, period_census
from test_family_reversal import compositions


class FourCellExchangeTests(unittest.TestCase):
    def test_full_small_shells_periods_addresses_and_census(self):
        for width in range(1, 5):
            for mass in range(1, 22):
                unseen = {(x[0] + 1,) + x[1:] for x in compositions(width, mass - 1)}
                census = Counter()
                while unseen:
                    start = current = min(unseen)
                    orbit, actual = ExchangeOrbit(start), []
                    while not actual or current != start:
                        actual.append(current)
                        unseen.remove(current)
                        current = exchange(current)
                    self.assertEqual(orbit.period, len(actual))
                    census[len(actual)] += 1
                    heads = visits = 0
                    for t, x in enumerate(actual):
                        located = ExchangeOrbit(x)
                        self.assertEqual((located.key, located.phase),
                                         (orbit.key, (orbit.phase + t) % orbit.period))
                        self.assertEqual(orbit.state_at(orbit.phase + t), x)
                        self.assertEqual(orbit.interval(orbit.phase, t)['exchange_clock'], heads)
                        self.assertEqual(orbit.interval(orbit.phase, t)['terminal_visits'], visits)
                        heads += x[0]
                        visits += x[-1] == 1
                    self.assertEqual((heads, visits), (orbit.clock_period, len(orbit.events)))
                self.assertEqual(dict(census), period_census(width, mass))
                self.assertEqual(sum(p * k for p, k in census.items()), comb(mass + width - 2, width - 1))

    def test_clock_inversion_at_every_small_phase_and_weight_boundary(self):
        for mass in range(1, 13):
            for raw in compositions(4, mass - 1):
                x = (raw[0] + 1,) + raw[1:]
                orbit = ExchangeOrbit(x)
                clock = orbit.clock_before(orbit.phase)
                for offset in sorted({0, x[0] // 2, x[0] - 1}):
                    self.assertEqual(orbit.locate_clock(clock + offset), (orbit.phase, offset))
                self.assertEqual(orbit.locate_clock(clock + x[0]), (orbit.phase + 1, 0))
                self.assertEqual(orbit.locate_clock(clock - orbit.clock_period),
                                 (orbit.phase - orbit.period, 0))

    def test_huge_binary_mass_and_time(self):
        big, duration = 2**1000, 2**5000 + 1234567
        sources = ((1, 2, 1, big), (big, 0, 1, 1), (1, 0, big, 2),
                   (2, big, big + 1, big + 2), (big, big, big, big),
                   (big, 1, 0, 2), (big,), (big, 2), (big, 1, big))
        for x in sources:
            work = Counter()
            orbit = ExchangeOrbit(x, work)
            self.assertLessEqual(work['exchange_calls'], 9)
            self.assertLessEqual(work['local_gates'], 81)
            result = advance(x, duration, work)
            self.assertEqual(exchange(result['endpoint']), orbit.state_at(orbit.phase + duration + 1))
            self.assertEqual(inverse_exchange(result['endpoint']), orbit.state_at(orbit.phase + duration - 1))
            self.assertEqual(orbit_shift(x, result['endpoint']), duration % orbit.period)
            step, offset = orbit.locate_clock(duration)
            self.assertEqual(orbit.clock_before(step) + offset, duration)
            self.assertLess(offset, orbit.state_at(step)[0])
            replay, heads, visits = x, 0, 0
            for _ in range(100):
                heads += replay[0]
                visits += replay[-1] == 1
                replay = exchange(replay)
            short = advance(x, 100)
            self.assertEqual((short['endpoint'], short['exchange_clock'], short['terminal_visits']),
                             (replay, heads, visits))
        for mass in (big, big + 1, big + 2):
            census = period_census(4, mass)
            self.assertEqual(sum(p * k for p, k in census.items()), comb(mass + 2, 3))

    def test_distinct_orbits_are_not_identified(self):
        self.assertIsNone(orbit_shift((1, 0, 1, 6), (1, 2, 1, 4)))
        self.assertIsNone(orbit_shift((1, 0, 0, 7), (2, 1, 0, 5)))
        self.assertIsNone(orbit_shift((1,), (1, 0)))

    def test_validation(self):
        for x in ((), (0,), (True,), (1, -1), (1.5,), (1,) * 5):
            with self.assertRaises(ValueError):
                ExchangeOrbit(x)
        orbit = ExchangeOrbit((1, 2, 1, 4))
        for value in (True, 1.5):
            with self.assertRaises(ValueError):
                orbit.state_at(value)
            with self.assertRaises(ValueError):
                orbit.locate_clock(value)
        with self.assertRaises(ValueError):
            advance((1,), -1)
        for width, mass in ((0, 1), (5, 1), (4, 0), (True, 1), (4, True)):
            with self.assertRaises(ValueError):
                period_census(width, mass)


if __name__ == '__main__':
    unittest.main()
