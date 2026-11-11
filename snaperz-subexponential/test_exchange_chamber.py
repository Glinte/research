from collections import Counter
from math import comb
import unittest

from arithmetic_return_family import exchange
from exchange_chamber import advance, decode, encode, offsets, period_census, primitive_period
from test_family_reversal import compositions


class ExchangeChamberTests(unittest.TestCase):
    def test_all_small_rotation_words_against_actual_exchange(self):
        for n in range(2, 9):
            for surplus in range(7):
                periods = Counter()
                for u in compositions(n, surplus):
                    x = encode(u)
                    self.assertEqual(decode(x), u)
                    self.assertEqual(exchange(x), encode(u[1:] + u[:1]))
                    period = primitive_period(u)
                    periods[period] += 1
                    if n <= 5:
                        y, heads, visits = x, 0, 0
                        for time in range(2 * n + 1):
                            result = advance(x, time)
                            self.assertEqual((result['endpoint'], result['exchange_clock'], result['terminal_visits']),
                                             (y, heads, visits))
                            heads += y[0]
                            visits += y[-1] == 1
                            y = exchange(y)
                census = period_census(n, sum(offsets(n)) + surplus)
                self.assertEqual({d: k // d for d, k in periods.items()}, census)

    def test_huge_parameters_and_period_clock_formula(self):
        big, duration = 2**1000, 2**5000 + 17
        for u in ((big, 0), (big, 1, 0), (big, 1, 0) * 23,
                  tuple(big + i for i in range(100))):
            x = encode(u)
            result = advance(x, duration)
            self.assertEqual(exchange(result['endpoint']), advance(x, duration + 1)['endpoint'])
            period = primitive_period(u)
            self.assertEqual(advance(x, period)['endpoint'], x)
            self.assertEqual(advance(x, period)['exchange_clock'],
                             period * (sum(x) + 2 * len(x) - 3) // len(x))
        for n in (2, 4, 17, 50):
            mass = big + sum(offsets(n))
            census = period_census(n, mass)
            self.assertEqual(sum(d * k for d, k in census.items()), comb(big + n - 1, n - 1))

    def test_canonical_mass_is_outside_from_width_four(self):
        for n in range(4, 101):
            self.assertEqual(period_census(n, n), {})
            self.assertGreater(sum(offsets(n)), n)

    def test_validation(self):
        for x in ((1,), (0, 1), (1, 1, 1, 1), (True, 0)):
            with self.assertRaises(ValueError):
                decode(x)
        with self.assertRaises(ValueError):
            encode((1, -1))
        for duration in (-1, True, 1.5):
            with self.assertRaises(ValueError):
                advance((2, 0), duration)


if __name__ == '__main__':
    unittest.main()
