from collections import Counter
import unittest

from arithmetic_return_family import exchange
from binary_exchange_inverse import inverse_exchange
from binary_mass_retiming import retiming_word_fast
from return_program_search import undo_exchange
from test_family_reversal import compositions


class BinaryExchangeInverseTests(unittest.TestCase):
    def test_every_small_positive_head_word_both_compositions(self):
        for width in range(1, 7):
            for mass in range(1, 13):
                for raw in compositions(width, mass - 1):
                    x = (raw[0] + 1,) + raw[1:]
                    work = Counter()
                    y = inverse_exchange(x, work)
                    self.assertEqual(exchange(y), x)
                    self.assertEqual(inverse_exchange(exchange(x)), x)
                    self.assertEqual(y, undo_exchange(x)[0])
                    self.assertEqual(work['inverse_injection_sweeps'], min(y[0], width - 1))
                    self.assertEqual(work['inverse_exchange_gates'],
                                     min(y[0], width - 1) * (width - 1))

    def test_binary_mass_and_independent_duality_factorization(self):
        big = 2**1000
        for x in ((big,), (big, 0, 1, big + 3), (1, big, 0, 7, 0),
                  (big + 1, 2, big + 3, big), (1,) * 30 + (big,)):
            work = Counter()
            y = inverse_exchange(x, work)
            self.assertEqual(exchange(y), x)
            self.assertEqual(inverse_exchange(exchange(x)), x)
            d = retiming_word_fast(x)
            self.assertEqual(y, d[:1] + retiming_word_fast(d[1:]))
            self.assertLessEqual(work['inverse_exchange_gates'], (len(x) - 1)**2)
            if all(x):
                self.assertEqual(work['omitted_inverse_injections'], x[-1])

    def test_validation(self):
        for x in ((), (0,), (0, 1), (True,), (1, -1), (1.5,)):
            with self.assertRaises(ValueError):
                inverse_exchange(x)


if __name__ == '__main__':
    unittest.main()
