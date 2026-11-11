import unittest

from prime_completion_counter import balanced_prefixes, count_prime_cycle, find_prime
from scalar_counter import _advance
from snaperz import states


def scalar_orbit(source):
    state = list(source)
    period = visits = 0
    while True:
        _advance(state)
        period += 1
        visits += state[-1]
        if tuple(state) == tuple(source):
            return period, visits


class PrimeCompletionTests(unittest.TestCase):
    def test_all_small_prime_sources(self):
        for width in range(1, 9):
            for state in states(width):
                if len(balanced_prefixes(state)) != 1:
                    continue
                period, visits = scalar_orbit(state)
                result = count_prime_cycle(state, 2 * period)
                if visits:
                    self.assertEqual(result['status'], 'complete')
                    self.assertEqual((result['period'], result['terminal_visits']),
                                     (period, visits))
                    self.assertEqual(result['work']['sweeps'], period + result['seed']['clock'])
                else:
                    self.assertEqual(result['status'], 'sweep_cap')
                    self.assertNotIn('period', result)

    def test_noncanonical_prime_and_silent_prime(self):
        prime = (4, 0, 0, 1, 0)
        result = count_prime_cycle(prime, 30, retain_jumps=True)
        self.assertEqual(result['period'], 11)
        self.assertEqual(result['completed_cycle_jumps'], 1)
        self.assertNotIn('pulses', result)
        silent = count_prime_cycle((2, 2, 0, 0), 30)
        self.assertEqual(silent['status'], 'sweep_cap')
        self.assertNotIn('period', silent)

    def test_prime_search_and_no_prime_cycle(self):
        result = find_prime((1, 1, 2, 1, 0), 11)
        self.assertEqual(result['status'], 'prime')
        self.assertEqual(balanced_prefixes(result['state']), (5,))
        foreign = find_prime((3, 0, 0, 2, 0), 5)
        self.assertEqual(foreign['status'], 'no_prime_on_cycle')
        self.assertEqual(foreign['elapsed_sweeps'], 5)
        self.assertEqual(foreign['work']['gates'], 20)
        self.assertEqual(find_prime((1, 1, 2, 1, 0), 0)['status'], 'sweep_cap')
        self.assertEqual(find_prime((4, 0, 0, 1, 0), 0)['status'], 'prime')

    def test_caps_and_validation(self):
        for cap in (0, 1, 2):
            result = count_prime_cycle((2, 0), cap)
            self.assertEqual(result['status'], 'sweep_cap')
            self.assertNotIn('period', result)
        self.assertEqual(count_prime_cycle((2, 0), 4)['period'], 2)
        for state in ((), (0, 2), (1, 1), (3, 0, 0, 2, 0)):
            with self.assertRaises(ValueError):
                count_prime_cycle(state)
        with self.assertRaises(ValueError):
            find_prime((2, 0), -1)
        with self.assertRaises(ValueError):
            count_prime_cycle((2, 0), retain_jumps=1)


if __name__ == '__main__':
    unittest.main()
