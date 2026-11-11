from collections import Counter
import unittest

from arithmetic_return_family import Family, exchange
from binary_exchange_inverse import inverse_exchange
from double_one_return import double_one_return, two_zero_phase
from quadratic_five_cell import macro_summary
from snaperz import states, sweep
from test_family_reversal import compositions


def replay(source, duration):
    x, visits, double_hits = source, 0, []
    for time in range(1, duration + 1):
        visits += x[-1] == 1
        x = sweep(x)
        if x[:2] == (1, 1):
            double_hits.append(time)
    return x, visits, double_hits


def prefix_return(source, cap=10000):
    x, visits, head_returns = source, 0, 0
    for elapsed in range(1, cap + 1):
        visits += x[-1] == 1
        x = sweep(x)
        head_returns += x[0] == 1
        if x[:2] == (1, 1) and x[2] >= 2 and x[3] == 1:
            return dict(endpoint=x, elapsed=elapsed, terminal_visits=visits,
                        head_one_returns=head_returns)
    raise TimeoutError('explicit prefix-return audit cap exhausted')


class DoubleOneReturnTests(unittest.TestCase):
    def test_all_small_arbitrary_mass_first_returns(self):
        for width in range(1, 6):
            for mass in range(1, 9):
                for raw in compositions(width, mass - 1):
                    y = (raw[0] + 1,) + raw[1:]
                    result = double_one_return(y)
                    x, visits, hits = replay((1, 1) + y, result['elapsed'])
                    self.assertEqual((x, visits), (result['endpoint'], result['terminal_visits']))
                    self.assertEqual(hits, [result['elapsed']])
                    self.assertEqual(result['elapsed'], sweep(y)[0] + 4)

    def test_normalization_clock_and_observation_coboundaries(self):
        for width in range(1, 9):
            for v in states(width):
                y = exchange(v)
                vnext, clock = Family(3, 1).step(v)
                result = double_one_return(y)
                self.assertEqual(result['reduced'], exchange(vnext))
                self.assertEqual(inverse_exchange(result['reduced']), vnext)
                self.assertEqual(result['elapsed'], clock + vnext[0] - v[0])
                phase, following = two_zero_phase(v), two_zero_phase(vnext)
                x, visits, _ = replay(phase['source'], phase['elapsed'])
                self.assertEqual((x, visits), (phase['endpoint'], phase['terminal_visits']))
                x, visits, _ = replay(phase['source'], clock)
                self.assertEqual(x, following['source'])
                self.assertEqual(visits, result['terminal_visits']
                                 + phase['terminal_visits'] - following['terminal_visits'])

    def test_one_cell_suffix_disproves_unmodified_five_cell_clock(self):
        for a, b, suffix, duration, returns in ((2, 0, 1, 16, 6),
                                               (2, 1, 0, 12, 4),
                                               (3, 0, 0, 6, 2)):
            x = (1, 1, a, 1, b, suffix)
            self.assertIn(x, set(states(6)))
            result = prefix_return(x)
            self.assertEqual((result['endpoint'], result['elapsed'], result['head_one_returns']),
                             (x, duration, returns))
            old = macro_summary(a, b)
            self.assertEqual(old['elapsed'] == duration, (a, b) == (3, 0))

    def test_huge_mass_uses_bounded_work(self):
        big = 2**1000
        for v in ((big,), (big, 0, 0, 7), (1, big, 0, 2), (big, big, big)):
            work = Counter()
            y = exchange(v)
            vnext, clock = Family(3, 1).step(v)
            result = double_one_return(y, work)
            phase = two_zero_phase(v, work)
            self.assertEqual(result['reduced'], exchange(vnext))
            self.assertEqual(result['elapsed'], clock + vnext[0] - v[0])
            self.assertEqual(phase['endpoint'], (1, 1) + y)
            self.assertLessEqual(work['local_gates'], 20 * (len(v) + 2)**2)
            self.assertEqual(result['terminal_parity'], result['terminal_visits'] % 2)

    def test_validation(self):
        for x in ((), (0,), (1, -1), (True,), (1.5,)):
            for function in (double_one_return, two_zero_phase):
                with self.assertRaises(ValueError):
                    function(x)


if __name__ == '__main__':
    unittest.main()
