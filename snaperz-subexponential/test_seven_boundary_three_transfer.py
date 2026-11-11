from collections import Counter
import unittest

from five_cell_audit import reference_sweep
from seven_boundary_three_transfer import transfer, verify_certificate


def replay(source, head_returns):
    state, elapsed, visits, returns = source, 0, 0, 0
    work = Counter()
    while returns < head_returns:
        if state[0] == state[1] == state[3] == state[6] == 1:
            raise AssertionError('unproved Q visit inside the transfer')
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        if elapsed > 100000:
            raise AssertionError('ordinary transfer replay cap')
    return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)


class ThreeTransferTests(unittest.TestCase):
    def test_unbounded_certificate(self):
        result = verify_certificate()
        self.assertEqual((result['final_boxes'], result['head_one_returns'], result['terminal_visits']), (3, 16, 15))

    def test_independent_primitive_and_repeated_transfers(self):
        for u in (7, 8, 12):
            for a in (10, 11, 12, 23):
                for c in (12, 13, 25):
                    source, mass = (1, 1, u, 2, 2, a, c), u + a + c + 6
                    expected = dict(endpoint=(1, 1, u+3, 2, 2, a-3, c), elapsed=2*mass+21,
                                    terminal_visits=15, head_one_returns=16)
                    self.assertEqual(replay(source, 16), expected)
        for u in (7, 11):
            for a in range(10, 81):
                for c in (12, 17):
                    expected = transfer(u, a, c)
                    self.assertEqual(replay((1, 1, u, 2, 2, a, c), expected['head_one_returns']), expected)

    def test_binary_control_and_guards(self):
        u, a, c = 2**999+7, 2**1000+17, 2**997+12
        result = transfer(u, a, c)
        self.assertIn(result['endpoint'][5], (7, 8, 9))
        self.assertEqual(sum(result['endpoint']), u+a+c+6)
        self.assertEqual(result['elapsed'], (a-7)//3 * (2*u+2*a+2*c+33))
        for args in ((6, 10, 12), (7, 9, 12), (7, 10, 11), (True, 10, 12)):
            with self.assertRaises(ValueError):
                transfer(*args)


if __name__ == '__main__':
    unittest.main()
