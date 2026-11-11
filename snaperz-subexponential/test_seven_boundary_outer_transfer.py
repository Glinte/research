from collections import Counter
import unittest

from five_cell_audit import reference_sweep
from seven_boundary_outer_transfer import certificate, transfer


def replay(source, head_returns):
    state, clock, visits, returns = source, 0, 0, 0
    work = Counter()
    while returns < head_returns:
        if state[0] == state[1] == state[3] == state[6] == 1:
            raise AssertionError('Q visit inside outer transfer')
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        clock += 1
        returns += state[0] == 1
        if clock > 1000000:
            raise AssertionError('ordinary outer-transfer cap')
    return dict(endpoint=state, elapsed=clock, terminal_visits=visits, head_one_returns=returns)


class OuterTransferTests(unittest.TestCase):
    def test_unbounded_rotations_and_composition(self):
        result = certificate()
        self.assertEqual(result['first']['maximum_operations'], 139)
        self.assertEqual(result['second']['maximum_operations'], 15)

    def test_independent_laps_and_complete_passages(self):
        for a in (17, 21, 29):
            for c in (14, 18, 30):
                for d in (27, 31, 39):
                    source, mass = (1, 1, 9, 1, a, c, d), a+c+d+12
                    expected = dict(endpoint=(1, 1, 9, 1, a, c+4, d-4),
                                    elapsed=((mass+8)**2+4)//2, terminal_visits=5*(mass+8)//2,
                                    head_one_returns=4*mass+20)
                    self.assertEqual(replay(source, expected['head_one_returns']), expected)
                    all_laps = transfer(a, c, d)
                    self.assertEqual(replay(source, all_laps['head_one_returns']), all_laps)

    def test_binary_control_and_guards(self):
        a, c, d = 2**1000+17, 2**999+14, 2**998+27
        result = transfer(a, c, d)
        self.assertEqual(result['endpoint'][-1], 23)
        self.assertEqual(sum(result['endpoint']), a+c+d+12)
        repetitions = (d-23)//4
        self.assertEqual(result['elapsed'], repetitions * ((a+c+d+20)**2+4)//2)
        for args in ((13, 14, 27), (17, 10, 27), (17, 14, 23), (18, 14, 27), (True, 14, 27)):
            with self.assertRaises(ValueError):
                transfer(*args)


if __name__ == '__main__':
    unittest.main()
