import unittest

from arithmetic_return_family import exchange
from exchange_embedding import (
    PREFIXES, embed, literal_exchange_step, literal_period,
    ordinary_power_via_exchange, recover_count, strip,
)
from snaperz import reference_count, states, sweep


class ExchangeEmbeddingTests(unittest.TestCase):
    def test_fixed_prefix_injection_certificates(self):
        expected = {
            2: ((2, 0, 0), (2, 1, 0)),
            3: ((3, 0, 1, 0, 0, 0), (3, 2, 0, 0, 0, 0), (3, 2, 1, 0, 0, 0)),
        }
        for stride, prefix in PREFIXES.items():
            current = (0,) + prefix[1:]
            for after in expected[stride]:
                current = sweep((current[0] + 1,) + current[1:])
                self.assertEqual(current, after)
                self.assertEqual(current[-1], 0)
            self.assertEqual(current, prefix)

    def test_all_small_endpoints_and_complete_terminal_traces(self):
        for n in range(8):
            for source in states(n):
                for stride in PREFIXES:
                    lifted = embed(source, stride)
                    endpoint, trace = literal_exchange_step(lifted, stride)
                    self.assertEqual(endpoint, exchange(lifted))
                    expected, expected_trace = source, []
                    for _ in range(stride):
                        expected_trace.append(expected[-1] if expected else 0)
                        expected = sweep(expected)
                    self.assertEqual(endpoint, embed(expected, stride))
                    self.assertEqual(trace, tuple(expected_trace))

    def test_power_reduction_uses_one_supplied_oracle_call(self):
        def oracle(state, count):
            invocations.append(count)
            for _ in range(count):
                state = exchange(state)
            return state
        for source in states(3):
            expected = source
            for exponent in range(41):
                invocations = []
                self.assertEqual(ordinary_power_via_exchange(source, exponent, oracle), expected)
                self.assertEqual(invocations, [exponent // 2])
                expected = sweep(expected)

    def test_period_lcm_and_odd_stride_parity_recover_complete_counts(self):
        for n in range(1, 19):
            two, three = (literal_period(n, stride) for stride in (2, 3))
            self.assertEqual(two['status'], 'complete')
            self.assertEqual(three['status'], 'complete')
            self.assertEqual(recover_count(n, two['period'], three['period'], three['terminal_parity']),
                             reference_count(n))
            for row in (two, three):
                self.assertEqual(row['injection_sweeps'], row['stride'] * row['period'])
                self.assertEqual(row['local_gates'], row['injection_sweeps'] * (row['exchange_width'] - 1))

    def test_caps_and_validation(self):
        self.assertEqual(literal_period(3, 2, max_calls=1)['status'], 'call_budget')
        for state in ((0, 2), (1, 0), (-1, 3)):
            with self.assertRaises(ValueError):
                embed(state, 2)
        with self.assertRaises(ValueError):
            strip((1, 1, 1), 2)
        with self.assertRaises(ValueError):
            recover_count(4, 2, 2, 0)
        with self.assertRaises(ValueError):
            ordinary_power_via_exchange((1,), -1, None)


if __name__ == '__main__':
    unittest.main()
