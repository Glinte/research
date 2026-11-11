import unittest

from bounded_three import shield_block
from snaperz import states, sweep
from wave_suffix_return import PacketState, LiteralTailPowers, round_trip
from packet_return_counter import packet_return, count_packet_cycle, controller_size


def source_cycle(state):
    root = x = state.materialize()
    period, visits = 0, 0
    while not period or x != root:
        visits += x[-1]
        x = sweep(x)
        period += 1
    return period, visits


class PacketReturnTests(unittest.TestCase):
    def test_first_return_and_observable(self):
        for m in range(1, 8):
            k = max(4, m+2)
            base = shield_block(k)
            count = 0
            for root in states(m+1):
                if root[0] < 2:
                    continue
                initial = PacketState(k, root[0]-1, root[1:])
                result = packet_return(initial)
                x, visits = initial.materialize(), 0
                for t in range(1, result['elapsed']+1):
                    visits += x[-1]
                    x = sweep(x)
                    in_section = x[0] >= 3 and x[1:k] == base[1:]
                    self.assertEqual(in_section, t == result['elapsed'], (k, initial, t))
                self.assertEqual(x, result['endpoint'].materialize())
                self.assertEqual(visits, result['terminal_visits'])
                self.assertLessEqual(result['endpoint'].packet, m)
                count += 1
            self.assertEqual(count, controller_size(m))

    def test_single_packet_agrees_with_previous_rule(self):
        for k in (4, 5, 9, 20):
            for m in range(1, 7):
                for balanced in states(m):
                    z = (balanced[0]-1,)+balanced[1:]
                    old = round_trip(k, z)
                    new = packet_return(PacketState(k, 1, z))
                    for field in ('endpoint', 'elapsed', 'terminal_visits', 'terminal_parity'):
                        self.assertEqual(new[field], old[field])

    def test_full_primitive_cycles(self):
        for m in range(1, 6):
            for k in (max(4, m+2), m+7):
                for root in states(m+1):
                    if root[0] < 2:
                        continue
                    initial = PacketState(k, root[0]-1, root[1:])
                    result = count_packet_cycle(initial)
                    period, visits = source_cycle(initial)
                    self.assertEqual(result['status'], 'complete')
                    self.assertEqual(result['period'], period)
                    self.assertEqual(result['terminal_visits'], visits)
                    self.assertEqual(result['terminal_parity'], visits % 2)
                    self.assertLessEqual(result['returns'], controller_size(m))
                    self.assertEqual(result['source_sweeps'], 0)

    def test_two_packet_cycle_formula(self):
        for k in (4, 5, 13, 1000, 10**100+7):
            result = count_packet_cycle(PacketState(k, 1, (1, 0)))
            self.assertEqual(result['status'], 'complete')
            self.assertEqual(result['period'], 6*k-9)
            self.assertEqual(result['returns'], 2)
            self.assertEqual(result['terminal_visits'], 0)
            self.assertLessEqual(result['tail_work']['sweeps'], 7)

    def test_mass_and_boundary_cases(self):
        # Long-tail single returns are valid without the stronger closure promise.
        initial = PacketState(4, 1, (6, 0, 0, 0, 0, 0, 0))
        result = packet_return(initial)
        self.assertEqual(result['endpoint'].width, initial.width)
        with self.assertRaises(ValueError):
            count_packet_cycle(initial)
        with self.assertRaises(ValueError):
            packet_return(PacketState(4, 3, (0, 0, 0)))

    def test_three_packet_parity_formula(self):
        for k in tuple(range(5, 33))+(10**100+7, 10**100+8):
            result = count_packet_cycle(PacketState(k, 3, (0, 0, 0)))
            self.assertEqual(result['status'], 'complete')
            self.assertEqual(result['period'], 6*k-8 if k % 2 else 12*k-17)
            self.assertEqual(result['returns'], 2 if k % 2 else 4)
            self.assertEqual(result['terminal_visits'], 0)

    def test_budgets_and_validation(self):
        initial = PacketState(8, 1, (1, 0))
        result = count_packet_cycle(initial, max_returns=1)
        self.assertEqual(result['status'], 'return_budget')
        self.assertIsNone(result['period'])
        self.assertIsNone(result['terminal_visits'])
        result = count_packet_cycle(initial, max_tail_sweeps=0)
        self.assertEqual(result['status'], 'tail_budget')
        self.assertIsNone(result['period'])
        self.assertEqual(result['returns'], 0)
        for m in (0, True, 1.5):
            with self.assertRaises(ValueError):
                controller_size(m)
        with self.assertRaises(ValueError):
            count_packet_cycle(initial, max_returns=-1)


if __name__ == '__main__':
    unittest.main()
