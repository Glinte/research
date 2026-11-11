import unittest

from local_score_obstruction import sector
from sixteen_section import is_catalan
from snaperz import sweep
from native_delay_line import NativeDelayLine, deficit_site
from native_delay_line_audit import collision_certificate


class NativeDelayTests(unittest.TestCase):
    def test_clock_and_receiver_phases(self):
        for length in range(40):
            line = NativeDelayLine(length)
            states = [line.state_at(t) for t in range(6)]
            self.assertEqual(len(set(states)), 6)
            for t, state in enumerate(states):
                self.assertTrue(is_catalan(state))
                self.assertEqual(sector(state), t % 2)
                self.assertEqual(sweep(state), states[(t+1) % 6])

    def test_all_patterns_through_first_collision(self):
        for length in range(2, 13):
            capacity = NativeDelayLine(length).capacity
            for bits in range(1, 1 << capacity):
                ranks = tuple(a+1 for a in range(capacity) if bits >> a & 1)
                line = NativeDelayLine(length, ranks)
                state = line.state_at(0)
                self.assertTrue(is_catalan(state))
                for time in range(line.first_driver_time+1):
                    self.assertEqual(state, line.state_at(time))
                    self.assertEqual(sector(state), time % 2)
                    self.assertLessEqual(max(state), 5)
                    self.assertEqual(state[-1], 0)
                    if time < line.first_driver_time:
                        state = sweep(state)

    def test_single_deficit_escape_and_adjacent_collision(self):
        for length in range(2, 30):
            capacity = NativeDelayLine(length).capacity
            for rank in range(1, capacity+1):
                line = NativeDelayLine(length, (rank,))
                state = line.state_at(line.first_driver_time)
                for offset in range(1, 5):
                    state = sweep(state)
                    self.assertEqual(max(state) > 5, offset == 4)
                self.assertEqual(state[3], 6)
            if capacity >= 2:
                line = NativeDelayLine(length, (capacity-1, capacity))
                state = line.state_at(line.first_driver_time)
                for _ in range(4):
                    state = sweep(state)
                self.assertEqual(state[3], 4)
                self.assertLessEqual(max(state), 5)

    def test_coordinate_queries_and_symbolic_sizes(self):
        for length in range(2, 20):
            capacity = NativeDelayLine(length).capacity
            for ranks in ((capacity,), (1, capacity)) if capacity > 1 else ((1,),):
                line = NativeDelayLine(length, ranks)
                for time in range(line.first_driver_time+1):
                    self.assertEqual(tuple(line.coordinate(time, i)
                                           for i in range(line.width)), line.state_at(time))
        length = 10**100 + 37
        capacity = NativeDelayLine(length).capacity
        line = NativeDelayLine(length, (capacity-2, capacity))
        time = line.first_driver_time
        self.assertEqual(line.coordinate(time, 3), 3)
        self.assertEqual(line.coordinate(time, 6), 3)
        self.assertEqual(line.coordinate(time, line.width-1), 0)
        self.assertEqual(line.transport_summary()['endpoint_deficit_sites'], (-1, 2))
        self.assertEqual(line.terminal_visits(time), 0)
        self.assertEqual(NativeDelayLine(length).coordinate(10**120+5, 0), 4)
        with self.assertRaises(ValueError):
            line.state_at(time)

    def test_invalid_inputs_and_collision_boundary(self):
        for args in ((-1,), (True,), (1, (1,)), (4, (2, 1)),
                     (4, (1, 1)), (4, (True,))):
            with self.assertRaises(ValueError):
                NativeDelayLine(*args)
        line = NativeDelayLine(4, (2,))
        for time in (-1, True, 13):
            with self.assertRaises(ValueError):
                line.state_at(time)
        with self.assertRaises(ValueError):
            deficit_site(0, 0)
        with self.assertRaises(ValueError):
            line.coordinate(0, line.width)

    def test_all_width_collision_certificate_and_escape_clock(self):
        result = collision_certificate()
        self.assertEqual(result['work']['long_prefix_patterns'], 4096)
        for length in range(2, 13):
            capacity = NativeDelayLine(length).capacity
            for bits in range(1, 1 << capacity):
                ranks = tuple(a+1 for a in range(capacity) if bits >> a & 1)
                line = NativeDelayLine(length, ranks)
                state = line.state_at(line.first_driver_time)
                duration = line.first_cap_five_escape - line.first_driver_time
                for tick in range(1, duration+1):
                    state = sweep(state)
                    self.assertEqual(max(state) > 5, tick == duration)
                result = line.escape_endpoint()
                self.assertEqual(result['state'], state)
                self.assertEqual(result['elapsed_sweeps'], line.first_cap_five_escape)
                self.assertEqual(result['work']['collision_sweeps'], duration)
                self.assertEqual(result['terminal_one_visits'], 0)
        self.assertIsNone(NativeDelayLine(20).first_cap_five_escape)
        with self.assertRaises(ValueError):
            NativeDelayLine(20).escape_endpoint()


if __name__ == '__main__':
    unittest.main()
