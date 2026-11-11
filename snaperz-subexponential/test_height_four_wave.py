from collections import Counter
from itertools import accumulate
import unittest

from arithmetic_return_family import inverse_sweep
from bounded_four_wave import wave_state
from height_three_collision import (build_certificate as exit_certificate, first_exit,
                                    query as exit_query, _verify_cones, transport_graph)
from height_four_wave import advance, build_certificate, packet_query, primitive_period, query
from packet_return_counter import count_packet_cycle
from snaperz import sweep
from wave_suffix_return import PacketState


class HeightFourWaveTests(unittest.TestCase):
    def test_finite_certificates_and_corruption(self):
        self.assertEqual(exit_certificate()['collision']['cones'], 51)
        report = build_certificate()
        self.assertEqual([v['transport']['cones'] for v in report.values()],
                         [198, 68, 58, 68, 159, 68, 61, 30])
        graph = transport_graph()
        graph['Z', 0] = tuple(((a, b + 1), end)
                              for (a, b), end in graph['Z', 0])
        with self.assertRaises(AssertionError):
            _verify_cones(graph, 6, 3, 3, {('W', 3), ('W', 4)})

    def test_complete_cycles_and_every_phase(self):
        for k in range(2, 25):
            root = x = query(k, 0).materialize()
            first_four, marked = None, []
            for t in range(primitive_period(k)):
                self.assertEqual(query(k, t).materialize(), x, (k, t))
                heights = tuple(accumulate(a - 1 for a in x))
                self.assertEqual(heights[-2:], (1, 0))
                self.assertLessEqual(max(heights), 4)
                if max(heights) == 4 and first_four is None:
                    first_four = t
                if heights[:3] == (3, 2, 2):
                    marked.append(t)
                if t <= first_exit(k):
                    self.assertEqual(exit_query(k, t).materialize(), x)
                x = inverse_sweep(x)
                if t + 1 < primitive_period(k):
                    self.assertNotEqual(x, root)
            self.assertEqual(x, root)
            self.assertEqual(marked, [0])
            self.assertEqual(first_four, first_exit(k))

    def test_one_height_defect_and_forward_direction(self):
        for k in range(2, 31):
            n = 3 * k + 2
            wave = tuple(accumulate(a - 1 for a in wave_state(n, -1)))
            actual = tuple(query(k, 0).height(i) for i in range(n))
            self.assertEqual([(i, a - b) for i, (a, b) in enumerate(zip(actual, wave))
                              if a != b], [(n - 3, -1)])
            for t in (0, 1, 6*k-1, 9*k, primitive_period(k)-1):
                x = query(k, t).materialize()
                self.assertEqual(sweep(x), query(k, t - 1).materialize())
                ring = inverse_sweep(x * 3)[n:2*n]
                self.assertEqual(ring, query(k, t + 1).materialize())

    def test_binary_width_and_time_without_materialization(self):
        k = 2**1000 + 37
        p, n = primitive_period(k), 3*k + 2
        work = Counter()
        times = (0, 6*k-7, 6*k-6, 6*k-1, 6*k, 9*k-6, 9*k,
                 15*k-12, 15*k-6, p-3, p-1, 10**1000+29)
        for t in times:
            before, after = query(k, t), query(k, t + 1)
            self.assertEqual(before.width, n)
            for i in (0, 1, 2, n//2, n-5, n-2, n-1):
                a, b, c = (before.height(i+j, work) for j in (-1, 0, 1))
                expected = b if a == b+1 else a if b == c+1 else b+1
                self.assertEqual(after.height(i, work), expected, (t, i))
            self.assertEqual(before.occupancy(n-1, work), 0)
            self.assertEqual(query(k, t + p), before)
        self.assertLessEqual(work['local_height_updates'], 25*work['height_queries'])
        answer = advance(k, 19, 10**1000+29)
        self.assertEqual(answer['endpoint'], query(k, 19+10**1000+29))
        self.assertEqual(answer['terminal_one_visits'], 0)
        self.assertEqual(answer['source_sweeps'], 0)

    def test_packet_identification_and_variable_height_extension(self):
        for k in range(2, 31):
            packet = PacketState(3*k, 1, (1, 0))
            self.assertEqual(sweep(query(k, 0).materialize()), packet.materialize())
            self.assertEqual(packet_query(3*k, 0).materialize(), packet.materialize())
            old = count_packet_cycle(packet)
            self.assertEqual(old['status'], 'complete')
            self.assertEqual(old['returns'], 2)
            self.assertEqual(old['period'], primitive_period(k))
            x = packet.materialize()
            for t in range(20):
                self.assertEqual(packet_query(3*k, t).materialize(), x)
                x = sweep(x)
            for extra in range(7):
                original = query(k, 0).materialize()
                raised = (original[0]+extra,) + original[1:] + (0,)*extra
                target = PacketState(3*k, extra+1, (1,) + (0,)*(extra+1))
                self.assertEqual(sweep(raised), target.materialize())
        for b in (0, 3, 4, 7, True):
            with self.assertRaises(ValueError):
                packet_query(b, 0)

    def test_minimal_parameter_and_input_validation(self):
        self.assertEqual(primitive_period(2), 27)
        for k in (True, 0, 1, -2, 2.5):
            with self.assertRaises(ValueError):
                primitive_period(k)
        for t in (True, 1.5):
            with self.assertRaises(ValueError):
                query(2, t)
        with self.assertRaises(ValueError):
            exit_query(2, first_exit(2)+1)
        with self.assertRaises(ValueError):
            advance(2, 0, -1)


if __name__ == '__main__':
    unittest.main()
