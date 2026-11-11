import random
import unittest

from particle_pump_completion import ParticlePump, PumpLimit, iterate_weighted
from period21_erodible import certificate, erasure_clock, history
from scalar_counter import _advance


class PumpCompletionTests(unittest.TestCase):
    def setUp(self):
        data = certificate()
        self.pump = ParticlePump(data['head'], data['block'])

    def test_complete_query_against_independent_markers(self):
        for k in (0, 1, 2, 5):
            for phase, source in enumerate(history(k)):
                point = self.pump.point(k, phase)
                result = self.pump.completion(point)
                state, marker, visits, elapsed = list(source), len(source), 0, 0
                while marker and elapsed < 10000:
                    _advance(state)
                    elapsed += 1
                    visits += state[-1]
                    marker -= int(state[marker - 1] > 0)
                self.assertEqual(marker, 0)
                self.assertEqual(elapsed, result['elapsed'])
                self.assertEqual(elapsed, erasure_clock(k, phase))
                self.assertEqual(visits, result['terminal_visits'])
                self.assertEqual(tuple(state), self.pump.materialize(result['endpoint']))
                self.assertEqual(result['terminal_parity'], visits % 2)

    def test_powers_and_random_access(self):
        for k in (0, 1, 3):
            for phase in range(21):
                point = self.pump.point(k, phase)
                source = self.pump.materialize(point)
                self.assertEqual(tuple(self.pump.coordinate(point, i) for i in range(len(source))), source)
                for elapsed in (0, 1, 20, 21, 47):
                    state, visits = list(source), 0
                    for _ in range(elapsed):
                        _advance(state)
                        visits += state[-1]
                    result = self.pump.power(point, elapsed)
                    self.assertEqual(tuple(state), self.pump.materialize(result['endpoint']))
                    self.assertEqual(visits, result['terminal_visits'])

    def test_huge_parameter_without_expansion(self):
        k = 10**100
        point = self.pump.point(k, 16)
        result = self.pump.completion(point)
        self.assertEqual(result['endpoint'], point)
        self.assertEqual(result['elapsed'], 63 * k + 42)
        self.assertEqual(result['terminal_visits'], 18 * k + 12)
        self.assertLessEqual(result['work']['weighted_transitions'], 42)
        for offset in range(1, 15):
            self.assertEqual(self.pump.coordinate(point, self.pump.width(point) - offset),
                             self.pump.coordinate(self.pump.point(3, 16), 77 - offset))
        with self.assertRaises(PumpLimit):
            self.pump.materialize(point)

    def test_different_head_and_loop_lengths(self):
        data = certificate()
        pump = ParticlePump(data['head'] + data['block'] * 2, data['block'] * 3)
        for k in (0, 1, 10**30):
            for phase in range(21):
                actual = pump.completion(pump.point(k, phase))
                expected = self.pump.completion(self.pump.point(2 + 3 * k, phase))
                self.assertEqual(actual['elapsed'], expected['elapsed'])
                self.assertEqual(actual['terminal_visits'], expected['terminal_visits'])
                if k < 2:
                    self.assertEqual(pump.materialize(actual['endpoint']),
                                     self.pump.materialize(expected['endpoint']))

    def test_interior_loop_with_a_required_right_context(self):
        data = certificate()
        forced_boundary_seen = False
        for split in (1, 4, 10, 20):
            head = data['head'] + data['block'][:split]
            block = data['block'][split:] + data['block'][:split]
            tail = data['block'][split:]
            forced_boundary_seen |= 1 in head[-1][1]
            pump = ParticlePump(head, block, tail=tail)
            for k in (0, 1, 10**30):
                for phase in range(21):
                    point = pump.point(k, phase)
                    result = pump.completion(point)
                    expected = self.pump.completion(self.pump.point(k + 1, phase))
                    self.assertEqual(result['elapsed'], expected['elapsed'])
                    self.assertEqual(result['terminal_visits'], expected['terminal_visits'])
                    self.assertEqual(result['endpoint'].phase, expected['endpoint'].phase)
                    if k < 2:
                        self.assertEqual(pump.materialize(result['endpoint']),
                                         self.pump.materialize(expected['endpoint']))
        self.assertTrue(forced_boundary_seen)

    def test_weighted_transients_cycles_and_zero_steps(self):
        randomizer = random.Random(21)
        for p in range(1, 15):
            successor = tuple(randomizer.randrange(p) for _ in range(p))
            weights = tuple(randomizer.randrange(20) for _ in range(p))
            for start in range(p):
                for count in (0, 1, 3, 1000):
                    phase, elapsed = start, 0
                    for _ in range(count):
                        elapsed += weights[phase]
                        phase = successor[phase]
                    actual, total, reads = iterate_weighted(successor, weights, count, start)
                    self.assertEqual((actual, total), (phase, elapsed))
                    self.assertLessEqual(reads, 2 * p)

    def test_malformed_certificate_and_caps(self):
        data = certificate()
        with self.assertRaises(PumpLimit):
            ParticlePump(data['head'], data['block'], max_work=1)
        bad = list(data['block'])
        h, q = bad[-1]
        bad[-1] = (h, (1,) * 21)
        with self.assertRaises(ValueError):
            ParticlePump(data['head'], bad)
        with self.assertRaises(ValueError):
            self.pump.point(-1)


if __name__ == '__main__':
    unittest.main()
