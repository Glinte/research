import unittest

from particle_pump_completion import PumpLimit
from period21_normal_form import catalogue, build_certificate
from scalar_counter import _advance


class NormalFormTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cat = catalogue()

    def test_counting_threshold_and_exception(self):
        cat = self.cat
        self.assertEqual((cat.count(34), cat.count(55)), (126, 84))
        for n in range(35, 100):
            self.assertEqual(cat.count(n), cat.count(n + 21))
        self.assertEqual(max(cat.count(n) for n in range(100)), 252)
        self.assertEqual(cat.count(29), 252)
        self.assertEqual(cat.count(20 + 21 * 10**100), 0)

    def test_rank_and_power_with_multiple_families(self):
        cat = self.cat
        for width in (0, 1, 14, 22, 29, 34, 55, 80):
            states = set()
            for rank in range(cat.count(width)):
                point = cat.unrank(width, rank)
                source = cat.materialize(point)
                self.assertNotIn(source, states)
                states.add(source)
                current, visits = list(source), 0
                for _ in range(47):
                    _advance(current)
                    visits += current[-1] if current else 0
                result = cat.power(point, 47)
                self.assertEqual(cat.materialize(result['endpoint']), tuple(current))
                self.assertEqual(result['terminal_visits'], visits)

    def test_completion_of_every_context(self):
        cat = self.cat
        self.assertEqual((len(cat.head), len(cat.block), len(cat.tails)), (10, 21, 92))
        for i in range(92):
            point = cat.point('pump', i, 1, 8)
            state = list(cat.materialize(point))
            marker, elapsed, visits = len(state), 0, 0
            while marker and elapsed < 21 * len(state):
                _advance(state)
                elapsed += 1
                visits += state[-1]
                marker -= int(state[marker - 1] > 0)
            self.assertEqual(marker, 0)
            result = cat.completion(point)
            self.assertEqual(result['elapsed'], elapsed)
            self.assertEqual(result['terminal_visits'], visits)
            self.assertEqual(cat.materialize(result['endpoint']), tuple(state))

    def test_huge_width_and_explicit_decode_cap(self):
        cat = self.cat
        width = 14 + 21 * 10**100
        self.assertEqual(cat.count(width), 42)
        for rank in (0, 20, 21, 41):
            point = cat.unrank(width, rank)
            result = cat.completion(point)
            self.assertEqual(cat.width(result['endpoint']), width)
            self.assertEqual(result['work']['affine_clock_terms'], 3)
            for i in (0, 9, width - 10, width - 1):
                self.assertGreaterEqual(cat.coordinate(point, i), 0)
            with self.assertRaises(PumpLimit):
                cat.materialize(point)

    def test_affine_clock_against_general_weighted_compiler(self):
        cat = self.cat
        self.assertEqual((cat.reset_phase, cat.loop_clock, cat.head_clock), (8, 63, 26))
        for i, pump in enumerate(cat.pumps):
            for k in (0, 1, 10**100):
                for phase in range(21):
                    actual = cat.completion(cat.point('pump', i, k, phase))
                    expected = pump.completion(pump.point(k, phase))
                    self.assertEqual(actual['elapsed'], expected['elapsed'])
                    self.assertEqual(actual['terminal_visits'], expected['terminal_visits'])
                    self.assertEqual(actual['endpoint'].phase, expected['endpoint'].phase)
                    self.assertEqual(actual['endpoint'].phase, 13)

    def test_boundaries_and_incomplete_graph(self):
        cat = self.cat
        self.assertEqual(cat.materialize(cat.unrank(0, 0)), ())
        self.assertEqual(cat.materialize(cat.unrank(1, 0)), (1,))
        self.assertEqual(cat.completion(cat.unrank(1, 0))['elapsed'], 1)
        with self.assertRaises(ValueError):
            cat.unrank(2, 0)
        with self.assertRaises(ValueError):
            cat.unrank(29, 252)
        with self.assertRaises(ValueError):
            cat.point('finite', 1, 1)
        with self.assertRaises(ValueError):
            cat.count(-1)
        with self.assertRaises(ValueError):
            build_certificate({'status': 'work_budget'})


if __name__ == '__main__':
    unittest.main()
