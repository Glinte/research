from itertools import product
import unittest

from color_floor_profiles import factor_words, join_words
from color_one_barrier import color_one
from cubic_boolean_invariants import second_color
from erasure_profiles import ProfileLimit
from local_score_obstruction import good_pair, sector
from scalar_counter import _advance
from six_cell_certificate import construct
from six_cell_floor import PATTERNS, SixCellFloorEngine, category, six_cell_color
from snaperz import states, sweep
from test_erasure_profiles import reference_profile


def native_prefix(word):
    if word[0] % 2:
        return (all(good_pair(word[i], word[i + 1]) for i in range(0, len(word) - 1, 2))
                and (len(word) % 2 == 0 or word[-1] == 0 or word[-1] % 2 == 1))
    return (word[0] > 0
            and all(good_pair(word[i], word[i + 1]) for i in range(1, len(word) - 1, 2))
            and (len(word) % 2 == 1 or word[-1] == 0 or word[-1] % 2 == 1))


class SixCellFloorTests(unittest.TestCase):
    def test_independent_graph_and_honest_caps(self):
        result = construct()
        self.assertEqual(result['strongly_connected_vertices'], 114)
        self.assertEqual(result['work']['scalar_sweeps'], 1405)
        self.assertEqual(result['minimum_prefix_heights'], (0, 2, 3, 3, 5, 5))
        for options in (dict(node_cap=1), dict(trial_cap=1)):
            with self.assertRaises(RuntimeError):
                construct(**options)

    def test_complete_abstract_closure_certificate(self):
        checks = 0
        self.assertEqual(len(PATTERNS), 114)
        for key in PATTERNS:
            self.assertTrue(color_one(key))
            self.assertEqual(second_color(key), 1)
            self.assertGreaterEqual(sum(key[:5]) - 5, 5)
            self.assertGreaterEqual(sum(key) - 6, 5)
            for source in product(*((a, a + 2) if a >= 5 else (a,) for a in key)):
                for b in range(9):
                    if not native_prefix(source + (b,)):
                        continue
                    after = sweep(source + (b,))[:6]
                    self.assertTrue(native_prefix(after))
                    self.assertIn(tuple(map(category, after)), PATTERNS)
                    checks += 1
        self.assertEqual(checks, 1405)

    def test_complete_small_native_domain(self):
        positive = 0
        engine = SixCellFloorEngine()
        for n in range(2, 13, 2):
            for source in states(n):
                if sector(source) is None:
                    continue
                after = list(source)
                _advance(after)
                self.assertEqual(six_cell_color(source), six_cell_color(tuple(after)))
                if not six_cell_color(source):
                    continue
                positive += 1
                plan = engine._plan(source)
                self.assertEqual(plan.kappa, 5)
                words = factor_words(source, plan)
                self.assertEqual(join_words(words, plan), source)
                outputs = []
                for word in words:
                    current = list(word)
                    _advance(current)
                    outputs.append(tuple(current))
                self.assertEqual(join_words(tuple(outputs), plan), tuple(after))
                self.assertEqual(engine._plan(tuple(after)), plan)
        self.assertGreater(positive, 0)

    def test_actual_split_profiles_and_large_values(self):
        source = (3,3,3,1,0,2,0,4,5,1,1,1,0,0,0,0,0,0,0,0,0,2,0,0,0,0)
        for cache in (False, True):
            engine = SixCellFloorEngine(power_cache=cache)
            plan = engine._plan(source)
            self.assertEqual(plan.widths(26), (24, 0, 2, 0, 0, 0))
            for horizon in (0, 1, 31, 435):
                result = engine.power(source, horizon)
                self.assertEqual((result.state, result.visits, result.events),
                                 reference_profile(source, horizon))
        for key in PATTERNS:
            word = tuple(a + 2000 if a >= 5 else a for a in key)
            for b in (1000, 1001):
                if native_prefix(word + (b,)):
                    after = sweep(word + (b,))[:6]
                    self.assertTrue(six_cell_color(after))

    def test_caps_and_old_color_independence(self):
        positive = (3,3,3,1,0,2) + (0,) * 6
        negative = (1,3,3,1,0,0,0,0,1,1,1,1)
        for source in (positive, negative):
            self.assertEqual(sector(source), 0)
            self.assertTrue(color_one(source))
            self.assertEqual(second_color(source), 1)
        self.assertTrue(six_cell_color(positive))
        self.assertFalse(six_cell_color(negative))
        current = list(positive)
        for t in range(1, 21):
            _advance(current)
            self.assertEqual(tuple(current) == positive, t == 20)
        source = positive + (1,1)
        for options in (dict(sweep_cap=0), dict(operation_cap=100), dict(record_cap=0)):
            engine = SixCellFloorEngine(**options)
            with self.assertRaises(ProfileLimit):
                engine.power(source, 435)
            self.assertEqual(engine.depth, 0)
            self.assertEqual(engine.active_records, 0)


if __name__ == '__main__':
    unittest.main()
