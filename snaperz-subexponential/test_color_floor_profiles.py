import unittest

from color_floor_profiles import (ColorFloorEngine, factor_words, floor_plan,
                                 join_words, count_with_color_floors)
from completion_from_code import catalan
from erasure_profiles import ProfileLimit, Shield
from local_score_obstruction import sector
from scalar_counter import _advance
from snaperz import states
from test_erasure_profiles import reference_code, reference_profile


class ColorFloorTests(unittest.TestCase):
    def test_complete_small_factor_domain(self):
        levels = set()
        split_levels = set()
        for n in range(1, 11):
            for source in states(n):
                plan = floor_plan(source)
                if plan is None:
                    continue
                levels.add(plan.kappa)
                words = factor_words(source, plan)
                self.assertEqual(join_words(words, plan), source)
                self.assertEqual(sum(map(len, words)), n)
                if len(words[0]) < n:
                    split_levels.add(plan.kappa)
                after = list(source)
                _advance(after)
                outputs = []
                for word in words:
                    self.assertEqual(catalan(word, allow_empty=True), word)
                    if word:
                        self.assertIn(sector(word), (0, 1))
                    output = list(word)
                    _advance(output)
                    outputs.append(tuple(output))
                self.assertEqual(join_words(tuple(outputs), plan), tuple(after))
                self.assertEqual(floor_plan(tuple(after)), plan)
                self.assertEqual(outputs[0][-1], 0)
                self.assertEqual(reference_code(source[:plan.shield])[0], ())
        self.assertEqual(levels, {1, 2, 3})
        self.assertEqual(split_levels, {1, 2, 3})

    def test_all_small_codes_and_powers(self):
        for rule in ('largest', 'balanced'):
            for cache in (False, True):
                engine = ColorFloorEngine(cut_rule=rule, power_cache=cache)
                for n in range(1, 9):
                    for source in states(n):
                        code = engine.code(source)
                        events, residual = reference_code(source)
                        if isinstance(code, Shield):
                            self.assertTrue(residual)
                            emitted, tail = reference_code(source[:code.width])
                            self.assertFalse(emitted)
                            self.assertEqual(len(tail), code.width)
                        else:
                            self.assertFalse(residual)
                            self.assertEqual(code.events[n], events)
                        for horizon in (0, 1, 7, 31):
                            result = engine.power(source, horizon)
                            self.assertEqual((result.state, result.visits, result.events),
                                             reference_profile(source, horizon))
                self.assertGreater(engine.work['floor_code_certificates'], 0)
                self.assertGreater(engine.work['floor_split_answers'], 0)
                self.assertEqual(engine.depth, 0)
                self.assertEqual(engine.active_records, 0)

    def test_small_markers_on_a_silent_eta_prefix(self):
        source = (1,1,3,1,0,0,2,0)
        plan = floor_plan(source)
        self.assertEqual(plan.kappa, 1)
        self.assertEqual(plan.cuts, (6,))
        engine = ColorFloorEngine()
        for horizon in range(5):
            result = engine.power(source, horizon)
            self.assertEqual((result.state, result.visits, result.events),
                             reference_profile(source, horizon))

    def test_caps_and_counter_controls(self):
        source = (1,3,3,1,0,0,2,0,0,0)
        self.assertEqual(floor_plan(source).kappa, 3)
        for options in (dict(sweep_cap=0), dict(operation_cap=100), dict(record_cap=0)):
            engine = ColorFloorEngine(**options)
            with self.assertRaises(ProfileLimit):
                engine.power(source, 435)
            self.assertEqual(engine.depth, 0)
            self.assertEqual(engine.active_records, 0)
        for n in range(1, 21):
            result = count_with_color_floors(n)
            self.assertEqual(result['status'], 'complete')
            root = (n,) + (0,) * (n - 1)
            state, period, visits = list(root), 0, 0
            while True:
                _advance(state)
                period += 1
                visits += state[-1]
                if tuple(state) == root:
                    break
            self.assertEqual((result['period'], result['terminal_visits']), (period, visits))


if __name__ == '__main__':
    unittest.main()
