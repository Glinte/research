import unittest

from color_one_barrier import barrier_cut, color_one
from completion_from_code import catalan
from erasure_profiles import ProfileLimit
from local_score_obstruction import sector
from scalar_counter import _advance
from snaperz import states
from surplus_profiles import SurplusProfileEngine, count_with_surplus_profiles, surplus_cut
from test_erasure_profiles import reference_profile


class SurplusProfileTests(unittest.TestCase):
    def test_complete_small_split_domain(self):
        hits = 0
        for n in range(1, 11):
            for source in states(n):
                cut = surplus_cut(source)
                if cut is None:
                    continue
                hits += 1
                left, right = source[:cut] + (0,), source[cut:-1]
                self.assertEqual(catalan(left), left)
                self.assertEqual(catalan(right), right)
                self.assertEqual(barrier_cut(left), len(left))
                self.assertEqual(sector(left), sector(source))
                self.assertEqual(sector(right), 1 - sector(source))
                expected, a, b = list(source), list(left), list(right)
                _advance(expected); _advance(a); _advance(b)
                self.assertEqual(tuple(expected), tuple(a[:-1] + b + [0]))
                self.assertEqual(surplus_cut(tuple(expected)), cut)
        self.assertGreater(hits, 10)

    def test_profiles_and_power_cache_modes(self):
        for cache in (False, True):
            engine = SurplusProfileEngine(power_cache=cache)
            for n in range(1, 9):
                for source in states(n):
                    for horizon in (0, 1, 7, 101):
                        answer = engine.power(source, horizon)
                        self.assertEqual((answer.state, answer.visits, answer.events),
                                         reference_profile(source, horizon))
            self.assertGreater(engine.work['surplus_split_answers'], 0)
            self.assertEqual(engine.depth, 0)
            self.assertEqual(engine.active_records, 0)

    def test_actual_hard_query_and_caps(self):
        source = (3,3,1,1,3,1,0,4,1,3,0,0,0,0,0,2,0,2,0,0,0,0,0,2,0,6,0,0,0,2,0,0,0,0)
        self.assertEqual(surplus_cut(source), 23)
        engine = SurplusProfileEngine()
        answer = engine.power(source, 435)
        self.assertEqual((answer.state, answer.visits, answer.events), reference_profile(source, 435))
        for options in (dict(sweep_cap=0), dict(operation_cap=100), dict(record_cap=0)):
            engine = SurplusProfileEngine(**options)
            with self.assertRaises(ProfileLimit):
                engine.power(source, 435)
            self.assertEqual(engine.depth, 0)
            self.assertEqual(engine.active_records, 0)

    def test_cold_canonical_controls(self):
        for n in range(1, 21):
            result = count_with_surplus_profiles(n)
            self.assertEqual(result['status'], 'complete')
            root = (n,) + (0,) * (n - 1)
            state = list(root)
            period = visits = 0
            while True:
                _advance(state)
                period += 1
                visits += state[-1]
                if tuple(state) == root:
                    break
            self.assertEqual((result['period'], result['terminal_visits']), (period, visits))


if __name__ == '__main__':
    unittest.main()
