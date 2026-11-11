import unittest
from collections import Counter

from eight_prefix_four_controller import FIELDS, compiled_rules
from eight_prefix_four_interval import SectionModel, count
from eight_prefix_four_interval_audit import check_chart, check_model, numerical_cycle, ordinary_cycle
from eight_prefix_four_native import compiled_returns
from eight_prefix_four_section import CHART_BOUND, address, program
from prefix_four_return import first_return


class EightPrefixIntervalTests(unittest.TestCase):
    def test_native_partition(self):
        pieces, construction = compiled_returns()
        self.assertEqual(construction, dict(symbolic_pre_states=458, native_pieces=1935))
        for piece in pieces[::31]:
            for binary in (False, True):
                point = tuple(low+2**200 if binary and high is None else low for low, high in piece.box)
                actual, expected = piece.apply(point), first_return(point)
                for field in ('endpoint',)+FIELDS[:3]:
                    self.assertEqual(actual[field], expected[field])

    def test_controller_lap_clocks(self):
        drifting = 0
        for mode in compiled_rules(16)[0]:
            plan = program(mode)
            if any(plan.drift):
                drifting += 1
                self.assertEqual(len({plan.clock[i] for i in range(4) if i != mode[0]}), 1)
                self.assertEqual(sum(c*d for c, d in zip(plan.clock[:-1], plan.drift)), 0)
        self.assertEqual(drifting, 12)
        self.assertEqual(CHART_BOUND, 82560)

    def test_whole_chart_endpoints_and_midpoints(self):
        for point in ((1,1,200,300), (3,10,100,200), (20,1,2,200), (1,1,97,83)):
            key, _ = address(point)
            for mass in (sum(point), sum(point)+40*2**200):
                self.assertGreater(check_chart(mass, key)['point_controls'], 0)

    def test_ranked_model(self):
        model = SectionModel((2,0,3,2))
        controls = check_model(model, Counter(), all_points=True)
        self.assertEqual(controls['ranked_point_controls'], model.size)
        self.assertEqual(model.count(), ordinary_cycle(model.source))

    def test_complete_ordinary_cycles(self):
        for point in ((0,0,0,0), (0,1,2,3), (1,0,0,0), (1,2,1,0), (2,0,3,2),
                      (10,16,16,2), (10,17,16,3), (9,5,7,3), (1,1,97,83)):
            self.assertEqual(count(*point), ordinary_cycle(point))

    def test_binary_complete_cycles(self):
        huge = 40*2**1000
        for point in ((1,1,huge+17,3), (1,1,huge+17,huge+3), (2,1,huge+17,0)):
            work = Counter()
            answer = count(*point, work)
            self.assertEqual(answer, numerical_cycle(point))
            self.assertGreater(answer['elapsed'].bit_length(), 1000)
            self.assertLessEqual(work['ranked_core_pieces'], 10)

    def test_guards_and_explicit_no_answer(self):
        for point in ((True,0,0,0), (-1,1,1,1), (1,2.0,3,4)):
            with self.assertRaises(ValueError):
                count(*point)
        with self.assertRaises(RuntimeError):
            count(94,104,9,56,max_charts=1)
        with self.assertRaises(ValueError):
            count(1,1,1,1,max_charts=0)


if __name__ == '__main__':
    unittest.main()
