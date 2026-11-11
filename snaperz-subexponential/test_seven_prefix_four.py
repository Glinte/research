import unittest
from math import lcm

from seven_prefix_four_audit import check_model, numerical_first_return, ordinary_cycle, ordinary_first_return
from seven_prefix_four_interval import SectionModel, count, in_bulk, verify_bulk
from seven_prefix_four_return import compiled_returns, first_return, physical
from seven_boundary_prefix_counter import count as boundary_count
from seven_boundary_corner_counter import count as previous_count


class PrefixFourTests(unittest.TestCase):
    def test_unbounded_partition(self):
        pieces, work = compiled_returns()
        self.assertEqual(len(pieces), 311)
        self.assertEqual(work['symbolic_pre_states'], 153)
        self.assertTrue(verify_bulk())
        for piece in pieces:
            point = tuple(low for low, _ in piece.box[3:])
            self.assertEqual(first_return(*point), ordinary_first_return(point))
            point = tuple(low+2**200 if high is None else low for low, high in piece.box[3:])
            self.assertEqual(first_return(*point), numerical_first_return(point))

    def test_ranked_boundary_models(self):
        for mass in (0, 1, 8, 15, 26, 40):
            check_model(mass)

    def test_resolved_periods(self):
        for point, period in (((1, 58, 1), 815), ((49, 10, 1), 6646), ((50, 9, 1), 6646)):
            answer = count(*point)
            self.assertEqual(answer['elapsed'], period)
            self.assertEqual(answer, ordinary_cycle(point))

    def test_bulk_and_zero_mass(self):
        for point in ((0, 0, 0), (9, 15, 2), (10, 15, 2), (100, 106, 93), (100, 107, 93)):
            self.assertEqual(count(*point), ordinary_cycle(point))
        huge = 2**1000
        self.assertEqual(count(huge, huge+6, huge-7)['elapsed'], huge+7)
        self.assertEqual(count(huge, huge+7, huge-7)['elapsed'], 3*huge+22)

    def test_binary_separated_formula(self):
        for residue in range(6):
            c = 6*2**300+residue
            period = lcm(6, c+1)
            self.assertEqual(count(0, c, 1), dict(event='cycle', endpoint=physical((0, c, 1)), elapsed=period,
                                                terminal_visits=period//(c+1), head_one_returns=period//3,
                                                boundary_returns=1, sigma_visits=1))

    def test_binary_phase_transport(self):
        for point in ((1, 58+360*2**200, 1), (50+360*2**200, 9, 1)):
            answer = count(*point)
            phase = count(*numerical_first_return(point)['endpoint'][4:])
            self.assertEqual({k: v for k, v in answer.items() if k != 'endpoint'},
                             {k: v for k, v in phase.items() if k != 'endpoint'})

    def test_combined_counter(self):
        for a, c in ((1, 58), (49, 10), (50, 9)):
            self.assertEqual(previous_count(1, a, c, three_lower=0, extra_transfers=True)['event'], 'exit')
            self.assertEqual(boundary_count(1, a, c), ordinary_cycle((a, c, 1)))
        self.assertEqual(boundary_count(100, 2, 1), previous_count(100, 2, 1, three_lower=0, extra_transfers=True))
        with self.assertRaises(ValueError):
            boundary_count(0, 1, 1)

    def test_guards(self):
        for point in ((-1, 0, 1), (1, True, 1), (1, 1, 1.5)):
            with self.assertRaises(ValueError):
                count(*point)
        model = SectionModel(26)
        self.assertTrue(in_bulk((9, 15, 2)))
        with self.assertRaises(ValueError):
            model.rank((9, 15, 2))
        with self.assertRaises(ValueError):
            model.unrank(0)


if __name__ == '__main__':
    unittest.main()
