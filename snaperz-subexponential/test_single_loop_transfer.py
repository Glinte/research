import unittest

from particle_contact_transfer import ParticleGraph
from single_loop_transfer import TransferLimit, feedback_series


class FeedbackSeriesTests(unittest.TestCase):
    def graph(self, rows, accepting):
        return ParticleGraph(1, False, tuple(range(len(rows))), tuple(rows),
                             frozenset(accepting), {})

    def test_acyclic_tail_with_one_unit_loop(self):
        graph = self.graph((((1, 3),), ((2, 1), (3, 2)), ((1, 1),), ()), {3})
        series = feedback_series(graph)
        self.assertEqual(series.unit_loop_length(), 2)
        self.assertEqual(series.coefficients(30), graph.counts(30))
        self.assertEqual([series.coefficient(n) for n in range(31)], graph.counts(30))
        self.assertEqual(series.coefficient(10**100 + 1), 6)

    def test_weighted_loop_really_has_exponential_counts(self):
        graph = self.graph((((1, 1),), ((1, 2), (2, 1)), ()), {2})
        series = feedback_series(graph)
        self.assertEqual(series.returns, (0, 2))
        self.assertEqual(series.coefficients(30), graph.counts(30))
        self.assertEqual(series.coefficients(10)[10], 2**7)
        with self.assertRaises(ValueError):
            series.coefficient(100)

    def test_two_return_lengths_need_a_recurrence(self):
        graph = self.graph((((1, 1),), ((2, 1), (3, 1)), ((4, 1),),
                            ((5, 1),), ((1, 1), (6, 1)), ((4, 1),), ()), {6})
        series = feedback_series(graph)
        self.assertEqual(sum(series.returns), 2)
        self.assertEqual(series.coefficients(40), graph.counts(40))

    def test_caps_and_unsupported_topology(self):
        graph = self.graph((((1, 1),), ((1, 1), (2, 1)), ((2, 1),)), {2})
        with self.assertRaises(ValueError):
            feedback_series(graph)
        with self.assertRaises(TransferLimit):
            feedback_series(graph, max_work=1)
        with self.assertRaises(ValueError):
            feedback_series({'status': 'work_budget'})


if __name__ == '__main__':
    unittest.main()
