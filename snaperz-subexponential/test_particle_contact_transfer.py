import unittest

from math import comb
from particle_contact_transfer import ParticleGraph, particle_graph
from periodic_contact_transfer import contact_graph


class ParticleTransferTests(unittest.TestCase):
    def test_weighted_quotient_against_cell_transfer(self):
        for period in range(1, 11):
            plain = particle_graph(period, rotation_quotient=False)
            quotient = particle_graph(period)
            self.assertIsInstance(plain, ParticleGraph)
            self.assertIsInstance(quotient, ParticleGraph)
            expected = contact_graph(period).all_width_summary()['coefficients']
            for graph in (plain, quotient):
                summary = graph.all_width_summary()
                self.assertEqual(summary['coefficients'], expected)
                self.assertEqual(graph.counts(15), expected + [0] * (16 - len(expected)))
                self.assertLessEqual(len(graph.frontiers), comb(2 * period, period))
        self.assertTrue(any(m > 1 for row in particle_graph(5).rows for _, m in row))

    def test_four_letter_encoding(self):
        graph = particle_graph(14)
        words = set()
        for h, req in graph.frontiers:
            word = []
            for t, q in enumerate(req):
                delta = h[(t + 1) % graph.period] - h[t]
                if delta == -1:
                    self.assertEqual(q, 0)
                    word.append('D')
                elif delta == 1:
                    self.assertEqual(q, -1)
                    word.append('U')
                else:
                    self.assertIn(q, (-1, 1))
                    word.append('F' if q == -1 else 'J')
            words.add(''.join(word))
        self.assertEqual(len(words), len(graph.frontiers))

    def test_capped_graphs_are_inconclusive(self):
        for args, status in ((dict(max_frontiers=1), 'frontier_budget'),
                             (dict(max_profiles=1), 'profile_budget'),
                             (dict(max_work=1), 'work_budget')):
            result = particle_graph(5, **args)
            self.assertEqual(result['status'], status)
            self.assertNotIn('coefficients', result)
        self.assertEqual(particle_graph(5, max_work=1)['work']['selected_work'], 1)

    def test_empty_width_and_invalid_parameters(self):
        self.assertEqual(particle_graph(1).counts(0), [1])
        for period in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                particle_graph(period)
        with self.assertRaises(ValueError):
            particle_graph(2, max_work=0)


if __name__ == '__main__':
    unittest.main()
