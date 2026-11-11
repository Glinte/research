from collections import Counter
import unittest

from polynomial_interval_orbits import marked_orbit_sum, orbit_sums
from seven_cell_channel import first_return_channel
from seven_channel_intervals import ChannelIntervals


class SevenChannelIntervalTests(unittest.TestCase):
    def test_complete_small_partial_graphs(self):
        for mass in range(48, 201):
            model = ChannelIntervals(mass)
            expected = Counter()
            states = set()
            for q in range(5, model.maximum_q + 1):
                source = model.rank_source(q)
                target = model.mate(source)
                self.assertEqual(model.mate(target), source)
                a = mass - 4 * q - 9
                answer = first_return_channel(q, a)
                self.assertEqual(model.state(source), (1, 2, 0, 2, 4 * q, a, 4))
                self.assertEqual(model.state(target), answer['endpoint'])
                weight = (answer['elapsed'], answer['terminal_visits'], answer['head_one_returns'], 1)
                expected[weight] += 1
                states.update((model.state(source), model.state(target)))
            actual = orbit_sums(model.size, model.pairings, model.weights)
            self.assertEqual(actual['orbits'], model.edges)
            self.assertEqual(Counter(w.at(x) for w in actual['weights'] for x in range(w.lo, w.hi + 1)), expected)
            self.assertEqual(len(states), model.size)

    def test_huge_mass_native_edge_weights(self):
        mass = 2**1000 + 73
        model = ChannelIntervals(mass)
        self.assertEqual(len(model.pairings), 5)
        self.assertEqual(len(model.weights), 10)
        self.assertTrue(all(w.degree <= 2 for w in model.weights))
        for chart in model.charts:
            for offset in (0, chart.count // 2, chart.count - 1):
                q = chart.q0 + 5 * offset
                root = model.rank_source(q)
                work = Counter()
                actual = marked_orbit_sum(model.size, model.pairings, model.weights, root, work)
                answer = first_return_channel(q, mass - 4 * q - 9)
                self.assertEqual(actual, (answer['elapsed'], answer['terminal_visits'],
                                          answer['head_one_returns'], 1))
                self.assertEqual(model.state(model.mate(root)), answer['endpoint'])
                self.assertLess(work['rounds'], 5)
        result = orbit_sums(model.size, model.pairings, model.weights)
        self.assertEqual(result['orbits'], model.edges)
        self.assertLessEqual(len(result['weights']), 5)

    def test_empty_shell_and_validation(self):
        for mass in range(48):
            model = ChannelIntervals(mass)
            self.assertEqual(orbit_sums(model.size, model.pairings, model.weights), dict(orbits=0, weights=[]))
        for mass in (True, -1, 1.5):
            with self.assertRaises(ValueError):
                ChannelIntervals(mass)
        model = ChannelIntervals(100)
        for rank in (0, model.size + 1, True):
            with self.assertRaises(ValueError):
                model.state(rank)
        for q in (4, model.maximum_q + 1, True):
            with self.assertRaises(ValueError):
                model.rank_source(q)


if __name__ == '__main__':
    unittest.main()
