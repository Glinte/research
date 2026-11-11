from collections import Counter
from itertools import accumulate, product
import unittest

from arithmetic_return_family import inverse_sweep
from bounded_four_wave import wave_period, wave_state
from height_two_certificate import (build_certificate, cyclic_accepts, initial_graph,
                                    local_height, preimage)
from height_two_rings import recognize
from ring_parking import parking
from test_bulk_stationary import compositions


def reference_ring(x):
    n = len(x)
    return inverse_sweep(x * 3)[n:2*n]


def reference_height(h):
    if len(set(h)) == 1:
        return tuple(a + 1 for a in h)
    x = tuple(1 + a - h[i - 1] for i, a in enumerate(h))
    y = reference_ring(x)
    floor = min(h)
    return tuple(a + floor for a in parking(y)['odometer'])


def reference_orbit(x):
    seen, history = {}, []
    while x not in seen:
        if max(parking(x)['odometer']) > 2:
            return None
        seen[x] = len(history)
        history.append(x)
        x = reference_ring(x)
    split = seen[x]
    return tuple(history[:split]), tuple(history[split:])


class HeightTwoRingTests(unittest.TestCase):
    def test_fixed_graph_certificate(self):
        report = build_certificate()
        self.assertEqual(report['rounds'][-1], dict(depth=18, vertices=74, edges=80))
        self.assertEqual(preimage(report['graph']), report['graph'])
        self.assertEqual(max(c['preperiod'] for c in report['periodic_components']), 5)
        self.assertEqual({c['period'] for c in report['periodic_components']}, {3, 10})

    def test_graph_preimages_against_independent_rings(self):
        graphs = [initial_graph()]
        for _ in range(19):
            graphs.append(preimage(graphs[-1]))
        for n in range(1, 7):
            for h in product(range(3), repeat=n):
                if any(h[i - 1] - h[i] > 1 for i in range(n)):
                    continue
                y, survives = h, True
                for graph in graphs:
                    survives = survives and max(y) <= 2
                    self.assertEqual(cyclic_accepts(graph, h), survives, (h, y))
                    if survives:
                        local = tuple(local_height(y[i - 1], y[i], y[(i + 1) % n])
                                      for i in range(n))
                        self.assertEqual(local, reference_height(y))
                        y = reference_height(y)

    def test_complete_small_mass_shells(self):
        periods = set()
        for n in range(1, 9):
            for x in compositions(n, n):
                reference = reference_orbit(x)
                work = Counter()
                answer = recognize(x, work)
                self.assertLessEqual(work['ring_sweeps'], 18)
                if reference is None:
                    self.assertIsNone(answer)
                else:
                    self.assertIsNotNone(answer)
                    self.assertEqual((answer.prefix, answer.cycle), reference)
                    periods.add(answer.period)
        self.assertEqual(periods, {1, 3, 10})

    def test_powers_counts_and_long_spatial_words(self):
        # A small spatial period may have a longer lift in the graph. Include
        # transient absorption, the sharp transient-five control, and both
        # spatial types of temporal period ten.
        heights = [(0,), (0, 1), (2, 1, 1, 1, 0, 0),
                   (2, 1, 0, 0, 0), (2, 1, 0, 1, 1, 0, 0, 0, 1, 0)]
        for h in heights:
            x = tuple(1 + a - h[i - 1] for i, a in enumerate(h))
            answer = recognize(x)
            self.assertIsNotNone(answer)
            y, counts = x, [0] * len(x)
            for t in range(101):
                self.assertEqual(answer.state_at(t), y)
                for i, count in enumerate(counts):
                    self.assertEqual(answer.one_visits(i, t), count)
                counts = [count + (a == 1) for count, a in zip(counts, y)]
                y = reference_ring(y)
            huge = 10**1000 + 7
            self.assertEqual(answer.state_at(huge), answer.state_at(huge + answer.period))
            for i in range(len(x)):
                self.assertEqual(answer.one_visits(i, huge + answer.period)
                                 - answer.one_visits(i, huge),
                                 sum(a[i] == 1 for a in answer.cycle))
            large = recognize(x * 1001)
            self.assertEqual((large.preperiod, large.period),
                             (answer.preperiod, answer.period))
            self.assertEqual(large.state_at(huge), answer.state_at(huge) * 1001)

    def test_height_three_threshold(self):
        for n in range(5, 61):
            peak = 0
            for t in range(wave_period(n)):
                x = wave_state(n, t)
                h = tuple(accumulate(a - 1 for a in x))
                peak = max(peak, max(h))
                self.assertLessEqual(max(h), 3)
                self.assertEqual(reference_ring(x), wave_state(n, t - 1))
            self.assertEqual(peak, 3)
            self.assertIsNone(recognize(wave_state(n)))

    def test_invalid_inputs(self):
        for x in ((), (0,), (True,), (-1, 3), (1.0,), (2, 0, 0)):
            with self.assertRaises(ValueError):
                recognize(x)
        answer = recognize((3, 0, 0, 1, 1))
        for t in (-1, True, 1.5):
            with self.assertRaises(ValueError):
                answer.state_at(t)
            with self.assertRaises(ValueError):
                answer.one_visits(0, t)
        for site in (-1, 5, True, 1.5):
            with self.assertRaises(ValueError):
                answer.one_visits(site, 1)


if __name__ == '__main__':
    unittest.main()
