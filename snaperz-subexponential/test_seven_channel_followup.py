from collections import Counter
import unittest

from five_cell_audit import reference_sweep
from polynomial_interval_orbits import marked_orbit_sum, orbit_sums
from seven_cell_channel import first_return_channel, in_target_section
from seven_channel_followup import endpoint_return, intermediate_return
from seven_channel_paths import ChannelPaths
from seven_followup_certificate import verify_certificate


def replay(source):
    state, elapsed, visits, returns = source, 0, 0, 0
    work = Counter()
    if not in_target_section(source):
        raise AssertionError('source is not on the section')
    while elapsed == 0 or not in_target_section(state):
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        if elapsed > 100000:
            raise AssertionError('literal first-return cap exceeded')
    return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)


class SevenFollowupTests(unittest.TestCase):
    def test_unbounded_certificate(self):
        self.assertEqual([r['final_boxes'] for r in verify_certificate()], [2, 1, 1, 1])

    def test_independent_literal_first_returns(self):
        for q in range(5, 9):
            for b in range(12, 22):
                for e in range(2, 7):
                    self.assertEqual(endpoint_return(q, b, e), replay((1, 1, b, 4 * q, 3, 4, e)))
                    if e <= 4:
                        self.assertEqual(intermediate_return(q, b, e),
                                         replay((1, b, 0, 4 * q - 1, 3, 4, e + 2)))

    def test_complete_small_native_path_compilation(self):
        for mass in range(48, 151):
            model = ChannelPaths(mass)
            expected, seen = Counter(), set()
            for q in range(5, model.base.maximum_q + 1):
                first = first_return_channel(q, mass - 4 * q - 9)
                _, _, b, _, _, _, e = first['endpoint']
                steps = [first, endpoint_return(q, b, e)]
                if e <= 4:
                    steps.append(intermediate_return(q, b, e))
                ranks = model.stages(q)
                self.assertEqual(len(ranks), len(steps) + 1)
                for rank, step in zip(ranks[1:], steps):
                    self.assertEqual(model.state(rank), step['endpoint'])
                states = [model.state(rank) for rank in ranks]
                self.assertTrue(all(in_target_section(state) for state in states))
                seen.update(states)
                expected[tuple(sum(step[key] for step in steps)
                               for key in ('elapsed', 'terminal_visits', 'head_one_returns')) + (len(steps),)] += 1
            actual = orbit_sums(model.size, model.pairings, model.weights)
            self.assertEqual(actual['orbits'], model.components)
            self.assertEqual(Counter(w.at(x) for w in actual['weights'] for x in range(w.lo, w.hi + 1)), expected)
            self.assertEqual(len(seen), model.size)

    def test_binary_mass_path_sums_and_bounds(self):
        mass = 2**1000 + 73
        model = ChannelPaths(mass)
        self.assertEqual(len(model.pairings), 13)
        self.assertEqual(len(model.weights), 18)
        for chart in model.base.charts:
            for offset in (0, chart.count // 2, chart.count - 1):
                q = chart.q0 + 5 * offset
                first = first_return_channel(q, mass - 4 * q - 9)
                e = first['endpoint'][-1]
                expected = (first['elapsed'] + (q - 1) * (mass + 12),
                            first['terminal_visits'] + 5 * (q - 1),
                            first['head_one_returns'] + 8 * (q - 1), 3 if e <= 4 else 2)
                work = Counter()
                self.assertEqual(marked_orbit_sum(model.size, model.pairings, model.weights,
                                                 model.rank_source(q), work), expected)
                self.assertLess(work['rounds'], 8)
        result = orbit_sums(model.size, model.pairings, model.weights)
        self.assertEqual(result['orbits'], model.components)
        self.assertLessEqual(len(result['weights']), 5)

    def test_guards_and_empty_graphs(self):
        for q, b, e in ((4, 20, 3), (5, 11, 3), (5, 20, 7), (True, 20, 3)):
            with self.assertRaises(ValueError):
                endpoint_return(q, b, e)
        with self.assertRaises(ValueError):
            intermediate_return(5, 20, 5)
        for mass in range(48):
            model = ChannelPaths(mass)
            self.assertEqual(orbit_sums(model.size, model.pairings, model.weights), dict(orbits=0, weights=[]))
        model = ChannelPaths(100)
        for rank in (0, model.size + 1, True):
            with self.assertRaises(ValueError):
                model.state(rank)


if __name__ == '__main__':
    unittest.main()
