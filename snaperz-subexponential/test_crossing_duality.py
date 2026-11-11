from collections import Counter
import unittest

from arithmetic_return_family import inverse_sweep
from controlled_peak import positions
from crossing_duality import (advance_clocks, catalan, clock_coordinates,
    crossings_from_supplied_dual_state, next_crossings, retiming, transpose_interval)
from snaperz import states, sweep


def literal_crossings(source, levels, work=None):
    """Independently find every first hit, including jumps over several levels."""
    if work is None:
        work = Counter()
    n, x = len(source), tuple(source)
    times, reached = [[None] * n for _ in range(levels)], [0] * n
    for t in range(levels + n):
        total = 0
        for i, a in enumerate(x):
            total += a
            ceiling = min(levels, t + 1 - total)
            for k in range(reached[i] + 1, ceiling + 1):
                times[k - 1][i] = t
                work['recorded_crossings'] += 1
            reached[i] = max(reached[i], ceiling)
            work['literal_clock_coordinates'] += 1
        if t + 1 < levels + n:
            x = inverse_sweep(x)
            work['literal_inverse_sweeps'] += 1
            work['literal_inverse_gates'] += n - 1
    assert all(t is not None for row in times for t in row)
    return tuple(map(tuple, times))


def cycle(source):
    x, answer = tuple(source), []
    while not answer or x != source:
        answer.append(x)
        x = sweep(x)
    return answer


class CrossingDualityTests(unittest.TestCase):
    def test_parallel_clocks_against_literal_inverse(self):
        for n in range(1, 9):
            for x in states(n):
                before = clock_coordinates(x, 19)
                after = advance_clocks(before, 19)
                self.assertEqual(after, clock_coordinates(inverse_sweep(x), 20))
                self.assertTrue(all(a <= b for a, b in zip(before, after)))

    def test_first_passage_recurrence_and_exact_dual_readout(self):
        for n in range(1, 8):
            for x in states(n):
                observed = literal_crossings(x, 2 * n + 1)
                y = retiming(x)['dual']
                for k, times in enumerate(observed, 1):
                    self.assertEqual(crossings_from_supplied_dual_state(y, k), times)
                    if k < len(observed):
                        self.assertEqual(next_crossings(times, k), observed[k])
                    y = sweep(y)

    def test_involution_reversal_and_diagonal_formula(self):
        for n in range(1, 9):
            for x in states(n):
                work = Counter()
                result = retiming(x, work)
                d = result['dual']
                self.assertEqual(retiming(d)['dual'], x)
                self.assertEqual(retiming(inverse_sweep(x))['dual'], sweep(d))
                self.assertEqual(work['inverse_sweeps'], n - 1)
                self.assertEqual(work['inverse_gates'], (n - 1) ** 2)
                y, diagonal, visits = x, [], 0
                for m in range(n):
                    diagonal.append(positions(y)[m])
                    if m < n - 1:
                        visits += y[-1]
                        y = inverse_sweep(y)
                self.assertEqual(positions(d), tuple(diagonal))
                self.assertEqual(result['window_visits'], visits)
                self.assertEqual(d[-1], y[-1])

    def test_interval_endpoint_clock_and_observation_correction(self):
        corrections = set()
        for n in range(1, 8):
            for x in states(n):
                z, count = x, 0
                for t in range(n + 3):
                    record = transpose_interval(x, z, t, count)
                    y, actual = record['source'], 0
                    for _ in range(t):
                        actual += y[-1]
                        y = sweep(y)
                    self.assertEqual((y, actual), (record['target'], record['visits']))
                    self.assertEqual(record['parity'], actual % 2)
                    self.assertEqual(record['elapsed'], t)
                    corrections.add(record['boundary_correction'])
                    count += z[-1]
                    z = inverse_sweep(z)
        self.assertTrue({-1, 0, 1} <= corrections)

    def test_canonical_particle_reflections(self):
        for n in range(1, 25):
            root = (n,) + (0,) * (n - 1)
            self.assertEqual(retiming(root)['dual'], (1,) * n)
            history = [positions(x) for x in cycle(root)]
            period = len(history)
            for t, particle_positions in enumerate(history):
                for m, position in enumerate(particle_positions, 1):
                    self.assertEqual(position, history[(n - m - t) % period][m - 1])

    def test_distinct_cycles_can_be_dual(self):
        x = (1, 2, 1, 0) * 2
        d = retiming(x)['dual']
        self.assertEqual(d, (3, 0, 1, 0, 2, 2, 0, 0))
        a, b = cycle(x), cycle(d)
        self.assertTrue(set(a).isdisjoint(b))
        self.assertEqual((len(a), len(b)), (3, 3))
        for m in range(len(x)):
            self.assertEqual(Counter(positions(y)[m] for y in a),
                             Counter(positions(y)[m] for y in b))

    def test_validation_and_supplied_endpoint_scope(self):
        for x in ((), (True,), (0, 2), (1, 0), (-1, 3)):
            with self.assertRaises(ValueError):
                retiming(x)
        with self.assertRaises(ValueError):
            advance_clocks((0, 0), 0)
        with self.assertRaises(ValueError):
            next_crossings((2, 2), 0)
        with self.assertRaises(ValueError):
            next_crossings((1, 3), 1)
        with self.assertRaises(ValueError):
            crossings_from_supplied_dual_state((1,), True)
        with self.assertRaises(ValueError):
            transpose_interval((1,), (1,), 0, 1)
        # The algebraic endpoint conversion is not an orbit-reachability test.
        record = transpose_interval((2, 0), (1, 1), 2, 1)
        self.assertEqual(record['elapsed'], 2)
        self.assertNotEqual(inverse_sweep(inverse_sweep((2, 0))), (1, 1))


if __name__ == '__main__':
    unittest.main()
