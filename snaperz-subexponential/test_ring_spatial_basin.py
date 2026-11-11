from collections import Counter
from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from ring_dynamics import predecessors, ring_inverse
from ring_spatial_basin import (compile_basin, dyadic_part, least_rotation,
                                initial_terminal_clock, primitive_word, query, query_repeated)
from test_bulk_stationary import compositions
from snaperz import states


class RingSpatialBasinTests(unittest.TestCase):
    def test_word_primitives_and_rotations(self):
        for n in range(1, 9):
            for x in product(range(3), repeat=n):
                expected = min(x[i:] + x[:i] for i in range(n))
                canonical, offset = least_rotation(x)
                self.assertEqual(canonical, expected)
                self.assertEqual(x[offset:] + x[:offset], canonical)
                p = next(d for d in range(1, n + 1)
                         if n % d == 0 and x[:d] * (n // d) == x)
                self.assertEqual(primitive_word(x), x[:p])

    def test_every_small_preimage_period(self):
        for n in range(1, 9):
            for mass in range(9):
                for x in compositions(mass, n):
                    y = ring_inverse(x)
                    p, q = len(primitive_word(x)), len(primitive_word(y))
                    self.assertIn(p, (q, 2 * q))
                    self.assertEqual(p // dyadic_part(p), q // dyadic_part(q))

    def test_complete_small_basins_and_all_phases(self):
        for n in range(1, 9):
            basin = compile_basin(dyadic_part(n))
            for x in compositions(n, n):
                y, seen, depth = x, set(), 0
                while y not in seen and y != (1,) * n:
                    seen.add(y)
                    y, depth = ring_inverse(y), depth + 1
                result = query(x, basin)
                self.assertEqual(result['status'] == 'member', y == (1,) * n)
                if result['status'] == 'member':
                    self.assertEqual(result['collapse_clock'], depth)
                    current, visits = x, 0
                    for t in range(depth + 3):
                        powered = query(x, basin, time=t)
                        self.assertEqual(powered['endpoint_block'] * powered['repetitions'], current)
                        self.assertEqual(powered['observed_one_visits'], visits)
                        current = ring_inverse(current)
                        visits += current[-1] == 1

    def test_rotational_closure_and_width_sixteen(self):
        basin = compile_basin(16)
        summary = basin.summary()
        self.assertTrue(basin.complete)
        self.assertEqual(summary['rotation_classes'], 772)
        self.assertEqual(summary['represented_states'], 12195)
        self.assertEqual(summary['maximum_depth'], 623)
        for i, record in enumerate(basin.records):
            for x in predecessors(record['state']):
                representative, _ = least_rotation(x)
                self.assertIn(representative, basin.index)
            if record['depth']:
                parent, shift, counts = record['jumps'][0]
                p = basin.records[parent]['state']
                self.assertEqual(ring_inverse(record['state']), p[shift:] + p[:shift])
                self.assertEqual(counts, tuple(int(a == 1) for a in ring_inverse(record['state'])))
        block = (2, 1, 1, 0, 2, 1, 1, 0, 2, 0, 2, 1, 1, 1, 1, 0)
        for copies in (1, 2, 3, 7):
            result = query(block * copies, basin, time=10 ** 100)
            self.assertEqual(result['collapse_clock'], 303)
            self.assertEqual(result['endpoint_block'], (1,))
            self.assertEqual(result['repetitions'], 16 * copies)
            self.assertEqual(result['observed_one_visits'], 10 ** 100 - 302)
        result = query_repeated(block, 10 ** 100, basin, time=10 ** 120)
        self.assertEqual(result['repetitions'], 16 * 10 ** 100)
        self.assertEqual(result['observed_one_visits'], 10 ** 120 - 302)

    def test_quiet_masks_and_stabilization_certificate(self):
        for n, gap in ((1, 1), (2, 2), (4, 6), (8, 16), (16, 436)):
            basin = compile_basin(n)
            counts = Counter()
            leaf_masks = []
            for record in basin.records:
                count = record['quiet_mask'].bit_count() * record['period'] // n
                counts[record['depth']] += count
                if not predecessors(record['state']):
                    leaf_masks.append(record['quiet_mask'])
            self.assertEqual({d: c for d, c in counts.items() if c},
                             {d: 1 for d in range(gap)})
            if n == 16:
                self.assertEqual(leaf_masks, [0, 0])
                self.assertEqual(initial_terminal_clock(2 ** 100, basin),
                                 dict(status='complete', clock=436))
            else:
                self.assertEqual(initial_terminal_clock(2 * n, basin)['status'], 'unresolved')
            self.assertEqual(initial_terminal_clock(3 * n, basin),
                             dict(status='complete', clock=gap))

    def test_caps_do_not_certify_missing_states(self):
        capped = compile_basin(16, node_cap=1)
        self.assertFalse(capped.complete)
        self.assertEqual(query((2, 0) * 8, capped)['status'], 'unresolved')
        self.assertEqual(query((1,) * 16, capped, time=100)['observed_one_visits'], 100)
        self.assertEqual(query((3, 0, 0), capped)['status'], 'outside')
        self.assertEqual(query((32,) + (0,) * 31, capped)['status'], 'unresolved')
        self.assertEqual(query((2,), capped)['status'], 'outside')

    def test_boundary_forcing_identity(self):
        for n in range(1, 11):
            for x in states(n):
                corrected = list(ring_inverse(x))
                corrected[0] += x[-1]
                corrected[-1] -= x[-1]
                self.assertEqual(tuple(corrected), inverse_sweep(x))
        for n in range(2, 65):
            self.assertEqual(len(primitive_word(inverse_sweep((1,) * n))), n)


if __name__ == '__main__':
    unittest.main()
