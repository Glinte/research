from collections import Counter
import unittest

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from interval_order import isometry_pieces, rank as lex_rank
from reflection_order import (ReflectionOrder, embedded_witness, forest_size,
                              piece_bound, primitive, recursive_piece_bound,
                              recursive_witness)
from snaperz import catalan_number, states, sweep
from test_family_reversal import compositions


class ReflectionOrderTests(unittest.TestCase):
    def test_complete_rank_bijections_and_two_piece_action(self):
        order = ReflectionOrder(8)
        for n in range(9):
            domain = tuple(states(n))
            for phase in (-2, -1, 0, 1, 3):
                ranks = [order.rank(x, phase) for x in domain]
                self.assertEqual(set(ranks), set(range(len(domain))))
                for x, rank in zip(domain, ranks):
                    self.assertEqual(order.unrank(n, rank, phase), x)
                    self.assertEqual(order.rank(order.reflect(x, phase), phase),
                                     order.reflected_rank(n, rank, phase))
                permutation = [order.reflected_rank(n, r, phase) for r in range(len(domain))]
                self.assertLessEqual(isometry_pieces(permutation), 2)

    def test_full_head_run_coordinates_and_reflection(self):
        order = ReflectionOrder(9)
        for n in range(2, 10):
            for x in states(n):
                a, b, z = order.decode_head_run(x)
                self.assertEqual(order.encode_head_run(a, b, z), x)
                self.assertEqual(order.encode_head_run(b, a, order.reflect(z, 1)), retiming_word(x))
                if a > 1:
                    self.assertEqual(sweep(x), order.encode_head_run(a - 1, b + 1, z))

    def test_all_forest_ranks_and_product_pair_labels(self):
        order = ReflectionOrder(6)
        for width in range(7):
            for mass in range(width + 1):
                zeros = width - mass
                domain = [x for x in compositions(width, mass)
                          if all(sum(x[i:]) <= width - i for i in range(width))]
                self.assertEqual(len(domain), forest_size(mass, zeros))
                self.assertEqual({order.all_forest_rank(x) for x in domain}, set(range(len(domain))))
                for x in domain:
                    self.assertEqual(order.all_forest_unrank(mass, zeros, order.all_forest_rank(x)), x)
                    for phase in (0, 1, 4):
                        kind, rank = order.forest_label(x, phase)
                        image_kind, image_rank = order.forest_label(order.reflect(x, phase), phase)
                        self.assertEqual(image_rank, rank)
                        self.assertEqual(image_kind, {'fixed': 'fixed', 'left': 'right', 'right': 'left'}[kind])

    def test_exact_companion_embedding_in_two_normal_rank_blocks(self):
        order = ReflectionOrder(10)
        for m in range(8):
            n = m + 3
            for v in states(m):
                x = (1, 2, 0) + sweep(v)
                y = inverse_sweep(retiming_word(x))
                hv = inverse_sweep(retiming_word(v))
                self.assertEqual(order.rank(x), order.fixed.count(n, 0) + (lex_rank(v) if v else 0))
                self.assertEqual(order.rank(y), order.fixed.count(n, 0) + catalan_number(n - 2)
                                 + (lex_rank(hv) if hv else 0))

    def test_all_prefix_witnesses_and_full_permutation_bounds(self):
        order = ReflectionOrder(10)
        for n in range(7, 11):
            bad_sources = set()
            for u in states(n - 7):
                witness = embedded_witness(u, order)
                bad_sources.add(witness['input_ranks'][0])
            self.assertEqual(len(bad_sources), catalan_number(n - 7))
            domain = [order.unrank(n, r) for r in range(catalan_number(n))]
            companion = [order.rank(inverse_sweep(retiming_word(x))) for x in domain]
            ordinary = [order.rank(sweep(x)) for x in domain]
            bound = piece_bound(n)
            self.assertGreaterEqual(isometry_pieces(companion), bound['companion_piece_lower_bound'])
            self.assertGreaterEqual(isometry_pieces(ordinary), bound['sweep_piece_lower_bound'])

    def test_large_supplied_ranks_and_nontrivial_witness(self):
        work = Counter()
        order = ReflectionOrder(100, work)
        for n in (40, 64, 100):
            size = catalan_number(n)
            for rank in (0, size // 4, size // 2, size - 1):
                x = order.unrank(n, rank)
                self.assertEqual(order.rank(x), rank)
                self.assertEqual(order.rank(retiming_word(x)), order.reflected_rank(n, rank))
        record = embedded_witness((93,) + (0,) * 92, order)
        self.assertEqual(record['width'], 100)
        self.assertGreater(record['rank_gap'], 1)
        self.assertGreater(work['inverse_gates'] + work['gate_evaluations'], 0)
        self.assertNotIn('cycle_length', work)

    def test_recursive_fallback_complete_bijections(self):
        order = ReflectionOrder(9, recursive_fallback=True)
        for n in range(10):
            for phase in (-1, 0, 1):
                domain = tuple(states(n))
                ranks = [order.rank(x, phase) for x in domain]
                self.assertEqual(set(ranks), set(range(len(domain))))
                for x, rank in zip(domain, ranks):
                    self.assertEqual(order.unrank(n, rank, phase), x)
                    self.assertEqual(order.rank(order.reflect(x, phase), phase),
                                     order.reflected_rank(n, rank, phase))

    def test_recursive_seed_cycles_and_nested_witnesses(self):
        order = ReflectionOrder(101, recursive_fallback=True)
        expected = ((5, 12), (10, 3), (1, 9), (5, 8), (10, 7), (1, 6))
        seed0 = order.fixed.unrank(4, -1, 0)
        seed1 = order.fixed.unrank(4, -1, 1)
        self.assertEqual(order.power(seed0, 3), seed0)
        self.assertEqual(order.power(seed1, 6), seed1)
        for t, ranks in enumerate(expected):
            self.assertEqual((order.rank(order.power(seed0, t)),
                              order.rank(order.power(seed1, t))), ranks)
            self.assertGreater(abs(ranks[1] - ranks[0]), 1)
        for n in (11, 13, 15, 17, 19, 101):
            size = recursive_piece_bound(n, order.fixed)['forced_bad_edges']
            selected = range(size) if n < 20 else (0, size // 2, size - 1)
            sources = set()
            for index in selected:
                witness = recursive_witness(n, index, order)
                sources.add(witness['input_ranks'][0])
                for x, y in zip(witness['source_pair'], witness['image_pair']):
                    self.assertEqual(retiming_word(x), x)
                    self.assertEqual(inverse_sweep(retiming_word(x)), y)
                self.assertGreater(witness['rank_gap'], 1)
            self.assertEqual(len(sources), len(selected))

    def test_validation(self):
        order = ReflectionOrder(4)
        with self.assertRaises(ValueError):
            order.rank((0, 2))
        with self.assertRaises(ValueError):
            order.unrank(4, catalan_number(4))
        with self.assertRaises(ValueError):
            order.unrank(5, 0)
        with self.assertRaises(ValueError):
            piece_bound(6)
        with self.assertRaises(ValueError):
            recursive_piece_bound(12)
        with self.assertRaises(ValueError):
            recursive_witness(11, 0, order)
        with self.assertRaises(ValueError):
            embedded_witness((), ReflectionOrder(7, recursive_fallback=True))
        self.assertEqual(primitive(()), (1,))


if __name__ == '__main__':
    unittest.main()
