import copy
import unittest

from balanced_block_filter_audit import deterministic_sector_model
from cubic_boolean_invariants import second_color
from local_score_obstruction import sector
from snaperz import states, sweep
from sector_counter_obstruction import (
    compile_obstruction, edge_counts, reduce_vector, sweep_difference,
    unit_basis, verify_basis, verify_obstruction,
)


def subtract(a, b):
    return [x-y for x, y in zip(a, b)]


def integer_annihilators(basis, dimension):
    pivots = {row['pivot'] for row in basis}
    for free in range(dimension):
        if free in pivots:
            continue
        weight = [0]*dimension
        weight[free] = 1
        for row in reversed(basis):
            p = row['pivot']
            weight[p] = -sum(v*w for v, w in zip(row['vector'], weight))
        yield weight


class SectorCounterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record = compile_obstruction()
        cls.automaton, cls.accepted = deterministic_sector_model()

    def test_complete_integer_and_grammar_certificates(self):
        result = verify_obstruction(self.record)
        self.assertEqual(result['minimum_even_width'], 8)
        self.assertEqual(result['integer_rank'], 10)
        self.assertEqual(result['physical_sources'], 71)
        self.assertEqual(self.record['work']['source_Catalan_states_enumerated'], 1578)
        self.assertEqual(self.record['work']['source_sweeps'], 75)
        self.assertEqual([r['generators'] for r in result['comparisons']], [53, 67])

    def test_counter_flow_and_reference_identities(self):
        model = self.automaton
        for n in (2, 4, 6, 8):
            for x in states(n):
                final, vector = edge_counts(model, x)
                self.assertEqual(final, model.read(x))
                self.assertEqual(sum(vector[::2]), n)
                self.assertEqual(sum(vector[1::2]), n)
                flow = [0]*model.size
                for s in range(model.size):
                    for bit, table in ((0, model.zero), (1, model.one)):
                        flow[s] += vector[2*s+bit]
                        flow[table[s]] -= vector[2*s+bit]
                expected = [int(s == model.start)-int(s == final) for s in range(model.size)]
                self.assertEqual(flow, expected)

    def test_padding_moves_every_source_to_the_requested_width(self):
        model = self.automaton
        for row in self.record['sources']:
            x = tuple(row['physical'])
            for n in (8, 10, 16, 40):
                tail = (1,)*(n-len(x))
                self.assertEqual(sweep(x+tail), sweep(x)+sweep(tail))
                self.assertEqual(sector(x+tail), 0)
                actual = subtract(sweep_difference(model, x+tail), sweep_difference(model, (1,)*n))
                self.assertEqual(actual, row['vector'])

    def test_same_padding_cancellation_for_arbitrary_aligned_tails(self):
        model = self.automaton
        tails = [tuple(row['physical']) for row in self.record['sources']]
        for row in self.record['sources']:
            x = tuple(row['physical'])
            for tail in tails:
                self.assertEqual(sweep(x+tail), sweep(x)+sweep(tail))
                actual = subtract(sweep_difference(model, x+tail),
                                  sweep_difference(model, (1,)*len(x)+tail))
                self.assertEqual(actual, row['vector'])

    def test_every_small_sector_deviation_lies_in_the_integer_lattice(self):
        model = self.automaton
        for n in (2, 4, 6, 8, 10):
            references = {0: edge_counts(model, (1,)*n)[1],
                          1: edge_counts(model, (2, 0)*(n//2))[1]}
            for x in states(n):
                phase = sector(x)
                if phase is None:
                    continue
                vector = subtract(edge_counts(model, x)[1], references[phase])
                self.assertFalse(any(reduce_vector(vector, self.record['basis'])))

    def test_fixed_width_integer_counters_and_composite_moduli(self):
        model = self.automaton
        for n in (8, 10):
            rows = [row['vector'] for row in self.record['basis']]+[sweep_difference(model, (1,)*n)]
            result = unit_basis(rows)
            self.assertEqual(result['status'], 'complete')
            verify_basis(rows, result['basis'])
            kernel = list(integer_annihilators(result['basis'], 2*model.size))
            self.assertEqual(len(kernel), 33)
            reference = edge_counts(model, (1,)*n)[1]
            for x in states(n):
                if sector(x) is None:
                    continue
                deviation = subtract(edge_counts(model, x)[1], reference)
                for weight in kernel:
                    self.assertEqual(sum(w*v for w, v in zip(weight, deviation)), 0)
            weight = [sum((j % 7-3)*v[i] for j, v in enumerate(kernel)) for i in range(2*model.size)]
            for modulus in (2, 4, 6, 9, 101):
                residue_weights = [v % modulus for v in weight]
                self.assertTrue(all(sum(w*v for w, v in zip(residue_weights, row)) % modulus == 0 for row in rows))

    def test_foreign_sector_witness_has_the_wrong_conserved_color(self):
        for n in range(8, 42, 2):
            x = (1, 3, 0, 2, 0, 0)+(1,)*(n-6)
            self.assertEqual(sector(x), 0)
            self.assertEqual(second_color(x), 1)
            self.assertEqual(second_color(sweep(x)), 1)
            self.assertEqual(second_color((n,)+(0,)*(n-1)), 0)

    def test_separate_root_marker_cannot_restore_score_freedom(self):
        model = self.automaton
        for n in (10, 16):
            root = (n,)+(0,)*(n-1)
            for row in self.record['sources']:
                x = tuple(row['physical'])+(1,)*(n-len(row['physical']))
                self.assertNotEqual(x, root)
                self.assertNotEqual(sweep(x), root)
            predecessor = (1, n-1)+(0,)*(n-2)
            self.assertEqual(sweep(predecessor), root)
            rows = [row['vector']+[0] for row in self.record['basis']]
            rows += [sweep_difference(model, (1,)*n)+[0], sweep_difference(model, predecessor)+[-1]]
            result = unit_basis(rows)
            self.assertEqual(result['status'], 'complete')
            verify_basis(rows, result['basis'])
            kernel = list(integer_annihilators(result['basis'], 2*model.size+1))
            self.assertEqual(len(kernel), 33)
            self.assertTrue(all(vector[-1] == 0 for vector in kernel))

    def test_nonunit_lattices_and_incomplete_source_sets_are_inconclusive(self):
        result = unit_basis([[2, 0], [0, 1]])
        self.assertEqual(result['status'], 'inconclusive')
        with self.assertRaises(ValueError):
            verify_basis([[2, 0]], [{'pivot': 0, 'vector': [1, 0], 'combination': [1]}])
        for cutoff in (2, 4, 6):
            partial = compile_obstruction(cutoff)
            self.assertEqual(partial['status'], 'inconclusive')
            with self.assertRaises(ValueError):
                verify_obstruction(partial)

    def test_corrupted_certificates_are_rejected(self):
        nonzero_source = next(i for i, row in enumerate(self.record['sources']) if any(row['vector']))

        def alter_provenance(record):
            record['basis'][0]['combination'][nonzero_source] += 1

        for mutate in (
            lambda r: r.__setitem__('minimum_even_width', 6),
            lambda r: r['sources'][0]['vector'].__setitem__(0, 1),
            alter_provenance,
            lambda r: r['basis'][0]['vector'].__setitem__(0, 1),
            lambda r: r['comparisons'][0]['summaries'].pop(),
            lambda r: r['comparisons'][0]['machine']['weights'][0][0].__setitem__(0, 5),
            lambda r: r['comparisons'].pop(),
        ):
            record = copy.deepcopy(self.record)
            mutate(record)
            with self.assertRaises(ValueError):
                verify_obstruction(record)


if __name__ == '__main__':
    unittest.main()
