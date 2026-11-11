import copy
from itertools import permutations, product
import unittest

from balanced_block_filter_audit import deterministic_sector_model
from balanced_block_filters import DeterministicAutomaton, is_root_composition
from eroding_prefix import ErasureClassifier
from joint_sector_filters import (
    construct_survivor, joint_certificate, sector_root_states, survivor_count,
    universal_joint_bound, verify_joint_certificate, verify_survivor,
)
from local_score_obstruction import sector
from pair_marginal_obstruction import canonical_cycle
from snaperz import states, sweep


class JointSectorTests(unittest.TestCase):
    def test_exact_language_and_independent_erasure(self):
        erasure = ErasureClassifier(max_states=100000)
        self.assertEqual(list(sector_root_states(0)), [()])
        for n in range(2, 11, 2):
            family = set(sector_root_states(n))
            expected = {x for x in states(n) if sector(x) == 0 and is_root_composition(x)}
            self.assertEqual(family, expected)
            self.assertEqual(len(family), 1 << (n//2-1))
            for x in family:
                self.assertEqual(erasure.classify(x)[0], 0)
                y = sweep(x)
                self.assertTrue(is_root_composition(y))
                self.assertEqual(sector(y), 1)
                self.assertTrue(all(v % 2 == 0 for v in y))

    def test_survivors_include_canonical_and_foreign_states(self):
        certificate = joint_certificate(DeterministicAutomaton((0,), (0,)), 4)
        canonical = set(canonical_cycle(8))
        family = {construct_survivor(certificate, 8, [i])['source'] for i in range(2)}
        self.assertEqual(len(family & canonical), 1)
        self.assertEqual(len(family-canonical), 1)
        for x in family:
            proof = verify_survivor(certificate, x)
            self.assertEqual(proof['canonical_membership'], 'not_determined')
        self.assertNotIn('false_positive_lower_bound', survivor_count(certificate, 8))

    def test_all_small_reversible_models_and_exact_repairs(self):
        for size in range(1, 4):
            for zero in permutations(range(size)):
                for one in permutations(range(size)):
                    automaton = DeterministicAutomaton(zero, one)
                    certificate = joint_certificate(automaton, 6)
                    checked = verify_joint_certificate(certificate)
                    self.assertLessEqual(checked['fixed_blocks'], size**2-1)
                    self.assertEqual(certificate['entry_blocks'], 0)
                    for r in (0, 2, 4):
                        n = 4+6*(certificate['fixed_blocks']+2)+r
                        family = set()
                        for middle in product(range(4), repeat=2):
                            witness = construct_survivor(certificate, n, middle)
                            x = witness['source']
                            family.add(x)
                            self.assertEqual(automaton.read(x), automaton.read((1,)*n))
                            self.assertTrue(is_root_composition(x))
                            self.assertEqual(sector(x), 0)
                        self.assertEqual(len(family), 16)

    def test_singular_sector_automaton(self):
        automaton, accepted = deterministic_sector_model()
        certificate = joint_certificate(automaton, 8)
        self.assertFalse(automaton.reversible)
        self.assertEqual(verify_joint_certificate(certificate)['fixed_blocks'], 0)
        for i in range(8):
            x = construct_survivor(certificate, 14, [i])['source']
            self.assertIn(automaton.read(x), accepted)

    def test_singular_transient_and_inconclusive_closure(self):
        automaton = DeterministicAutomaton(tuple(range(16)), tuple(range(1, 16))+(15,))
        certificate = joint_certificate(automaton, 8)
        self.assertEqual(certificate['all_one_transient'], 2)
        self.assertEqual(certificate['entry_blocks'], 2)
        self.assertEqual(certificate['repair_blocks'], 0)
        self.assertEqual(verify_joint_certificate(certificate)['minimum_width'], 20)
        for i in range(8):
            witness = construct_survivor(certificate, 30, [i])
            self.assertEqual(automaton.read(witness['source']), 15)
        with self.assertRaises(ValueError):
            survivor_count(certificate, 18)
        failure = joint_certificate(DeterministicAutomaton((0, 0, 2), (1, 2, 2)), 8)
        self.assertEqual(failure['status'], 'inconclusive')
        with self.assertRaises(ValueError):
            verify_joint_certificate(failure)

    def test_nontrivial_phase_padding(self):
        automaton = DeterministicAutomaton((1, 2, 0, 3, 4), (1, 2, 3, 4, 0))
        certificate = joint_certificate(automaton, 8)
        self.assertEqual(certificate['phase_period'], 5)
        n = 4+8*(certificate['fixed_blocks']+2)
        paddings = []
        for middle in product(range(8), repeat=2):
            witness = construct_survivor(certificate, n, middle)
            paddings.append(witness['all_one_padding_blocks'])
            self.assertEqual(witness['all_one_padding_blocks'] % 5, 0)
        self.assertGreater(max(paddings), 0)

    def test_tampered_certificates_rejected(self):
        original = joint_certificate(DeterministicAutomaton((1, 0), (0, 1)), 4)
        for key, value in (
            ('prefix', [2, 0, 1, 1]), ('complete_alphabet', False),
            ('phase_period', 99), ('entry_blocks', 99), ('repair_blocks', 99),
            ('fixed_blocks', 99), ('minimum_whole_blocks', 99),
            ('component_vertices', [[999, 0]]), ('claim', 'foreign_states'),
        ):
            record = copy.deepcopy(original)
            record[key] = value
            with self.assertRaises(ValueError):
                verify_joint_certificate(record)
        record = copy.deepcopy(original)
        record['blocks'][0] = [2, 0, 2, 0]
        with self.assertRaises(ValueError):
            verify_joint_certificate(record)

    def test_caps_and_input_validation(self):
        automaton = DeterministicAutomaton((1, 2, 0, 3, 4), (1, 2, 3, 4, 0))
        self.assertEqual(joint_certificate(automaton, 100)['status'], 'budget')
        self.assertEqual(joint_certificate(automaton, 8, max_vertices=1)['status'], 'budget')
        for n in (-2, 1, True, 2.0):
            with self.assertRaises(ValueError):
                list(sector_root_states(n))
        for blocks in ([(2, 0, 2, 0)], [(1, 3, 0, 0)], [(1,)*4]*2):
            with self.assertRaises(ValueError):
                joint_certificate(automaton, 4, blocks)
        certificate = joint_certificate(DeterministicAutomaton((0,), (0,)), 4)
        with self.assertRaises(ValueError):
            survivor_count(certificate, 9)
        with self.assertRaises(ValueError):
            construct_survivor(certificate, 8, [2])
        with self.assertRaises(ValueError):
            verify_survivor(certificate, (1, 1, 1, 1, 2, 0))

    def test_universal_symbolic_bound(self):
        bound = universal_joint_bound(7, 1000000, 204, materialize_count=False)
        self.assertEqual(bound['log2_survivor_lower_bound'], 490153)
        self.assertNotIn('survivor_lower_bound', bound)
        self.assertEqual(bound['blocks_enumerated'], 0)
        self.assertEqual(universal_joint_bound(7, 6)['status'], 'inconclusive')
        self.assertEqual(universal_joint_bound(1, 4)['survivor_lower_bound'], 1)


if __name__ == '__main__':
    unittest.main()
