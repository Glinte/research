import copy
from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from balanced_block_filters import DeterministicAutomaton
from canonical_anchor_filters import (
    BlockProfile, ProfileLimit, anchor_certificate, anchor_outputs,
    construct_anchor_survivor, family_distribution, lift_three_state_certificate,
    verify_anchor_certificate,
)
from joint_sector_filters import joint_certificate, sector_root_states
from snaperz import sweep


class CanonicalAnchorTests(unittest.TestCase):
    def test_anchor_identity_and_outputs(self):
        model = DeterministicAutomaton((1, 2, 0), (1, 0, 2))
        for n in range(4, 31, 2):
            root = (n,)+(0,)*(n-1)
            previous = (1, n-1)+(0,)*(n-2)
            self.assertEqual(inverse_sweep(root), previous)
            self.assertEqual(sweep(previous), root)
            outputs = anchor_outputs(model, n)
            self.assertEqual(outputs['ones'], model.read((1,)*n))
            self.assertEqual(outputs['inverse_root'], model.read(previous))
            self.assertEqual(outputs, anchor_outputs(model, n+48))

    def test_symbolic_counts_and_witnesses_against_enumeration(self):
        models = [DeterministicAutomaton(zero, one) for zero, one in (
            ((0,), (0,)), ((0, 1, 1), (2, 0, 2)), ((1, 2, 0), (1, 0, 2)),
            ((1, 2, 0, 3, 4), (1, 2, 3, 4, 0)),
        )]
        for model in models:
            for width in range(0, 15, 2):
                profile = BlockProfile(model, width)
                literal = [[0]*model.size for _ in range(model.size)]
                for block in sector_root_states(width):
                    for start in range(model.size):
                        literal[start][model.read(block, start)] += 1
                self.assertEqual(profile.matrix, literal)
                for start in range(model.size):
                    for target in range(model.size):
                        if literal[start][target]:
                            block = profile.witness(start, target)
                            self.assertEqual(len(block), width)
                            self.assertEqual(model.read(block, start), target)

    def test_distribution_is_exact_but_does_not_claim_canonical_count(self):
        model = DeterministicAutomaton((0, 1, 1), (2, 0, 2))
        result = family_distribution(model, 16)
        literal = [0]*model.size
        for block in sector_root_states(12):
            literal[model.read((1,)*4+block)] += 1
        self.assertEqual(result['counts_by_final_state'], literal)
        self.assertEqual(sum(literal), 32)
        self.assertEqual(result['canonical_membership'], 'not_determined')

    def test_second_anchor_resolves_old_inconclusive_model(self):
        model = DeterministicAutomaton((0, 1, 1), (2, 0, 2))
        self.assertEqual(joint_certificate(model, 8)['status'], 'inconclusive')
        record = anchor_certificate(model, 36)
        verify_anchor_certificate(record)
        self.assertEqual(record['anchor'], 'inverse_root')
        self.assertNotEqual(record['anchor_final_state'], model.read((1,)*36))
        alphabet = list(sector_root_states(8))
        family = set()
        for middle in product(alphabet, repeat=record['free_blocks']):
            witness = construct_anchor_survivor(record, middle)
            family.add(witness['source'])
            self.assertEqual(model.read(witness['source']), record['anchor_final_state'])
        self.assertEqual(len(family), 1 << record['log2_survivor_lower_bound'])

    def test_three_state_residue_lifts(self):
        models = [DeterministicAutomaton(zero, one) for zero, one in (
            ((1, 2, 0), (1, 2, 2)), ((0, 1, 1), (2, 0, 2)),
            ((1, 2, 0), (0, 1, 2)), ((1, 2, 0), (1, 0, 2)),
        )]
        for model in models:
            for n in range(20, 68, 2):
                record = anchor_certificate(model, n)
                self.assertLessEqual(verify_anchor_certificate(record)['fixed_blocks'], 2)
                lifted = lift_three_state_certificate(record, n+480)
                self.assertEqual(lifted['log2_survivor_lower_bound'], record['log2_survivor_lower_bound']+180)
                block = (1,)*8
                witness = construct_anchor_survivor(lifted, [block]*lifted['free_blocks'])
                self.assertEqual(len(witness['source']), n+480)

    def test_large_alphabet_compiles_without_enumeration(self):
        model = DeterministicAutomaton((1, 2, 0, 3, 4), (1, 2, 3, 4, 0))
        record = anchor_certificate(model, 1000000, 204)
        checked = verify_anchor_certificate(record)
        self.assertEqual(record['work']['alphabet_size'], 1 << 101)
        self.assertEqual(record['work']['blocks_enumerated'], 0)
        self.assertGreater(checked['log2_survivor_lower_bound'], 490000)

    def test_tampering_is_rejected(self):
        original = anchor_certificate(DeterministicAutomaton((0, 1, 1), (2, 0, 2)), 36)
        for key, value in (
            ('anchor', 'ones'), ('anchor_final_state', 99), ('target_state', 99),
            ('loop', []), ('entry_path', []), ('fixed_blocks', 99),
            ('free_blocks', 99), ('log2_survivor_lower_bound', 99),
            ('canonical_membership', 'foreign'), ('component_vertices', []),
            ('assumption', 'unconditional acceptance'),
            ('prefix', [2, 0, 1, 1]),
        ):
            record = copy.deepcopy(original)
            record[key] = value
            with self.assertRaises(ValueError):
                verify_anchor_certificate(record)
        record = copy.deepcopy(original)
        record['transition_counts'][0][0] += 1
        with self.assertRaises(ValueError):
            verify_anchor_certificate(record)

    def test_caps_and_invalid_inputs(self):
        model = DeterministicAutomaton((0, 1, 1), (2, 0, 2))
        with self.assertRaises(ProfileLimit):
            BlockProfile(model, 10000, 10)
        self.assertEqual(anchor_certificate(model, 1000000, 204, max_additions=1)['status'], 'budget')
        missing = anchor_certificate(model, 4)
        self.assertEqual(missing['status'], 'inconclusive')
        with self.assertRaises(ValueError):
            verify_anchor_certificate(missing)
        for width in (3, -2, True):
            with self.assertRaises(ValueError):
                BlockProfile(model, width)
        record = anchor_certificate(model, 36)
        with self.assertRaises(ValueError):
            lift_three_state_certificate(record, 38)
        with self.assertRaises(ValueError):
            construct_anchor_survivor(record, [(2, 0)*4]*record['free_blocks'])


if __name__ == '__main__':
    unittest.main()
