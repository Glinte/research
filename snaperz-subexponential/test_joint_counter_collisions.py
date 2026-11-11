import copy
from itertools import product
import unittest

from balanced_block_filter_audit import deterministic_sector_model
from balanced_block_filters import DeterministicAutomaton, is_root_composition
from eroding_prefix import ErasureClassifier
from joint_counter_collisions import (
    BLOCKS, PARENTS, common_features, construct_member, construction_certificate,
    counter_certificate, decode_member, family_count, family_parameters,
    pair_histogram, verify_construction, verify_counter_certificate, verify_member,
)
from pair_marginal_obstruction import canonical_cycle
from sector_counter_obstruction import edge_counts
from snaperz import sweep


def advance(state, count):
    for _ in range(count):
        state = sweep(state)
    return state


class JointCounterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model, _ = deterministic_sector_model()
        cls.counter = counter_certificate(cls.model)

    def test_finite_block_and_tail_certificates(self):
        report = verify_construction(construction_certificate())
        self.assertEqual(report['block_gate_operations'], 330)
        self.assertEqual(report['tail_gate_operations'], 539)
        self.assertEqual(verify_counter_certificate(self.counter), self.model)
        self.assertEqual(self.counter['loop_state'], 3)
        for parent, block in zip(PARENTS, BLOCKS):
            self.assertTrue(is_root_composition(parent))
            self.assertEqual(advance(parent, 11), block)

    def test_all_small_bit_families_and_remainders(self):
        for blocks in range(1, 5):
            for remainder in range(0, 16, 2):
                width = 16*blocks+remainder
                reference = advance((1,)*width, 14)
                expected = common_features(self.counter, width)
                family = set()
                for bits in product((0, 1), repeat=blocks):
                    member = construct_member(width, bits)
                    x = member['physical']
                    self.assertNotIn(x, family)
                    family.add(x)
                    self.assertEqual(decode_member(x), bits)
                    self.assertEqual(advance(member['parent'], 11), x)
                    verified = verify_member(x)
                    self.assertEqual(verified['root_composition_parent'], member['parent'])
                    self.assertEqual(verified['erasure_core'], 0)
                    self.assertEqual(verified['known_colors'], [0, 0])
                    self.assertEqual(verified['sector'], 0)
                    self.assertEqual(edge_counts(self.model, x), (expected['final_state'], expected['transition_counts']))
                    self.assertEqual(pair_histogram(x), expected['aligned_pair_histogram'])
                    self.assertEqual(pair_histogram(x, include_pair_parity=True), expected['pair_parity_histogram'])
                    self.assertEqual(x[-1], expected['terminal_coordinate'])
                    self.assertNotEqual(x, (width,)+(0,)*(width-1))
                    if not any(bits):
                        self.assertEqual(x, reference)
                        self.assertEqual(verified['canonical_membership'], 'canonical')
                    else:
                        self.assertEqual(verified['canonical_membership'], 'undetermined')
                self.assertEqual(len(family), 1 << blocks)

    def test_windows_preserve_exact_occupancies(self):
        for width, prefix, suffix in ((64, 0, 0), (64, 1, 1), (64, 15, 15), (64, 16, 16),
                                      (64, 17, 17), (78, 17, 9), (34, 20, 20), (18, 18, 18)):
            parameters = family_parameters(width, prefix, suffix)
            free = parameters['free_blocks']
            self.assertEqual(free, max(0, (width-suffix)//16-(prefix+15)//16))
            reference = advance((1,)*width, 14)
            family = set()
            for bits in product((0, 1), repeat=free):
                x = construct_member(width, bits, prefix, suffix)['physical']
                self.assertEqual(x[:prefix], reference[:prefix])
                self.assertEqual(x[width-suffix:], reference[width-suffix:])
                self.assertEqual(decode_member(x, prefix, suffix), bits)
                verify_member(x, prefix, suffix)
                family.add(x)
            self.assertEqual(len(family), family_count(width, prefix, suffix, materialize=True)['exact_count'])

    def test_independent_erasure_replays_on_small_examples(self):
        classifier = ErasureClassifier(max_states=50000)
        for width in (16, 18):
            for bit in (0, 1):
                x = construct_member(width, [bit])['physical']
                self.assertEqual(classifier.classify(x)[0], 0)
        self.assertGreater(classifier.sweeps, 0)

    def test_foreign_claim_is_limited_to_a_complete_finite_orbit(self):
        orbit = set(canonical_cycle(16))
        canonical = construct_member(16, [0])['physical']
        foreign = construct_member(16, [1])['physical']
        self.assertIn(canonical, orbit)
        self.assertNotIn(foreign, orbit)
        self.assertFalse(family_count(16)['all_members_foreign'])
        self.assertEqual(edge_counts(self.model, canonical), edge_counts(self.model, foreign))

    def test_a_nonzero_block_choice_can_be_canonical(self):
        orbit = canonical_cycle(32)
        member = construct_member(32, [0, 1])['physical']
        self.assertEqual(orbit[3339], member)
        self.assertEqual(verify_member(member)['canonical_membership'], 'undetermined')
        self.assertNotEqual(member, construct_member(32, [0, 0])['physical'])

    def test_large_counts_and_features_do_not_expand_physical_words(self):
        count = family_count(1000000, 1000, 1000)
        self.assertEqual(count['survivor_count']['exponent'], 62374)
        self.assertNotIn('exact_count', count)
        width = 10**50
        features = common_features(self.counter, width)
        self.assertEqual(sum(features['transition_counts']), 2*width)
        self.assertEqual(family_count(width)['survivor_count']['exponent'], width//16)
        self.assertEqual(construct_member(width, ())['status'], 'budget')
        self.assertEqual(family_count(1000, materialize=True, max_count_bits=2)['status'], 'budget')

    def test_other_counters_and_a_position_sensitive_control(self):
        for model in (DeterministicAutomaton((0,), (0,)), DeterministicAutomaton((0, 1), (1, 0)),
                      DeterministicAutomaton((1, 0), (0, 1)),
                      DeterministicAutomaton((1, 2, 3, 0), (0, 1, 2, 3))):
            certificate = counter_certificate(model)
            verify_counter_certificate(certificate)
            for width in (16, 18, 32):
                a = construct_member(width, [0]*(width//16))['physical']
                b = construct_member(width, [1]*(width//16))['physical']
                self.assertEqual(edge_counts(model, a), edge_counts(model, b))
        position_mod_eight = DeterministicAutomaton(tuple((i+1) % 8 for i in range(8)), tuple(range(8)))
        failed = counter_certificate(position_mod_eight)
        self.assertEqual(failed['status'], 'inconclusive')
        self.assertNotEqual(edge_counts(position_mod_eight, BLOCKS[0]), edge_counts(position_mod_eight, BLOCKS[1]))
        with self.assertRaises(ValueError):
            common_features(failed, 16)
        for modulus in (2, 4):
            zero = tuple(self.model.zero[s]*modulus+(r+1) % modulus
                         for s in range(self.model.size) for r in range(modulus))
            one = tuple(self.model.one[s]*modulus+r
                        for s in range(self.model.size) for r in range(modulus))
            joint = DeterministicAutomaton(zero, one, self.model.start*modulus)
            certificate = counter_certificate(joint)
            verify_counter_certificate(certificate)
            self.assertEqual(edge_counts(joint, BLOCKS[0]), edge_counts(joint, BLOCKS[1]))

    def test_invalid_members_windows_and_parameters(self):
        for args in ((15,), (17,), (True,), (16, -1), (16, 17), (16, 0, 17)):
            with self.assertRaises(ValueError):
                family_parameters(*args)
        for bits in ([], [0, 0], [2], [True]):
            with self.assertRaises(ValueError):
                construct_member(16, bits)
        altered = list(BLOCKS[0]);altered[0] += 1
        with self.assertRaises(ValueError):
            decode_member(altered)
        with self.assertRaises(ValueError):
            decode_member(BLOCKS[1], prefix_width=1)
        with self.assertRaises(ValueError):
            decode_member(BLOCKS[0]+(2, 0))  # The required width-two tail is (1,1).
        with self.assertRaises(ValueError):
            pair_histogram((1,))

    def test_corrupted_physical_certificates(self):
        original = construction_certificate()
        for mutate in (
            lambda r: r.__setitem__('canonical_phase_from_ones', 7),
            lambda r: r['blocks'][1]['trace'][2].__setitem__(-1, 1),
            lambda r: r['blocks'][0]['parent'].__setitem__(0, 3),
            lambda r: r['tails'][1]['output'].__setitem__(0, 2),
            lambda r: r['tails'].pop(),
        ):
            record = copy.deepcopy(original)
            mutate(record)
            with self.assertRaises(ValueError):
                verify_construction(record)

    def test_corrupted_counter_certificates(self):
        for mutate in (
            lambda r: r.__setitem__('loop_state', 0),
            lambda r: r['initial_blocks'][1]['counts'].__setitem__(0, 1),
            lambda r: r['loop_blocks'][0]['counts'].__setitem__(0, 1),
            lambda r: r['tails'][1].__setitem__('final_state', 0),
        ):
            record = copy.deepcopy(self.counter)
            mutate(record)
            with self.assertRaises(ValueError):
                verify_counter_certificate(record)


if __name__ == '__main__':
    unittest.main()
