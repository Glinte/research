import copy
from itertools import product
import random
import unittest

from canonical_membership import normalize_to_section
from balanced_block_filter_audit import deterministic_sector_model
from joint_counter_collisions import construct_member
from section_prefix_audit import dyck_language_counts, product_transition_signature
from section_prefix_recognizer import (
    compile_section_automaton, construct_filtered_member, filtered_family_count,
    prefix_certificate, section_membership, section_prefix_clock,
    verify_prefix_certificate, verify_section_automaton,
)
from sixteen_section import is_catalan
from snaperz import states, sweep


def random_catalan(width, rng):
    word = [1]*width+[-1]*width
    rng.shuffle(word)
    height = minimum = cut = 0
    for i, bit in enumerate(word):
        height += bit
        if height < minimum:
            minimum, cut = height, i+1
    result, occupancy = [], 0
    for bit in word[cut:]+word[:cut]:
        if bit == 1:
            occupancy += 1
        else:
            result.append(occupancy)
            occupancy = 0
    return tuple(result)


class SectionPrefixTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.certificate = prefix_certificate()
        cls.automaton_record = compile_section_automaton()
        cls.automaton = verify_section_automaton(cls.automaton_record)
        cls.accepted = set(cls.automaton_record['accepted'])

    def assert_matches_normalizer(self, x):
        self.assertTrue(is_catalan(x))
        fast = section_membership(x)
        literal = normalize_to_section(x, 16)
        self.assertEqual(fast['status'], literal['status'])
        self.assertEqual(self.automaton.read(x) in self.accepted,
                         fast['status'] == 'in_suspension')
        if fast['status'] == 'in_suspension':
            self.assertEqual(fast['next_section_sweeps'], literal['normalization_sweeps'])
        else:
            self.assertIsNone(fast['next_section_sweeps'])
        self.assertEqual(fast['physical_sweeps'], 0)

    def test_finite_certificate_and_corruption(self):
        self.assertEqual(verify_prefix_certificate(self.certificate)['autonomous_patterns'], 436)
        for key in ('ones_to_section_sweeps', 'section_response_index', 'first_return_constant'):
            broken = copy.deepcopy(self.certificate)
            broken[key] += 1
            with self.assertRaises(ValueError):
                verify_prefix_certificate(broken)
        broken = copy.deepcopy(self.certificate)
        broken['affine_response'][16][0][1] += 1
        with self.assertRaises(ValueError):
            verify_prefix_certificate(broken)

    def test_every_autonomous_phase(self):
        for prefix in self.certificate['autonomous_prefixes']:
            self.assert_matches_normalizer(tuple(prefix)+(1,))

    def test_all_affine_phases_and_drain_cases(self):
        for c in (1, 2, 5, 19):
            for row in self.certificate['affine_response']:
                x = tuple(k*c+b for k, b in row)+(0,)*c
                self.assert_matches_normalizer(x)
        for a in (2, 3, 7, 32):
            self.assert_matches_normalizer((a,)+(1,)*15+(0,)*(a-1))
            self.assert_matches_normalizer((a,)+(1,)*16+(0,)*(a-1))

    def test_seventeenth_coordinate_is_necessary(self):
        for n in range(18, 31):
            yes = (17,)+(0,)*16+(1,)*(n-17)
            no = (17,)+(0,)*15+(1, 0)+(1,)*(n-18)
            self.assertEqual(yes[:16], no[:16])
            self.assert_matches_normalizer(yes)
            self.assert_matches_normalizer(no)
            self.assertEqual(section_membership(yes)['next_section_sweeps'], 0)
            self.assertEqual(section_membership(no)['status'], 'outside_suspension')

    def test_wrong_response_boundary_is_rejected(self):
        for c in (1, 2, 4):
            for row in self.certificate['affine_response'][:30]:
                x = tuple(k*c+b for k, b in row)+(1,)+(0,)*c
                self.assert_matches_normalizer(x)
                self.assertEqual(section_membership(x)['status'], 'outside_suspension')

    def test_complete_small_section_towers(self):
        for m in range(1, 5):
            seen = set()
            for reduced in states(m):
                x = (reduced[0]+16,)+(0,)*16+reduced[1:]
                duration = reduced[0]+466
                for t in range(duration):
                    self.assertNotIn(x, seen)
                    seen.add(x)
                    result = section_membership(x, validate=False)
                    self.assertEqual(result['next_section_sweeps'], 0 if t == 0 else duration-t)
                    self.assertEqual(self.automaton.read(x) in self.accepted, True)
                    x = sweep(x)
                self.assertGreaterEqual(x[0], 17)
                self.assertFalse(any(x[1:17]))

    def test_random_negative_and_positive_completions(self):
        rng = random.Random(816)
        for n in (17, 18, 24, 32, 48, 80):
            for _ in range(20):
                self.assert_matches_normalizer(random_catalan(n, rng))
            x = (1,)*16+random_catalan(n-16, rng)
            for t in range(550):
                result = section_membership(x, validate=False)
                self.assertEqual(result['status'], 'in_suspension')
                if t % 97 == 0:
                    self.assert_matches_normalizer(x)
                y = sweep(x)
                expected = result['next_section_sweeps']-1 if result['next_section_sweeps'] else x[0]+449
                self.assertEqual(section_membership(y, validate=False)['next_section_sweeps'], expected)
                x = y

    def test_all_small_binary_families(self):
        for n in range(18, 81, 2):
            for bits in product((0, 1), repeat=n//16):
                x = construct_member(n, bits)['physical']
                result = section_membership(x)
                self.assertEqual(result['status'] == 'in_suspension', bits[0] == 0)
                if bits[0] == 0:
                    self.assertEqual(result['next_section_sweeps'], 437)
                self.assertEqual(self.automaton.read(x) in self.accepted, bits[0] == 0)

    def test_filtered_family_counts_windows_and_caps(self):
        for n, a, b in ((64, 0, 0), (78, 17, 9), (34, 20, 20), (18, 18, 18)):
            count = filtered_family_count(n, a, b, materialize=True)
            expected = max(0, (n-b)//16-max(1, (a+15)//16))
            self.assertEqual(count['exact_count'], 1 << expected)
            reference = construct_member(n, [0]*(n//16))['physical']
            for bits in product((0, 1), repeat=expected):
                x = construct_filtered_member(n, bits, a, b)['physical']
                self.assertEqual(x[:a], reference[:a])
                self.assertEqual(x[n-b:], reference[n-b:])
                self.assertEqual(section_membership(x)['next_section_sweeps'], 437)
        self.assertEqual(filtered_family_count(10**6)['free_blocks'], 62499)
        self.assertEqual(filtered_family_count(10**6, 1000, 1000)['free_blocks'], 62374)
        self.assertEqual(filtered_family_count(10**50)['free_blocks'], 10**50//16-1)
        self.assertEqual(filtered_family_count(10**6, materialize=True, max_count_bits=5)['status'], 'budget')
        self.assertEqual(construct_filtered_member(10**6, (), max_width=100)['status'], 'budget')

    def test_large_parameter_without_physical_expansion(self):
        c = 10**100
        for j, row in enumerate(self.certificate['affine_response'][:30]):
            prefix = tuple(k*c+b for k, b in row)+(0,)
            result = section_prefix_clock(prefix)
            self.assertEqual(result['next_section_sweeps'], 15-j if j <= 15 else c+481-j)
        self.assertEqual(section_prefix_clock((c,)+(1,)*16)['next_section_sweeps'], c+450)

    def test_balanced_right_extension_preserves_membership_and_clock(self):
        for source in ((1,)*17, (17,)+(0,)*16, (17,)+(0,)*15+(1, 0)):
            before = section_membership(source)
            for m in range(1, 5):
                for suffix in states(m):
                    self.assert_matches_normalizer(source+suffix)
                    after = section_membership(source+suffix)
                    self.assertEqual(before['status'], after['status'])
                    self.assertEqual(before['next_section_sweeps'], after['next_section_sweeps'])

    def test_independent_Dyck_counts_and_terminal_counts(self):
        result = dyck_language_counts(self.automaton, self.accepted, max_width=32)
        rows = result['rows']
        self.assertTrue(all(row['accepted'] == 0 for row in rows[:17]))
        self.assertEqual(rows[17]['accepted'], 467)
        self.assertEqual(rows[17]['terminal_one'], 436)
        self.assertEqual(rows[18]['terminal_one'], rows[17]['accepted'])
        self.assertEqual(result['Catalan_states_enumerated'], 0)

    def test_product_transition_counters_preserve_the_survivor_collision(self):
        sector, _ = deterministic_sector_model()
        for n in (18, 32, 48, 64, 78):
            reference = construct_member(n, [0]*(n//16))['physical']
            expected = product_transition_signature(sector, self.automaton, reference)
            for bits in product((0, 1), repeat=n//16-1):
                x = construct_filtered_member(n, bits)['physical']
                self.assertEqual(product_transition_signature(sector, self.automaton, x), expected)

    def test_automaton_certificate_caps_and_corruption(self):
        self.assertEqual(self.automaton.size, 1143)
        self.assertEqual(compile_section_automaton(max_states=100)['status'], 'budget')
        broken = copy.deepcopy(self.automaton_record)
        broken['automaton']['zero'][broken['automaton']['start']] = broken['accepted'][0]
        with self.assertRaises(ValueError):
            verify_section_automaton(broken)
        broken = copy.deepcopy(self.automaton_record)
        broken['quotient_map'][0] = -1
        with self.assertRaises(ValueError):
            verify_section_automaton(broken)

    def test_invalid_inputs_and_optional_validation(self):
        for prefix in ((), (0,)*16, (0,)*18, (-1,)+(0,)*16, (True,)+(0,)*16):
            with self.assertRaises(ValueError):
                section_prefix_clock(prefix)
        for x in ((1,)*16, (0,)*17, (1,)*17+(2,)):
            with self.assertRaises(ValueError):
                section_membership(x)
        for args in ((16,), (19,), (32, -1, 0), (32, True, 0), (32, 0, 33)):
            with self.assertRaises(ValueError):
                filtered_family_count(*args)
        result = section_membership((1,)*17, validate=False)
        self.assertFalse(result['validated_full_state'])
        self.assertEqual(result['status'], 'in_suspension')


if __name__ == '__main__':
    unittest.main()
