import unittest

from arithmetic_return_family import CANONICAL_FAMILIES, decode_canonical
from canonical_membership import (MembershipIndex, build_membership_index,
                                  canonical_membership, normalize_to_section, suspension_size)
from snaperz import catalan_number, states, sweep


def root_orbit(width):
    root = current = (width,)+(0,)*(width-1)
    orbit = set()
    while current not in orbit:
        orbit.add(current)
        current = sweep(current)
    assert current == root
    return orbit


class CanonicalMembershipTests(unittest.TestCase):
    def test_all_small_words_against_independent_root_sets(self):
        for width in range(1, 11):
            canonical = root_orbit(width)
            for state in states(width):
                result = canonical_membership(state)
                self.assertNotEqual(result['status'], 'undecided')
                self.assertEqual(result['status'] == 'canonical', state in canonical)

    def test_exact_suspension_recognizer_and_size(self):
        for removed, width in ((2, 6), (3, 7), (4, 8), (8, 9)):
            suspension = set()
            for reduced in states(width-removed):
                current = decode_canonical(reduced, removed)
                duration = reduced[0]+CANONICAL_FAMILIES[removed].constant
                for _ in range(duration):
                    self.assertNotIn(current, suspension)
                    suspension.add(current)
                    current = sweep(current)
            self.assertEqual(len(suspension), suspension_size(width, removed))
            for state in states(width):
                result = normalize_to_section(state, removed)
                self.assertEqual(result['status'] == 'in_suspension', state in suspension)
                self.assertLess(result['normalization_sweeps'], result['max_gap'])
                if state in suspension:
                    self.assertEqual(decode_canonical(result['reduced_state'], removed),
                                     result['section_state'])

    def test_budget_does_not_turn_a_member_into_a_rejection(self):
        reduced_root = (5, 0, 0, 0, 0)
        next_reduced, _ = CANONICAL_FAMILIES[8].step(reduced_root)
        self.assertNotEqual(next_reduced, reduced_root)
        state = decode_canonical(next_reduced, 8)
        self.assertEqual(canonical_membership(state, max_return_steps=0)['status'], 'undecided')
        result = canonical_membership(state, max_return_steps=20)
        self.assertEqual(result['status'], 'canonical')
        for _ in range(result['elapsed_to_root']):
            state = sweep(state)
        self.assertEqual(state, (13,)+(0,)*12)
        for invalid in ((), (0, 2), (2, 1)):
            with self.assertRaises(ValueError):
                canonical_membership(invalid)

    def test_preprocessed_index_and_construction_budget(self):
        for width in range(4, 11):
            index = build_membership_index(width)
            self.assertIsInstance(index, MembershipIndex)
            canonical = root_orbit(width)
            self.assertEqual(index.period, len(canonical))
            for state in states(width):
                self.assertEqual(index.query(state)['status'] == 'canonical', state in canonical)
        self.assertEqual(build_membership_index(13, max_return_steps=1)['status'], 'return_budget')


if __name__ == '__main__':
    unittest.main()
