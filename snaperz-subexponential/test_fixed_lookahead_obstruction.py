from itertools import product
from math import lcm
import unittest

from fixed_lookahead_obstruction import (PeriodSemigroup, projected_cycle, rooted_family,
                                         rooted_witness, strip_frontiers, verify_strip)
from periodic_contact_transfer import can_continue, canonical_frontier, contact_heights
from root_terminal_observation import primitive_word
from snaperz import reference_count


class FixedLookaheadTests(unittest.TestCase):
    def test_padding_matches_independent_coin_reachability(self):
        for periods in ((5, 6), (6, 13), (14, 28, 30, 31), (6, 10), (7,), (2, 6)):
            semigroup = PeriodSemigroup(periods)
            limit = max(150, semigroup.threshold+50)
            possible = {0}
            for length in range(1, limit+1):
                if any(length-period in possible for period in periods):
                    possible.add(length)
            for length in range(limit+1):
                counts = semigroup.decompose(length)
                self.assertEqual(counts is not None, length in possible)
                if counts is not None:
                    self.assertEqual(sum(p*c for p, c in zip(periods, counts)), length)
                if length >= semigroup.threshold and length % semigroup.gcd == 0:
                    self.assertIsNotNone(counts)

    def test_two_blocks_stitch_at_every_checked_depth(self):
        for depth in range(1, 9):
            loops = tuple(projected_cycle(width, depth) for width in (depth+1, depth+2))
            length = lcm(*(loop.period for loop in loops))
            blocks = tuple(loop.rows*(length//loop.period) for loop in loops)
            frontiers = set()
            for bits in product((0, 1), repeat=2):
                rows = blocks[bits[0]]+blocks[bits[1]]
                verify_strip(rows, depth, depth+3)
                profiles = strip_frontiers(rows, depth)
                for cut, (flux, required) in enumerate(profiles, 1):
                    heights = contact_heights(flux)
                    self.assertEqual(heights, tuple(sum(row[:cut])-cut for row in rows))
                    self.assertTrue(can_continue(heights, required))
                    self.assertTrue(all(e == -1 or e == rows[t][cut]
                                        for t, e in enumerate(required)))
                frontiers.add(profiles[0])
            self.assertEqual(len(frontiers), 4)

    def test_exhaustive_rooted_profiles_are_distinct_primitive_false_positives(self):
        for depth, width, bank in ((2, 14, (3, 4)), (3, 16, (4, 5)), (4, 16, (5, 6))):
            family = rooted_family(depth, width, bank)
            profiles, rotations = set(), set()
            for bits in product((0, 1), repeat=family.choices):
                rows = rooted_witness(family, bits)
                check = verify_strip(rows, depth, width)
                self.assertEqual(check["root_head_visits"], 1)
                self.assertEqual(rows[0], (width,)+(0,)*depth)
                head = tuple(row[0] for row in rows)
                frontier = strip_frontiers(rows, 1)[0]
                self.assertEqual(len(primitive_word(head)), len(rows))
                self.assertEqual(len(primitive_word(frontier[0])), len(rows))
                profiles.add(frontier)
                rotations.add(canonical_frontier(*frontier))
            self.assertEqual(len(profiles), 1 << family.choices)
            self.assertEqual(len(rotations), len(profiles))
            self.assertEqual(family.reference.period, reference_count(width)["period"])
            # A true trajectory from this root repeats twice at the supplied
            # period, so it cannot have the witnesses' unique root visit.
            self.assertEqual(len(rows), 2*family.reference.period)

    def test_nonunit_bank_gcd_is_retained_not_assumed_away(self):
        family = rooted_family(1, 14, (2, 4), block_widths=(2, 4))
        self.assertEqual(family.gcd, 2)
        self.assertEqual(family.choices, 33)
        verify_strip(rooted_witness(family, (1,)*33), 1, 14)
        with self.assertRaisesRegex(ValueError, "does not certify padding"):
            rooted_family(1, 13, (2, 4), block_widths=(2, 4))

    def test_invalid_strips_and_reference_caps_do_not_certify(self):
        with self.assertRaisesRegex(RuntimeError, "budget exhausted"):
            projected_cycle(4, 2, max_sweeps=5)
        with self.assertRaisesRegex(ValueError, "prefix surplus"):
            verify_strip(((1, 0),), 1)
        with self.assertRaisesRegex(ValueError, "gates disagree"):
            verify_strip(((1, 1),), 1)
        family = rooted_family(2, 14, (3, 4))
        rows = rooted_witness(family, (0,)*family.choices)
        with self.assertRaisesRegex(ValueError, "ambient width"):
            verify_strip(rows, 2, 13)
        with self.assertRaisesRegex(ValueError, "one binary choice"):
            rooted_witness(family, (0,))


if __name__ == "__main__":
    unittest.main()
