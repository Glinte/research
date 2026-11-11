import unittest

from arithmetic_return_family import inverse_sweep
from boundary_word_induction import boundary_encode, Unsupported
from canonical_tower_restriction import (RootCodec, build_root_codec,
    column_base, column_height, decode, encode, invariant_size, parent_step)
from interval_order import isometry_pieces
from snaperz import reference_count, states, sweep
from tower_interval_obstruction import two_level_order


class CanonicalTowerTests(unittest.TestCase):
    def test_invariant_union_and_unique_parent_columns(self):
        for width in range(4, 10):
            parents = [boundary_encode(base, mode) for base in states(width-3) for mode in (0, 1)]
            selected = {}
            for parent in parents:
                middle = column_base(parent)
                self.assertEqual(column_height(parent), middle[0]+1)
                for phase in range(column_height(parent)):
                    physical = encode(parent, phase)
                    self.assertNotIn(physical, selected)
                    selected[physical] = parent, phase
                    self.assertEqual(decode(physical), (parent, phase))
                    expected = (encode(parent, phase+1) if phase+1 < column_height(parent)
                                else encode(parent_step(parent), 0))
                    self.assertEqual(sweep(physical), expected)
            self.assertEqual(len(selected), invariant_size(width))
            self.assertEqual(set(map(sweep, selected)), set(selected))
            for physical in states(width):
                if physical in selected:
                    continue
                with self.assertRaises(Unsupported):
                    decode(physical)

    def test_exact_root_codec_period_and_midpoint(self):
        for width in range(4, 31):
            codec = build_root_codec(width)
            self.assertIsInstance(codec, RootCodec)
            result = codec.count()
            self.assertEqual({key: result[key] for key in ("period", "epsilon", "pulses")},
                             reference_count(width))
            if width >= 6:
                work = result["construction_work"]
                self.assertEqual(work["injection_sweeps"]+work["tail_sweeps"], codec.period-1)
                self.assertEqual(work["gate_evaluations"],
                                 (width-4)*(codec.period-1)-5*(len(codec.parents)//2))
                self.assertGreaterEqual(len(codec.parents)*(width+2), 2*codec.period)
            state = (width,)+(0,)*(width-1)
            for time in range(codec.period):
                self.assertEqual(codec.rank(state), time)
                if time in (0, 1, codec.period//2, codec.period-1):
                    self.assertEqual(codec.unrank(time), state)
                state = sweep(state)
            self.assertEqual(state, codec.unrank(0))

    def test_the_two_piece_order_extends_to_a_full_nested_tower_order(self):
        for width in range(4, 9):
            codec = build_root_codec(width)
            root_domain = {codec.unrank(i) for i in range(codec.period)}
            used = set(codec.parents)
            bases = codec.parents+[base for base in states(width-2) if base not in used]
            full_order = two_level_order(bases)
            restricted = [state for state in full_order if state in root_domain]
            self.assertEqual(restricted, [codec.unrank(i) for i in range(codec.period)])
            index = {state: i for i, state in enumerate(restricted)}
            permutation = [index[sweep(state)] for state in restricted]
            self.assertEqual(isometry_pieces(permutation), 2)

    def test_invariant_membership_does_not_assert_root_membership(self):
        codec = build_root_codec(6)
        outside = next(state for state in states(6)
                       if self.in_union(state) and state not in {codec.unrank(i) for i in range(codec.period)})
        with self.assertRaises(ValueError):
            codec.rank(outside)

    @staticmethod
    def in_union(state):
        try:
            decode(state)
            return True
        except Unsupported:
            return False

    def test_predecessor_and_budget_are_honest(self):
        codec = build_root_codec(20)
        root = (20,)+(0,)*19
        self.assertEqual(codec.unrank(codec.period-1), inverse_sweep(root))
        partial = build_root_codec(20, max_parent_states=1)
        self.assertEqual(partial["status"], "parent_state_budget")
        self.assertNotIn("period", partial)
        self.assertNotIn("pulses", partial)
        self.assertGreater(partial["construction_work"]["gate_evaluations"], 0)


if __name__ == "__main__":
    unittest.main()
