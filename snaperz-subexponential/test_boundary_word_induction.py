"""Independent sweeps check both endpoints and signed time cocycles."""

from functools import lru_cache
from itertools import product
from math import gcd
from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from boundary_word_induction import (Op, Tables, TableLimit, Unsupported, boundary_decode,
    boundary_encode, canonical_count, compile_word, count_word, induce_word,
    lift_word, simplify)
from snaperz import reference_count, states, sweep


def direct_exchange(state):
    current = (0,)+state[1:]
    for _ in range(state[0]):
        current = sweep((current[0]+1,)+current[1:])
    return current


@lru_cache(None)
def inverse_exchanges(dimension):
    return {direct_exchange(state): state for state in states(dimension)}


def direct(word, state):
    duration = 0
    for op in word:
        if op.name == "E":
            if op.exponent == 1:
                duration += state[0]
                state = direct_exchange(state)
            else:
                state = inverse_exchanges(len(state))[state]
                duration -= state[0]
        else:
            duration += op.exponent
            step = sweep if op.exponent >= 0 else inverse_sweep
            for _ in range(abs(op.exponent)):
                state = step(state) if op.name == "A" else (state[0],)+step(state[1:])
    return state, duration


class BoundaryWordTests(unittest.TestCase):
    def test_sweep_towers_partition_the_complete_domain(self):
        for dimension in range(1, 7):
            covered = set()
            for state in states(dimension):
                head, suffix = state[0], (0,)+state[1:]
                current = boundary_encode(state, 0)
                for level in range(head+1):
                    self.assertEqual(current, (head+1-level,)+suffix)
                    self.assertNotIn(current, covered)
                    covered.add(current)
                    suffix = sweep((suffix[0]+1,)+suffix[1:])
                    current = sweep(current)
                returned, clock = direct((Op("E"), Op("P")), state)
                self.assertEqual(current, boundary_encode(returned, 0))
                self.assertEqual(clock, head+1)
            self.assertEqual(covered, set(states(dimension+1)))

    def test_every_uniform_boundary_rule_with_signed_clocks(self):
        for dimension in range(1, 7):
            for state in states(dimension):
                for mode in (0, 1):
                    encoded = boundary_encode(state, mode)
                    self.assertEqual(boundary_decode(encoded), (mode, state))
                    instructions = [Op("P", q) for q in (-3, -1, 0, 1, 4)]
                    instructions += [Op("E"), Op("E", -1), Op("A", 1 if mode else -1)]
                    for instruction in instructions:
                        lower, end = compile_word((instruction,), mode)
                        target, clock = direct(lower, state)
                        self.assertEqual(direct((instruction,), encoded),
                                         (boundary_encode(target, end), clock))

    def test_unsupported_is_an_explicit_missing_rule(self):
        for instruction, mode in ((Op("A"), 0), (Op("A", -1), 1),
                                  (Op("A", 2), 1)):
            with self.assertRaises(Unsupported):
                compile_word((instruction,), mode)
        result = count_word((Op("A"),), 5, base_width=3)
        self.assertEqual(result["status"], "unsupported_boundary_word")
        self.assertNotIn("weighted_period", result)

    def test_first_return_at_whole_word_boundaries(self):
        alphabet = (Op("P", 2), Op("P", -1), Op("E"), Op("E", -1))
        for word in product(alphabet, repeat=3):
            reduced = induce_word(word)
            for dimension in range(1, 5):
                for state in states(dimension):
                    current = boundary_encode(state, 0)
                    total = 0
                    for j in range(reduced["source_steps"]):
                        current, duration = direct(word, current)
                        total += duration
                        self.assertEqual(boundary_decode(current)[0] == 0,
                                         j+1 == reduced["source_steps"])
                    target, clock = direct(reduced["word"], state)
                    self.assertEqual((current, total), (boundary_encode(target, 0), clock))

    def test_lift_embeds_every_generator_and_compositions(self):
        rng = Random(90210)
        alphabet = [Op(name, power) for name in ("A", "P") for power in (-3, 0, 4)]
        alphabet += [Op("E"), Op("E", -1)]
        words = [(op,) for op in alphabet]
        words += [tuple(rng.choice(alphabet) for _ in range(6)) for _ in range(20)]
        for word in words:
            lifted = lift_word(word)
            reduced, mode = compile_word(lifted)
            self.assertEqual(mode, 0)
            self.assertEqual(reduced, simplify(word))
            for dimension in range(1, 5):
                for state in states(dimension):
                    target, clock = direct(word, state)
                    self.assertEqual(direct(lifted, boundary_encode(state, 0)),
                                     (boundary_encode(target, 0), clock))

    def test_weighted_tables_against_literal_signed_execution(self):
        words = [(Op("A", -7), Op("E"), Op("P", 5), Op("E", -1)),
                 (Op("E", -1), Op("P", -3), Op("A", 9)),
                 (Op("E"), Op("E", -1), Op("A", 5), Op("A", -5))]
        for dimension in range(1, 7):
            tables = Tables(dimension)
            for state in states(dimension):
                for word in words:
                    self.assertEqual(tables.execute(word, state), direct(word, state))

    def test_structural_seed_reductions(self):
        word = (Op("E"), Op("P"))
        expected = [((Op("P"), Op("E"), Op("A"), Op("P", 2)), 2),
                    ((Op("P", 2), Op("E"), Op("P", 3)), 1),
                    ((Op("P", 3), Op("E"), Op("A", 5), Op("P", 4)), 2)]
        for target, factor in expected:
            result = induce_word(word)
            self.assertEqual(result["word"], target)
            self.assertEqual(result["source_steps"], factor)
            word = result["word"]
        with self.assertRaises(Unsupported):
            induce_word(word)

    def test_canonical_period_and_physical_midpoint(self):
        for base_width in (1, 2, 3, 4):
            for width in range(2, base_width+5):
                result = canonical_count(width, base_width=base_width)
                self.assertEqual(result["status"], "exact_canonical_count")
                self.check_physical(result, width)
            result = canonical_count(base_width+5, base_width=base_width)
            self.assertEqual(result["status"], "unsupported_boundary_word")

    def check_physical(self, result, width):
        self.assertEqual({key: result[key] for key in ("period", "epsilon", "pulses")},
                         reference_count(width))
        if result["period"] % 2 == 0:
            state = (width,)+(0,)*(width-1)
            for _ in range(result["period"]//2):
                state = sweep(state)
            self.assertEqual(result["physical_midpoint"], state)

    def test_previously_certified_physical_seeds(self):
        for removed in (2, 3, 4, 8, 16):
            for residual in range(1, 5):
                result = canonical_count(removed+residual, removed, base_width=4)
                self.assertEqual(result["status"], "exact_canonical_count")
                self.check_physical(result, removed+residual)

    def test_midpoint_on_a_return_boundary(self):
        word = (Op("E"), Op("P"))
        # Compare descent through both one-step and two-step induction layers.
        result = count_word(word, 5, base_width=2, midpoint=True)
        target = result["weighted_period"]//2
        state, elapsed = (5, 0, 0, 0, 0), 0
        while True:
            following, duration = direct(word, state)
            if elapsed+duration > target:
                break
            state, elapsed = following, elapsed+duration
        self.assertEqual(result["midpoint_edge"],
                         {"source_state": state, "remaining_time": target-elapsed})

    def test_period_success_does_not_silently_assert_midpoint_access(self):
        word = (Op("P", 2), Op("E"), Op("P", -1))
        result = count_word(word, 6, base_width=3, midpoint=True)
        self.assertEqual(result["status"], "exact_word_cycle")
        self.assertEqual(result["midpoint_status"], "unsupported_boundary_access")
        self.assertIsNone(result["midpoint_edge"])
        root = state = (6, 0, 0, 0, 0, 0)
        elapsed = steps = 0
        while True:
            state, clock = direct(word, state)
            self.assertGreater(clock, 0)
            elapsed += clock
            steps += 1
            if state == root:
                break
        self.assertEqual(result["weighted_period"], elapsed)
        self.assertEqual(result["source_iterations"], steps)
        self.assertEqual(elapsed % 2, 0)

    def test_large_binary_powers_are_charged_at_small_base(self):
        exponent = 10**100+3
        result = count_word(lift_word((Op("A", exponent),)), 4, base_width=3)
        order = 5//gcd(5, exponent)
        self.assertEqual(result["source_iterations"], order)
        self.assertEqual(result["weighted_period"], exponent*order)
        stats = result["table_statistics"][3]
        self.assertEqual(stats["states_constructed"], 5)
        self.assertLess(stats["table_entry_operations"], 5000)
        self.assertGreaterEqual(stats["maximum_clock_bits"], exponent.bit_length())

    def test_exponential_residual_tables_respect_the_budget(self):
        with self.assertRaises(TableLimit):
            Tables(15)
        result = count_word((Op("A"),), 15, base_width=15)
        self.assertEqual(result["status"], "state_budget")
        self.assertNotIn("weighted_period", result)
        self.assertEqual(canonical_count(20, removed=16, max_states=13)["status"],
                         "state_budget")


if __name__ == "__main__":
    unittest.main()
