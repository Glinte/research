from itertools import product
import unittest

from deletion_code_counter import CodeLimit, CodeOracle, code_count, erase_with_bit
from deletion_prefix_cycles import PrefixCycles
from eroding_prefix import ErasureClassifier
from scalar_counter import _advance, streaming_count
from snaperz import states, sweep


def literal_code(state, limit=100000):
    state, times, clock = list(state), [], 0
    while state:
        if clock == limit:
            raise TimeoutError
        _advance(state)
        clock += 1
        if state[-1] == 1:
            state.pop()
            times.append(clock)
    return tuple(times)


class DeletionCodeTests(unittest.TestCase):
    def test_driven_tail_identity_with_arbitrary_catalan_tails(self):
        for left in range(1, 6):
            for right in range(1, 8-left):
                for a in states(left):
                    for b in states(right):
                        prefix, queue, full = a, b, a+b
                        for _ in range(10):
                            prefix, arrival = erase_with_bit(prefix)
                            queue, _ = erase_with_bit(((1,) if arrival else ()) + queue)
                            full, _ = erase_with_bit(full)
                            self.assertEqual(prefix+queue, full)

    def test_known_codes_and_insertion_against_independent_physical_erasure(self):
        oracle = CodeOracle(10)
        for state, code in list(oracle.codes.items()):
            self.assertEqual(code, literal_code(state))
        classifier = ErasureClassifier()
        for n in range(1, 8):
            for state in states(n):
                if classifier.classify(state)[0]:
                    continue
                self.assertEqual(oracle.insert_one(literal_code(state)), literal_code(state+(1,)))

    def test_canonical_composition_needs_nonerodible_internal_states(self):
        driver = (1, 2, 3, 6, 7, 8, 9)
        self.assertEqual(literal_code((1,)*7), driver)
        trace = []
        output = CodeOracle(8, use_shortcuts=False).insert_one(driver, trace)
        self.assertEqual(output, literal_code((1,)*8))
        state = next(queue for clock, _, queue, _ in trace if clock == 6)
        self.assertEqual(state, (3, 0, 2, 0, 0))
        self.assertEqual(ErasureClassifier().classify(state)[0], 5)

    def test_complete_period_and_midpoint_from_code_clock(self):
        for n in (*range(1, 21), 24, 28, 32):
            actual, expected = code_count(n), streaming_count(n)
            for key in ("period", "epsilon", "pulses"):
                self.assertEqual(actual[key], expected[key], (n, key))

    def test_literal_unbatched_queue_work_covers_the_full_period(self):
        for n in range(1, 15):
            result = code_count(n, use_shortcuts=False, batch_runs=False)
            work = result["work"]["literal_queue_steps"] - result["constructor_work"]["literal_queue_steps"]
            self.assertGreaterEqual(work, result["period"])
        with self.assertRaises(CodeLimit):
            code_count(16, max_queue_steps=3)

    def test_separated_prefix_cycle_jump_against_full_physical_evolution(self):
        catalogue = PrefixCycles(4)
        classifier, oracle, checks = ErasureClassifier(), CodeOracle(10), 0
        for n in range(3, 10):
            for state in states(n):
                if classifier.classify(state)[0]:
                    continue
                code = oracle.drain(state)
                jump = catalogue.best_jump(code)
                if jump is None:
                    continue
                k, elapsed = jump["width"], jump["elapsed"]
                predicted = code[:k] + tuple(t-elapsed for t in code[k:])
                after = state
                for step in range(elapsed):
                    after = sweep(after)
                    self.assertEqual(after[-1], jump["terminal_bits"][(jump["phase"]+step) % jump["period"]])
                self.assertEqual(literal_code(after), predicted)
                checks += 1
        self.assertGreater(checks, 500)

    def test_prefix_macros_preserve_canonical_marker_and_midpoint_readout(self):
        for n in (3, 8, 14, 16, 17, 18, 20, 21, 24, 28, 32):
            actual, expected = code_count(n, prefix_width=8), streaming_count(n)
            for key in ("period", "epsilon", "pulses"):
                self.assertEqual(actual[key], expected[key], (n, key))


if __name__ == "__main__":
    unittest.main()
