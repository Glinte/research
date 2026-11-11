import unittest

from arithmetic_return_family import Family
from cubic_boolean_invariants import evaluate_anf
from return_cubic_invariants import audit_width, return_table
from snaperz import states


class ReturnCubicTests(unittest.TestCase):
    def test_power_tables_agree_with_literal_return_on_every_small_input(self):
        for n in range(3, 7):
            inputs, table, work = return_table(n)
            for i, state in enumerate(inputs):
                target, clock = Family(31, 435).step(state)
                self.assertEqual(target, inputs[table[i]])
                self.assertEqual(clock, state[0] + 466)
            self.assertEqual(work["ordinary_power_table"]["sweep_evaluations"], len(inputs))
            self.assertEqual(work["tail_power_table"]["sweep_evaluations"], len(inputs))

    def test_small_feature_space_recovers_all_cycle_indicators(self):
        inputs, table, _ = return_table(5)
        seen, cycles = set(), 0
        for i in range(len(inputs)):
            if i in seen:
                continue
            cycles += 1
            while i not in seen:
                seen.add(i)
                i = table[i]
        record = audit_width(5, extract=True)
        self.assertEqual(record["invariant_function_dimension"], cycles)
        for function in record["nonconstant_basis"]:
            support = {tuple(x) for x in function["support_states"]}
            for state in states(5):
                self.assertEqual(evaluate_anf(function["terms"], state), int(state in support))


if __name__ == "__main__":
    unittest.main()
