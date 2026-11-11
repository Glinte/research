"""Independent endpoint replay and exhaustive finite power-language checks."""

import unittest
from itertools import product

from arithmetic_return_family import Family, inverse_sweep
from return_program_search import (PowerOrbits, SearchLimit, literal_program,
    literal_word, root_sample, sample_return, shortest_endpoint_program,
    synthesize_aeapa, topology_audit, undo_exchange, weight_filter)
from snaperz import states, sweep


class ReturnProgramTests(unittest.TestCase):
    def test_integer_power_orbits_and_budget_failure(self):
        for dimension in range(1, 7):
            for operator in ("A", "P"):
                index = PowerOrbits(operator)
                for state in states(dimension):
                    number, _ = index.info(state)
                    period = len(index.cycles[number])
                    for exponent in (-10**12-1, -1, 0, 1, 10**12+1):
                        expected = state
                        for _ in range(exponent % period):
                            expected = sweep(expected) if operator == "A" else (expected[0],)+sweep(expected[1:])
                        self.assertEqual(index.power(state, exponent), expected)
        with self.assertRaises(SearchLimit):
            PowerOrbits("A", max_states=2).power((3, 0, 0), 1)

    def test_inverse_exchange_for_every_small_catalan_state(self):
        from arithmetic_return_family import exchange
        for dimension in range(1, 8):
            for state in states(dimension):
                self.assertEqual(undo_exchange(exchange(state))[0], state)

    def test_known_dimension_reductions_with_direct_programs(self):
        controls = [(1, 0, 1, 3, 1), (3, 1, 1, 5, 0), (5, 0, 1, 7, 5),
                    (5, 0, 5, 15, 15), (15, 15, 8, 31, 435)]
        for d, q, removed, new_d, new_q in controls:
            for dimension in range(1, 5):
                for state in states(dimension):
                    sample = sample_return(Family(d, q), state, removed)
                    output, _ = literal_program(sample["input"], new_d, new_q, 0)
                    self.assertEqual(output, sample["output"])
                    self.assertEqual(sample["duration"], state[0]+new_d+new_q)
                    kept, _ = weight_filter(sample, {(new_d, 0)})
                    self.assertEqual(kept, {(new_d, 0)})

    def test_smallest_topology_counterexample_and_physical_reachability(self):
        sample = root_sample(7)
        result = topology_audit(sample)
        self.assertEqual(len(result["patterns"]), 17)
        self.assertTrue(all(not r["contains_target"] for r in result["patterns"]))
        self.physical_return_check(sample)

    def physical_return_check(self, sample):
        width = sample["physical_width"]
        current = (width,) + (0,)*(width-1)
        for time in range(1, sample["duration"]+1):
            current = sweep(current)
            in_section = current[0] >= 18 and current[1:18] == (0,)*17
            self.assertEqual(in_section, time == sample["duration"])
        tail = current[18:]
        for _ in range(16):
            tail = sweep(tail)
        self.assertEqual((current[0]-17,)+tail, sample["output"])

    def test_variable_exponents_cannot_repair_the_clock_law(self):
        sample = root_sample(12)
        kept, result = weight_filter(sample)
        self.assertEqual(result["parameter_pairs_tested"], 109746)
        self.assertEqual(kept, set())
        self.physical_return_check(sample)

    def test_clock_free_endpoint_programs_and_independent_execution_cost(self):
        for dimension in (7, 12):
            sample = root_sample(dimension)
            for signed in (False, True):
                result = shortest_endpoint_program(sample, signed)
                self.assertEqual(result["status"], "shortest_endpoint_program")
                output, work = literal_program(sample["input"], **result["exponents"])
                self.assertEqual(output, sample["output"])
                self.assertEqual(work["gate_evaluations"], result["execution_gate_evaluations"])
                if dimension == 12:
                    self.assertNotEqual(result["natural_clock"], sample["duration"])

    def test_uniform_constants_version_space_is_exhausted(self):
        parameters = {(u, w) for u in range(468) for w in range(468-u)}
        counts = []
        for dimension in range(1, 7):
            parameters, result = weight_filter(root_sample(dimension), parameters)
            counts.append(result["survivors"])
        self.assertEqual(counts, [109746, 54990, 10857, 721, 47, 0])

    def test_four_power_blocks_are_necessary_and_sufficient_at_width_30(self):
        sample = root_sample(13)
        for inverse in (False, True):
            audit = topology_audit(sample, 3, inverse_exchange=inverse)
            self.assertEqual(len(audit["patterns"]), 49)
            self.assertTrue(all(not r["contains_target"] for r in audit["patterns"]))
        word = [{"operator": "A", "exponent": 33}, {"operator": "E"},
                {"operator": "A", "exponent": 70}, {"operator": "P", "exponent": 2},
                {"operator": "A", "exponent": -3}]
        endpoint, work = literal_word(sample["input"], word)
        self.assertEqual(endpoint, sample["output"])
        self.assertEqual(work["gate_evaluations"], 1318)
        self.physical_return_check(sample)

    def test_inverse_exchange_program_witnesses(self):
        for dimension in range(1, 7):
            root = (dimension,) + (0,)*(dimension-1)
            target, _ = undo_exchange(sweep(root))
            sample = {"input": root, "output": target}
            audit = topology_audit(sample, 1, patterns=["AE"], inverse_exchange=True)
            self.assertTrue(audit["patterns"][0]["contains_target"])
            word = audit["patterns"][0]["witness_program"]
            self.assertEqual(word[-1]["operator"], "Einverse")
            self.assertEqual(literal_word(root, word)[0], target)

    def test_signature_synthesis_against_exhaustive_programs(self):
        cases = []
        for dimension in (2, 3):
            for state in states(dimension):
                target, duration = Family(7, 5).step(state)
                cases.append({"input": state, "output": target, "duration": duration})
        for exponents in ((0, 1), (-2, -1, 0, 1, 2)):
            optimum = None
            for r, s, t, u in product(exponents, repeat=4):
                word = [{"operator": "A", "exponent": r}, {"operator": "E"},
                        {"operator": "A", "exponent": s}, {"operator": "P", "exponent": t},
                        {"operator": "A", "exponent": u}]
                total = 0
                for row in cases:
                    endpoint, work = literal_word(row["input"], word)
                    if endpoint != row["output"]:
                        break
                    total += work["gate_evaluations"]
                else:
                    optimum = total if optimum is None else min(optimum, total)
            result = synthesize_aeapa(cases, exponents)
            if optimum is None:
                self.assertEqual(result["status"], "no_fixed_program_in_library")
            else:
                self.assertEqual(result["total_execution_gates"], optimum)


if __name__ == "__main__":
    unittest.main()
