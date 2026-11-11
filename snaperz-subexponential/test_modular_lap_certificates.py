import unittest
from dataclasses import replace

from coordinate_lap_certificates import explicit_cycle
from flow_grammar_obstruction import sweep_with_trace
from modular_lap_certificates import (ModularLap, TimeNode, TimeProgram, interval_word,
                                      periodic_word, reference_modular_lap,
                                      sparse_defect_modular_lap, verify_modular_lap)
from snaperz import catalan_number, reference_count


def pulse_decorated_lap(n):
    rows = explicit_cycle((n,)+(0,)*(n-1))
    traces = [sweep_with_trace(row)[1] for row in rows]
    program = TimeProgram()
    counter = 0

    def word(values):
        nonlocal counter
        roots = []
        for time, value in enumerate(values):
            counter += 1
            roots.append(program.pulse(100+counter, time, program.value(value), program.value(int(value == 0))))

        def build(left, right):
            if right-left == 1:
                return roots[left]
            middle = (left+right)//2
            return program.cut(middle, build(left, middle), build(middle, right))
        return build(0, len(values))

    coordinates = tuple(word([row[i] for row in rows]) for i in range(n))
    pre = tuple(word([row[i] for row in traces]) for i in range(n-1))
    return ModularLap(n, len(rows), program, coordinates, pre, {})


class ModularLapTests(unittest.TestCase):
    def test_exact_counts_match_independent_midpoint_definition(self):
        for n in (*range(1, 13), 16, 20):
            certificate = reference_modular_lap(n)
            result = verify_modular_lap(certificate)
            self.assertEqual(result["status"], "accepted_exactly")
            self.assertEqual({key: result[key] for key in ("period", "epsilon", "pulses")}, reference_count(n))
            self.assertEqual(result["maximum_local_pulses"], 0)
            self.assertEqual(result["work"]["time_positions_enumerated"], 0)

    def test_shifted_modular_tests_are_local_after_interval_restriction(self):
        certificate = pulse_decorated_lap(4)
        total_pulses = sum(node.kind == "pulse" for node in certificate.program.nodes)
        self.assertGreater(total_pulses, 30)
        result = verify_modular_lap(certificate, max_patterns=8)
        self.assertEqual(result["status"], "accepted_exactly")
        self.assertLessEqual(result["maximum_local_pulses"], 3)
        self.assertEqual(result["period"], 6)

    def test_periodic_pulse_words_and_cyclic_last_step(self):
        for n in (2, 3, 4):
            rows = explicit_cycle((n,)+(0,)*(n-1))
            traces = [sweep_with_trace(row)[1] for row in rows]
            program = TimeProgram()
            coordinates = tuple(periodic_word(program, [row[i] for row in rows]) for i in range(n))
            pre = tuple(periodic_word(program, [row[i] for row in traces]) for i in range(n-1))
            certificate = ModularLap(n, len(rows), program, coordinates, pre, {})
            self.assertEqual(verify_modular_lap(certificate)["status"], "accepted_exactly")
        shortened = replace(reference_modular_lap(4), horizon=5)
        result = verify_modular_lap(shortened)
        self.assertEqual((result["status"], result["reason"], result["witness_time"]),
                         ("rejected", "wrong_closing_sweep", 4))
        certificate = reference_modular_lap(4)
        root = certificate.program.cut(5, certificate.pre_gate[0], certificate.program.value(0))
        result = verify_modular_lap(replace(certificate, pre_gate=(root,)+certificate.pre_gate[1:]))
        self.assertEqual(result["reason"], "wrong_closing_gate_inputs")

    def test_every_coordinate_and_pre_gate_is_constrained(self):
        original = reference_modular_lap(4)
        for family in ("coordinates", "pre_gate"):
            for index, root in enumerate(getattr(original, family)):
                old_value = original.program.at(root, 2)
                new_value = original.program.value(int(old_value == 0))
                patched = original.program.cut(2, root, original.program.cut(3, new_value, root))
                roots = list(getattr(original, family))
                roots[index] = patched
                candidate = replace(original, **{family: tuple(roots)})
                result = verify_modular_lap(candidate)
                self.assertEqual(result["status"], "rejected", (family, index, result))
                self.assertNotIn("period", result)
                if result["reason"] == "violated_local_equation":
                    self.assertIn(result["witness_time"], (1, 2))

    def test_primitive_root_count_format_and_budget_controls(self):
        original = reference_modular_lap(4)
        program = TimeProgram()
        coordinates = tuple(interval_word(program, [original.program.at(root, t % 6) for t in range(12)])
                            for root in original.coordinates)
        pre = tuple(interval_word(program, [original.program.at(root, t % 6) for t in range(12)])
                    for root in original.pre_gate)
        result = verify_modular_lap(ModularLap(4, 12, program, coordinates, pre, {}))
        self.assertEqual((result["reason"], result["head_n_visits"]), ("nonunique_root_head", 2))
        malformed = reference_modular_lap(4)
        malformed.program.nodes[0] = TimeNode("cut", (0, 0, 0))
        self.assertEqual(verify_modular_lap(malformed)["reason"], "invalid_DAG_edge")
        for settings, reason in (({"max_nodes": 1}, "certificate_size_budget"),
                                  ({"max_work": 1}, "verification_work_budget"),
                                  ({"max_partitions": 1}, "partition_cache_budget")):
            result = verify_modular_lap(original, **settings)
            self.assertEqual((result["status"], result["reason"]), ("inconclusive", reason))
            self.assertNotIn("period", result)
        result = verify_modular_lap(pulse_decorated_lap(4), max_patterns=1)
        self.assertEqual((result["status"], result["reason"]), ("inconclusive", "local_truth_pattern_budget"))

    def test_catalan_horizon_two_defect_family_is_checked_without_expansion(self):
        for n in (4, 16, 32, 64):
            certificate = sparse_defect_modular_lap(n)
            self.assertFalse(certificate.construction["canonical_lap_enumerated"])
            self.assertLessEqual(catalan_number(n)-certificate.horizon, 2)
            result = verify_modular_lap(certificate, max_patterns=8)
            self.assertEqual(result["status"], "rejected")
            self.assertEqual(result["witness_time"], n-1)
            self.assertLessEqual(result["maximum_local_pulses"], 3)
            self.assertEqual(result["work"]["time_positions_enumerated"], 0)


if __name__ == "__main__":
    unittest.main()
