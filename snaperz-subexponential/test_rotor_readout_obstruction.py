import itertools
import unittest
from dataclasses import replace
from fractions import Fraction
from math import lcm

from arrival_threshold import SwitchGraph
from rotor_pair import invoke
from rotor_readout_obstruction import (affine_witness_bound, finite_read_tree, harmonic_budget,
                                       pair_reset_count, run_invocations,
                                       universal_mass_gate)
from snaperz import sweep


class RotorReadoutTests(unittest.TestCase):
    def test_every_small_graph_memory_and_completed_prefix(self):
        for R in (1, 2):
            for edges in itertools.product(range(-2, R), repeat=2*R):
                graph = SwitchGraph(edges[:R], edges[R:])
                budget = harmonic_budget(graph)
                self.assertLessEqual(2*budget.variation, R)
                entries = tuple(t % R for t in range(9))
                counts = {}
                for initial in range(1 << R):
                    result = run_invocations(graph, initial, entries)
                    phase, expected_exits = initial, []
                    for entry in entries:
                        sink, after = invoke(replace(graph, start=entry), phase)
                        if sink is None:
                            break
                        phase = after
                        expected_exits.append(sink)
                    self.assertEqual(result["exits"], expected_exits)
                    self.assertEqual(result["phase_after_completed"], phase)
                    self.assertEqual(budget.identity_residual(initial, phase,
                                                              result["entries_completed"], expected_exits), 0)
                    counts.setdefault(len(expected_exits), []).append(expected_exits.count(-2))
                for values in counts.values():
                    self.assertLessEqual(max(values)-min(values), 2*budget.variation)

    def test_traps_caps_and_exact_entry_order_independence(self):
        graph = SwitchGraph((-2, 1), (1, 1))
        budget = harmonic_budget(graph)
        self.assertEqual(budget.hitting, (Fraction(1, 2), Fraction(0)))
        result = run_invocations(graph, 0, (0, 0))
        self.assertEqual(result["status"], "nonterminating")
        self.assertEqual(result["exits"], [-2])
        self.assertEqual(budget.identity_residual(0, result["phase_after_completed"], (0,), (-2,)), 0)
        capped = run_invocations(graph, 0, (0,), max_steps=0)
        self.assertEqual(capped["status"], "inconclusive")
        self.assertEqual(capped["completed_invocations"], 0)
        graph = SwitchGraph((-1, -2), (1, 0))
        budget = harmonic_budget(graph)
        outputs = []
        for entries in ((0, 0, 1, 1), (1, 0, 1, 0)):
            result = run_invocations(graph, 0, entries)
            self.assertEqual(result["status"], "complete")
            self.assertEqual(budget.identity_residual(0, result["phase_after_completed"], entries, result["exits"]), 0)
            outputs.append((result["exits"].count(-2), result["phase_after_completed"]))
        self.assertEqual(outputs[0], outputs[1])

    def test_finite_read_budget_is_linear_and_exhausts(self):
        for horizon in (1, 2, 3, 4, 8, 16, 32):
            for bit in (0, 1):
                spec = finite_read_tree(horizon, bit)
                graph, initial, H = spec["graph"], spec["phase"], spec["answer_budget"]
                budget = harmonic_budget(graph)
                self.assertEqual(2*budget.variation, H)
                result = run_invocations(graph, initial, (0,)*(2*H))
                first_sink, second_sink = (-2, -1) if bit else (-1, -2)
                self.assertEqual(result["exits"], [first_sink]*H+[second_sink]*H)
                self.assertEqual((result["phase_after_completed"] >> spec["label_switch"]) & 1, bit)
                self.assertEqual(budget.identity_residual(initial, result["phase_after_completed"],
                                                          result["entries_completed"], result["exits"]), 0)
                self.assertEqual(len(graph.even), 2*H)
        # The extra logical label is necessary for this particular decoder:
        # without it, one epoch's final leaf memory is the opposite initial code.
        zero, one = finite_read_tree(8, 0, keep_label=False), finite_read_tree(8, 1, keep_label=False)
        result = run_invocations(zero["graph"], zero["phase"], (0,)*8)
        self.assertEqual(result["phase_after_completed"], one["phase"])

    def test_all_admitted_small_universal_mass_memories(self):
        for B in range(2, 8):
            gate = universal_mass_gate(B)
            D, k = lcm(*range(1, B+1)), len(gate.core.weights)
            self.assertEqual(gate.common_period, D)
            self.assertEqual(k, (D-1).bit_length())
            for mass in range(2, B+1):
                for core in range(1 << k):
                    initial = core | ((mass-2) << k)
                    before = gate.decode(initial)
                    sink, final = invoke(gate.graph, initial)
                    self.assertEqual(sink, -1)
                    self.assertEqual(gate.decode(final), sweep(before))
                    self.assertEqual(final >> k, initial >> k)

    def test_initialization_and_shared_graph_at_larger_mass_bounds(self):
        for B in (8, 12, 16, 24, 32):
            gate = universal_mass_gate(B)
            for mass in (2, 3, B//2, B):
                for a in (1, mass//2, mass):
                    pair = (a, mass-a)
                    initial = gate.encode(*pair)
                    self.assertEqual(gate.decode(initial), pair)
                    phase = initial
                    for _ in range(2*mass+1):
                        pair = sweep(pair)
                        result = run_invocations(gate.graph, phase, (0,), max_steps=100000)
                        self.assertEqual(result["status"], "complete")
                        phase = result["phase_after_completed"]
                        self.assertEqual(gate.decode(phase), pair)

    def test_reset_count_and_canonical_membership_of_pair_witnesses(self):
        for mass in range(2, 12):
            for a in range(1, mass+1):
                pair, count = (a, mass-a), 0
                for H in range(50):
                    self.assertEqual(pair_reset_count(H, mass, a), count)
                    count += pair[0] == 1
                    pair = sweep(pair)
        for multiple in (1, 10, 1000000, 10**100):
            H = 6*multiple
            self.assertEqual(pair_reset_count(H, 2)-pair_reset_count(H, 3), multiple)
        rows, state = [], (3, 0, 0)
        for _ in range(5):
            rows.append(state)
            state = sweep(state)
        self.assertEqual(state, rows[0])
        self.assertEqual(set(rows), {(3, 0, 0), (2, 1, 0), (1, 2, 0), (2, 0, 1), (1, 1, 1)})

    def test_input_validation(self):
        gate = universal_mass_gate(4)
        for call in (lambda: universal_mass_gate(True), lambda: universal_mass_gate(1),
                     lambda: gate.encode(0, 3), lambda: gate.encode(3, 3),
                     lambda: gate.decode(-1), lambda: gate.decode(1 << len(gate.graph.even)),
                     lambda: gate.decode(3 << len(gate.core.weights)),
                     lambda: harmonic_budget(gate.graph, selected=(3,)),
                     lambda: harmonic_budget(gate.graph, max_switches=0),
                     lambda: finite_read_tree(0, 1), lambda: finite_read_tree(3, True),
                     lambda: run_invocations(gate.graph, 0, (-1,))):
            with self.assertRaises(ValueError):
                call()

    def test_affine_dual_rail_and_amplified_output_bounds(self):
        inputs = ((0, 0), (1, 0), (0, 1), (1, 1))
        coeff = (1, -1, -1, 1)
        for scale in (1, 2, 3, 1000, 1 << 256):
            fixed = affine_witness_bound(coeff, inputs, (0, 0, 0, 1), scale=scale)
            variable = affine_witness_bound(coeff, inputs, (0, 0, 0, 1), scale=scale,
                                             fixed_initial_memory=False)
            self.assertEqual(fixed["required_switches"], scale)
            self.assertEqual(variable["required_switches"], (scale+1)//2)
            pairs = ((1, 1), (2, 1), (3, 1))
            result = affine_witness_bound((1, -2, 1), pairs, tuple(sweep(x)[0] for x in pairs), scale=scale)
            self.assertEqual(result["required_switches"], 2*scale)
        # An unamplified AND is a valid one-switch positive control.
        gate = SwitchGraph((-1,), (-2,))
        observed = [run_invocations(gate, 0, (0,)*sum(x))["exits"].count(-2) for x in inputs]
        self.assertEqual(observed, [0, 0, 0, 1])

        # Full two-switch graph audit on an affine complementary encoding.
        # Input token counts at entries 0,1 are Q*(2-a-b), Q*(a+b).
        for edges in itertools.product(range(-2, 2), repeat=4):
            graph = SwitchGraph(edges[:2], edges[2:])
            for scale in (1, 3):
                per_input = []
                fixed_values = {phase: [] for phase in range(4)}
                for x in inputs:
                    entries = (0,)*(scale*(2-sum(x)))+(1,)*(scale*sum(x))
                    values = []
                    for phase in range(4):
                        result = run_invocations(graph, phase, entries)
                        if result["status"] == "complete":
                            value = result["exits"].count(-2)
                            values.append(value)
                            fixed_values[phase].append(value)
                    per_input.append(values)
                for values in fixed_values.values():
                    if len(values) == 4:
                        bound = affine_witness_bound(coeff, inputs, values)
                        self.assertLessEqual(bound["required_switches"], 2)
                if all(per_input):
                    for sign in (-1, 1):
                        values = [max(v) if sign*c > 0 else min(v) for c, v in zip(coeff, per_input)]
                        bound = affine_witness_bound(coeff, inputs, values, fixed_initial_memory=False)
                        self.assertLessEqual(bound["required_switches"], 2)
        with self.assertRaises(ValueError):
            affine_witness_bound((1, -1), ((0,), (1,)), (0, 1))

    def test_canonical_only_amplification_witness(self):
        for n in (*range(3, 40), 64, 256, 1000):
            root = (n,)+(0,)*(n-1)
            following = (n-1, 1)+(0,)*(n-2)
            previous = (1, n-1)+(0,)*(n-2)
            self.assertEqual(sweep(root), following)
            self.assertEqual(sweep(previous), root)
            inputs = (root, following, previous)
            outputs = tuple(sweep(x)[0] for x in inputs)
            self.assertEqual(outputs, (n-1, n-2, n))
            for Q in (1, 17, 1 << n):
                for fixed in (False, True):
                    result = affine_witness_bound((n-2, -(n-1), 1), inputs, outputs,
                                                   scale=Q, fixed_initial_memory=fixed)
                    numerator = (2 if fixed else 1)*n*Q
                    self.assertEqual(result["required_switches"], (numerator+n-2)//(n-1))


if __name__ == "__main__":
    unittest.main()
