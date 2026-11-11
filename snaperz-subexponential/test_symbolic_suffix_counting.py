from collections import Counter
from itertools import product
import unittest

from contact_prefix_completion import canonical_prefix
from snaperz import catalan_number, states, sweep
from symbolic_suffix_counting import (BoundaryCircuit, count_boundary_family,
                                      motif_choice_circuit, stitched_prefix_circuit,
                                      suffix_states)


def full_prefix_counts(trace, suffix_width):
    """Independent full-state enumeration, with no boundary transfer tables."""
    cut, period = len(trace[0]), len(trace)
    even = odd = 0
    for start in states(cut+suffix_width):
        if start[:cut] != trace[0]:
            continue
        state, visits = start, 0
        minima = [len(start)]*len(start)
        for phase in range(period):
            if state[:cut] != trace[phase]:
                break
            visits += state[-1]
            mass = 0
            for index, value in enumerate(state):
                mass += value
                minima[index] = min(minima[index], mass-index-1)
            state = sweep(state)
        else:
            if state == start and not any(minima):
                odd += visits % 2
                even += 1-visits % 2
    return even, odd


def expanded_family(circuit, root):
    values = {}
    for index in circuit.reachable(root):
        node = circuit.nodes[index]
        if node.kind == "empty":
            value = Counter({(): 1})
        elif node.kind == "letter":
            value = Counter({(node.arguments,): 1})
        elif node.kind == "add":
            value = values[node.arguments[0]]+values[node.arguments[1]]
        else:
            value = Counter()
            for a, count_a in values[node.arguments[0]].items():
                for b, count_b in values[node.arguments[1]].items():
                    value[a+b] += count_a*count_b
        values[index] = value
    return values[root]


def direct_family_counts(words, width):
    """Enumerate words and suffix paths; avoid matrices and inclusion-exclusion."""
    configurations = set(suffix_states(width))
    even = odd = 0
    for word, multiplicity in words.items():
        for start in configurations:
            state, visited, parity = start, set(), 0
            for flux, required in word:
                visited.update(j for j in range(width) if sum(state[j:]) == width-j)
                parity ^= state[-1]
                if required >= 0 and state[0] != required:
                    break
                following = list(state)
                following[0] += flux
                if following[0] < 0:
                    break
                for j in range(width-1):
                    if following[j] == 1:
                        following[j], following[j+1] = following[j+1]+1, 0
                    elif following[j] >= 2:
                        following[j] -= 1
                        following[j+1] += 1
                state = tuple(following)
                if state not in configurations:
                    break
            else:
                if state == start and len(visited) == width:
                    even += multiplicity*(1-parity)
                    odd += multiplicity*parity
    return even, odd


class SymbolicSuffixTests(unittest.TestCase):
    def test_suffix_state_bijection_against_inequalities(self):
        for width in range(1, 5):
            expected = {q for q in product(range(width+1), repeat=width)
                        if all(sum(q[j:]) <= width-j for j in range(width))}
            self.assertEqual(set(suffix_states(width)), expected)
            self.assertEqual(len(expected), catalan_number(width+1))

    def test_fixed_prefix_counts_against_full_physical_trajectories(self):
        for reference_width in range(3, 7):
            for cut in (reference_width-2, reference_width-1):
                prefix = canonical_prefix(reference_width, cut)
                trace, state = [], (reference_width,)+(0,)*(reference_width-1)
                for _ in range(prefix["period"]):
                    trace.append(state[:cut])
                    state = sweep(state)
                circuit = BoundaryCircuit()
                root = circuit.word(zip(*prefix["frontier"]))
                for width in range(1, 4):
                    result = count_boundary_family(circuit, root, width,
                                                   initial_height=reference_width-cut)
                    self.assertEqual(result["status"], "complete_exact")
                    self.assertEqual((result["even"], result["odd"]),
                                     full_prefix_counts(trace, width))

    def test_general_family_algebra_and_multiplicities(self):
        circuit = BoundaryCircuit()
        a = circuit.word(((1, -1), (-1, 1)))
        b = circuit.word(((0, -1), (0, 0)))
        root = circuit.power(circuit.add(circuit.add(a, b), b), 3)
        words = expanded_family(circuit, root)
        self.assertEqual(sum(words.values()), 27)
        for width in range(1, 5):
            result = count_boundary_family(circuit, root, width)
            expected = direct_family_counts(words, width)
            self.assertEqual((result["even"], result["odd"]), expected)
            modular = count_boundary_family(circuit, root, width, modulus=9)
            self.assertEqual((modular["even_residue"], modular["odd_residue"]),
                             tuple(value % 9 for value in expected))

    def test_choice_motifs_against_independent_full_prefixes(self):
        first = (2, 1, 4, 3, 2, 1)
        second = (0, 3, 0, 1, 1, 1)
        for repeats in range(1, 5):
            circuit, root = motif_choice_circuit(repeats)
            for width in range(1, 4):
                expected = [0, 0]
                for bits in product((0, 1), repeat=repeats):
                    trace = []
                    for bit in bits:
                        third = (2, 0, 0, 0, 1 if bit else 3, 1 if bit else 3)
                        trace.extend(zip(first, second, third))
                    counts = full_prefix_counts(trace, width)
                    expected = [a+b for a, b in zip(expected, counts)]
                result = count_boundary_family(circuit, root, width, initial_height=1)
                self.assertEqual((result["even"], result["odd"]), tuple(expected))
                self.assertEqual(result["total"], int(width == 1))

    def test_contact_cancellation_needs_no_enormous_integer(self):
        repeats = 10**100+1
        circuit = BoundaryCircuit()
        root = circuit.power(circuit.add(circuit.letter(0, -1), circuit.letter(0, 0)), repeats)
        exact = count_boundary_family(circuit, root, 1, max_integer_bits=128)
        self.assertEqual(exact["status"], "integer_budget")
        self.assertNotIn("total", exact)
        modular = count_boundary_family(circuit, root, 1, modulus=5, max_integer_bits=128)
        self.assertEqual(modular["status"], "complete_modular")
        self.assertEqual((modular["even_residue"], modular["odd_residue"]), (0, 1))
        self.assertLessEqual(modular["work"]["maximum_integer_bits"], 3)
        self.assertLess(len(circuit.nodes), 500)

    def test_stitched_prefix_families_are_rejected_without_profile_enumeration(self):
        for repeats in (1, 2, 10**100):
            circuit, root, charges = stitched_prefix_circuit(17, 20, (18, 19), repeats)
            result = count_boundary_family(circuit, root, 3, initial_height=0, modulus=29)
            self.assertEqual(result["status"], "complete_modular")
            self.assertEqual((result["even_residue"], result["odd_residue"]), (0, 0))
            self.assertEqual(charges["paid_reference_sweeps"], 1874)
            self.assertEqual(result["temporal_length"], 470+936*repeats)
            self.assertLess(result["work"]["scalar_products"], 20000)
            self.assertLess(result["reachable_circuit_nodes"], 600)

    def test_unforced_suffix_counts_full_erodible_fixed_states(self):
        for width in range(1, 5):
            for period in range(1, 11):
                circuit = BoundaryCircuit()
                root = circuit.power(circuit.letter(0, -1), period)
                result = count_boundary_family(circuit, root, width, initial_height=0)
                self.assertEqual((result["even"], result["odd"]),
                                 full_prefix_counts([()]*period, width))

    def test_caps_and_invalid_inputs_never_report_counts(self):
        circuit = BoundaryCircuit()
        root = circuit.power(circuit.letter(0, -1), 10)
        state_cap = count_boundary_family(circuit, root, 4, max_states=5)
        self.assertEqual(state_cap["status"], "state_budget")
        product_cap = count_boundary_family(circuit, root, 2, max_products=1)
        self.assertEqual(product_cap["status"], "product_budget")
        self.assertNotIn("total", product_cap)
        with self.assertRaises(ValueError):
            circuit.letter(1, 0)
        with self.assertRaises(ValueError):
            circuit.add(root, circuit.letter(0, -1))
        with self.assertRaises(ValueError):
            count_boundary_family(circuit, root, 1, modulus=6)


if __name__ == "__main__":
    unittest.main()
