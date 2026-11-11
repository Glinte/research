import unittest
from math import comb

from guard_band_map import Components, band_count, build_map, cycle_labels
from guard_tree_control import to_star
from snaperz import reference_count, states, sweep
from whirling_recognition import bottom_swap, ordinary_sweep


def word(state):
    return "".join("1" * a + "0" for a in state)


def rotated_word(binary):
    height = 0
    for i, bit in enumerate(binary):
        height += 1 if bit == "1" else -1
        if height == 0:
            return binary[1:i] + "1" + binary[i + 1:] + "0"
    raise ValueError("not a nonempty Dyck word")


class GuardBandTests(unittest.TestCase):
    def test_boundary_permutation_and_independent_dyck_band_counts(self):
        for n in range(1, 10):
            model = build_map(n)
            occurrences = 0
            for i, state in enumerate(model.domain):
                self.assertEqual(model.domain[model.boundary[i]], sweep(state))
                self.assertEqual(model.domain[model.ordinary[i]], ordinary_sweep(state))
                self.assertEqual(word(ordinary_sweep(state)), rotated_word(word(state)))
                binary = word(state)
                occurrences += sum(binary[j:j + 3] == "001" for j in range(len(binary) - 2))
            self.assertEqual(occurrences, band_count(n))
            inventory = model.inventory()
            reference = reference_count(n)
            self.assertEqual(inventory["canonical_period"], reference["period"])
            self.assertEqual(inventory["canonical_pulses"], reference["pulses"])

    def test_leaf_slide_control_words_on_entire_small_domains(self):
        for n in range(1, 8):
            for state in states(n):
                control = to_star(state)
                current = state
                for action, count in control.operations:
                    if action == "rotate":
                        for _ in range(count):
                            current = ordinary_sweep(current)
                    else:
                        self.assertEqual(action, "slide")
                        self.assertEqual(count, 1)
                        changed = bottom_swap(current, n - 2)
                        self.assertNotEqual(changed, current)
                        current = changed
                self.assertEqual(current, (1,) * n)
                self.assertEqual(control.slides, control.depth_drop)
                self.assertLessEqual(control.slides, n * (n - 1) // 2)
                self.assertLessEqual(control.rotations, (control.slides + 1) * (2 * n - 1))

    def test_last_layer_alone_connects_ordinary_cycles(self):
        for n in range(1, 11):
            model = build_map(n)
            vertices, at = cycle_labels(model.ordinary)
            components = Components(len(vertices))
            if model.layers:
                for a, b in model.layers[-1]:
                    components.join(at[a], at[b])
            self.assertEqual(components.count, 1)
            self.assertEqual(model.inventory()["components"], 1)

    def test_handle_count_and_factorization_order(self):
        for n in range(1, 8):
            model = build_map(n)
            report = model.check_band_attachments()
            self.assertEqual(report["splits"] + report["joins"], band_count(n))
        model = build_map(4)
        wrong = list(model.ordinary)
        for layer in model.layers:
            for a, b in layer:
                wrong[a], wrong[b] = wrong[b], wrong[a]
        self.assertNotEqual(tuple(wrong), model.boundary)
        self.assertEqual(model.inventory()["genus"], 1)

    def test_formula_and_genus_bounds_have_exact_integer_meanings(self):
        for n in range(3, 151):
            catalan = comb(2 * n, n) // (n + 1)
            self.assertEqual(2 * (2 * n - 1) * band_count(n),
                             (n - 1) * (n - 2) * catalan)
        for n in range(3, 10):
            row = build_map(n).inventory()
            twice = row["bands"] - row["ordinary_cycles"] - row["snaperz_cycles"] + 2
            self.assertEqual(twice, 2 * row["genus"])
            self.assertGreaterEqual(twice, row["bands"] - 2 * row["states"] + 2)
            self.assertLessEqual(twice, row["bands"])

    def test_invalid_inputs_and_caps(self):
        for n in [0, -1, True, 2.5]:
            with self.assertRaises(ValueError):
                build_map(n)
            with self.assertRaises(ValueError):
                band_count(n)
        with self.assertRaises(ValueError):
            build_map(10, max_states=100)
        with self.assertRaises(ValueError):
            to_star((4, 0, 0, 0), max_operations=0)
        for state in [(), (0, 2), (3, 0), (1, -1), (True,)]:
            with self.assertRaises(ValueError):
                to_star(state)


if __name__ == "__main__":
    unittest.main()
