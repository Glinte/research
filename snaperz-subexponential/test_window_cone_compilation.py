from random import Random
from itertools import product
from math import comb
import unittest

from joint_history_windows import history_patches
from mass_window_words import bounded_mass_words
from snaperz import states, sweep
from window_cone_compilation import ConeCompilationLimit, compile_cones, count_compiled
from window_support_closure import sweep_projection


class WindowConeTests(unittest.TestCase):
    def test_mass_bounded_enumeration_skips_the_full_coordinate_cube(self):
        for length in range(6):
            for mass in range(6):
                actual = list(bounded_mass_words(length, mass))
                expected = [x for x in product(range(mass+1), repeat=length) if sum(x) <= mass]
                self.assertEqual(actual, expected)
                self.assertEqual(len(actual), comb(length+mass, length))
        # The implementation is iterative, including degenerate large spans.
        self.assertEqual(list(bounded_mass_words(2000, 0)), [(0,)*2000])
        for args in ((-1, 2), (2, -1), (True, 2)):
            with self.assertRaises(ValueError):
                list(bounded_mass_words(*args))

    def test_translation_and_original_terminal_count(self):
        rng = Random(291801)
        for n in range(1, 6):
            domain = list(states(n))
            for w, h in ((1, 0), (1, 1), (1, 2), (min(2, n), 1)):
                selected = rng.sample(domain, min(4, len(domain)))
                tables = [set(rows) for rows in zip(*(history_patches(x, w, h) for x in selected))]
                accepted = [x for x in domain if all(row in table for row, table in
                            zip(history_patches(x, w, h), tables))]
                expected_image = set()
                for x in accepted:
                    for _ in range(h):
                        x = sweep(x)
                    expected_image.add(x)
                result = compile_cones(n, w, h, tables)
                actual = {x for x in domain if all(x[i:i+result['span']] in table
                          for i, table in enumerate(result['tables']))}
                self.assertEqual(actual, expected_image)
                counts = count_compiled(result)
                self.assertEqual(counts['states'], len(accepted))
                self.assertEqual(counts['terminal_states'], sum(x[-1] == 1 for x in accepted))

    def test_full_domain_and_physical_walls(self):
        n, w, h = 5, 2, 2
        tables = [set(rows) for rows in zip(*(history_patches(x, w, h) for x in states(n)))]
        result = compile_cones(n, w, h, tables)
        self.assertEqual(result['span'], n)
        self.assertEqual(result['candidate_words'], comb(2*n, n))
        counts = count_compiled(result)
        self.assertEqual((counts['states'], counts['terminal_states']), (42, 14))

    def test_invariant_domain_is_not_shifted(self):
        n, w, h = 5, 3, 1
        root = (n,)+(0,)*(n-1)
        orbit, state = [], root
        while not orbit or state != root:
            orbit.append(state)
            state = sweep(state)
        # Full enough joint features isolate this finite root cycle.
        tables = [set(rows) for rows in zip(*(history_patches(x, w, h) for x in orbit))]
        original = {x for x in states(n) if all(row in table for row, table in
                    zip(history_patches(x, w, h), tables))}
        self.assertEqual(original, set(orbit))
        result = compile_cones(n, w, h, tables)
        compiled = {x for x in states(n) if all(x[i:i+result['span']] in table
                    for i, table in enumerate(result['tables']))}
        self.assertEqual(compiled, original)

    def test_terminal_readout_tracks_the_original_state(self):
        n, w, h = 4, 4, 1
        tables = [{history_patches((1,)*n, w, h)[0]}]
        result = compile_cones(n, w, h, tables)
        # A(1111)=2020: counting terminal ones after the rotation would
        # silently give zero instead of the requested count of one.
        shifted = sweep_projection(n, result['span'], result['tables'])
        self.assertEqual(shifted['terminal_states'], 0)
        counts = count_compiled(result)
        self.assertEqual((counts['states'], counts['terminal_states']), (1, 1))

    def test_cap_and_validation(self):
        n, w, h = 4, 1, 1
        root = (n,)+(0,)*(n-1)
        tables = [{row} for row in history_patches(root, w, h)]
        with self.assertRaises(ConeCompilationLimit):
            compile_cones(n, w, h, tables, work_cap=1)
        with self.assertRaises(ValueError):
            compile_cones(n, w, h, tables, work_cap=0)


if __name__ == '__main__':
    unittest.main()
