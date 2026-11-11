from collections import Counter
import unittest

from arithmetic_return_family import inverse_sweep
from contact_lattice import contact_row
from particle_pump_audit import scalar_erasure, scalar_orbit
from period21_normal_form import catalogue
from snaperz import states, sweep
from terminal_three_barrier import (THREE_WORDS, difference, erodible_extension_chain,
                                    matching_length, sharp_witnesses, terminal_prefix)


class TerminalThreeTests(unittest.TestCase):
    def test_linear_three_cycle_of_derivatives(self):
        for word in THREE_WORDS:
            derivative = difference(word)
            self.assertEqual(sum(derivative), 2)
            self.assertFalse(any(derivative[t] == derivative[t - 1] == 0 for t in range(3)))
            self.assertEqual(difference(difference(difference(derivative))), derivative)

    def test_sharp_family_every_width_through_200(self):
        work = Counter()
        previous = None
        for n, source in enumerate(sharp_witnesses(200, work), 1):
            if previous is not None:
                expected = inverse_sweep(previous) + (1,) if n % 3 == 2 else inverse_sweep(previous + (1,))
                self.assertEqual(source, expected)
            bits = terminal_prefix(source, n + 2)
            word = tuple(int((t + n) % 3 != 0) for t in range(3))
            self.assertEqual(matching_length(bits, word), n + 1)
            previous = source
        self.assertEqual(work['inverse_sweeps'], 199)

    def test_complete_small_states_and_contact_rule(self):
        for n in range(1, 9):
            for state in states(n):
                bits = terminal_prefix(state, n + 2)
                self.assertTrue(all(matching_length(bits, word) <= n + 1 for word in THREE_WORDS))
                after = sweep(state)
                old, new = contact_row(state), contact_row(after)
                for k in range(1, n):
                    a, b = (old >> (k - 1)) & 1, (new >> (k - 1)) & 1
                    left = 1 if k == 1 else (new >> (k - 2)) & 1
                    if a or b:
                        self.assertEqual(left, a ^ b)
                    if k == n - 1:
                        self.assertEqual(left, a ^ b)

    def test_extension_depth_is_sharp(self):
        orbit = scalar_orbit((1, 1, 1), Counter())
        chain = erodible_extension_chain(orbit)
        self.assertEqual([len(x[0]) for x in chain], [4, 5])
        self.assertEqual([len(x) for x in chain], [5, 5])
        self.assertEqual(len(erodible_extension_chain(((1,),))), 1)
        for child in chain:
            self.assertGreater(scalar_erasure(child[0], Counter()), 0)

    def test_new_torsion_cycles_do_not_have_unbounded_compatible_lifts(self):
        cat = catalogue()
        for kind, index in (('pump', 1), ('pump', 90), ('finite', 1), ('finite', 65)):
            source = cat.materialize(cat.point(kind, index))
            chain = erodible_extension_chain(scalar_orbit(source, Counter()))
            self.assertLessEqual(len(chain), 2)
        with self.assertRaises(ValueError):
            erodible_extension_chain(scalar_orbit((2, 2, 0, 0), Counter()))
        with self.assertRaises(ValueError):
            list(sharp_witnesses(0))


if __name__ == '__main__':
    unittest.main()
