"""Independent weighted permutation and physical return checks."""

from math import comb, gcd
from random import Random
import unittest

from boundary_word_induction import Op, Tables
from return_clock_lattice import (clock_lattice, family_section_return,
    physical_section_return, section_certificate, word_total_clock)
from snaperz import states


class ReturnClockLatticeTests(unittest.TestCase):
    def test_domain_head_sum_and_closed_gcd(self):
        for dimension in range(1, 9):
            lattice = clock_lattice(dimension)
            self.assertEqual(lattice["head_sum"], sum(x[0] for x in states(dimension)))
            self.assertEqual(lattice["clock_gcd"] * (dimension + 2),
                             lattice["domain_size"] * gcd(dimension + 2, 6))

    def test_signed_weighted_words_including_large_binary_powers(self):
        rng = Random(625831)
        alphabet = [Op(name, exponent) for name in ("A", "P") for exponent in (-4, 1, 7)]
        alphabet += [Op("E"), Op("E", -1)]
        words = [tuple(rng.choice(alphabet) for _ in range(9)) for _ in range(25)]
        words.append((Op("A", 10**40), Op("E", -1), Op("P", -10**30), Op("E")))
        for dimension in range(1, 7):
            tables = Tables(dimension)
            for word in words:
                self.assertEqual(sum(tables.table(word)[1]), word_total_clock(word, dimension))
            power = 10**40 + 1
            self.assertEqual(sum(tables.power(tables.atom("E"), power)[1]),
                             power * clock_lattice(dimension)["head_sum"])

    def test_weighted_conjugacy_and_time_potential_cannot_change_total(self):
        tables = Tables(5)
        word = tables.table((Op("E"), Op("A", -3), Op("P", 9)))
        coordinate_change = tables.table((Op("A", 5), Op("E", -1)))
        conjugated = tables.compose(coordinate_change,
                                   tables.compose(word, tables.invert(coordinate_change)))
        self.assertEqual(sum(conjugated[1]), sum(word[1]))
        potential = [i*i - 17*i for i in range(len(tables.states))]
        corrected = [weight + potential[i] - potential[destination]
                     for i, (destination, weight) in enumerate(zip(word[0], word[1]))]
        self.assertEqual(sum(corrected), sum(word[1]))

    def test_physical_first_returns_against_certified_seeds(self):
        for removed in (1, 2, 3, 4, 5, 7, 8, 16, 17):
            for dimension in range(1, 5):
                for state in states(dimension):
                    direct = physical_section_return(state, removed)
                    reference = family_section_return(state, removed)
                    self.assertEqual(direct["status"], "complete")
                    self.assertEqual(reference["status"], "complete")
                    self.assertEqual((direct["output"], direct["duration"]),
                                     (reference["output"], reference["duration"]))

    def test_full_word_language_is_rejected_at_two_canonical_sections(self):
        for removed, total, residue in ((5, 494, 4), (17, 15447, 5)):
            result = section_certificate(removed, 4, verify_saturation=True)
            self.assertEqual(result["status"], "rejected_by_clock_lattice")
            self.assertEqual(result["total_clock"], total)
            self.assertEqual(result["clock_residue"], residue)
            self.assertEqual(result["saturation_states_explicitly_checked"], total)

    def test_known_uniform_families_pass_and_caps_are_incomplete(self):
        for removed in (1, 2, 3, 4, 8, 16):
            result = section_certificate(removed, 4)
            self.assertEqual(result["status"], "passes_necessary_condition")
        result = section_certificate(5, 4, max_sweeps=1)
        self.assertEqual(result["status"], "incomplete")
        self.assertNotIn("total_clock", result)
        self.assertNotIn("clock_residue", result)

    def test_integer_polynomial_head_clocks_and_rational_escape(self):
        heads = [x[0] for x in states(4)]
        self.assertEqual([heads.count(h) for h in (1, 2, 3, 4)], [5, 5, 3, 1])
        self.assertEqual(sum(h % 2 for h in heads), 8)
        for degree in range(30):
            self.assertEqual(sum(h**degree for h in heads) % 2, 0)
        self.assertEqual(sum(h // 4 for h in heads), 1)
        self.assertEqual(sum(comb(h - 1, 3) for h in heads), 1)

    def test_width_uniform_exponent_fit_fails(self):
        totals = [section_certificate(5, dimension)["total_clock"] for dimension in (1, 2, 3)]
        self.assertEqual(totals, [14, 55, 167])
        ordinary, exchanges = 3 * totals[0] - totals[1], totals[1] - 2 * totals[0]
        self.assertEqual((ordinary, exchanges), (-13, 27))
        self.assertEqual(5 * ordinary + 9 * exchanges, 178)


if __name__ == "__main__":
    unittest.main()
