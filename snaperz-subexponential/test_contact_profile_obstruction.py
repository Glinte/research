from itertools import product
import unittest

from contact_column_coaccess import coaccessible_columns, column_work, count_contact_columns
from contact_prefix_completion import canonical_prefix
from contact_profile_obstruction import (first_row_lower_bound, motif_column,
                                         motif_degree, motif_frontier, reset_frontier,
                                         recognize_motifs, productive_motif_column,
                                         terminal_forcing_pattern)
from periodic_contact_transfer import canonical_frontier, contact_graph
from root_terminal_observation import primitive_word


class ContactProfileObstructionTests(unittest.TestCase):
    def test_first_row_injections_against_full_graph(self):
        for period in range(2, 11):
            frontiers = set()
            for bits in product((0, 1), repeat=period):
                if not any(bits) or any(bits[t] and bits[(t+1) % period] for t in range(period)):
                    continue
                frontiers.add(reset_frontier(bits))
            self.assertEqual(len(frontiers), first_row_lower_bound(period)["distinct_frontiers"])
            graph = contact_graph(period)
            actual = {graph.frontiers[target] for target, _ in graph.rows[0]}
            self.assertTrue({canonical_frontier(*f) for f in frontiers} <= actual)

    def test_every_motif_choice_and_exact_degree(self):
        for delays in ((0,), (2,), (0, 0), (3, 0, 1), (0,)*5):
            flux, required = motif_frontier(delays)
            expected = {motif_column(delays, bits)
                        for bits in product((0, 1), repeat=len(delays)) if any(bits)}
            actual = set(coaccessible_columns(len(flux), flux, required, column_work()))
            self.assertEqual(actual, expected)
            self.assertEqual(len(actual), motif_degree(delays)["columns"])
            self.assertEqual(count_contact_columns(len(flux), flux, required)["total_columns"],
                             len(actual))

    def test_real_canonical_prefixes_realize_the_family(self):
        four = canonical_prefix(4, 2)
        self.assertEqual(canonical_frontier(*four["frontier"]), motif_frontier((0,)))
        twenty = canonical_prefix(20, 18)
        delays = (32,)+(0,)*72
        frontier = motif_frontier(delays)
        self.assertEqual(canonical_frontier(*twenty["frontier"]), frontier)
        count = count_contact_columns(470, *frontier)
        self.assertEqual(count["total_columns"], 2**73-1)

    def test_primitive_choices_give_full_temporal_period(self):
        for repeats in range(2, 8):
            for bits in product((0, 1), repeat=repeats):
                if not any(bits) or len(primitive_word(bits)) != repeats:
                    continue
                flux, required, _ = motif_column((0,)*repeats, bits)
                self.assertEqual(len(primitive_word(tuple(zip(flux, required)))), 6*repeats)

    def test_only_all_low_can_have_a_further_cell(self):
        for delays in ((0,), (2,), (1, 0, 2), (0,)*5):
            for bits in product((0, 1), repeat=len(delays)):
                if not any(bits):
                    continue
                flux, required, _ = motif_column(delays, bits)
                self.assertIsNotNone(terminal_forcing_pattern(flux, required))
                degree = count_contact_columns(len(flux), flux, required)
                self.assertEqual(degree["internal_columns"], 0)
                self.assertEqual(degree["terminal_columns"], int(all(bits)))

    def test_motif_recognition_and_pruning_under_every_rotation(self):
        for delays in ((0,), (2,), (1, 0, 2)):
            flux, required = motif_frontier(delays)
            good_flux, good_required, _ = motif_column(delays, (1,)*len(delays))
            period = len(flux)
            for shift in range(period):
                f = flux[shift:]+flux[:shift]
                e = required[shift:]+required[:shift]
                self.assertIsNotNone(recognize_motifs(f, e))
                result = productive_motif_column(f, e)
                self.assertEqual(result["column"][:2],
                                 (good_flux[shift:]+good_flux[:shift],
                                  good_required[shift:]+good_required[:shift]))
                self.assertIn(result["column"],
                              set(coaccessible_columns(period, f, e, column_work())))


if __name__ == "__main__":
    unittest.main()
