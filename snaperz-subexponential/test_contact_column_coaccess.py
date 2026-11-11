import unittest

from contact_column_coaccess import (CoaccessBudget, coaccessible_columns,
                                     column_work, count_contact_columns)
from periodic_contact_transfer import (ContactGraph, can_continue, contact_columns,
                                       contact_graph, contact_heights)


class ContactColumnCoaccessTests(unittest.TestCase):
    def test_every_small_reachable_frontier(self):
        for period in range(1, 12):
            graph = contact_graph(period, rotation_quotient=False)
            self.assertIsInstance(graph, ContactGraph)
            for flux, required in graph.frontiers:
                if not can_continue(contact_heights(flux), required):
                    continue
                old_work = {"temporal_walk_nodes": 0, "terminal_checks": 0}
                expected = set(contact_columns(period, flux, required, old_work, 1000000))
                work = column_work()
                columns = list(coaccessible_columns(period, flux, required, work))
                self.assertEqual(set(columns), expected)
                self.assertEqual(len(columns), len(set(columns)))
                # At most period productive nodes per internal output.
                self.assertLessEqual(work["walk_nodes"], period*len(columns))

    def test_exact_degree_without_column_enumeration(self):
        for period in range(1, 10):
            graph = contact_graph(period)
            for flux, required in graph.frontiers:
                count = count_contact_columns(period, flux, required)
                self.assertEqual(count["status"], "complete")
                columns = list(coaccessible_columns(period, flux, required, column_work()))
                self.assertEqual(count["total_columns"], len(columns))
        self.assertEqual(count_contact_columns(5, (0,)*5, (-1,)*5, max_cells=1)["status"],
                         "count_budget")

    def test_closing_and_contact_conditions_are_separate(self):
        work = column_work()
        columns = list(coaccessible_columns(1, (0,), (-1,), work))
        self.assertEqual(columns, [((0,), (0,), 1)])
        self.assertEqual(work["walk_nodes"], 0)

    def test_explicit_budgets(self):
        with self.assertRaises(CoaccessBudget) as error:
            list(coaccessible_columns(5, (0,)*5, (-1,)*5, column_work(), max_dp_rows=1))
        self.assertEqual(error.exception.reason, "dp_budget")
        with self.assertRaises(CoaccessBudget) as error:
            list(coaccessible_columns(5, (0,)*5, (-1,)*5, column_work(), max_walk_nodes=0))
        self.assertEqual(error.exception.reason, "walk_budget")


if __name__ == "__main__":
    unittest.main()
